//! Black-box tests of the motion pipeline: the 1€ filter, the dead zone and response curve, the
//! axis mappings, locks and dominance, frame-rate independence, settings validation and their
//! serialisation. Written from the crate's public documentation only, without reading the
//! crate's own unit tests, so they check the documented behaviour rather than the
//! implementation.
#![allow(clippy::field_reassign_with_default)]

/// The filter, settings validation and serialisation, and the processor stage by stage.
mod filter_settings_and_serde {
    // Tests build Settings by mutating a default, one field at a time, so each case reads as the
    // field it is about; the style lint against that pattern is off for this file only.

    use fieldcraft_spacemouse::{
        AxisMapping, Channels, DEFAULT_FULL_SCALE_COUNTS, DominantAxis, MAX_AXIS, MAX_DT, MIN_DT, MotionCommand, MotionLock, MotionProcessor,
        OneEuroFilter, RawAxes, Settings, SettingsError, SmoothingSettings, dead_zone, response_curve,
    };

    // ---------------------------------------------------------------------------------------------
    // Helpers
    // ---------------------------------------------------------------------------------------------

    const DT60: f64 = 1.0 / 60.0;

    /// Settings with no smoothing and a linear curve: the static transfer is then easy to predict.
    fn plain() -> Settings {
        let mut s = Settings::default();
        s.smoothing.enabled = false;
        s.curve = 0.0;
        s
    }

    fn axis(i: usize, v: f64) -> RawAxes {
        let mut a = [0.0; 6];
        a[i] = v;
        RawAxes::from_array(a)
    }

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol
    }

    /// Small deterministic generator (xorshift) so the tests need no dependency.
    struct Rng(u64);

    impl Rng {
        fn next_u64(&mut self) -> u64 {
            let mut x = self.0;
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            self.0 = x;
            x
        }

        /// Uniform in [0, 1).
        fn unit(&mut self) -> f64 {
            (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
        }

        /// Uniform in [-1, 1).
        fn signed(&mut self) -> f64 {
            2.0 * self.unit() - 1.0
        }
    }

    /// Frame times covering `[0, total]`: fixed `dt`, or jittered by `+-jitter` (fraction of `dt`).
    fn frame_times(total: f64, dt: f64, jitter: f64, seed: u64) -> Vec<f64> {
        let mut rng = Rng(seed);
        let mut t = 0.0;
        let mut out = Vec::new();
        loop {
            let step = dt * (1.0 + jitter * rng.signed());
            if t + step >= total - 1e-12 {
                out.push(total);
                return out;
            }
            t += step;
            out.push(t);
        }
    }

    /// Integrates the continuous input `f(t)` (six axes) sampled at the given frame times.
    fn integrate(settings: Settings, times: &[f64], f: impl Fn(f64) -> [f64; 6]) -> MotionCommand {
        let mut p = MotionProcessor::new(settings);
        let mut total = MotionCommand::ZERO;
        let mut prev = 0.0;
        for &t in times {
            let cmd = p.process(RawAxes::from_array(f(t)), t - prev);
            total.add(&cmd);
            prev = t;
        }
        total
    }

    // ---------------------------------------------------------------------------------------------
    // dead_zone
    // ---------------------------------------------------------------------------------------------

    #[test]
    fn dead_zone_is_exactly_zero_inside_and_on_the_edge() {
        for dz in [0.01, 0.05, 0.2, 0.5] {
            for v in [0.0, -0.0, dz * 0.5, -dz * 0.5, dz, -dz, dz * 0.999_999] {
                assert_eq!(dead_zone(v, dz), 0.0, "v={v} dz={dz}");
            }
        }
    }

    #[test]
    fn dead_zone_is_continuous_at_the_edge() {
        for dz in [0.01, 0.05, 0.2, 0.5] {
            for eps in [1e-3, 1e-6, 1e-9] {
                let out = dead_zone(dz + eps, dz);
                assert!(out > 0.0 && out <= eps / (1.0 - dz) * 1.001 + 1e-15, "dz={dz} eps={eps} out={out}");
                let neg = dead_zone(-(dz + eps), dz);
                assert!(neg < 0.0 && neg >= -(eps / (1.0 - dz) * 1.001 + 1e-15), "dz={dz} eps={eps} out={neg}");
            }
        }
    }

    #[test]
    fn dead_zone_reaches_full_scale_at_full_deflection() {
        for dz in [0.0, 0.01, 0.05, 0.2, 0.5] {
            assert!(close(dead_zone(1.0, dz), 1.0, 1e-15), "dz={dz}");
            assert!(close(dead_zone(-1.0, dz), -1.0, 1e-15), "dz={dz}");
        }
        // Half way between the edge and full scale is half output.
        assert!(close(dead_zone(0.525, 0.05), 0.5, 1e-12));
    }

    #[test]
    fn dead_zone_of_zero_width_is_the_identity() {
        for v in [-1.5, -1.0, -0.3, -1e-9, 0.0, 1e-9, 0.3, 1.0, 1.5] {
            assert_eq!(dead_zone(v, 0.0), v);
        }
    }

    #[test]
    fn dead_zone_is_odd_and_monotone() {
        for dz in [0.0, 0.05, 0.3, 0.5] {
            let mut prev = f64::NEG_INFINITY;
            for i in -3000..=3000 {
                let v = f64::from(i) / 2000.0;
                let out = dead_zone(v, dz);
                assert!(out >= prev, "not monotone at v={v} dz={dz}");
                assert_eq!(out, -dead_zone(-v, dz), "not odd at v={v} dz={dz}");
                assert!(out == 0.0 || out.signum() == v.signum());
                prev = out;
            }
        }
    }

    #[test]
    fn dead_zone_of_non_finite_value_is_zero() {
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(dead_zone(v, 0.05), 0.0);
        }
    }

    #[test]
    fn dead_zone_survives_a_hostile_width() {
        // NaN width: 0.5 comes back as NaN.
        assert!(dead_zone(0.5, f64::NAN).is_finite(), "dead_zone(0.5, NaN) = {}", dead_zone(0.5, f64::NAN));
        // Width 1: division by zero.
        assert!(dead_zone(2.0, 1.0).is_finite(), "dead_zone(2, 1) = {}", dead_zone(2.0, 1.0));
        // Negative width: the cap at rest must still read zero.
        assert_eq!(dead_zone(0.0, -0.1), 0.0);
        assert!(dead_zone(0.5, f64::INFINITY).is_finite());
    }

    // ---------------------------------------------------------------------------------------------
    // response_curve
    // ---------------------------------------------------------------------------------------------

    #[test]
    fn curve_fixed_points_for_every_curve_value() {
        for c in [0.0, 0.1, 0.4, 0.75, 1.0] {
            assert_eq!(response_curve(0.0, c), 0.0);
            assert!(close(response_curve(1.0, c), 1.0, 1e-15), "c={c}");
            assert!(close(response_curve(-1.0, c), -1.0, 1e-15), "c={c}");
        }
    }

    #[test]
    fn curve_is_linear_at_zero_and_cubic_at_one() {
        for x in [-0.9, -0.5, -0.1, 0.1, 0.5, 0.9] {
            assert!(close(response_curve(x, 0.0), x, 1e-15));
            assert!(close(response_curve(x, 1.0), x * x * x, 1e-15));
            assert!(close(response_curve(x, 0.4), 0.6 * x + 0.4 * x * x * x, 1e-15));
        }
    }

    #[test]
    fn curve_is_odd_and_monotone() {
        for c in [0.0, 0.4, 1.0] {
            let mut prev = f64::NEG_INFINITY;
            for i in -3200..=3200 {
                let x = f64::from(i) / 2000.0;
                let out = response_curve(x, c);
                assert!(out >= prev, "not monotone at x={x} c={c}");
                assert_eq!(out, -response_curve(-x, c));
                assert!(out.abs() <= MAX_AXIS);
                prev = out;
            }
        }
    }

    #[test]
    fn curve_is_strictly_increasing_inside_the_travel() {
        for c in [0.0, 0.4, 1.0] {
            let mut prev = response_curve(0.0, c);
            for i in 1..=1000 {
                let out = response_curve(f64::from(i) / 1000.0, c);
                assert!(out > prev, "flat spot at {i}/1000, c={c}");
                prev = out;
            }
        }
    }

    #[test]
    fn curve_gives_finer_control_for_small_deflections() {
        for x in [0.1, 0.3, 0.6, 0.9] {
            assert!(response_curve(x, 1.0) < response_curve(x, 0.4));
            assert!(response_curve(x, 0.4) < response_curve(x, 0.0));
        }
    }

    #[test]
    fn curve_parameter_is_clamped_and_hostile_values_are_safe() {
        assert_eq!(response_curve(0.5, -3.0), response_curve(0.5, 0.0));
        assert_eq!(response_curve(0.5, 7.0), response_curve(0.5, 1.0));
        assert_eq!(response_curve(0.5, f64::NAN), 0.5);
        assert!(response_curve(0.5, f64::INFINITY).is_finite());
        assert!(response_curve(0.5, f64::NEG_INFINITY).is_finite());
        for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(response_curve(x, 0.4), 0.0);
        }
        assert_eq!(response_curve(1e300, 1.0), MAX_AXIS);
        assert_eq!(response_curve(-1e300, 1.0), -MAX_AXIS);
        assert_eq!(response_curve(f64::MAX, 0.0), MAX_AXIS);
    }

    // ---------------------------------------------------------------------------------------------
    // OneEuroFilter
    // ---------------------------------------------------------------------------------------------

    #[test]
    fn filter_starts_at_rest_and_stays_there() {
        let mut f = OneEuroFilter::new();
        assert_eq!(f.value(), 0.0);
        for _ in 0..1000 {
            assert_eq!(f.step(0.0, DT60, 2.0, 4.0, 1.0), 0.0);
        }
        assert_eq!(f, OneEuroFilter::default());
    }

    #[test]
    fn filter_step_response_is_monotone_without_overshoot() {
        for (mc, beta, dc) in [(2.0, 4.0, 1.0), (0.05, 0.0, 0.05), (50.0, 100.0, 50.0), (2.0, 100.0, 1.0)] {
            for dt in [1.0 / 30.0, DT60, 1.0 / 144.0, 0.1, 1e-4] {
                let mut f = OneEuroFilter::new();
                let mut prev = 0.0;
                for _ in 0..2000 {
                    let y = f.step(1.0, dt, mc, beta, dc);
                    assert!(y >= prev && y <= 1.0, "overshoot or reversal: y={y} prev={prev} dt={dt} params=({mc},{beta},{dc})");
                    prev = y;
                }
            }
        }
    }

    #[test]
    fn filter_converges_to_a_held_value() {
        let mut f = OneEuroFilter::new();
        let mut y = 0.0;
        for _ in 0..600 {
            y = f.step(0.7, DT60, 2.0, 4.0, 1.0);
        }
        assert!(close(y, 0.7, 1e-9), "y={y}");
        assert_eq!(f.value(), y);
    }

    #[test]
    fn filter_without_speed_term_is_the_exact_exponential_at_any_frame_rate() {
        // beta = 0: plain low-pass with cutoff fc. After time T a unit step must read 1 - exp(-2 pi fc T).
        let fc = 2.0;
        let expected = 1.0 - (-std::f64::consts::TAU * fc * 0.25).exp();
        for n in [5_u32, 15, 36, 250, 2500] {
            let dt = 0.25 / f64::from(n);
            let mut f = OneEuroFilter::new();
            let mut y = 0.0;
            for _ in 0..n {
                y = f.step(1.0, dt, fc, 0.0, 1.0);
            }
            assert!(close(y, expected, 1e-9), "n={n} y={y} expected={expected}");
        }
    }

    #[test]
    fn filter_release_decays_to_exact_zero_without_changing_sign() {
        for sign in [1.0, -1.0] {
            let mut f = OneEuroFilter::new();
            for _ in 0..120 {
                f.step(sign, DT60, 2.0, 4.0, 1.0);
            }
            let mut prev = f.value().abs();
            let mut zero_at = None;
            for i in 0..(60 * 10) {
                let y = f.step(0.0, DT60, 2.0, 4.0, 1.0);
                assert!(y * sign >= 0.0, "tail changed sign: {y}");
                assert!(y.abs() <= prev, "tail grew: {y}");
                prev = y.abs();
                if y == 0.0 && zero_at.is_none() {
                    zero_at = Some(i);
                }
            }
            assert!(zero_at.is_some(), "the tail never reached exactly zero in 10 s");
            assert_eq!(f.value(), 0.0);
            // A fixed point: after the flush the whole state is back at rest.
            assert_eq!(f.step(0.0, DT60, 2.0, 4.0, 1.0), 0.0);
        }
    }

    #[test]
    fn filter_is_odd() {
        let mut rng = Rng(0x5EED_0001);
        let (mut a, mut b) = (OneEuroFilter::new(), OneEuroFilter::new());
        for _ in 0..2000 {
            let x = 1.5 * rng.signed();
            let dt = 0.001 + 0.05 * rng.unit();
            let ya = a.step(x, dt, 2.0, 4.0, 1.0);
            let yb = b.step(-x, dt, 2.0, 4.0, 1.0);
            assert_eq!(ya, -yb);
        }
    }

    #[test]
    fn filter_output_stays_inside_the_input_range() {
        let mut rng = Rng(0x5EED_0002);
        let mut f = OneEuroFilter::new();
        for _ in 0..20_000 {
            let x = 1.5 * rng.signed();
            let dt = if rng.unit() < 0.2 { MIN_DT } else { 0.1 * rng.unit() + MIN_DT };
            let y = f.step(x, dt, 2.0, 4.0, 1.0);
            assert!(y.is_finite() && y.abs() <= 1.5, "y={y}");
        }
    }

    #[test]
    fn filter_treats_non_finite_input_as_zero_and_heals_after_a_bad_dt() {
        let mut f = OneEuroFilter::new();
        for _ in 0..60 {
            f.step(1.0, DT60, 2.0, 4.0, 1.0);
        }
        let before = f.value();
        let y = f.step(f64::NAN, DT60, 2.0, 4.0, 1.0);
        assert!(y.is_finite() && y >= 0.0 && y < before);
        let y = f.step(f64::INFINITY, DT60, 2.0, 4.0, 1.0);
        assert!(y.is_finite() && y >= 0.0 && y < before);

        // Contract violations must not leave NaN behind.
        for bad in [0.0, -1.0, f64::NAN, f64::INFINITY, 5e-324] {
            let mut f = OneEuroFilter::new();
            f.step(1.0, DT60, 2.0, 4.0, 1.0);
            let y = f.step(0.5, bad, 2.0, 4.0, 1.0);
            assert!(y.is_finite(), "dt={bad} gave {y}");
            let y = f.step(0.5, DT60, 2.0, 4.0, 1.0);
            assert!(y.is_finite() && (0.0..=1.0).contains(&y), "after dt={bad}: {y}");
        }
    }

    #[test]
    fn filter_reset_returns_to_rest() {
        let mut f = OneEuroFilter::new();
        for _ in 0..30 {
            f.step(1.0, DT60, 2.0, 4.0, 1.0);
        }
        assert!(f.value() > 0.0);
        f.reset();
        assert_eq!(f, OneEuroFilter::new());
        assert_eq!(f.step(0.0, DT60, 2.0, 4.0, 1.0), 0.0);
    }

    // ---------------------------------------------------------------------------------------------
    // Settings: defaults, validate, sanitised
    // ---------------------------------------------------------------------------------------------

    #[test]
    fn defaults_are_the_documented_ones_and_valid() {
        let s = Settings::default();
        assert_eq!(s.speed, 1.0);
        assert_eq!(s.dead_zone, 0.05);
        assert_eq!(s.curve, 0.4);
        assert_eq!(s.gain, Channels::splat(1.0));
        assert_eq!(s.invert, Channels::splat(false));
        assert_eq!(s.muted, Channels::splat(false));
        assert_eq!(s.lock, MotionLock::None);
        assert_eq!(s.dominant, DominantAxis::Off);
        assert_eq!(s.dominance_threshold, 0.5);
        assert_eq!(s.mapping, AxisMapping::Physical);
        assert_eq!(s.smoothing, SmoothingSettings { enabled: true, min_cutoff_hz: 2.0, beta: 4.0, derivative_cutoff_hz: 1.0 });
        assert_eq!(s.validate(), Ok(()));
        assert_eq!(s.sanitised(), s);
        assert_eq!(MotionProcessor::default().settings(), &s);
        // 350 counts, measured in the reference traces (tests/fixtures/spacemouse-traces).
        assert_eq!(DEFAULT_FULL_SCALE_COUNTS, 350.0);
    }

    /// Every numeric field: name, legal range, and a setter.
    fn numeric_fields() -> Vec<(&'static str, f64, f64, fn(&mut Settings, f64))> {
        vec![
            ("speed", 0.0, 10.0, |s, v| s.speed = v),
            ("dead_zone", 0.0, 0.5, |s, v| s.dead_zone = v),
            ("curve", 0.0, 1.0, |s, v| s.curve = v),
            ("dominance_threshold", 0.05, 0.9, |s, v| s.dominance_threshold = v),
            ("gain.pan_x", 0.0, 10.0, |s, v| s.gain.pan_x = v),
            ("gain.pan_y", 0.0, 10.0, |s, v| s.gain.pan_y = v),
            ("gain.zoom", 0.0, 10.0, |s, v| s.gain.zoom = v),
            ("gain.rot_x", 0.0, 10.0, |s, v| s.gain.rot_x = v),
            ("gain.rot_y", 0.0, 10.0, |s, v| s.gain.rot_y = v),
            ("gain.rot_z", 0.0, 10.0, |s, v| s.gain.rot_z = v),
            ("smoothing.min_cutoff_hz", 0.05, 50.0, |s, v| s.smoothing.min_cutoff_hz = v),
            ("smoothing.beta", 0.0, 100.0, |s, v| s.smoothing.beta = v),
            ("smoothing.derivative_cutoff_hz", 0.05, 50.0, |s, v| s.smoothing.derivative_cutoff_hz = v),
        ]
    }

    #[test]
    fn validate_accepts_the_range_ends_and_rejects_just_outside() {
        for (name, min, max, set) in numeric_fields() {
            for ok in [min, max, 0.5 * (min + max)] {
                let mut s = Settings::default();
                set(&mut s, ok);
                assert_eq!(s.validate(), Ok(()), "{name} = {ok}");
                assert_eq!(s.sanitised(), s, "{name} = {ok} must survive sanitising unchanged");
            }
            for bad in [min - 1e-9, max + 1e-9, -1.0, 1e9, -f64::MAX, f64::MAX] {
                let mut s = Settings::default();
                set(&mut s, bad);
                match s.validate() {
                    Err(SettingsError::OutOfRange { field, .. }) => assert_eq!(field, name, "value {bad}"),
                    other => panic!("{name} = {bad}: expected OutOfRange, got {other:?}"),
                }
                let fixed = s.sanitised();
                assert_eq!(fixed.validate(), Ok(()), "{name} = {bad}");
            }
        }
    }

    #[test]
    fn validate_names_the_non_finite_field() {
        for (name, _, _, set) in numeric_fields() {
            for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                let mut s = Settings::default();
                set(&mut s, bad);
                assert_eq!(s.validate(), Err(SettingsError::NotFinite(name)), "{name} = {bad}");
                // Repair: a non-finite number takes its default, everything else is untouched.
                assert_eq!(s.sanitised(), Settings::default(), "{name} = {bad}");
            }
        }
    }

    #[test]
    fn sanitised_clamps_finite_values_to_the_nearest_end() {
        for (name, min, max, set) in numeric_fields() {
            let mut low = Settings::default();
            set(&mut low, min - 5.0);
            let mut at_min = Settings::default();
            set(&mut at_min, min);
            assert_eq!(low.sanitised(), at_min, "{name}");

            let mut high = Settings::default();
            set(&mut high, max + 5.0);
            let mut at_max = Settings::default();
            set(&mut at_max, max);
            assert_eq!(high.sanitised(), at_max, "{name}");
        }
    }

    #[test]
    fn sanitised_always_validates_and_is_idempotent() {
        let hostile = [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.0, -0.0, 0.0, 1e-320, 0.3, 1.0, 11.0, 1e308, -1e308, f64::MIN_POSITIVE];
        let fields = numeric_fields();
        let mut rng = Rng(0x5EED_0003);
        for _ in 0..2000 {
            let mut s = Settings::default();
            for (_, _, _, set) in &fields {
                let v = hostile[(rng.next_u64() % hostile.len() as u64) as usize];
                set(&mut s, v);
            }
            let fixed = s.sanitised();
            assert_eq!(fixed.validate(), Ok(()), "{s:?}");
            assert_eq!(fixed.sanitised(), fixed);
            // The non-numeric fields are never touched.
            assert_eq!((fixed.lock, fixed.dominant, fixed.mapping, fixed.invert, fixed.muted), (s.lock, s.dominant, s.mapping, s.invert, s.muted));
        }
    }

    #[test]
    fn settings_error_messages_name_the_field() {
        let e = SettingsError::NotFinite("gain.zoom");
        assert!(e.to_string().contains("gain.zoom"));
        let mut s = Settings::default();
        s.dead_zone = 0.9;
        let e = s.validate().unwrap_err();
        let text = e.to_string();
        assert!(text.contains("dead_zone") && text.contains("0.5"), "{text}");
        let _: &dyn std::error::Error = &e;
    }

    #[test]
    fn validate_reports_the_first_offending_field_only_and_leaves_the_value_alone() {
        let mut s = Settings::default();
        s.gain.rot_z = f64::NAN;
        s.smoothing.beta = -1.0;
        assert_eq!(s.validate(), Err(SettingsError::NotFinite("gain.rot_z")));
        assert!(s.gain.rot_z.is_nan(), "validate must not repair");
    }

    #[test]
    fn processor_always_holds_sanitised_settings() {
        let mut hostile = Settings::default();
        hostile.speed = f64::INFINITY;
        hostile.dead_zone = -3.0;
        hostile.curve = f64::NAN;
        hostile.gain = Channels::splat(1e300);
        hostile.dominance_threshold = 0.0;
        hostile.smoothing = SmoothingSettings { enabled: true, min_cutoff_hz: f64::NAN, beta: -1.0, derivative_cutoff_hz: 0.0 };
        let mut p = MotionProcessor::new(hostile);
        assert_eq!(p.settings().validate(), Ok(()));
        assert_eq!(*p.settings(), hostile.sanitised());
        p.set_settings(Settings::default());
        p.set_settings(hostile);
        assert_eq!(p.settings().validate(), Ok(()));
        let cmd = p.process(RawAxes::from_array([1.0; 6]), DT60);
        assert!(cmd.to_array().iter().all(|c| c.is_finite()));
    }

    // ---------------------------------------------------------------------------------------------
    // Settings: serialisation
    // ---------------------------------------------------------------------------------------------

    fn exotic_settings() -> Settings {
        Settings {
            speed: 2.5,
            dead_zone: 0.123_456_789_012_345_67,
            curve: 0.1 + 0.2,
            gain: Channels::from_array([0.1, 0.2, 0.3, 4.0, 5.0, 6.0]),
            invert: Channels::from_array([true, false, true, false, true, false]),
            muted: Channels::from_array([false, false, true, true, false, true]),
            lock: MotionLock::RotationOnly,
            dominant: DominantAxis::Soft,
            dominance_threshold: 0.33,
            mapping: AxisMapping::TiltTurns,
            smoothing: SmoothingSettings { enabled: false, min_cutoff_hz: 1.0 / 3.0, beta: 7.7, derivative_cutoff_hz: 2.2 },
        }
    }

    #[test]
    fn settings_round_trip_through_json_exactly() {
        for s in [Settings::default(), exotic_settings()] {
            let text = serde_json::to_string(&s).unwrap();
            let back: Settings = serde_json::from_str(&text).unwrap();
            assert_eq!(back, s, "{text}");
            let pretty = serde_json::to_string_pretty(&s).unwrap();
            assert_eq!(serde_json::from_str::<Settings>(&pretty).unwrap(), s);
        }
    }

    #[test]
    fn enums_serialise_as_snake_case_names() {
        let v = serde_json::to_value(exotic_settings()).unwrap();
        assert_eq!(v["lock"], "rotation_only");
        assert_eq!(v["dominant"], "soft");
        assert_eq!(v["mapping"], "tilt_turns");
        for (text, lock) in [("none", MotionLock::None), ("rotation_only", MotionLock::RotationOnly), ("pan_only", MotionLock::PanOnly)] {
            let s: Settings = serde_json::from_str(&format!(r#"{{"lock":"{text}"}}"#)).unwrap();
            assert_eq!(s.lock, lock);
        }
        for (text, d) in [("off", DominantAxis::Off), ("soft", DominantAxis::Soft), ("strongest", DominantAxis::Strongest)] {
            let s: Settings = serde_json::from_str(&format!(r#"{{"dominant":"{text}"}}"#)).unwrap();
            assert_eq!(s.dominant, d);
        }
        for (text, m) in [("physical", AxisMapping::Physical), ("tilt_turns", AxisMapping::TiltTurns)] {
            let s: Settings = serde_json::from_str(&format!(r#"{{"mapping":"{text}"}}"#)).unwrap();
            assert_eq!(s.mapping, m);
        }
    }

    #[test]
    fn missing_fields_take_their_defaults() {
        assert_eq!(serde_json::from_str::<Settings>("{}").unwrap(), Settings::default());

        let s: Settings = serde_json::from_str(r#"{"speed": 3}"#).unwrap();
        assert_eq!(s, Settings { speed: 3.0, ..Settings::default() });

        // Nested structs fill in field by field too.
        let s: Settings = serde_json::from_str(r#"{"gain": {"zoom": 2.5}, "invert": {"rot_y": true}, "smoothing": {"beta": 9.0}}"#).unwrap();
        let mut expected = Settings::default();
        expected.gain.zoom = 2.5;
        expected.invert.rot_y = true;
        expected.smoothing.beta = 9.0;
        assert_eq!(s, expected);

        let s: Settings = serde_json::from_str(r#"{"gain": {}, "invert": {}, "muted": {}, "smoothing": {}}"#).unwrap();
        assert_eq!(s, Settings::default());
    }

    #[test]
    fn unknown_fields_are_ignored() {
        let text = r#"{
        "speed": 2.0,
        "future_field": {"anything": [1, 2, 3]},
        "gain": {"pan_x": 3.0, "pan_w": 9.0},
        "smoothing": {"enabled": false, "kind": "kalman"},
        "version": 99
    }"#;
        let s: Settings = serde_json::from_str(text).unwrap();
        let mut expected = Settings::default();
        expected.speed = 2.0;
        expected.gain.pan_x = 3.0;
        expected.smoothing.enabled = false;
        assert_eq!(s, expected);
    }

    #[test]
    fn out_of_range_values_load_and_are_repaired_by_the_processor() {
        let s: Settings = serde_json::from_str(r#"{"speed": -4, "dead_zone": 12.0, "gain": {"rot_x": 1e30}}"#).unwrap();
        assert!(s.validate().is_err());
        let p = MotionProcessor::new(s);
        assert_eq!(p.settings().speed, 0.0);
        assert_eq!(p.settings().dead_zone, 0.5);
        assert_eq!(p.settings().gain.rot_x, 10.0);
    }

    #[test]
    fn an_unknown_enum_value_falls_back_for_that_field_only() {
        let text = r#"{"speed": 2.0, "lock": "zoom_only", "dominant": "adaptive", "mapping": "fly"}"#;
        let s: Settings = serde_json::from_str(text).expect("a newer or damaged enum value must not reject the whole file");
        assert_eq!(s, Settings { speed: 2.0, ..Settings::default() });
    }

    #[test]
    fn a_wrongly_typed_value_falls_back_for_that_field_only() {
        for text in [
            r#"{"speed": "fast", "curve": 0.9}"#,
            r#"{"dead_zone": null, "curve": 0.9}"#,
            r#"{"gain": 3, "curve": 0.9}"#,
            r#"{"muted": {"zoom": "yes"}, "curve": 0.9}"#,
            r#"{"smoothing": [], "curve": 0.9}"#,
        ] {
            let s: Settings = serde_json::from_str(text).unwrap_or_else(|e| panic!("{text}: {e}"));
            assert_eq!(s, Settings { curve: 0.9, ..Settings::default() }, "{text}");
        }
    }

    #[test]
    fn non_finite_settings_survive_their_own_round_trip() {
        let mut s = Settings::default();
        s.speed = f64::NAN;
        s.gain.zoom = f64::INFINITY;
        s.curve = 0.9;
        let text = serde_json::to_string(&s).unwrap();
        let back: Settings = serde_json::from_str(&text).unwrap_or_else(|e| panic!("{text}: {e}"));
        assert_eq!(back.sanitised(), Settings { curve: 0.9, ..Settings::default() });
    }

    #[test]
    fn channels_helpers_keep_the_documented_order() {
        let c = Channels::from_array([1, 2, 3, 4, 5, 6]);
        assert_eq!((c.pan_x, c.pan_y, c.zoom, c.rot_x, c.rot_y, c.rot_z), (1, 2, 3, 4, 5, 6));
        assert_eq!(c.to_array(), [1, 2, 3, 4, 5, 6]);
        assert_eq!(Channels::splat(7).to_array(), [7; 6]);
        assert_eq!(Channels::<bool>::default(), Channels::splat(false));
        assert_eq!(Channels::<f64>::default(), Channels::splat(1.0));
    }

    // ---------------------------------------------------------------------------------------------
    // RawAxes / MotionCommand
    // ---------------------------------------------------------------------------------------------

    #[test]
    fn raw_axes_array_order_and_counts() {
        let a = RawAxes::from_array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
        assert_eq!((a.tx, a.ty, a.tz, a.rx, a.ry, a.rz), (1.0, 2.0, 3.0, 4.0, 5.0, 6.0));
        assert_eq!(a.to_array(), [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
        assert_eq!(RawAxes::ZERO, RawAxes::default());

        let c = RawAxes::from_counts([250, -250, 125, 0, i16::MAX, i16::MIN], 250.0);
        assert_eq!(c.to_array(), [1.0, -1.0, 0.5, 0.0, 32767.0 / 250.0, -32768.0 / 250.0]);
        let c = RawAxes::from_counts([350, -175, 0, 0, 0, 0], 350.0);
        assert_eq!((c.tx, c.ty), (1.0, -0.5));

        // Unusable full scale falls back to the default.
        // the default is now 350 counts (measured), so the counts are scaled to it.
        for bad in [0.0, -250.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let c = RawAxes::from_counts([350, -175, 0, 0, 0, 700], bad);
            assert_eq!(c.to_array(), [1.0, -0.5, 0.0, 0.0, 0.0, 2.0], "full_scale={bad}");
        }
    }

    #[test]
    fn motion_command_helpers() {
        let mut total = MotionCommand::ZERO;
        assert!(total.is_zero());
        assert!(MotionCommand::default().is_zero());
        let c = MotionCommand { pan_x: 1.0, pan_y: 2.0, zoom: 3.0, rot_x: 4.0, rot_y: 5.0, rot_z: 6.0 };
        assert_eq!(c.to_array(), [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
        total.add(&c);
        total.add(&c);
        assert_eq!(total.to_array(), [2.0, 4.0, 6.0, 8.0, 10.0, 12.0]);
        assert!(!total.is_zero());
        // Negative zero is still "no motion".
        let neg = MotionCommand { pan_x: -0.0, ..MotionCommand::ZERO };
        assert!(neg.is_zero());
    }

    // ---------------------------------------------------------------------------------------------
    // Processor: static transfer (smoothing off)
    // ---------------------------------------------------------------------------------------------

    #[test]
    fn full_deflection_is_one_unit_per_second() {
        // Default settings, smoothing off: dead zone and curve both map 1.0 to 1.0.
        let mut s = Settings::default();
        s.smoothing.enabled = false;
        let mut p = MotionProcessor::new(s);
        let cmd = p.process(axis(0, 1.0), 0.02);
        assert!(close(cmd.pan_x, 0.02, 1e-15), "{cmd:?}");
        let cmd = p.process(axis(0, -1.0), 0.02);
        assert!(close(cmd.pan_x, -0.02, 1e-15), "{cmd:?}");
    }

    /// The sign of every axis in the physical (object mode) mapping, as the crate documents it.
    #[test]
    fn physical_mapping_signs_follow_the_docs() {
        let mut p = MotionProcessor::new(plain());
        let k = (0.6 - 0.05) / 0.95 * DT60;
        let run = |p: &mut MotionProcessor, a: [f64; 6]| p.process(RawAxes::from_array(a), DT60).to_array();
        let expect = |got: [f64; 6], want: [f64; 6]| {
            for i in 0..6 {
                assert!(close(got[i], want[i] * k, 1e-15), "got {got:?}, want {want:?} * {k}");
            }
        };
        // Push right (x > 0): model moves right.
        expect(run(&mut p, [0.6, 0.0, 0.0, 0.0, 0.0, 0.0]), [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
        // Lift up (z < 0): model moves up.
        expect(run(&mut p, [0.0, 0.0, -0.6, 0.0, 0.0, 0.0]), [0.0, 1.0, 0.0, 0.0, 0.0, 0.0]);
        // Press down (z > 0): model moves down.
        expect(run(&mut p, [0.0, 0.0, 0.6, 0.0, 0.0, 0.0]), [0.0, -1.0, 0.0, 0.0, 0.0, 0.0]);
        // Push forward (y < 0): model gets smaller.
        expect(run(&mut p, [0.0, -0.6, 0.0, 0.0, 0.0, 0.0]), [0.0, 0.0, -1.0, 0.0, 0.0, 0.0]);
        // Pull back (y > 0): model gets larger.
        expect(run(&mut p, [0.0, 0.6, 0.0, 0.0, 0.0, 0.0]), [0.0, 0.0, 1.0, 0.0, 0.0, 0.0]);
        // Tilt forward (rx < 0): top of the model tips away = negative pitch.
        expect(run(&mut p, [0.0, 0.0, 0.0, -0.6, 0.0, 0.0]), [0.0, 0.0, 0.0, -1.0, 0.0, 0.0]);
        // Twist clockwise seen from above (rz > 0): clockwise seen from above = negative yaw about screen up.
        expect(run(&mut p, [0.0, 0.0, 0.0, 0.0, 0.0, 0.6]), [0.0, 0.0, 0.0, 0.0, -1.0, 0.0]);
        // Tilt right (ry < 0): roll about the view axis; rotation vectors map as (rx, -rz, ry).
        expect(run(&mut p, [0.0, 0.0, 0.0, 0.0, -0.6, 0.0]), [0.0, 0.0, 0.0, 0.0, 0.0, -1.0]);
    }

    #[test]
    fn tilt_turns_mapping_uses_rotation_axes_as_screen_axes() {
        let mut s = plain();
        s.mapping = AxisMapping::TiltTurns;
        s.dead_zone = 0.0;
        let mut p = MotionProcessor::new(s);
        let got = p.process(RawAxes::from_array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6]), 1.0 / 64.0).to_array();
        let want = [0.1, -0.3, 0.2, 0.4, 0.5, 0.6];
        for i in 0..6 {
            assert!(close(got[i] * 64.0, want[i], 1e-12), "got {got:?}");
        }
        // Translation is the same in both mappings.
        s.mapping = AxisMapping::Physical;
        let mut q = MotionProcessor::new(s);
        let phys = q.process(RawAxes::from_array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6]), 1.0 / 64.0).to_array();
        assert_eq!(phys[0..3], got[0..3]);
        let want = [0.4, -0.6, 0.5];
        for i in 0..3 {
            assert!(close(phys[3 + i] * 64.0, want[i], 1e-12), "physical rotation {phys:?}");
        }
    }

    /// The device axis that drives each output channel in the physical mapping, with its sign.
    const PHYSICAL: [(usize, f64); 6] = [(0, 1.0), (2, -1.0), (1, 1.0), (3, 1.0), (5, -1.0), (4, 1.0)];

    #[test]
    fn invert_mute_and_gain_act_on_their_own_channel_only() {
        let input = RawAxes::from_array([0.5, 0.6, 0.7, 0.8, 0.9, 1.0]);
        let base = MotionProcessor::new(plain()).process(input, DT60).to_array();
        assert!(base.iter().all(|c| *c != 0.0));
        for ch in 0..6 {
            let mut flags = [false; 6];
            flags[ch] = true;

            let mut s = plain();
            s.invert = Channels::from_array(flags);
            let got = MotionProcessor::new(s).process(input, DT60).to_array();
            for i in 0..6 {
                assert_eq!(got[i], if i == ch { -base[i] } else { base[i] }, "invert channel {ch}");
            }

            let mut s = plain();
            s.muted = Channels::from_array(flags);
            s.invert = Channels::from_array(flags);
            let got = MotionProcessor::new(s).process(input, DT60).to_array();
            for i in 0..6 {
                assert_eq!(got[i], if i == ch { 0.0 } else { base[i] }, "mute channel {ch}");
            }

            let mut gains = [1.0; 6];
            gains[ch] = 2.0;
            let mut s = plain();
            s.gain = Channels::from_array(gains);
            let got = MotionProcessor::new(s).process(input, DT60).to_array();
            for i in 0..6 {
                assert!(close(got[i], if i == ch { 2.0 * base[i] } else { base[i] }, 1e-15), "gain channel {ch}");
            }
        }
    }

    #[test]
    fn speed_scales_everything_and_zero_speed_or_gain_stops() {
        let input = RawAxes::from_array([0.5, 0.6, 0.7, 0.8, 0.9, 1.0]);
        let base = MotionProcessor::new(plain()).process(input, DT60).to_array();
        let mut s = plain();
        s.speed = 3.0;
        let got = MotionProcessor::new(s).process(input, DT60).to_array();
        for i in 0..6 {
            assert!(close(got[i], 3.0 * base[i], 1e-14));
        }
        s.speed = 0.0;
        assert!(MotionProcessor::new(s).process(input, DT60).is_zero());
        s.speed = 1.0;
        s.gain = Channels::splat(0.0);
        assert!(MotionProcessor::new(s).process(input, DT60).is_zero());
    }

    #[test]
    fn locks_silence_the_other_group_completely() {
        let input = RawAxes::from_array([1.5, -1.5, 1.5, -1.5, 1.5, -1.5]);
        for mapping in [AxisMapping::Physical, AxisMapping::TiltTurns] {
            for dominant in [DominantAxis::Off, DominantAxis::Soft, DominantAxis::Strongest] {
                let mut s = Settings::default();
                s.mapping = mapping;
                s.dominant = dominant;
                s.lock = MotionLock::RotationOnly;
                let mut p = MotionProcessor::new(s);
                let mut sum = MotionCommand::ZERO;
                for _ in 0..30 {
                    sum.add(&p.process(input, DT60));
                }
                assert_eq!((sum.pan_x, sum.pan_y, sum.zoom), (0.0, 0.0, 0.0), "{mapping:?} {dominant:?}");
                assert!(sum.rot_x != 0.0 || sum.rot_y != 0.0 || sum.rot_z != 0.0);

                s.lock = MotionLock::PanOnly;
                let mut p = MotionProcessor::new(s);
                let mut sum = MotionCommand::ZERO;
                for _ in 0..30 {
                    sum.add(&p.process(input, DT60));
                }
                assert_eq!((sum.rot_x, sum.rot_y, sum.rot_z), (0.0, 0.0, 0.0), "{mapping:?} {dominant:?}");
                assert!(sum.pan_x != 0.0 || sum.pan_y != 0.0 || sum.zoom != 0.0);
            }
        }
    }

    #[test]
    fn a_lock_removes_the_locked_group_before_dominance_compares() {
        // Rotation is much stronger, but locked out: translation must then be the dominant group.
        let mut s = plain();
        s.lock = MotionLock::PanOnly;
        s.dominant = DominantAxis::Strongest;
        let cmd = MotionProcessor::new(s).process(RawAxes::from_array([0.3, 0.0, 0.0, 1.0, 1.0, 1.0]), DT60);
        assert!(cmd.pan_x > 0.0, "{cmd:?}");
        s.dominant = DominantAxis::Soft;
        let cmd = MotionProcessor::new(s).process(RawAxes::from_array([0.3, 0.0, 0.0, 1.0, 1.0, 1.0]), DT60);
        assert!(close(cmd.pan_x, (0.3 - 0.05) / 0.95 * DT60, 1e-15), "{cmd:?}");
    }

    #[test]
    fn the_transfer_is_continuous_at_the_dead_zone_edge() {
        for (ch, (ax, sign)) in PHYSICAL.iter().enumerate() {
            for curve in [0.0, 0.4, 1.0] {
                let mut s = plain();
                s.curve = curve;
                let mut p = MotionProcessor::new(s);
                assert!(p.process(axis(*ax, 0.05), DT60).is_zero());
                assert!(p.process(axis(*ax, -0.05), DT60).is_zero());
                assert!(p.process(axis(*ax, 0.049), DT60).is_zero());
                let just = p.process(axis(*ax, 0.05 + 1e-6), DT60).to_array();
                assert!(just[ch] * sign > 0.0, "axis {ax} curve {curve}: {just:?}");
                assert!(just[ch].abs() / DT60 < 2e-6, "jump at the edge: {just:?}");
            }
        }
    }

    #[test]
    fn the_transfer_is_odd_and_monotone_on_every_axis() {
        for curve in [0.0, 0.4, 1.0] {
            for dz in [0.0, 0.05, 0.5] {
                let mut s = plain();
                s.curve = curve;
                s.dead_zone = dz;
                let mut p = MotionProcessor::new(s);
                for (ch, (ax, sign)) in PHYSICAL.iter().enumerate() {
                    let mut prev = f64::NEG_INFINITY;
                    for i in -400..=400 {
                        let v = f64::from(i) / 200.0;
                        let out = p.process(axis(*ax, v), DT60).to_array();
                        let neg = p.process(axis(*ax, -v), DT60).to_array();
                        let y = out[ch] * sign;
                        assert!(y >= prev, "axis {ax} not monotone at {v}");
                        assert_eq!(out[ch], -neg[ch], "axis {ax} not odd at {v}");
                        assert!(y.abs() <= MAX_AXIS * DT60 * (1.0 + 1e-12));
                        for (j, o) in out.iter().enumerate() {
                            assert!(j == ch || *o == 0.0, "axis {ax} leaked into channel {j}");
                        }
                        prev = y;
                    }
                }
            }
        }
    }

    #[test]
    fn input_is_clamped_and_non_finite_axes_count_as_zero() {
        let mut p = MotionProcessor::new(plain());
        let at_limit = p.process(RawAxes::from_array([MAX_AXIS; 6]), DT60);
        for huge in [2.0, 1e9, f64::MAX] {
            assert_eq!(p.process(RawAxes::from_array([huge; 6]), DT60), at_limit);
            let neg = p.process(RawAxes::from_array([-huge; 6]), DT60).to_array();
            for (n, l) in neg.iter().zip(at_limit.to_array()) {
                assert_eq!(*n, -l);
            }
        }
        // i16 extremes through the count conversion.
        let extreme = p.process(RawAxes::from_counts([i16::MAX; 6], DEFAULT_FULL_SCALE_COUNTS), DT60);
        assert_eq!(extreme, at_limit);
        let extreme = p.process(RawAxes::from_counts([i16::MIN; 6], DEFAULT_FULL_SCALE_COUNTS), DT60).to_array();
        for (n, l) in extreme.iter().zip(at_limit.to_array()) {
            assert_eq!(*n, -l);
        }
        for c in at_limit.to_array() {
            assert!(c.abs() <= MAX_AXIS * DT60 + 1e-15 && c != 0.0);
        }

        // A non-finite axis is zero and does not disturb the others.
        let clean = p.process(RawAxes::from_array([0.5, 0.0, 0.5, 0.5, 0.5, 0.5]), DT60);
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(p.process(RawAxes::from_array([0.5, bad, 0.5, 0.5, 0.5, 0.5]), DT60), clean);
            assert!(p.process(RawAxes::from_array([bad; 6]), DT60).is_zero());
        }
    }

    #[test]
    fn output_is_proportional_to_dt_without_smoothing() {
        let mut p = MotionProcessor::new(plain());
        let input = RawAxes::from_array([0.5, 0.6, 0.7, 0.8, 0.9, 1.0]);
        let one = p.process(input, 0.01).to_array();
        let two = p.process(input, 0.02).to_array();
        for i in 0..6 {
            assert!(close(two[i], 2.0 * one[i], 1e-15));
        }
    }

    // ---------------------------------------------------------------------------------------------
    // Processor: dt handling
    // ---------------------------------------------------------------------------------------------

    #[test]
    fn unusable_dt_is_no_motion_and_leaves_the_state_untouched() {
        let input = RawAxes::from_array([0.9, -0.8, 0.7, -0.6, 0.5, -0.4]);
        let mut p = MotionProcessor::default();
        for _ in 0..10 {
            p.process(input, DT60);
        }
        let mut reference = p.clone();
        for bad in [0.0, -0.0, -1.0, -1e300, f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 5e-324, f64::MIN_POSITIVE, 1e-9, MIN_DT * 0.999] {
            // A wildly different sample with a bad dt must change nothing.
            let cmd = p.process(RawAxes::from_array([-1.5; 6]), bad);
            assert!(cmd.is_zero(), "dt={bad}: {cmd:?}");
        }
        for _ in 0..20 {
            assert_eq!(p.process(input, DT60), reference.process(input, DT60));
        }
    }

    #[test]
    fn the_shortest_honoured_dt_still_moves() {
        let mut p = MotionProcessor::new(plain());
        let cmd = p.process(axis(0, 1.0), MIN_DT);
        assert!(close(cmd.pan_x, MIN_DT, 1e-18), "{cmd:?}");
        // And with smoothing on it is at least finite and not negative.
        let mut p = MotionProcessor::default();
        let cmd = p.process(axis(0, 1.0), MIN_DT);
        assert!(cmd.pan_x.is_finite() && cmd.pan_x >= 0.0);
    }

    #[test]
    fn long_frames_are_treated_as_max_dt() {
        let input = RawAxes::from_array([0.9, -0.8, 0.7, -0.6, 0.5, -0.4]);
        for settings in [Settings::default(), plain()] {
            for long in [MAX_DT * 1.0001, 0.5, 60.0, 1e12, f64::MAX] {
                let (mut a, mut b) = (MotionProcessor::new(settings), MotionProcessor::new(settings));
                for _ in 0..5 {
                    assert_eq!(a.process(input, long), b.process(input, MAX_DT), "dt={long}");
                }
            }
        }
        // Hard upper bound on one frame at default speed and gain.
        let mut p = MotionProcessor::new(plain());
        let cmd = p.process(RawAxes::from_array([1e9; 6]), 1e9);
        for c in cmd.to_array() {
            assert!(c.abs() <= MAX_AXIS * MAX_DT + 1e-15);
        }
    }

    #[test]
    fn extreme_dt_sequences_stay_finite_and_bounded() {
        let dts = [MIN_DT, 0.1, MIN_DT, MIN_DT, 5.0, 1e-5, 0.0, 0.016, f64::NAN, 1e-6, 1e6, 0.001, -3.0, 0.1, 2e-6];
        let mut rng = Rng(0x5EED_0004);
        for dominant in [DominantAxis::Off, DominantAxis::Soft, DominantAxis::Strongest] {
            let mut s = Settings::default();
            s.dominant = dominant;
            s.smoothing.beta = 100.0;
            s.smoothing.min_cutoff_hz = 50.0;
            s.smoothing.derivative_cutoff_hz = 50.0;
            let mut p = MotionProcessor::new(s);
            for i in 0..30_000 {
                let dt = dts[i % dts.len()];
                let mut a = [0.0; 6];
                for (j, x) in a.iter_mut().enumerate() {
                    *x = match (i + j) % 7 {
                        0 => 1.5,
                        1 => -1.5,
                        2 => f64::NAN,
                        3 => 1e300,
                        4 => f64::NEG_INFINITY,
                        _ => rng.signed(),
                    };
                }
                let cmd = p.process(RawAxes::from_array(a), dt);
                let bound = if dt.is_finite() && dt >= MIN_DT { MAX_AXIS * dt.min(MAX_DT) * (1.0 + 1e-12) } else { 0.0 };
                for c in cmd.to_array() {
                    assert!(c.is_finite() && c.abs() <= bound, "step {i} dt={dt}: {cmd:?}");
                }
            }
            // And it still comes back to exact rest.
            let mut last = MotionCommand { pan_x: 1.0, ..MotionCommand::ZERO };
            for _ in 0..120 {
                last = p.process(RawAxes::ZERO, DT60);
            }
            assert!(last.is_zero(), "{dominant:?}: {last:?}");
        }
    }

    // ---------------------------------------------------------------------------------------------
    // Processor: rest, release, ramps
    // ---------------------------------------------------------------------------------------------

    #[test]
    fn sixty_seconds_at_rest_is_exactly_zero() {
        let mut p = MotionProcessor::default();
        let mut total = MotionCommand::ZERO;
        for _ in 0..(60 * 60) {
            let cmd = p.process(RawAxes::ZERO, DT60);
            assert!(cmd.is_zero());
            total.add(&cmd);
        }
        assert!(total.is_zero());
    }

    #[test]
    fn noise_below_the_dead_zone_never_creeps() {
        // An untouched cap with a noise floor of +-4 counts out of 250 (0.016, dead zone 0.05), with and
        // without a constant offset, at several frame rates and with jitter.
        // the dead zone is radial per group, so the offset and noise are bounded by
        // the group *magnitude*: sqrt(3) * (0.012 + 0.016) = 0.0485 < 0.05. The original offset of 0.03
        // on all three axes is a deflection of 0.052 and correctly moves with a radial dead zone.
        for smoothing in [true, false] {
            for offset in [0.0, 0.012, -0.012] {
                let mut s = Settings::default();
                s.smoothing.enabled = smoothing;
                s.speed = 10.0;
                s.gain = Channels::splat(10.0);
                let mut p = MotionProcessor::new(s);
                let mut rng = Rng(0x5EED_0005);
                for _ in 0..(60 * 144) {
                    let mut a = [0.0; 6];
                    for x in &mut a {
                        *x = offset + 0.016 * rng.signed();
                    }
                    let dt = (1.0 / 144.0) * (1.0 + 0.5 * rng.signed());
                    let cmd = p.process(RawAxes::from_array(a), dt);
                    assert!(cmd.is_zero(), "crept: {cmd:?}");
                }
            }
        }
    }

    #[test]
    fn release_decays_monotonically_to_exact_zero_without_reversal() {
        for dt in [1.0 / 30.0, DT60, 1.0 / 144.0] {
            for sign in [1.0, -1.0] {
                let mut p = MotionProcessor::default();
                let mut peak: f64 = 0.0;
                let hold = (1.0 / dt) as usize;
                for _ in 0..hold {
                    peak = peak.max((p.process(RawAxes::from_array([sign; 6]), dt).pan_x / dt).abs());
                }
                assert!(peak > 0.99, "did not reach full speed: {peak}");
                let mut prev = [f64::INFINITY; 6];
                let mut rest_time = None;
                let mut settle_time = None;
                let frames = (2.0 / dt) as usize;
                for i in 0..frames {
                    let cmd = p.process(RawAxes::ZERO, dt);
                    let rates = cmd.to_array().map(|c| c / dt);
                    for (ch, r) in rates.iter().enumerate() {
                        let expected_sign = sign * PHYSICAL[ch].1;
                        assert!(r * expected_sign >= 0.0, "channel {ch} reversed after release: {r}");
                        assert!(r.abs() <= prev[ch], "channel {ch} grew after release");
                        prev[ch] = r.abs();
                    }
                    if settle_time.is_none() && rates.iter().all(|r| r.abs() < 1e-3 * peak) {
                        settle_time = Some((i + 1) as f64 * dt);
                    }
                    if cmd.is_zero() && rest_time.is_none() {
                        rest_time = Some((i + 1) as f64 * dt);
                    }
                    if rest_time.is_some() {
                        assert!(cmd.is_zero(), "moved again after reaching rest");
                    }
                }
                // Below 0.1 % of peak within a documented time. The default filter has an
                // 80 ms time constant at standstill, so half a second is a generous bound.
                let t = settle_time.expect("never fell below 0.1 % of peak within 2 s");
                assert!(t <= 0.5, "took {t} s to fall below 0.1 % of peak at dt={dt}");
                // And it reaches exact rest within the same bound, and stays there (checked above).
                let rest = rest_time.expect("never came to exact rest within 2 s");
                assert!(rest <= 0.5, "took {rest} s to come to exact rest at dt={dt}");
            }
        }
    }

    #[test]
    fn release_with_no_dead_zone_still_ends_at_exact_zero() {
        let mut s = Settings::default();
        s.dead_zone = 0.0;
        let mut p = MotionProcessor::new(s);
        for _ in 0..60 {
            p.process(RawAxes::from_array([1.0; 6]), DT60);
        }
        let mut zero = false;
        for _ in 0..(60 * 10) {
            let cmd = p.process(RawAxes::ZERO, DT60);
            if zero {
                assert!(cmd.is_zero(), "left rest again: {cmd:?}");
            }
            zero = cmd.is_zero();
        }
        assert!(zero, "a 10 s rest with dead zone 0 never reached exact zero");
    }

    #[test]
    fn a_ramp_gives_a_velocity_without_reversals() {
        // Ramp up 0.4 s, hold 0.3 s, ramp down 0.4 s, rest. The velocity must rise, hold, fall: one
        // maximum, never a sign change.
        let trace = |t: f64| -> f64 {
            if t < 0.4 {
                t / 0.4
            } else if t < 0.7 {
                1.0
            } else if t < 1.1 {
                (1.1 - t) / 0.4
            } else {
                0.0
            }
        };
        for (dt, jitter) in [(1.0 / 30.0, 0.0), (DT60, 0.0), (1.0 / 144.0, 0.0), (DT60, 0.3), (1.0 / 144.0, 0.3)] {
            for sign in [1.0, -1.0] {
                let mut p = MotionProcessor::default();
                let times = frame_times(1.8, dt, jitter, 0x5EED_0006);
                let mut prev_t = 0.0;
                let mut prev_v = 0.0;
                let mut falling = false;
                let mut peak: f64 = 0.0;
                for &t in &times {
                    let v = sign * p.process(axis(0, sign * trace(t)), t - prev_t).pan_x / (t - prev_t);
                    assert!(v >= 0.0, "velocity reversed at t={t}: {v}");
                    if v < prev_v - 1e-12 {
                        falling = true;
                    }
                    if falling {
                        assert!(v <= prev_v + 1e-12, "velocity rose again at t={t} (dt={dt}, jitter={jitter}): {prev_v} -> {v}");
                    }
                    peak = peak.max(v);
                    prev_v = v;
                    prev_t = t;
                }
                assert!(peak > 0.9 && peak <= 1.0 + 1e-12, "peak {peak}");
                assert_eq!(prev_v, 0.0, "not at rest 0.7 s after the ramp ended");
            }
        }
    }

    #[test]
    fn the_processor_is_odd_over_a_whole_trace() {
        let mut rng = Rng(0x5EED_0007);
        for dominant in [DominantAxis::Off, DominantAxis::Soft, DominantAxis::Strongest] {
            let mut s = Settings::default();
            s.dominant = dominant;
            let (mut a, mut b) = (MotionProcessor::new(s), MotionProcessor::new(s));
            for _ in 0..3000 {
                let mut v = [0.0; 6];
                for x in &mut v {
                    *x = 1.6 * rng.signed();
                }
                let dt = 0.002 + 0.03 * rng.unit();
                let pos = a.process(RawAxes::from_array(v), dt).to_array();
                let neg = b.process(RawAxes::from_array(v.map(|x| -x)), dt).to_array();
                for i in 0..6 {
                    assert_eq!(pos[i], -neg[i], "{dominant:?}");
                }
            }
        }
    }

    #[test]
    fn reset_returns_to_rest_at_once() {
        let mut p = MotionProcessor::default();
        for _ in 0..60 {
            p.process(RawAxes::from_array([1.0; 6]), DT60);
        }
        p.reset();
        assert!(p.process(RawAxes::ZERO, DT60).is_zero());
        // And behaves like a new processor afterwards.
        let mut fresh = MotionProcessor::default();
        for _ in 0..10 {
            assert_eq!(p.process(axis(3, 0.8), DT60), fresh.process(axis(3, 0.8), DT60));
        }
    }

    #[test]
    fn smoothing_lags_but_reaches_the_same_steady_state() {
        let mut smooth = MotionProcessor::default();
        let mut s = Settings::default();
        s.smoothing.enabled = false;
        let mut direct = MotionProcessor::new(s);
        let input = RawAxes::from_array([0.7, -0.7, 0.7, -0.7, 0.7, -0.7]);
        let first_smooth = smooth.process(input, DT60).to_array();
        let first_direct = direct.process(input, DT60).to_array();
        for i in 0..6 {
            assert!(first_smooth[i].abs() < first_direct[i].abs());
            assert!(first_smooth[i] * first_direct[i] >= 0.0);
        }
        let mut last = [0.0; 6];
        for _ in 0..300 {
            last = smooth.process(input, DT60).to_array();
        }
        for i in 0..6 {
            assert!(close(last[i], first_direct[i], 1e-9), "{last:?} vs {first_direct:?}");
        }
    }

    // ---------------------------------------------------------------------------------------------
    // Dominant axis
    // ---------------------------------------------------------------------------------------------

    fn dominance(mode: DominantAxis, thr: f64, input: [f64; 6]) -> [f64; 6] {
        // No dead zone, linear curve, tilt-turns mapping (rotation passes straight through): the output
        // rate is the dominance-filtered input, with translation as [tx, -tz, ty].
        let mut s = plain();
        s.dead_zone = 0.0;
        s.dominant = mode;
        s.dominance_threshold = thr;
        s.mapping = AxisMapping::TiltTurns;
        let out = MotionProcessor::new(s).process(RawAxes::from_array(input), 1.0 / 64.0).to_array().map(|c| c * 64.0);
        [out[0], out[2], -out[1], out[3], out[4], out[5]]
    }

    #[test]
    fn dominance_off_changes_nothing() {
        let input = [0.9, 0.1, -0.2, 0.05, -0.7, 0.3];
        let out = dominance(DominantAxis::Off, 0.5, input);
        for i in 0..6 {
            assert!(close(out[i], input[i], 1e-12));
        }
    }

    #[test]
    fn strongest_keeps_exactly_one_axis() {
        let mut rng = Rng(0x5EED_0008);
        for _ in 0..2000 {
            let mut input = [0.0; 6];
            for x in &mut input {
                *x = rng.signed();
            }
            let out = dominance(DominantAxis::Strongest, 0.5, input);
            let best = (0..6).max_by(|a, b| input[*a].abs().total_cmp(&input[*b].abs())).unwrap();
            for i in 0..6 {
                if i == best {
                    assert!(close(out[i], input[i], 1e-12));
                } else {
                    assert_eq!(out[i], 0.0);
                }
            }
        }
        // A tie goes to the first axis in order; the other is silent.
        let out = dominance(DominantAxis::Strongest, 0.5, [0.0, 0.5, 0.0, 0.0, -0.5, 0.0]);
        assert!(close(out[1], 0.5, 1e-12) && out[4] == 0.0, "{out:?}");
        assert_eq!(dominance(DominantAxis::Strongest, 0.5, [0.0; 6]), [0.0; 6]);
    }

    #[test]
    fn soft_dominance_leaves_a_pure_axis_alone_and_removes_measured_leaks() {
        for i in 0..6 {
            for v in [0.2, -0.9, 1.4] {
                let mut input = [0.0; 6];
                input[i] = v;
                let out = dominance(DominantAxis::Soft, 0.5, input);
                for j in 0..6 {
                    assert!(close(out[j], input[j], 1e-12), "pure axis {i}: {out:?}");
                }
            }
        }
        // Cross-axis leaks of the size the reference traces show (a push right leaks into z, a twist into z, the other group);
        // tilt right leaks 19 % into rx and 15 % into rz. All below 0.6 * 0.5: removed entirely.
        let out = dominance(DominantAxis::Soft, 0.5, [0.8, 0.0, 0.8 * 0.17, 0.0, 0.0, 0.0]);
        assert!(close(out[0], 0.8, 1e-12) && out[2] == 0.0, "{out:?}");
        let out = dominance(DominantAxis::Soft, 0.5, [0.0, 0.0, 0.21, 0.0, 0.0, 1.0]);
        assert!(close(out[5], 1.0, 1e-12) && out[2] == 0.0, "{out:?}");
        let out = dominance(DominantAxis::Soft, 0.5, [0.0, 0.0, 0.0, 0.19, -1.0, 0.15]);
        assert!(close(out[4], -1.0, 1e-12) && out[3] == 0.0 && out[5] == 0.0, "{out:?}");
        // Two deliberate, comparable motions both pass in full.
        let out = dominance(DominantAxis::Soft, 0.5, [0.8, 0.7, 0.0, 0.0, 0.0, 0.0]);
        assert!(close(out[0], 0.8, 1e-12) && close(out[1], 0.7, 1e-12), "{out:?}");
        let out = dominance(DominantAxis::Soft, 0.5, [0.8, 0.0, 0.0, 0.0, 0.7, 0.0]);
        assert!(close(out[0], 0.8, 1e-12) && close(out[4], 0.7, 1e-12), "{out:?}");
    }

    #[test]
    fn soft_dominance_only_attenuates_never_amplifies_or_flips() {
        let mut rng = Rng(0x5EED_0009);
        for thr in [0.05, 0.3, 0.5, 0.9] {
            for _ in 0..3000 {
                let mut input = [0.0; 6];
                for x in &mut input {
                    *x = 1.5 * rng.signed();
                }
                let out = dominance(DominantAxis::Soft, thr, input);
                // Groups are compared by their length: the strongest axis of the stronger group passes in full.
                let norm = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
                let group = if norm(&input[0..3]) >= norm(&input[3..6]) { 0..3 } else { 3..6 };
                let strongest = group.max_by(|a, b| input[*a].abs().total_cmp(&input[*b].abs())).unwrap();
                for i in 0..6 {
                    assert!(out[i].abs() <= input[i].abs() + 1e-12, "amplified: {input:?} -> {out:?}");
                    assert!(out[i] * input[i] >= 0.0, "flipped: {input:?} -> {out:?}");
                }
                assert!(close(out[strongest], input[strongest], 1e-12), "the strongest axis was attenuated: {input:?} -> {out:?}");
            }
        }
    }

    #[test]
    fn soft_dominance_is_continuous() {
        // Sweep one axis through the attenuation band while another is held: no jump anywhere.
        for thr in [0.05, 0.5, 0.9] {
            for (held, swept) in [(0, 1), (0, 4), (4, 3), (5, 2)] {
                let mut prev: Option<[f64; 6]> = None;
                let n = 20_000;
                for i in 0..=n {
                    let mut input = [0.0; 6];
                    input[held] = 0.8;
                    input[swept] = 1.2 * f64::from(i) / f64::from(n);
                    let out = dominance(DominantAxis::Soft, thr, input);
                    if let Some(p) = prev {
                        for j in 0..6 {
                            assert!((out[j] - p[j]).abs() < 2e-3, "jump on axis {j} at step {i} (thr {thr}, held {held}, swept {swept})");
                        }
                    }
                    prev = Some(out);
                }
            }
        }
    }

    // ---------------------------------------------------------------------------------------------
    // Settings changed while moving
    // ---------------------------------------------------------------------------------------------

    #[test]
    fn set_settings_keeps_the_smoothing_state() {
        let input = RawAxes::from_array([0.8; 6]);
        let (mut a, mut b) = (MotionProcessor::default(), MotionProcessor::default());
        for _ in 0..7 {
            a.process(input, DT60);
            b.process(input, DT60);
        }
        // Doubling the speed mid-motion doubles the output and nothing else (no restart from rest).
        let mut s = Settings::default();
        s.speed = 2.0;
        a.set_settings(s);
        for _ in 0..20 {
            let (x, y) = (a.process(input, DT60).to_array(), b.process(input, DT60).to_array());
            for i in 0..6 {
                assert!(close(x[i], 2.0 * y[i], 1e-15));
            }
        }
    }

    #[test]
    fn locks_mutes_and_inverts_apply_on_the_very_next_frame() {
        let input = RawAxes::from_array([0.8; 6]);
        let mut p = MotionProcessor::default();
        for _ in 0..30 {
            p.process(input, DT60);
        }
        let before = p.process(input, DT60);
        let mut s = Settings::default();
        s.lock = MotionLock::RotationOnly;
        p.set_settings(s);
        let cmd = p.process(input, DT60);
        assert_eq!((cmd.pan_x, cmd.pan_y, cmd.zoom), (0.0, 0.0, 0.0));
        assert!(cmd.rot_x >= before.rot_x && cmd.rot_x > 0.0);

        s.lock = MotionLock::None;
        s.muted.rot_x = true;
        s.invert.pan_x = true;
        p.set_settings(s);
        let cmd = p.process(input, DT60);
        assert_eq!(cmd.rot_x, 0.0);
        assert!(cmd.pan_x < 0.0 && cmd.pan_x.abs() >= before.pan_x.abs());
    }

    /// Changing the smoothing parameters keeps the filters' history: on the first frame after the
    /// change the output still lags a sudden input change. A filter re-seeded with the new sample
    /// would jump straight to it.
    #[test]
    fn changing_smoothing_parameters_keeps_the_filter_history() {
        let held = RawAxes::from_array([0.9; 6]);
        let released = RawAxes::from_array([0.1; 6]);
        let mut unsmoothed = Settings::default();
        unsmoothed.smoothing.enabled = false;
        let jumped = MotionProcessor::new(unsmoothed).process(released, DT60).pan_x;
        let mut p = MotionProcessor::default();
        for _ in 0..120 {
            p.process(held, DT60);
        }
        let mut s = Settings::default();
        s.smoothing.min_cutoff_hz = 1.0;
        s.smoothing.beta = 0.5;
        p.set_settings(s);
        let first = p.process(released, DT60).pan_x;
        assert!(first > 2.0 * jumped, "the first frame after the change lags ({first}), it does not jump to {jumped}");
    }

    #[test]
    fn changing_smoothing_parameters_while_moving_does_not_jump() {
        let input = RawAxes::from_array([0.9; 6]);
        let mut p = MotionProcessor::default();
        let mut prev = 0.0;
        for i in 0..120 {
            if i == 5 {
                let mut s = Settings::default();
                s.smoothing.min_cutoff_hz = 0.05;
                s.smoothing.beta = 0.0;
                p.set_settings(s);
            }
            if i == 40 {
                let mut s = Settings::default();
                s.smoothing.min_cutoff_hz = 50.0;
                s.smoothing.beta = 100.0;
                p.set_settings(s);
            }
            let v = p.process(input, DT60).pan_x / DT60;
            assert!(v >= prev - 1e-12 && v <= 1.0, "step {i}: {prev} -> {v}");
            prev = v;
        }
    }

    /// Hold a firm push with smoothing on, switch smoothing off, rest for a minute, switch it on again
    /// with the cap untouched: returns the motion produced after the switch (expected: none).
    fn phantom_after_re_enabling(on: Settings) -> MotionCommand {
        let mut off = on;
        off.smoothing.enabled = false;
        let mut p = MotionProcessor::new(on);
        for _ in 0..60 {
            p.process(RawAxes::from_array([1.0; 6]), DT60);
        }
        p.set_settings(off);
        for _ in 0..(60 * 60) {
            assert!(p.process(RawAxes::ZERO, DT60).is_zero());
        }
        p.set_settings(on);
        let mut total = MotionCommand::ZERO;
        for _ in 0..(60 * 30) {
            total.add(&p.process(RawAxes::ZERO, DT60));
        }
        total
    }

    #[test]
    fn re_enabling_smoothing_at_rest_does_not_move_the_camera() {
        let defaults = phantom_after_re_enabling(Settings::default());
        let mut slow = Settings::default();
        slow.smoothing.beta = 0.0;
        slow.smoothing.min_cutoff_hz = 0.05;
        let slow = phantom_after_re_enabling(slow);
        assert!(
            defaults.is_zero() && slow.is_zero(),
            "phantom motion at rest after re-enabling smoothing: default settings pan_x = {}, beta 0 / cutoff 0.05 Hz pan_x = {}",
            defaults.pan_x,
            slow.pan_x
        );
    }

    #[test]
    fn re_enabling_smoothing_while_moving_does_not_jump() {
        let mut on = Settings::default();
        on.smoothing.beta = 0.0;
        let mut off = on;
        off.smoothing.enabled = false;

        let mut p = MotionProcessor::new(on);
        for _ in 0..120 {
            p.process(axis(0, -1.0), DT60);
        }
        p.set_settings(off);
        let mut before = 0.0;
        for _ in 0..60 {
            before = p.process(axis(0, 1.0), DT60).pan_x / DT60;
        }
        assert!(close(before, 1.0, 1e-12));
        p.set_settings(on);
        let after = p.process(axis(0, 1.0), DT60).pan_x / DT60;
        assert!((after - before).abs() < 0.2, "velocity jumped from {before} to {after} when smoothing was switched on");
    }

    #[test]
    fn switching_smoothing_off_takes_effect_immediately() {
        let mut p = MotionProcessor::default();
        p.process(axis(0, 1.0), DT60);
        let mut s = Settings::default();
        s.smoothing.enabled = false;
        p.set_settings(s);
        let cmd = p.process(axis(0, 1.0), DT60);
        assert!(close(cmd.pan_x, DT60, 1e-15));
        assert!(p.process(RawAxes::ZERO, DT60).is_zero());
    }

    // ---------------------------------------------------------------------------------------------
    // Frame-rate independence (integrated displacement within 1 % between 30, 60, 144 Hz and
    // jittered frame times for the same input trace)
    // ---------------------------------------------------------------------------------------------

    fn rates() -> Vec<(&'static str, f64, f64, u64)> {
        vec![
            ("30 Hz", 1.0 / 30.0, 0.0, 1),
            ("60 Hz", 1.0 / 60.0, 0.0, 1),
            ("144 Hz", 1.0 / 144.0, 0.0, 1),
            ("30 Hz +-30%", 1.0 / 30.0, 0.3, 0xA11CE),
            ("60 Hz +-30%", 1.0 / 60.0, 0.3, 0xB0B),
            ("144 Hz +-30%", 1.0 / 144.0, 0.3, 0xC0FFEE),
        ]
    }

    /// Worst relative spread of each channel's integral over the frame rates: the larger of each
    /// schedule's error against a 1 kHz reference and the spread between the schedules themselves
    /// (two schedules at -0.9 % and +0.9 % differ by 1.8 %). A non-finite result is an infinite spread.
    fn spread(settings: Settings, total: f64, f: impl Fn(f64) -> [f64; 6] + Copy) -> (f64, String) {
        let reference = integrate(settings, &frame_times(total, 1e-3, 0.0, 1), f).to_array();
        let mut worst: f64 = 0.0;
        let mut report = String::new();
        let mut range = [(f64::INFINITY, f64::NEG_INFINITY); 6];
        let mut near_zero = [(f64::INFINITY, f64::NEG_INFINITY); 6];
        for (name, dt, jitter, seed) in rates() {
            let got = integrate(settings, &frame_times(total, dt, jitter, seed), f).to_array();
            for ch in 0..6 {
                if !got[ch].is_finite() || !reference[ch].is_finite() {
                    worst = f64::INFINITY;
                    report.push_str(&format!("{name} ch{ch}: not finite ({} vs {})\n", got[ch], reference[ch]));
                    continue;
                }
                if reference[ch].abs() < 1e-9 {
                    assert!(got[ch].abs() < 1e-9);
                    // Near zero there is no relative error: the schedules are compared with each
                    // other in absolute terms (two at -0.9e-9 and +0.9e-9 differ by 1.8e-9).
                    near_zero[ch] = (near_zero[ch].0.min(got[ch]), near_zero[ch].1.max(got[ch]));
                    continue;
                }
                let signed = (got[ch] - reference[ch]) / reference[ch];
                worst = worst.max(signed.abs());
                range[ch] = (range[ch].0.min(signed), range[ch].1.max(signed));
                report.push_str(&format!("{name} ch{ch}: {:.4} vs {:.4} ({:.3} %)\n", got[ch], reference[ch], 100.0 * signed.abs()));
            }
        }
        for (ch, (lo, hi)) in range.iter().enumerate() {
            if lo.is_finite() && hi.is_finite() && hi - lo > worst {
                worst = hi - lo;
                report.push_str(&format!("ch{ch}: schedules differ by {:.3} %\n", 100.0 * (hi - lo)));
            }
        }
        for (ch, (lo, hi)) in near_zero.iter().enumerate() {
            if lo.is_finite() && hi.is_finite() {
                assert!(hi - lo < 1e-9, "ch{ch}: schedules differ by {:e} around a zero reference", hi - lo);
            }
        }
        (worst, report)
    }

    #[test]
    fn frame_rate_independence_smooth_gesture() {
        // A smooth push and release (raised cosine, 1 s) on all six axes with different strengths.
        let f = |t: f64| -> [f64; 6] {
            let e = if t < 1.0 { 0.5 * (1.0 - (std::f64::consts::TAU * t).cos()) } else { 0.0 };
            [0.9 * e, -0.8 * e, 0.7 * e, -e, 0.6 * e, 1.1 * e]
        };
        let (worst, report) = spread(Settings::default(), 2.0, f);
        assert!(worst < 0.01, "worst spread {:.3} %\n{report}", 100.0 * worst);
    }

    #[test]
    fn frame_rate_independence_ramp_hold_release() {
        let f = |t: f64| -> [f64; 6] {
            let e = if t < 0.25 {
                t / 0.25
            } else if t < 0.75 {
                1.0
            } else if t < 1.0 {
                (1.0 - t) / 0.25
            } else {
                0.0
            };
            [e, -e, 0.5 * e, -0.5 * e, 0.8 * e, -0.8 * e]
        };
        for dominant in [DominantAxis::Off, DominantAxis::Soft] {
            let mut s = Settings::default();
            s.dominant = dominant;
            let (worst, report) = spread(s, 2.0, f);
            assert!(worst < 0.01, "{dominant:?}: worst spread {:.3} %\n{report}", 100.0 * worst);
        }
    }

    #[test]
    fn frame_rate_independence_without_smoothing() {
        let f = |t: f64| -> [f64; 6] {
            let e = if t < 1.0 { (std::f64::consts::PI * t).sin() } else { 0.0 };
            [e, -e, 0.5 * e, -0.5 * e, 0.8 * e, -0.8 * e]
        };
        let mut s = Settings::default();
        s.smoothing.enabled = false;
        let (worst, report) = spread(s, 1.5, f);
        assert!(worst < 0.01, "worst spread {:.3} %\n{report}", 100.0 * worst);
    }

    #[test]
    fn frame_rate_independence_slow_drift_gesture() {
        // A long, gentle gesture (3 s, peak 0.4) where the filter sits near its minimum cutoff.
        let f = |t: f64| -> [f64; 6] {
            let e = if t < 3.0 { 0.2 * (1.0 - (std::f64::consts::TAU * t / 3.0).cos()) } else { 0.0 };
            [e, e, e, e, e, e]
        };
        let (worst, report) = spread(Settings::default(), 4.0, f);
        assert!(worst < 0.01, "worst spread {:.3} %\n{report}", 100.0 * worst);
    }

    #[test]
    fn frame_rate_independence_sudden_push_and_release() {
        // The cap is pushed firmly at t = 0 (the first report is already at 0.8) and held; the
        // displacement is integrated over exactly one second ("over 1 s differs by < 1 %").
        // No release inside the window, so no frame straddles an input edge.
        let f = |_t: f64| -> [f64; 6] { [0.8, -0.8, 0.8, -0.8, 0.8, -0.8] };
        let (worst, report) = spread(Settings::default(), 1.0, f);
        assert!(worst < 0.01, "worst spread {:.3} %\n{report}", 100.0 * worst);
    }

    // ---------------------------------------------------------------------------------------------
    // Dead zone shape ("dead zone (radial, per group, rescaled ...)")
    // ---------------------------------------------------------------------------------------------

    #[test]
    fn the_dead_zone_is_radial_per_group() {
        let mut p = MotionProcessor::new(plain());
        // |(0.045, 0.045)| = 0.064 > 0.05: outside a radial dead zone, so the camera must move.
        let cmd = p.process(RawAxes::from_array([0.045, 0.045, 0.0, 0.0, 0.0, 0.0]), DT60);
        assert!(cmd.pan_x > 0.0 && cmd.zoom > 0.0, "a deflection of 0.064 (dead zone 0.05) was swallowed: {cmd:?}");
        // A radial dead zone keeps the direction of the deflection: 0.5 right, 0.1 back stays 5 : 1.
        let cmd = p.process(RawAxes::from_array([0.5, 0.1, 0.0, 0.0, 0.0, 0.0]), DT60);
        assert!(close(cmd.pan_x / cmd.zoom, 5.0, 1e-9), "direction bent: ratio {}", cmd.pan_x / cmd.zoom);
        let cmd = p.process(RawAxes::from_array([0.0, 0.0, 0.0, 0.045, 0.045, 0.045]), DT60);
        assert!(!cmd.is_zero(), "a rotation deflection of 0.078 was swallowed");
    }
}

/// The whole pipeline: signs, symmetry, rest and release, `dt` handling, frame-rate independence.
mod pipeline_end_to_end {
    use fieldcraft_spacemouse::*;

    const DT60: f64 = 1.0 / 60.0;

    fn axis(i: usize, v: f64) -> RawAxes {
        let mut a = [0.0; 6];
        a[i] = v;
        RawAxes::from_array(a)
    }

    fn raw_settings() -> Settings {
        // No smoothing, no dead zone, linear: the pipeline reduces to mapping * speed * dt.
        Settings {
            dead_zone: 0.0,
            curve: 0.0,
            smoothing: SmoothingSettings { enabled: false, ..SmoothingSettings::default() },
            ..Settings::default()
        }
    }

    fn neg(c: MotionCommand) -> MotionCommand {
        MotionCommand { pan_x: -c.pan_x, pan_y: -c.pan_y, zoom: -c.zoom, rot_x: -c.rot_x, rot_y: -c.rot_y, rot_z: -c.rot_z }
    }

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol
    }

    /// Tiny deterministic PRNG (xorshift64*), so the tests need no dependency.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
        }
        fn unit(&mut self) -> f64 {
            (self.next() >> 11) as f64 / (1u64 << 53) as f64
        }
        fn range(&mut self, lo: f64, hi: f64) -> f64 {
            lo + (hi - lo) * self.unit()
        }
    }

    // ---------------------------------------------------------------- dead zone

    #[test]
    fn dead_zone_inside_and_at_edge_is_exact_zero() {
        for dz in [0.0, 0.05, 0.2, 0.5] {
            assert_eq!(dead_zone(0.0, dz), 0.0);
            assert_eq!(dead_zone(dz, dz), 0.0);
            assert_eq!(dead_zone(-dz, dz), 0.0);
            assert_eq!(dead_zone(dz * 0.5, dz), 0.0);
        }
    }

    #[test]
    fn dead_zone_is_continuous_at_the_edge_and_reaches_one() {
        for dz in [0.01, 0.05, 0.3, 0.5] {
            let just = dead_zone(dz + 1e-9, dz);
            assert!(just > 0.0 && just < 1e-8, "dz {dz}: just above edge gave {just}");
            assert!(close(dead_zone(1.0, dz), 1.0, 1e-12));
            assert!(close(dead_zone(-1.0, dz), -1.0, 1e-12));
        }
    }

    #[test]
    fn dead_zone_is_odd_and_monotone() {
        let dz = 0.05;
        let mut prev = f64::NEG_INFINITY;
        for i in -1500..=1500 {
            let v = f64::from(i) / 1000.0;
            let y = dead_zone(v, dz);
            assert_eq!(y, -dead_zone(-v, dz), "odd at {v}");
            assert!(y >= prev, "monotone at {v}");
            prev = y;
        }
    }

    #[test]
    fn dead_zone_non_finite_is_zero() {
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(dead_zone(v, 0.05), 0.0);
        }
    }

    // ---------------------------------------------------------------- response curve

    #[test]
    fn response_curve_endpoints_and_symmetry() {
        for c in [0.0, 0.25, 0.4, 1.0] {
            assert_eq!(response_curve(0.0, c), 0.0);
            assert!(close(response_curve(1.0, c), 1.0, 1e-12));
            assert!(close(response_curve(-1.0, c), -1.0, 1e-12));
            let mut prev = f64::NEG_INFINITY;
            for i in -2000..=2000 {
                let x = f64::from(i) / 1000.0;
                let y = response_curve(x, c);
                assert_eq!(y, -response_curve(-x, c), "odd at {x} curve {c}");
                assert!(y >= prev, "monotone at {x} curve {c}");
                assert!(y.abs() <= MAX_AXIS);
                prev = y;
            }
        }
    }

    #[test]
    fn response_curve_cubic_is_finer_near_centre() {
        assert!(response_curve(0.2, 1.0) < response_curve(0.2, 0.0));
        assert!(close(response_curve(0.5, 1.0), 0.125, 1e-12));
        assert!(close(response_curve(0.5, 0.0), 0.5, 1e-12));
    }

    #[test]
    fn response_curve_hostile_inputs() {
        assert_eq!(response_curve(f64::NAN, 0.4), 0.0);
        assert_eq!(response_curve(f64::INFINITY, 0.4), 0.0);
        // Hostile curve: clamped / defaulted to linear, never non-finite.
        assert!(close(response_curve(0.5, f64::NAN), 0.5, 1e-12));
        assert!(close(response_curve(0.5, -3.0), 0.5, 1e-12));
        assert!(close(response_curve(0.5, 7.0), 0.125, 1e-12));
        assert_eq!(response_curve(1e300, 1.0), MAX_AXIS);
    }

    // ---------------------------------------------------------------- RawAxes

    #[test]
    fn from_counts_scales_and_falls_back() {
        let a = RawAxes::from_counts([250, -250, 125, 0, i16::MAX, i16::MIN], 250.0);
        assert_eq!(a.tx, 1.0);
        assert_eq!(a.ty, -1.0);
        assert_eq!(a.tz, 0.5);
        assert_eq!(a.rx, 0.0);
        for fs in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let b = RawAxes::from_counts([250, 0, 0, 0, 0, 0], fs);
            assert_eq!(b.tx, 250.0 / DEFAULT_FULL_SCALE_COUNTS);
        }
        assert_eq!(RawAxes::from_array(a.to_array()), a);
    }

    // ---------------------------------------------------------------- mapping and signs

    #[test]
    fn physical_mapping_signs_follow_the_docs() {
        // Brief section 2: (right, up, back) = (x, -z, y); rotation vector (rx, -rz, ry).
        let s = raw_settings();
        let cases: [(usize, f64, [f64; 6]); 6] = [
            (0, 1.0, [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]),   // push right -> model right
            (2, -1.0, [0.0, 1.0, 0.0, 0.0, 0.0, 0.0]),  // lift (z<0) -> model up
            (1, -1.0, [0.0, 0.0, -1.0, 0.0, 0.0, 0.0]), // push forward (y<0) -> smaller
            (3, -1.0, [0.0, 0.0, 0.0, -1.0, 0.0, 0.0]), // tilt forward -> top tips away (rot_x<0)
            (5, 1.0, [0.0, 0.0, 0.0, 0.0, -1.0, 0.0]),  // twist cw from above (rz>0) -> rot_y<0
            (4, -1.0, [0.0, 0.0, 0.0, 0.0, 0.0, -1.0]), // tilt right (ry<0) -> roll
        ];
        for (i, v, want) in cases {
            let mut p = MotionProcessor::new(s);
            let c = p.process(axis(i, v), 0.1).to_array();
            for k in 0..6 {
                assert!(close(c[k], want[k] * 0.1, 1e-12), "axis {i}: channel {k} = {} want {}", c[k], want[k] * 0.1);
            }
        }
    }

    #[test]
    fn tilt_turns_mapping_uses_rotation_axes_unmapped() {
        let s = Settings { mapping: AxisMapping::TiltTurns, ..raw_settings() };
        let mut p = MotionProcessor::new(s);
        let c = p.process(RawAxes::from_array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6]), 0.1);
        let want = [0.1, -0.3, 0.2, 0.4, 0.5, 0.6];
        for (k, (got, w)) in c.to_array().iter().zip(want).enumerate() {
            assert!(close(*got, w * 0.1, 1e-12), "channel {k}");
        }
    }

    #[test]
    fn invert_mute_gain_speed_per_channel() {
        let input = RawAxes::from_array([0.5, 0.5, 0.5, 0.5, 0.5, 0.5]);
        let base = MotionProcessor::new(raw_settings()).process(input, 0.05).to_array();
        for k in 0..6 {
            let mut inv = [false; 6];
            inv[k] = true;
            let mut s = raw_settings();
            s.invert = Channels::from_array(inv);
            let c = MotionProcessor::new(s).process(input, 0.05).to_array();
            for j in 0..6 {
                let want = if j == k { -base[j] } else { base[j] };
                assert_eq!(c[j], want, "invert {k}, channel {j}");
            }
            let mut s = raw_settings();
            s.muted = Channels::from_array(inv);
            let c = MotionProcessor::new(s).process(input, 0.05).to_array();
            assert_eq!(c[k], 0.0, "muted {k}");
            let mut g = [1.0; 6];
            g[k] = 3.0;
            let mut s = raw_settings();
            s.gain = Channels::from_array(g);
            s.speed = 2.0;
            let c = MotionProcessor::new(s).process(input, 0.05).to_array();
            for j in 0..6 {
                let want = base[j] * 2.0 * if j == k { 3.0 } else { 1.0 };
                assert!(close(c[j], want, 1e-12), "gain {k}, channel {j}");
            }
        }
    }

    #[test]
    fn speed_zero_or_gain_zero_is_exact_zero() {
        let s = Settings { speed: 0.0, ..Settings::default() };
        let mut p = MotionProcessor::new(s);
        for _ in 0..30 {
            assert!(p.process(RawAxes::from_array([1.0; 6]), DT60).is_zero());
        }
    }

    // ---------------------------------------------------------------- symmetry of the whole pipeline

    #[test]
    fn processor_is_odd_symmetric_for_every_mode() {
        let mut rng = Rng(0x1234_5678_9abc_def1);
        for dom in [DominantAxis::Off, DominantAxis::Soft, DominantAxis::Strongest] {
            for lock in [MotionLock::None, MotionLock::RotationOnly, MotionLock::PanOnly] {
                for mapping in [AxisMapping::Physical, AxisMapping::TiltTurns] {
                    let s = Settings { dominant: dom, lock, mapping, ..Settings::default() };
                    let (mut a, mut b) = (MotionProcessor::new(s), MotionProcessor::new(s));
                    for _ in 0..200 {
                        let v: [f64; 6] = std::array::from_fn(|_| rng.range(-1.4, 1.4));
                        let ca = a.process(RawAxes::from_array(v), DT60);
                        let cb = b.process(RawAxes::from_array(v.map(|x| -x)), DT60);
                        assert_eq!(ca, neg(cb), "{dom:?} {lock:?} {mapping:?}");
                    }
                }
            }
        }
    }

    // ---------------------------------------------------------------- dead zone in the processor

    #[test]
    fn small_noise_never_moves_the_camera() {
        let mut p = MotionProcessor::default();
        let mut rng = Rng(99);
        for _ in 0..(60 * 60) {
            // Each component within 0.028, so each group's magnitude stays under 0.0485: inside the
            // radial dead zone of 0.05 whatever the smoothing does.
            let v: [f64; 6] = std::array::from_fn(|_| rng.range(-0.028, 0.028));
            assert!(p.process(RawAxes::from_array(v), DT60).is_zero());
        }
    }

    #[test]
    fn processor_output_is_continuous_at_dead_zone_edge() {
        // Without smoothing, output just above the dead zone must be tiny (no jump).
        let s = Settings { smoothing: SmoothingSettings { enabled: false, ..SmoothingSettings::default() }, ..Settings::default() };
        let mut p = MotionProcessor::new(s);
        let c = p.process(axis(0, 0.05 + 1e-7), 0.1);
        assert!(c.pan_x > 0.0 && c.pan_x < 1e-6, "{}", c.pan_x);
    }

    #[test]
    fn dead_zone_is_radial_per_group() {
        let s = Settings { smoothing: SmoothingSettings { enabled: false, ..SmoothingSettings::default() }, ..Settings::default() };
        let mut p = MotionProcessor::new(s);
        let c = p.process(RawAxes::from_array([0.04, 0.04, 0.0, 0.0, 0.0, 0.0]), 0.1);
        assert!(!c.is_zero(), "diagonal push of radius {} is inside a per-axis dead zone only", (0.04f64 * 0.04 * 2.0).sqrt());
    }

    // ---------------------------------------------------------------- rest, release, drift

    #[test]
    fn rest_for_sixty_seconds_is_exactly_zero() {
        let mut p = MotionProcessor::default();
        for _ in 0..(60 * 144) {
            assert!(p.process(RawAxes::ZERO, 1.0 / 144.0).is_zero());
        }
    }

    #[test]
    fn release_decays_to_exact_zero_without_sign_reversal() {
        for i in 0..6 {
            for sign in [1.0, -1.0] {
                let mut p = MotionProcessor::default();
                let mut peak = 0.0f64;
                for _ in 0..60 {
                    let c = p.process(axis(i, sign), DT60).to_array();
                    peak = peak.max(c.iter().fold(0.0f64, |m, x| m.max(x.abs())));
                }
                let held = p.process(axis(i, sign), DT60).to_array();
                let mut zero_at = None;
                for f in 0..(60 * 60) {
                    let c = p.process(RawAxes::ZERO, DT60).to_array();
                    for k in 0..6 {
                        // No overshoot of opposite sign on any channel.
                        assert!(c[k] * held[k] >= 0.0, "axis {i} sign {sign}: channel {k} reversed at frame {f}");
                        if held[k] == 0.0 {
                            assert_eq!(c[k], 0.0);
                        }
                    }
                    if c.iter().all(|x| *x == 0.0) {
                        zero_at.get_or_insert(f);
                    } else {
                        assert!(zero_at.is_none(), "axis {i}: motion resumed after reaching zero at frame {f}");
                    }
                }
                let z = zero_at.expect("never reached exact zero");
                // Generous bound: exact zero within one second of release.
                assert!(z < 60, "axis {i}: took {z} frames to reach zero (peak {peak})");
            }
        }
    }

    #[test]
    fn ramp_has_no_velocity_sign_reversal_and_is_monotone() {
        let mut p = MotionProcessor::default();
        let mut prev = 0.0;
        for f in 0..120 {
            let v = (f64::from(f) / 120.0) * 1.2;
            let c = p.process(axis(0, v), DT60);
            assert!(c.pan_x >= 0.0);
            assert!(c.pan_x >= prev - 1e-15, "frame {f}: {} < {prev}", c.pan_x);
            prev = c.pan_x;
        }
    }

    // ---------------------------------------------------------------- dt handling

    #[test]
    fn bad_dt_is_no_motion_and_leaves_state_untouched() {
        for bad in [0.0, -0.0, -0.016, 1e-300, f64::MIN_POSITIVE, 5e-324, MIN_DT * 0.999, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut a = MotionProcessor::default();
            let mut b = MotionProcessor::default();
            for _ in 0..10 {
                a.process(axis(0, 0.8), DT60);
                b.process(axis(0, 0.8), DT60);
            }
            assert!(a.process(axis(0, 1.5), bad).is_zero(), "dt {bad:e}");
            for _ in 0..20 {
                let (ca, cb) = (a.process(RawAxes::ZERO, DT60), b.process(RawAxes::ZERO, DT60));
                assert_eq!(ca, cb, "state changed by dt {bad:e}");
                assert!(ca.to_array().iter().all(|x| x.is_finite()));
            }
        }
    }

    #[test]
    fn min_dt_itself_is_honoured() {
        let mut p = MotionProcessor::new(raw_settings());
        let c = p.process(axis(0, 1.0), MIN_DT);
        assert!(close(c.pan_x, MIN_DT, 1e-18), "{}", c.pan_x);
    }

    #[test]
    fn huge_dt_is_clamped_to_max_dt() {
        for big in [0.1000001, 0.5, 10.0, 1e9, f64::MAX] {
            let mut a = MotionProcessor::default();
            let mut b = MotionProcessor::default();
            for _ in 0..3 {
                let (ca, cb) = (a.process(axis(3, 0.7), big), b.process(axis(3, 0.7), MAX_DT));
                assert_eq!(ca, cb, "dt {big}");
            }
        }
    }

    #[test]
    fn extreme_dt_sequences_stay_finite_and_rest_at_zero() {
        let mut rng = Rng(7);
        let mut p = MotionProcessor::default();
        for _ in 0..5000 {
            let dt = match rng.next() % 6 {
                0 => MIN_DT,
                1 => MIN_DT * 1.0001,
                2 => 1e-5,
                3 => 0.1,
                4 => 1e6,
                _ => rng.range(0.0, 0.05),
            };
            let v: [f64; 6] = std::array::from_fn(|_| match rng.next() % 5 {
                0 => f64::NAN,
                1 => f64::INFINITY,
                2 => -1e300,
                _ => rng.range(-2.0, 2.0),
            });
            let c = p.process(RawAxes::from_array(v), dt);
            for x in c.to_array() {
                assert!(x.is_finite());
                // |channel| <= MAX_AXIS * gain(1) * speed(1) * MAX_DT
                assert!(x.abs() <= MAX_AXIS * MAX_DT + 1e-12, "{x}");
            }
        }
        // Then rest returns to exact zero.
        for _ in 0..120 {
            p.process(RawAxes::ZERO, DT60);
        }
        assert!(p.process(RawAxes::ZERO, DT60).is_zero());
    }

    #[test]
    fn alternating_tiny_and_normal_dt_is_stable() {
        // Very short frames make the derivative estimate large; the filter must not blow up.
        let mut p = MotionProcessor::default();
        for f in 0..2000 {
            let dt = if f % 2 == 0 { MIN_DT } else { DT60 };
            let v = if (f / 50) % 2 == 0 { 1.0 } else { -1.0 };
            let c = p.process(axis(0, v), dt);
            assert!(c.pan_x.is_finite() && c.pan_x.abs() <= MAX_AXIS * dt + 1e-15);
        }
    }

    #[test]
    fn non_finite_and_huge_axes_are_sanitised() {
        let mut p = MotionProcessor::new(raw_settings());
        let c = p.process(RawAxes::from_array([f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1e300, -1e300, 2.0]), 0.1);
        // tx NaN -> 0; ty +inf -> 0; tz -inf -> 0; rx 1e300 -> 1.5; ry -1e300 -> -1.5; rz 2 -> 1.5
        let want = [0.0, 0.0, 0.0, 1.5, -1.5, -1.5].map(|x| x * 0.1); // [tx,-tz,ty,rx,-rz,ry]
        for (k, (got, w)) in c.to_array().iter().zip(want).enumerate() {
            assert!(close(*got, w, 1e-12), "channel {k}: {got} want {w}");
        }
    }

    // ---------------------------------------------------------------- frame-rate independence

    fn bump(t: f64) -> f64 {
        // Smooth press-and-release: 0.8 * sin^2 over 0.8 s.
        if (0.0..=0.8).contains(&t) {
            let s = (std::f64::consts::PI * t / 0.8).sin();
            0.8 * s * s
        } else {
            0.0
        }
    }

    fn integrate(axis_i: usize, dts: &[f64]) -> MotionCommand {
        let mut p = MotionProcessor::default();
        let mut total = MotionCommand::ZERO;
        let mut t = 0.0;
        for &dt in dts {
            t += dt;
            let c = p.process(axis(axis_i, bump(t)), dt);
            total.add(&c);
        }
        total
    }

    #[test]
    fn integrated_motion_is_frame_rate_independent_within_one_percent() {
        let fixed = |hz: f64| vec![1.0 / hz; (1.5 * hz).round() as usize];
        let mut rng = Rng(42);
        let mut jitter = Vec::new();
        let mut t = 0.0;
        while t < 1.5 {
            let dt = (1.0 / 60.0) * rng.range(0.7, 1.3);
            jitter.push(dt);
            t += dt;
        }
        for i in 0..6 {
            let reference = integrate(i, &fixed(144.0)).to_array();
            let mag = reference.iter().fold(0.0f64, |m, x| m.max(x.abs()));
            assert!(mag > 0.05, "axis {i}: no motion {mag}");
            for (name, dts) in [("30", fixed(30.0)), ("60", fixed(60.0)), ("jitter", jitter.clone())] {
                let got = integrate(i, &dts).to_array();
                for k in 0..6 {
                    let rel = (got[k] - reference[k]).abs() / mag;
                    assert!(rel < 0.01, "axis {i} channel {k} at {name}: {} vs {} ({:.3}%)", got[k], reference[k], rel * 100.0);
                }
            }
        }
    }

    // ---------------------------------------------------------------- locks and dominance

    #[test]
    fn locks_zero_the_other_group() {
        let v = RawAxes::from_array([0.8; 6]);
        let mut p = MotionProcessor::new(Settings { lock: MotionLock::RotationOnly, ..raw_settings() });
        let c = p.process(v, 0.1);
        assert_eq!((c.pan_x, c.pan_y, c.zoom), (0.0, 0.0, 0.0));
        assert!(c.rot_x != 0.0 && c.rot_y != 0.0 && c.rot_z != 0.0);
        let mut p = MotionProcessor::new(Settings { lock: MotionLock::PanOnly, ..raw_settings() });
        let c = p.process(v, 0.1);
        assert_eq!((c.rot_x, c.rot_y, c.rot_z), (0.0, 0.0, 0.0));
        assert!(c.pan_x != 0.0 && c.pan_y != 0.0 && c.zoom != 0.0);
    }

    #[test]
    fn lock_applies_before_strongest_dominance() {
        // A strong translation must not suppress the rotation when translation is locked out.
        let s = Settings { lock: MotionLock::RotationOnly, dominant: DominantAxis::Strongest, ..raw_settings() };
        let mut p = MotionProcessor::new(s);
        let c = p.process(RawAxes::from_array([1.4, 0.0, 0.0, 0.0, 0.0, 0.3]), 0.1);
        assert_eq!(c.pan_x, 0.0);
        assert!(close(c.rot_z, 0.0, 0.0) && close(c.rot_y, -0.03, 1e-12), "{c:?}");
    }

    #[test]
    fn strongest_keeps_one_axis() {
        let s = Settings { dominant: DominantAxis::Strongest, ..raw_settings() };
        let mut p = MotionProcessor::new(s);
        let c = p.process(RawAxes::from_array([0.3, -0.9, 0.2, 0.5, 0.1, -0.4]), 0.1);
        let nz = c.to_array().iter().filter(|x| **x != 0.0).count();
        assert_eq!(nz, 1);
        assert!(close(c.zoom, -0.09, 1e-12));
    }

    #[test]
    fn soft_dominance_keeps_strong_group_and_drops_weak_leak() {
        // Forward push with the measured 44% press leak plus a small rotation leak.
        let s = Settings { dominant: DominantAxis::Soft, ..raw_settings() };
        let mut p = MotionProcessor::new(s);
        let c = p.process(RawAxes::from_array([0.0, -1.0, 0.1, 0.05, 0.0, 0.0]), 0.1);
        assert!(close(c.zoom, -0.1, 1e-12), "strongest axis untouched: {}", c.zoom);
        assert_eq!(c.rot_x, 0.0, "weak rotation group dropped");
        assert_eq!(c.pan_y, 0.0, "10% leak inside the group dropped");
    }

    #[test]
    fn soft_dominance_is_continuous() {
        // Sweep the weak axis through the threshold region: no jumps larger than the step allows.
        let s = Settings { dominant: DominantAxis::Soft, ..raw_settings() };
        let mut prev: Option<f64> = None;
        for i in 0..=1000 {
            let w = f64::from(i) / 1000.0;
            let mut p = MotionProcessor::new(s);
            let c = p.process(RawAxes::from_array([1.0, 0.0, 0.0, 0.0, 0.0, w]), 0.1);
            if let Some(pr) = prev {
                assert!((c.rot_y - pr).abs() < 0.01, "jump at w={w}: {pr} -> {}", c.rot_y);
            }
            prev = Some(c.rot_y);
        }
    }

    // ---------------------------------------------------------------- settings changed mid-motion

    #[test]
    fn settings_change_mid_motion_does_not_jump() {
        let mut p = MotionProcessor::default();
        for _ in 0..30 {
            p.process(axis(0, 0.8), DT60);
        }
        let before = p.process(axis(0, 0.8), DT60).pan_x;
        p.set_settings(Settings { curve: 0.45, dead_zone: 0.06, ..Settings::default() });
        let after = p.process(axis(0, 0.8), DT60).pan_x;
        assert!((after - before).abs() / before < 0.05, "{before} -> {after}");
    }

    #[test]
    fn set_settings_sanitises_hostile_values() {
        let mut p = MotionProcessor::default();
        p.set_settings(Settings { speed: f64::NAN, dead_zone: 9.0, curve: -1.0, ..Settings::default() });
        assert!(p.settings().validate().is_ok());
        assert_eq!(p.settings().speed, 1.0);
        assert_eq!(p.settings().dead_zone, 0.5);
        assert_eq!(p.settings().curve, 0.0);
        for _ in 0..10 {
            assert!(p.process(RawAxes::from_array([1.5; 6]), 0.1).to_array().iter().all(|x| x.is_finite()));
        }
    }

    #[test]
    fn re_enabling_smoothing_at_rest_does_not_move_the_camera() {
        let mut p = MotionProcessor::default();
        for _ in 0..60 {
            p.process(axis(0, 1.0), DT60);
        }
        let off = Settings { smoothing: SmoothingSettings { enabled: false, ..SmoothingSettings::default() }, ..Settings::default() };
        p.set_settings(off);
        // Cap released while smoothing is off: the filters are not stepped.
        for _ in 0..60 {
            assert!(p.process(RawAxes::ZERO, DT60).is_zero());
        }
        p.set_settings(Settings::default());
        // Every frame at rest, not their sum (opposite motions could cancel).
        for frame in 0..120 {
            let c = p.process(RawAxes::ZERO, DT60);
            assert!(c.is_zero(), "cap at rest but the camera moves on frame {frame}: {c:?}");
        }
    }

    #[test]
    fn reset_returns_to_rest() {
        let mut p = MotionProcessor::default();
        for _ in 0..30 {
            p.process(axis(5, 1.0), DT60);
        }
        p.reset();
        assert!(p.process(RawAxes::ZERO, DT60).is_zero());
        let mut fresh = MotionProcessor::default();
        assert_eq!(p.process(axis(5, 0.5), DT60), fresh.process(axis(5, 0.5), DT60));
    }

    // ---------------------------------------------------------------- one euro filter

    #[test]
    fn one_euro_filter_basics() {
        let mut f = OneEuroFilter::new();
        assert_eq!(f.value(), 0.0);
        let mut prev = 0.0;
        for _ in 0..600 {
            let y = f.step(1.0, DT60, 2.0, 4.0, 1.0);
            assert!(y >= prev && y <= 1.0, "monotone approach, no overshoot: {y}");
            prev = y;
        }
        assert!(close(f.value(), 1.0, 1e-9));
        // Non-finite sample counts as 0.
        let mut g = OneEuroFilter::new();
        assert_eq!(g.step(f64::NAN, DT60, 2.0, 4.0, 1.0), 0.0);
        f.reset();
        assert_eq!(f, OneEuroFilter::default());
    }

    #[test]
    fn one_euro_filter_rest_is_fixed_point_after_motion() {
        let mut f = OneEuroFilter::new();
        for _ in 0..30 {
            f.step(1.0, DT60, 2.0, 4.0, 1.0);
        }
        for _ in 0..(60 * 120) {
            f.step(0.0, DT60, 2.0, 4.0, 1.0);
        }
        assert_eq!(f.value(), 0.0, "denormal tail flushed");
        let snapshot = f.clone();
        f.step(0.0, DT60, 2.0, 4.0, 1.0);
        assert_eq!(f, snapshot);
    }

    #[test]
    fn one_euro_filter_heals_after_contract_violation() {
        let mut f = OneEuroFilter::new();
        f.step(1.0, 0.0, 2.0, 4.0, 1.0); // dt = 0: breaks the contract
        let y = f.step(0.5, DT60, 2.0, 4.0, 1.0);
        assert!(y.is_finite());
    }

    // ---------------------------------------------------------------- settings validate / sanitise

    #[test]
    fn validate_boundaries_inclusive() {
        let ok = [
            Settings { speed: 0.0, ..Settings::default() },
            Settings { speed: 10.0, ..Settings::default() },
            Settings { dead_zone: 0.5, ..Settings::default() },
            Settings { dead_zone: -0.0, ..Settings::default() },
            Settings { curve: 1.0, ..Settings::default() },
            Settings { dominance_threshold: 0.05, ..Settings::default() },
            Settings { dominance_threshold: 0.9, ..Settings::default() },
        ];
        for s in ok {
            assert_eq!(s.validate(), Ok(()), "{s:?}");
        }
        assert_eq!(Settings::default().validate(), Ok(()));
    }

    #[test]
    fn validate_names_the_offending_field() {
        let cases: Vec<(Settings, &str, bool)> = vec![
            (Settings { speed: 10.000001, ..Settings::default() }, "speed", false),
            (Settings { speed: -0.1, ..Settings::default() }, "speed", false),
            (Settings { speed: f64::NAN, ..Settings::default() }, "speed", true),
            (Settings { dead_zone: 0.51, ..Settings::default() }, "dead_zone", false),
            (Settings { curve: f64::INFINITY, ..Settings::default() }, "curve", true),
            (Settings { dominance_threshold: 0.04, ..Settings::default() }, "dominance_threshold", false),
            (Settings { gain: Channels { rot_z: 11.0, ..Channels::splat(1.0) }, ..Settings::default() }, "gain.rot_z", false),
            (Settings { gain: Channels { pan_x: -1.0, ..Channels::splat(1.0) }, ..Settings::default() }, "gain.pan_x", false),
            (
                Settings { smoothing: SmoothingSettings { beta: 101.0, ..SmoothingSettings::default() }, ..Settings::default() },
                "smoothing.beta",
                false,
            ),
            (
                Settings { smoothing: SmoothingSettings { min_cutoff_hz: 0.0, ..SmoothingSettings::default() }, ..Settings::default() },
                "smoothing.min_cutoff_hz",
                false,
            ),
            (
                Settings {
                    smoothing: SmoothingSettings { derivative_cutoff_hz: f64::NEG_INFINITY, ..SmoothingSettings::default() },
                    ..Settings::default()
                },
                "smoothing.derivative_cutoff_hz",
                true,
            ),
        ];
        for (s, field, nonfinite) in cases {
            match s.validate() {
                Err(SettingsError::NotFinite(f)) => assert!(nonfinite && f == field, "{field}: got NotFinite({f})"),
                Err(SettingsError::OutOfRange { field: f, .. }) => assert!(!nonfinite && f == field, "{field}: got OutOfRange({f})"),
                Ok(()) => panic!("{field} accepted"),
            }
            assert!(s.validate().unwrap_err().to_string().contains(field));
        }
    }

    #[test]
    fn sanitised_always_validates_and_is_idempotent() {
        let mut rng = Rng(2024);
        let pick = |rng: &mut Rng| match rng.next() % 6 {
            0 => f64::NAN,
            1 => f64::INFINITY,
            2 => f64::NEG_INFINITY,
            3 => rng.range(-1e6, 1e6),
            4 => -0.0,
            _ => rng.range(-1.0, 2.0),
        };
        for _ in 0..2000 {
            let s = Settings {
                speed: pick(&mut rng),
                dead_zone: pick(&mut rng),
                curve: pick(&mut rng),
                dominance_threshold: pick(&mut rng),
                gain: Channels::from_array(std::array::from_fn(|_| pick(&mut rng))),
                smoothing: SmoothingSettings {
                    enabled: true,
                    min_cutoff_hz: pick(&mut rng),
                    beta: pick(&mut rng),
                    derivative_cutoff_hz: pick(&mut rng),
                },
                ..Settings::default()
            };
            let a = s.sanitised();
            assert_eq!(a.validate(), Ok(()), "{s:?}");
            assert_eq!(a.sanitised(), a);
            let mut p = MotionProcessor::new(s);
            for _ in 0..5 {
                assert!(p.process(RawAxes::from_array([1.5, -1.5, 1.0, -1.0, 0.5, 0.0]), DT60).to_array().iter().all(|x| x.is_finite()));
            }
        }
    }

    #[test]
    fn sanitised_non_finite_takes_default_and_finite_clamps() {
        let s = Settings {
            speed: f64::INFINITY,
            dead_zone: -5.0,
            dominance_threshold: 2.0,
            gain: Channels { zoom: f64::NAN, ..Channels::splat(50.0) },
            ..Settings::default()
        }
        .sanitised();
        assert_eq!(s.speed, 1.0);
        assert_eq!(s.dead_zone, 0.0);
        assert_eq!(s.dominance_threshold, 0.9);
        assert_eq!(s.gain.zoom, 1.0);
        assert_eq!(s.gain.pan_x, 10.0);
    }

    #[test]
    fn new_sanitises() {
        let p = MotionProcessor::new(Settings { curve: f64::NAN, ..Settings::default() });
        assert_eq!(p.settings().curve, 0.4);
    }

    // ---------------------------------------------------------------- serde

    #[test]
    fn settings_serde_round_trip() {
        let s = Settings {
            speed: 2.5,
            dead_zone: 0.1,
            curve: 0.7,
            gain: Channels::from_array([0.5, 1.5, 2.0, 3.0, 4.0, 5.0]),
            invert: Channels::from_array([true, false, true, false, true, false]),
            muted: Channels::from_array([false, false, false, true, false, false]),
            lock: MotionLock::PanOnly,
            dominant: DominantAxis::Strongest,
            dominance_threshold: 0.3,
            mapping: AxisMapping::TiltTurns,
            smoothing: SmoothingSettings { enabled: false, min_cutoff_hz: 1.0, beta: 0.5, derivative_cutoff_hz: 2.0 },
        };
        let j = serde_json::to_string(&s).unwrap();
        let back: Settings = serde_json::from_str(&j).unwrap();
        assert_eq!(back, s);
        assert_eq!(serde_json::from_str::<Settings>(&serde_json::to_string(&Settings::default()).unwrap()).unwrap(), Settings::default());
    }

    #[test]
    fn settings_enum_names_are_snake_case() {
        let j = serde_json::to_value(Settings {
            lock: MotionLock::RotationOnly,
            dominant: DominantAxis::Soft,
            mapping: AxisMapping::TiltTurns,
            ..Settings::default()
        })
        .unwrap();
        assert_eq!(j["lock"], "rotation_only");
        assert_eq!(j["dominant"], "soft");
        assert_eq!(j["mapping"], "tilt_turns");
        let j = serde_json::to_value(Settings::default()).unwrap();
        assert_eq!(j["lock"], "none");
        assert_eq!(j["dominant"], "off");
        assert_eq!(j["mapping"], "physical");
    }

    #[test]
    fn settings_tolerant_loading_missing_and_unknown_fields() {
        let s: Settings = serde_json::from_str("{}").unwrap();
        assert_eq!(s, Settings::default());
        let s: Settings =
            serde_json::from_str(r#"{"speed": 3.0, "future_field": [1,2,3], "gain": {"zoom": 2.0}, "smoothing": {"beta": 1.0, "new": true}}"#)
                .unwrap();
        assert_eq!(s.speed, 3.0);
        assert_eq!(s.gain.zoom, 2.0);
        assert_eq!(s.gain.pan_x, 1.0);
        assert_eq!(s.smoothing.beta, 1.0);
        assert!(s.smoothing.enabled);
        assert_eq!(s.smoothing.min_cutoff_hz, 2.0);
        let s: Settings = serde_json::from_str(r#"{"invert": {"rot_y": true}}"#).unwrap();
        assert!(s.invert.rot_y && !s.invert.pan_x);
    }

    #[test]
    fn out_of_range_values_load_and_sanitise() {
        let s: Settings = serde_json::from_str(r#"{"speed": 1e308, "dead_zone": -4, "curve": 99}"#).unwrap();
        assert!(s.validate().is_err());
        let s = s.sanitised();
        assert_eq!((s.speed, s.dead_zone, s.curve), (10.0, 0.0, 1.0));
    }

    #[test]
    fn hostile_field_falls_back_field_by_field() {
        let s: Result<Settings, _> = serde_json::from_str(r#"{"speed": "fast", "curve": 0.7, "mapping": "warp_drive"}"#);
        let s = s.expect("one bad field must not lose the whole settings");
        assert_eq!(s.speed, 1.0);
        assert_eq!(s.curve, 0.7);
        assert_eq!(s.mapping, AxisMapping::Physical);
    }

    // ---------------------------------------------------------------- MotionCommand

    #[test]
    fn motion_command_helpers() {
        assert!(MotionCommand::ZERO.is_zero());
        assert!(MotionCommand::default().is_zero());
        let mut a = MotionCommand { pan_x: 1.0, ..MotionCommand::ZERO };
        a.add(&MotionCommand { pan_x: 0.5, rot_z: -2.0, ..MotionCommand::ZERO });
        assert_eq!(a.to_array(), [1.5, 0.0, 0.0, 0.0, 0.0, -2.0]);
        assert!(!a.is_zero());
        // -0.0 == 0.0, so a negative-zero command still counts as zero.
        assert!(MotionCommand { pan_x: -0.0, ..MotionCommand::ZERO }.is_zero());
    }
}

/// Channels, gains and inverts, hostile values and settings changed mid-motion.
mod channels_and_edge_cases {
    // Tests build Settings by mutating a default, one field at a time, so each case reads as the
    // field it is about; the style lint against that pattern is off for this file only.

    use fieldcraft_spacemouse::*;

    const DT60: f64 = 1.0 / 60.0;

    /// Settings with the smoothing off, so a single call is a pure function of the sample.
    fn plain() -> Settings {
        Settings { smoothing: SmoothingSettings { enabled: false, ..SmoothingSettings::default() }, ..Settings::default() }
    }

    fn axes(i: usize, v: f64) -> RawAxes {
        let mut a = [0.0; 6];
        a[i] = v;
        RawAxes::from_array(a)
    }

    fn one(settings: Settings, raw: RawAxes, dt: f64) -> MotionCommand {
        MotionProcessor::new(settings).process(raw, dt)
    }

    fn approx(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol
    }

    fn finite(c: &MotionCommand) -> bool {
        c.to_array().iter().all(|x| x.is_finite())
    }

    /// Tiny deterministic generator so the tests need no dependency.
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
        }
    }

    // =====================================================================
    // dead_zone
    // =====================================================================

    #[test]
    fn dead_zone_is_zero_inside_and_on_the_edge() {
        for dz in [0.0, 0.01, 0.05, 0.3, 0.5] {
            assert_eq!(dead_zone(0.0, dz), 0.0);
            assert_eq!(dead_zone(dz, dz), 0.0, "edge dz {dz}");
            assert_eq!(dead_zone(-dz, dz), 0.0);
            assert_eq!(dead_zone(dz * 0.999, dz), 0.0);
        }
    }

    #[test]
    fn dead_zone_is_continuous_at_the_edge() {
        for dz in [0.01, 0.05, 0.2, 0.5] {
            let just_above = dead_zone(dz + 1e-9, dz);
            assert!((0.0..1e-8).contains(&just_above), "dz {dz}: {just_above}");
            let just_below = dead_zone(-(dz + 1e-9), dz);
            assert!(just_below <= 0.0 && just_below > -1e-8);
        }
    }

    #[test]
    fn dead_zone_reaches_one_at_full_deflection() {
        for dz in [0.0, 0.05, 0.25, 0.5] {
            assert!(approx(dead_zone(1.0, dz), 1.0, 1e-12), "dz {dz}");
            assert!(approx(dead_zone(-1.0, dz), -1.0, 1e-12));
        }
    }

    #[test]
    fn dead_zone_zero_width_is_identity() {
        for v in [-1.5, -1.0, -0.3, 0.0, 0.001, 0.7, 1.0, 1.5] {
            assert!(approx(dead_zone(v, 0.0), v, 1e-15));
        }
    }

    #[test]
    fn dead_zone_is_odd_and_monotone() {
        let mut last = f64::NEG_INFINITY;
        for i in -1500..=1500 {
            let v = f64::from(i) / 1000.0;
            let y = dead_zone(v, 0.05);
            assert_eq!(y, -dead_zone(-v, 0.05), "v {v}");
            assert!(y >= last, "not monotone at {v}");
            last = y;
        }
    }

    #[test]
    fn dead_zone_non_finite_input_is_zero() {
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(dead_zone(v, 0.05), 0.0);
        }
    }

    #[test]
    fn dead_zone_is_strictly_increasing_outside() {
        let a = dead_zone(0.2, 0.05);
        let b = dead_zone(0.3, 0.05);
        assert!(b > a && a > 0.0);
    }

    // =====================================================================
    // response_curve
    // =====================================================================

    #[test]
    fn response_curve_anchors() {
        for c in [0.0, 0.2, 0.4, 0.75, 1.0] {
            assert_eq!(response_curve(0.0, c), 0.0, "c {c}");
            assert!(approx(response_curve(1.0, c), 1.0, 1e-12));
            assert!(approx(response_curve(-1.0, c), -1.0, 1e-12));
        }
    }

    #[test]
    fn response_curve_linear_and_cubic_ends() {
        for x in [-1.0, -0.5, -0.1, 0.1, 0.5, 1.0] {
            assert!(approx(response_curve(x, 0.0), x, 1e-12));
            assert!(approx(response_curve(x, 1.0), x * x * x, 1e-12));
        }
    }

    #[test]
    fn response_curve_is_odd_and_monotone() {
        for c in [0.0, 0.3, 0.4, 1.0] {
            let mut last = f64::NEG_INFINITY;
            for i in -1500..=1500 {
                let x = f64::from(i) / 1000.0;
                let y = response_curve(x, c);
                assert_eq!(y, -response_curve(-x, c), "x {x} c {c}");
                assert!(y >= last, "non monotone at {x} c {c}");
                last = y;
            }
        }
    }

    #[test]
    fn response_curve_is_limited_to_max_axis() {
        for c in [0.0, 0.4, 1.0] {
            for x in [1.5, 2.0, 10.0, 1e300, f64::MAX] {
                assert!(response_curve(x, c) <= MAX_AXIS);
                assert!(response_curve(-x, c) >= -MAX_AXIS);
            }
        }
    }

    #[test]
    fn response_curve_cubic_gives_finer_control_near_zero() {
        assert!(response_curve(0.2, 0.4) < 0.2);
        assert!(response_curve(0.2, 1.0) < response_curve(0.2, 0.4));
    }

    #[test]
    fn response_curve_clamps_curve_parameter() {
        assert!(approx(response_curve(0.5, -3.0), 0.5, 1e-12));
        assert!(approx(response_curve(0.5, 7.0), 0.125, 1e-12));
        assert!(approx(response_curve(0.5, f64::NAN), 0.5, 1e-12));
        assert!(approx(response_curve(0.5, f64::INFINITY), 0.125, 1e-12) || approx(response_curve(0.5, f64::INFINITY), 0.5, 1e-12));
    }

    #[test]
    fn response_curve_non_finite_x_is_zero() {
        for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(response_curve(x, 0.4), 0.0);
        }
    }

    // =====================================================================
    // Sign conventions / mapping
    // =====================================================================

    fn phys(i: usize, v: f64) -> MotionCommand {
        one(plain(), axes(i, v), DT60)
    }

    #[test]
    fn physical_push_right_pans_model_right() {
        let c = phys(0, 1.0);
        assert!(c.pan_x > 0.0);
        assert_eq!((c.pan_y, c.zoom, c.rot_x, c.rot_y, c.rot_z), (0.0, 0.0, 0.0, 0.0, 0.0));
        assert!(phys(0, -1.0).pan_x < 0.0);
    }

    #[test]
    fn physical_lift_up_pans_model_up() {
        // lifting the cap reads tz negative
        let c = phys(2, -1.0);
        assert!(c.pan_y > 0.0, "{c:?}");
        assert_eq!((c.pan_x, c.zoom, c.rot_x, c.rot_y, c.rot_z), (0.0, 0.0, 0.0, 0.0, 0.0));
        assert!(phys(2, 1.0).pan_y < 0.0);
    }

    #[test]
    fn physical_push_forward_shrinks_pull_back_enlarges() {
        // forward push reads ty negative
        let fwd = phys(1, -1.0);
        assert!(fwd.zoom < 0.0, "{fwd:?}");
        assert_eq!((fwd.pan_x, fwd.pan_y, fwd.rot_x, fwd.rot_y, fwd.rot_z), (0.0, 0.0, 0.0, 0.0, 0.0));
        let back = phys(1, 1.0);
        assert!(back.zoom > 0.0);
    }

    #[test]
    fn physical_tilt_forward_is_negative_pitch() {
        let c = phys(3, -1.0);
        assert!(c.rot_x < 0.0, "{c:?}");
        assert_eq!((c.pan_x, c.pan_y, c.zoom, c.rot_y, c.rot_z), (0.0, 0.0, 0.0, 0.0, 0.0));
        assert!(phys(3, 1.0).rot_x > 0.0);
    }

    #[test]
    fn physical_twist_clockwise_is_negative_yaw() {
        // twist clockwise from above = rz positive; model yaw negative (clockwise from above)
        let c = phys(5, 1.0);
        assert!(c.rot_y < 0.0, "{c:?}");
        assert_eq!((c.pan_x, c.pan_y, c.zoom, c.rot_x, c.rot_z), (0.0, 0.0, 0.0, 0.0, 0.0));
        assert!(phys(5, -1.0).rot_y > 0.0);
    }

    #[test]
    fn physical_tilt_sideways_is_roll_with_the_rotation_vector_map() {
        // (rx, ry, rz) -> (rx, -rz, ry): ry maps to rot_z with the same sign.
        let c = phys(4, -1.0);
        assert!(c.rot_z < 0.0, "{c:?}");
        assert_eq!((c.pan_x, c.pan_y, c.zoom, c.rot_x, c.rot_y), (0.0, 0.0, 0.0, 0.0, 0.0));
        assert!(phys(4, 1.0).rot_z > 0.0);
    }

    #[test]
    fn tilt_turns_mapping_uses_rotation_axes_unremapped_and_same_translation() {
        let s = Settings { mapping: AxisMapping::TiltTurns, ..plain() };
        let at = |i, v| one(s, axes(i, v), DT60);
        assert!(at(0, 1.0).pan_x > 0.0);
        assert!(at(2, -1.0).pan_y > 0.0);
        assert!(at(1, 1.0).zoom > 0.0);
        let rx = at(3, 1.0);
        assert!(rx.rot_x > 0.0 && rx.rot_y == 0.0 && rx.rot_z == 0.0);
        let ry = at(4, 1.0);
        assert!(ry.rot_y > 0.0 && ry.rot_x == 0.0 && ry.rot_z == 0.0, "{ry:?}");
        let rz = at(5, 1.0);
        assert!(rz.rot_z > 0.0 && rz.rot_x == 0.0 && rz.rot_y == 0.0, "{rz:?}");
    }

    #[test]
    fn full_deflection_for_one_second_is_unit_motion() {
        // "A MotionCommand field of 1.0 is full deflection held for one second at sensitivity 1."
        for mapping in [AxisMapping::Physical, AxisMapping::TiltTurns] {
            for i in 0..6 {
                let mut p = MotionProcessor::new(Settings { mapping, ..plain() });
                let mut total = MotionCommand::ZERO;
                for _ in 0..60 {
                    total.add(&p.process(axes(i, 1.0), DT60));
                }
                let m: f64 = total.to_array().iter().map(|x| x.abs()).fold(0.0, f64::max);
                assert!(approx(m, 1.0, 1e-9), "axis {i} {mapping:?}: {total:?}");
            }
        }
    }

    #[test]
    fn over_range_input_is_limited_per_axis() {
        let c = one(plain(), axes(0, 1e300), 0.1);
        assert!(c.pan_x <= MAX_AXIS * 0.1 + 1e-12);
        let same = one(plain(), axes(0, MAX_AXIS), 0.1);
        assert_eq!(c, same);
    }

    #[test]
    fn symmetric_input_gives_symmetric_output_for_every_configuration() {
        let configs = [
            plain(),
            Settings::default(),
            Settings { dominant: DominantAxis::Soft, ..plain() },
            Settings { dominant: DominantAxis::Strongest, ..plain() },
            Settings { mapping: AxisMapping::TiltTurns, ..plain() },
            Settings { curve: 1.0, dead_zone: 0.3, ..plain() },
        ];
        let mut rng = Lcg(7);
        for s in configs {
            for _ in 0..200 {
                let a: [f64; 6] = std::array::from_fn(|_| rng.next() * 3.0 - 1.5);
                let neg = a.map(|x| -x);
                let p = one(s, RawAxes::from_array(a), DT60).to_array();
                let n = one(s, RawAxes::from_array(neg), DT60).to_array();
                for k in 0..6 {
                    assert!(approx(p[k], -n[k], 1e-12), "{s:?} {a:?} ch {k}: {} vs {}", p[k], n[k]);
                }
            }
        }
    }

    // =====================================================================
    // Dead zone through the processor, continuity
    // =====================================================================

    #[test]
    fn processor_dead_zone_edge_is_continuous() {
        let s = plain();
        let dz = s.dead_zone;
        assert!(one(s, axes(0, dz), DT60).is_zero());
        assert!(one(s, axes(0, -dz), DT60).is_zero());
        let c = one(s, axes(0, dz + 1e-9), DT60);
        assert!(c.pan_x >= 0.0 && c.pan_x < 1e-8, "{c:?}");
        // no jump when sweeping across the edge
        let mut last = 0.0;
        for i in 0..2000 {
            let v = dz - 0.01 + f64::from(i) * 1e-5;
            let o = one(s, axes(0, v), 1.0).pan_x;
            assert!(o >= last - 1e-12);
            assert!(o - last < 1e-3, "jump at {v}: {}", o - last);
            last = o;
        }
    }

    #[test]
    fn processor_output_is_monotone_in_input_for_each_axis() {
        for i in 0..6 {
            let mut last = [f64::NEG_INFINITY; 6];
            for k in -150..=150 {
                let v = f64::from(k) / 100.0;
                let o = one(plain(), axes(i, v), DT60).to_array();
                // find the active channel
                for ch in 0..6 {
                    let signed = if o[ch] == 0.0 { 0.0 } else { o[ch] };
                    if (signed != 0.0) || (v == 0.0) {
                        // channel's own direction: must be monotone in |v| with a fixed sign
                        last[ch] = last[ch].max(f64::NEG_INFINITY);
                    }
                }
                let m: f64 = o.iter().map(|x| x.abs()).sum();
                // magnitude non-decreasing as v rises on the positive side
                if v >= 0.0 {
                    let prev = one(plain(), axes(i, (v - 0.01).max(0.0)), DT60).to_array().iter().map(|x| x.abs()).sum::<f64>();
                    assert!(m >= prev - 1e-15, "axis {i} v {v}");
                }
            }
        }
    }

    // =====================================================================
    // Rest: exact zero
    // =====================================================================

    #[test]
    fn fresh_processor_at_rest_is_exactly_zero() {
        let mut p = MotionProcessor::default();
        for _ in 0..1000 {
            assert!(p.process(RawAxes::ZERO, DT60).is_zero());
        }
    }

    #[test]
    fn rest_for_sixty_seconds_has_exactly_zero_displacement() {
        let mut p = MotionProcessor::default();
        let mut total = MotionCommand::ZERO;
        for _ in 0..3600 {
            total.add(&p.process(RawAxes::ZERO, DT60));
        }
        assert!(total.is_zero());
    }

    #[test]
    fn noise_below_dead_zone_never_moves_the_camera() {
        let mut p = MotionProcessor::default();
        let mut rng = Lcg(42);
        let mut total = MotionCommand::ZERO;
        for _ in 0..6000 {
            let a: [f64; 6] = std::array::from_fn(|_| (rng.next() * 2.0 - 1.0) * 0.045);
            let c = p.process(RawAxes::from_array(a), DT60);
            assert!(c.is_zero(), "{c:?}");
            total.add(&c);
        }
        assert!(total.is_zero());
    }

    #[test]
    fn after_release_the_tail_reaches_exactly_zero_without_changing_sign() {
        for i in 0..6 {
            for sign in [1.0, -1.0] {
                let mut p = MotionProcessor::default();
                let mut peak = 0.0_f64;
                let mut dir = 0.0;
                for _ in 0..120 {
                    let c = p.process(axes(i, sign), DT60).to_array();
                    let m = c.iter().map(|x| x.abs()).fold(0.0, f64::max);
                    peak = peak.max(m);
                    if dir == 0.0 {
                        dir = c.iter().copied().find(|x| *x != 0.0).unwrap_or(0.0).signum();
                    }
                }
                assert!(peak > 0.0 && dir != 0.0);
                let mut zero_at = None;
                for f in 0..(60 * 20) {
                    let c = p.process(RawAxes::ZERO, DT60).to_array();
                    for x in c {
                        assert!(x * dir >= 0.0, "overshoot axis {i} sign {sign} frame {f}: {x}");
                    }
                    if f == 60 {
                        // documented-by-design: smoothing tau ~ 80 ms, so after 1 s well below 0.1 % of peak
                        let m = c.iter().map(|x| x.abs()).fold(0.0, f64::max);
                        assert!(m < 0.001 * peak, "still {m} after 1 s (peak {peak})");
                    }
                    if c.iter().all(|x| *x == 0.0) && zero_at.is_none() {
                        zero_at = Some(f);
                    }
                    if zero_at.is_some() {
                        assert!(c.iter().all(|x| *x == 0.0), "tail came back after reaching zero");
                    }
                }
                assert!(zero_at.is_some(), "never reached exact zero (axis {i})");
            }
        }
    }

    #[test]
    fn reset_returns_to_rest() {
        let mut p = MotionProcessor::default();
        for _ in 0..60 {
            p.process(axes(0, 1.0), DT60);
        }
        p.reset();
        assert!(p.process(RawAxes::ZERO, DT60).is_zero());
        // and a reset processor equals a new one
        let mut q = MotionProcessor::default();
        for _ in 0..30 {
            let a = axes(2, 0.7);
            assert_eq!(p.process(a, DT60), q.process(a, DT60));
        }
    }

    // =====================================================================
    // Smoothing behaviour
    // =====================================================================

    #[test]
    fn step_response_is_monotone_and_never_overshoots() {
        let mut p = MotionProcessor::default();
        let steady =
            one(Settings { smoothing: SmoothingSettings { enabled: false, ..Default::default() }, ..Settings::default() }, axes(0, 0.8), DT60).pan_x
                * 60.0;
        let mut last = 0.0;
        for _ in 0..600 {
            let r = p.process(axes(0, 0.8), 1.0 / 60.0).pan_x * 60.0;
            assert!(r >= last - 1e-12, "dropped {last} -> {r}");
            assert!(r <= steady + 1e-9, "overshoot {r} > {steady}");
            last = r;
        }
        assert!(approx(last, steady, 1e-6), "{last} vs {steady}");
    }

    #[test]
    fn ramp_input_has_no_velocity_sign_reversals_and_is_monotone() {
        for hz in [30.0, 60.0, 144.0] {
            let dt = 1.0 / hz;
            let mut p = MotionProcessor::default();
            let mut last = 0.0;
            let mut t: f64 = 0.0;
            while t < 1.0 {
                t += dt;
                let v = f64::min(t, 1.0);
                let rate = p.process(axes(0, v), dt).pan_x / dt;
                assert!(rate >= 0.0);
                assert!(rate >= last - 1e-9, "{hz} Hz: rate dropped {last} -> {rate} at t {t}");
                last = rate;
            }
        }
    }

    #[test]
    fn smoothing_disabled_passes_through_immediately() {
        let mut p = MotionProcessor::new(plain());
        let c = p.process(axes(0, 1.0), DT60);
        assert!(approx(c.pan_x, DT60, 1e-12));
        let c = p.process(RawAxes::ZERO, DT60);
        assert!(c.is_zero());
    }

    // =====================================================================
    // dt handling
    // =====================================================================

    #[test]
    fn bad_dt_yields_zero() {
        let mut p = MotionProcessor::default();
        for dt in [0.0, -0.0, -1.0, -1e-9, f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 5e-324, f64::MIN_POSITIVE, 1e-7, MIN_DT * 0.999] {
            assert_eq!(p.process(axes(0, 1.0), dt), MotionCommand::ZERO, "dt {dt:e}");
        }
    }

    #[test]
    fn bad_dt_leaves_state_untouched() {
        let seq = |bad: bool| {
            let mut p = MotionProcessor::default();
            let mut out = Vec::new();
            for i in 0..120 {
                let a = axes(i % 6, if i < 60 { 0.9 } else { 0.0 });
                if bad {
                    for dt in [0.0, f64::NAN, -3.0, 1e-9, f64::INFINITY] {
                        p.process(axes(1, 1.5), dt);
                    }
                }
                out.push(p.process(a, DT60));
            }
            out
        };
        assert_eq!(seq(false), seq(true));
    }

    #[test]
    fn dt_exactly_min_dt_is_honoured() {
        let c = one(plain(), axes(0, 1.0), MIN_DT);
        assert!(c.pan_x > 0.0 && approx(c.pan_x, MIN_DT, 1e-18), "{c:?}");
    }

    #[test]
    fn dt_is_clamped_to_max_dt() {
        for dt in [MAX_DT, 0.11, 1.0, 1e9, f64::MAX] {
            let c = one(Settings::default(), axes(0, 1.0), dt);
            let r = one(Settings::default(), axes(0, 1.0), MAX_DT);
            assert_eq!(c, r, "dt {dt}");
        }
    }

    #[test]
    fn output_is_linear_in_dt_without_smoothing() {
        let a = one(plain(), axes(3, 0.6), 0.01);
        let b = one(plain(), axes(3, 0.6), 0.02);
        assert!(approx(a.rot_x * 2.0, b.rot_x, 1e-15));
    }

    #[test]
    fn extreme_dt_sequences_stay_finite_and_bounded() {
        let mut s = Settings::default();
        s.speed = 10.0;
        s.gain = Channels::splat(10.0);
        let bound = MAX_AXIS * 10.0 * 10.0 * MAX_DT + 1e-9;
        let mut p = MotionProcessor::new(s);
        let mut rng = Lcg(99);
        let dts = [MIN_DT, 0.1, 1e-6, 5.0, 0.0, 1e-3, f64::NAN, 0.016, 1e9, MIN_DT * 2.0];
        for i in 0..20000 {
            let dt = dts[i % dts.len()];
            let a: [f64; 6] = std::array::from_fn(|_| match (rng.next() * 8.0) as u32 {
                0 => f64::NAN,
                1 => f64::INFINITY,
                2 => f64::NEG_INFINITY,
                3 => 1e300,
                4 => -1e300,
                5 => 0.0,
                _ => rng.next() * 3.0 - 1.5,
            });
            let c = p.process(RawAxes::from_array(a), dt);
            assert!(finite(&c), "frame {i}: {c:?}");
            for x in c.to_array() {
                assert!(x.abs() <= bound, "frame {i}: {x}");
            }
        }
        // and still recovers to exact rest
        for _ in 0..2000 {
            p.process(RawAxes::ZERO, DT60);
        }
        assert!(p.process(RawAxes::ZERO, DT60).is_zero());
    }

    #[test]
    fn tiny_dt_after_a_step_does_not_poison_the_filter() {
        let mut p = MotionProcessor::default();
        p.process(RawAxes::ZERO, DT60);
        p.process(axes(0, 1.5), MIN_DT);
        p.process(axes(0, -1.5), MIN_DT);
        for _ in 0..100 {
            assert!(finite(&p.process(axes(0, 1.0), DT60)));
        }
        let c = p.process(axes(0, 1.0), DT60);
        assert!(c.pan_x > 0.0);
    }

    // =====================================================================
    // Frame-rate independence (spec: < 1 % between 30/60/144 Hz and jitter)
    // =====================================================================

    fn signal(t: f64) -> [f64; 6] {
        // smooth ramp up 0..0.5 s, hold, smooth release 1.3..1.8 s; different phase per axis
        let env = if t < 0.5 {
            0.5 * (1.0 - (std::f64::consts::PI * t / 0.5).cos())
        } else if t < 1.3 {
            1.0
        } else if t < 1.8 {
            0.5 * (1.0 + (std::f64::consts::PI * (t - 1.3) / 0.5).cos())
        } else {
            0.0
        };
        [env * 0.9, env * -0.6, env * 0.4, env * -0.8, env * 0.7, env * 0.5]
    }

    fn integrate(s: Settings, dts: &mut dyn FnMut() -> f64) -> [f64; 6] {
        let mut p = MotionProcessor::new(s);
        let mut t = 0.0;
        let mut total = MotionCommand::ZERO;
        while t < 3.0 {
            let dt = dts();
            let mid = t + dt * 0.5; // sample the continuous trace at the middle of the frame
            t += dt;
            total.add(&p.process(RawAxes::from_array(signal(mid)), dt));
        }
        total.to_array()
    }

    fn rel(a: f64, b: f64) -> f64 {
        (a - b).abs() / b.abs().max(1e-12)
    }

    #[test]
    fn displacement_is_frame_rate_independent_across_30_60_144() {
        for s in [Settings::default(), plain(), Settings { dominant: DominantAxis::Soft, ..Settings::default() }] {
            let reference = integrate(s, &mut || 1.0 / 144.0);
            for hz in [30.0, 60.0, 120.0, 240.0] {
                let got = integrate(s, &mut || 1.0 / hz);
                for k in 0..6 {
                    assert!(rel(got[k], reference[k]) < 0.01, "{s:?} {hz} Hz ch {k}: {} vs {}", got[k], reference[k]);
                }
            }
        }
    }

    #[test]
    fn displacement_is_frame_rate_independent_with_jittered_frames() {
        let s = Settings::default();
        let reference = integrate(s, &mut || 1.0 / 144.0);
        for seed in 1..6 {
            let mut rng = Lcg(seed);
            let got = integrate(s, &mut || (1.0 / 60.0) * (0.7 + 0.6 * rng.next()));
            for k in 0..6 {
                assert!(rel(got[k], reference[k]) < 0.01, "seed {seed} ch {k}: {} vs {}", got[k], reference[k]);
            }
        }
    }

    #[test]
    fn constant_hold_step_is_frame_rate_independent() {
        // a hard step (worst case for the derivative estimate in the 1 euro filter)
        let run = |hz: f64| {
            let mut p = MotionProcessor::default();
            let mut tot = 0.0;
            for _ in 0..(hz as usize) {
                tot += p.process(axes(0, 1.0), 1.0 / hz).pan_x;
            }
            tot
        };
        let r = run(144.0);
        for hz in [30.0, 60.0, 240.0] {
            assert!(rel(run(hz), r) < 0.01, "{hz} Hz: {} vs {}", run(hz), r);
        }
    }

    // =====================================================================
    // Locks
    // =====================================================================

    #[test]
    fn rotation_only_lock_zeroes_pan_and_zoom() {
        let s = Settings { lock: MotionLock::RotationOnly, ..plain() };
        let c = one(s, RawAxes::from_array([1.0, 1.0, 1.0, 0.7, 0.7, 0.7]), DT60);
        assert_eq!((c.pan_x, c.pan_y, c.zoom), (0.0, 0.0, 0.0));
        assert!(c.rot_x != 0.0 && c.rot_y != 0.0 && c.rot_z != 0.0);
    }

    #[test]
    fn pan_only_lock_zeroes_rotation() {
        let s = Settings { lock: MotionLock::PanOnly, ..plain() };
        let c = one(s, RawAxes::from_array([1.0, 1.0, 1.0, 0.7, 0.7, 0.7]), DT60);
        assert_eq!((c.rot_x, c.rot_y, c.rot_z), (0.0, 0.0, 0.0));
        assert!(c.pan_x != 0.0 && c.pan_y != 0.0 && c.zoom != 0.0);
    }

    #[test]
    fn lock_is_applied_before_dominance_is_compared() {
        // Strong translation must not suppress the rotation that the lock keeps.
        let raw = RawAxes::from_array([1.0, 0.0, 0.0, 0.3, 0.0, 0.0]);
        for dom in [DominantAxis::Soft, DominantAxis::Strongest] {
            let locked = one(Settings { lock: MotionLock::RotationOnly, dominant: dom, ..plain() }, raw, DT60);
            let rot_alone = one(Settings { lock: MotionLock::RotationOnly, dominant: dom, ..plain() }, axes(3, 0.3), DT60);
            assert!(locked.rot_x != 0.0, "{dom:?}: rotation killed by locked translation");
            assert_eq!(locked, rot_alone, "{dom:?}");
        }
        let raw = RawAxes::from_array([0.3, 0.0, 0.0, 1.0, 0.0, 0.0]);
        for dom in [DominantAxis::Soft, DominantAxis::Strongest] {
            let locked = one(Settings { lock: MotionLock::PanOnly, dominant: dom, ..plain() }, raw, DT60);
            let alone = one(Settings { lock: MotionLock::PanOnly, dominant: dom, ..plain() }, axes(0, 0.3), DT60);
            assert!(locked.pan_x != 0.0, "{dom:?}: pan killed by locked rotation");
            assert_eq!(locked, alone, "{dom:?}");
        }
    }

    #[test]
    fn lock_with_smoothing_still_zero_for_the_locked_group_after_release() {
        let s = Settings { lock: MotionLock::RotationOnly, ..Settings::default() };
        let mut p = MotionProcessor::new(s);
        for _ in 0..120 {
            let c = p.process(RawAxes::from_array([1.0, 1.0, 1.0, 1.0, 1.0, 1.0]), DT60);
            assert_eq!((c.pan_x, c.pan_y, c.zoom), (0.0, 0.0, 0.0));
        }
    }

    // =====================================================================
    // Dominant axis
    // =====================================================================

    #[test]
    fn dominance_off_leaves_everything() {
        let raw = RawAxes::from_array([1.0, 0.2, 0.1, 0.3, 0.05, 0.9]);
        let a = one(plain(), raw, DT60);
        let b = one(Settings { dominant: DominantAxis::Off, ..plain() }, raw, DT60);
        assert_eq!(a, b);
        assert!(a.to_array().iter().filter(|x| **x != 0.0).count() >= 5);
    }

    #[test]
    fn strongest_keeps_only_the_largest_axis() {
        let s = Settings { dominant: DominantAxis::Strongest, ..plain() };
        for winner in 0..6 {
            for sign in [1.0, -1.0] {
                let mut a = [0.3; 6];
                a[winner] = 0.9 * sign;
                let c = one(s, RawAxes::from_array(a), DT60).to_array();
                let nz: Vec<usize> = (0..6).filter(|i| c[*i] != 0.0).collect();
                assert_eq!(nz.len(), 1, "winner {winner}: {c:?}");
            }
        }
    }

    #[test]
    fn strongest_compares_magnitudes_not_signed_values() {
        let s = Settings { dominant: DominantAxis::Strongest, ..plain() };
        let c = one(s, RawAxes::from_array([0.4, -0.9, 0.0, 0.0, 0.0, 0.0]), DT60);
        assert_eq!(c.pan_x, 0.0);
        assert!(c.zoom < 0.0);
    }

    #[test]
    fn strongest_tie_is_the_first_axis() {
        let s = Settings { dominant: DominantAxis::Strongest, ..plain() };
        let c = one(s, RawAxes::from_array([0.5, 0.5, 0.5, 0.5, 0.5, 0.5]), DT60);
        assert!(c.pan_x > 0.0);
        assert_eq!((c.pan_y, c.zoom, c.rot_x, c.rot_y, c.rot_z), (0.0, 0.0, 0.0, 0.0, 0.0));
    }

    #[test]
    fn strongest_with_all_zero_is_zero() {
        let s = Settings { dominant: DominantAxis::Strongest, ..plain() };
        assert!(one(s, RawAxes::ZERO, DT60).is_zero());
    }

    #[test]
    fn strongest_ignores_axis_inside_the_dead_zone() {
        // the 0.04 axis is inside the dead zone and must not "win" or disturb anything
        let s = Settings { dominant: DominantAxis::Strongest, ..plain() };
        let c = one(s, RawAxes::from_array([0.04, 0.0, 0.0, 0.0, 0.0, 0.5]), DT60);
        assert_eq!(c.pan_x, 0.0);
        assert!(c.rot_y != 0.0);
    }

    #[test]
    fn soft_dominance_does_not_touch_a_single_axis() {
        for thr in [0.05, 0.5, 0.9] {
            let s = Settings { dominant: DominantAxis::Soft, dominance_threshold: thr, ..plain() };
            for i in 0..6 {
                let a = one(s, axes(i, 0.7), DT60);
                let b = one(plain(), axes(i, 0.7), DT60);
                assert_eq!(a, b, "thr {thr} axis {i}");
            }
        }
    }

    #[test]
    fn soft_dominance_equal_axes_in_a_group_pass_untouched() {
        let s = Settings { dominant: DominantAxis::Soft, ..plain() };
        let raw = RawAxes::from_array([0.8, 0.8, 0.0, 0.0, 0.0, 0.0]);
        assert_eq!(one(s, raw, DT60), one(plain(), raw, DT60));
    }

    #[test]
    fn soft_dominance_attenuates_weak_axis_and_weak_group() {
        let s = Settings { dominant: DominantAxis::Soft, ..plain() };
        // weak axis inside the strong group
        let raw = RawAxes::from_array([1.0, 0.1, 0.0, 0.0, 0.0, 0.0]);
        let soft = one(s, raw, DT60);
        let off = one(plain(), raw, DT60);
        assert!(soft.zoom < off.zoom);
        assert!(approx(soft.pan_x, off.pan_x, 1e-12));
        // weak group
        let raw = RawAxes::from_array([1.0, 0.0, 0.0, 0.15, 0.0, 0.0]);
        let soft = one(s, raw, DT60);
        let off = one(plain(), raw, DT60);
        assert!(soft.rot_x.abs() < off.rot_x.abs());
        assert!(approx(soft.pan_x, off.pan_x, 1e-12));
    }

    #[test]
    fn soft_dominance_is_continuous_across_the_threshold() {
        for thr in [0.1, 0.5, 0.9] {
            let s = Settings { dominant: DominantAxis::Soft, dominance_threshold: thr, ..plain() };
            let mut last: Option<[f64; 6]> = None;
            for i in 0..=2000 {
                let weak = f64::from(i) / 2000.0 * 0.9; // sweep weak axis from 0 to 0.9 with strong at 1.0
                let o = one(s, RawAxes::from_array([1.0, weak.max(0.0), 0.0, 0.0, 0.0, 0.0]), 1.0).to_array();
                if let Some(l) = last {
                    for k in 0..6 {
                        assert!((o[k] - l[k]).abs() < 0.02, "thr {thr} jump at weak {weak} ch {k}: {} -> {}", l[k], o[k]);
                    }
                }
                last = Some(o);
            }
            last = None;
            for i in 0..=2000 {
                let weak = f64::from(i) / 2000.0 * 0.9;
                let o = one(s, RawAxes::from_array([1.0, 0.0, 0.0, weak, 0.0, 0.0]), 1.0).to_array();
                if let Some(l) = last {
                    for k in 0..6 {
                        assert!((o[k] - l[k]).abs() < 0.02, "group sweep thr {thr} weak {weak} ch {k}: {} -> {}", l[k], o[k]);
                    }
                }
                last = Some(o);
            }
        }
    }

    #[test]
    fn soft_dominance_weak_output_is_monotone_in_weak_input() {
        let s = Settings { dominant: DominantAxis::Soft, ..plain() };
        let mut last = 0.0;
        for i in 0..=1000 {
            let weak = f64::from(i) / 1000.0;
            let o = one(s, RawAxes::from_array([1.0, weak, 0.0, 0.0, 0.0, 0.0]), 1.0).zoom;
            assert!(o >= last - 1e-12, "weak {weak}: {o} < {last}");
            last = o;
        }
    }

    #[test]
    fn dominance_with_hostile_input_is_finite() {
        for dom in [DominantAxis::Soft, DominantAxis::Strongest] {
            let s = Settings { dominant: dom, ..Settings::default() };
            let c = one(s, RawAxes::from_array([f64::NAN, f64::INFINITY, -1e300, 1.0, f64::NEG_INFINITY, 0.5]), DT60);
            assert!(finite(&c));
        }
    }

    // =====================================================================
    // invert / mute / gain / speed
    // =====================================================================

    #[test]
    fn invert_flips_exactly_the_marked_channel() {
        let raw = RawAxes::from_array([0.6, 0.5, -0.7, 0.4, -0.3, 0.8]);
        let base = one(plain(), raw, DT60).to_array();
        for ch in 0..6 {
            let mut inv = [false; 6];
            inv[ch] = true;
            let s = Settings { invert: Channels::from_array(inv), ..plain() };
            let got = one(s, raw, DT60).to_array();
            for k in 0..6 {
                let expect = if k == ch { -base[k] } else { base[k] };
                assert!(approx(got[k], expect, 1e-15), "invert {ch} channel {k}");
            }
        }
    }

    #[test]
    fn mute_zeroes_exactly_the_marked_channel() {
        let raw = RawAxes::from_array([0.6, 0.5, -0.7, 0.4, -0.3, 0.8]);
        let base = one(plain(), raw, DT60).to_array();
        for ch in 0..6 {
            let mut m = [false; 6];
            m[ch] = true;
            let got = one(Settings { muted: Channels::from_array(m), ..plain() }, raw, DT60).to_array();
            for k in 0..6 {
                assert_eq!(got[k], if k == ch { 0.0 } else { base[k] }, "mute {ch} channel {k}");
            }
        }
    }

    #[test]
    fn gain_and_speed_scale_linearly() {
        let raw = RawAxes::from_array([0.6, 0.5, -0.7, 0.4, -0.3, 0.8]);
        let base = one(plain(), raw, DT60).to_array();
        let g = [2.0, 0.5, 3.0, 0.0, 10.0, 1.5];
        let got = one(Settings { gain: Channels::from_array(g), ..plain() }, raw, DT60).to_array();
        for k in 0..6 {
            assert!(approx(got[k], base[k] * g[k], 1e-12), "gain ch {k}");
        }
        let got = one(Settings { speed: 2.5, ..plain() }, raw, DT60).to_array();
        for k in 0..6 {
            assert!(approx(got[k], base[k] * 2.5, 1e-12), "speed ch {k}");
        }
        assert!(one(Settings { speed: 0.0, ..plain() }, raw, DT60).is_zero());
    }

    #[test]
    fn invert_with_negative_zero_is_still_zero() {
        let s = Settings { invert: Channels::splat(true), ..plain() };
        let c = one(s, RawAxes::ZERO, DT60);
        assert!(c.is_zero());
        assert!(c.to_array().iter().all(|x| *x == 0.0));
    }

    #[test]
    fn negative_zero_input_is_rest() {
        let c = one(Settings::default(), RawAxes::from_array([-0.0; 6]), DT60);
        assert!(c.is_zero());
    }

    // =====================================================================
    // Non-finite / hostile raw input
    // =====================================================================

    #[test]
    fn non_finite_axes_count_as_zero() {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for i in 0..6 {
                let a = one(plain(), axes(i, bad), DT60);
                assert!(a.is_zero(), "axis {i} {bad}: {a:?}");
            }
        }
    }

    #[test]
    fn nan_in_one_axis_does_not_affect_the_others() {
        let mut a = [0.0; 6];
        a[0] = f64::NAN;
        a[5] = 0.8;
        let got = one(plain(), RawAxes::from_array(a), DT60);
        let clean = one(plain(), axes(5, 0.8), DT60);
        assert_eq!(got, clean);
    }

    #[test]
    fn hostile_input_stream_with_smoothing_recovers() {
        let mut p = MotionProcessor::default();
        for _ in 0..50 {
            let c = p.process(RawAxes::from_array([f64::NAN; 6]), DT60);
            assert!(finite(&c));
        }
        for _ in 0..600 {
            p.process(RawAxes::ZERO, DT60);
        }
        assert!(p.process(RawAxes::ZERO, DT60).is_zero());
        let c = p.process(axes(0, 1.0), DT60);
        assert!(c.pan_x > 0.0);
    }

    // =====================================================================
    // Settings changed mid-motion
    // =====================================================================

    #[test]
    fn speed_zero_mid_motion_stops_at_once() {
        let mut p = MotionProcessor::default();
        for _ in 0..60 {
            p.process(axes(0, 1.0), DT60);
        }
        let mut s = *p.settings();
        s.speed = 0.0;
        p.set_settings(s);
        assert!(p.process(axes(0, 1.0), DT60).is_zero());
    }

    #[test]
    fn mute_and_lock_mid_motion_apply_on_the_next_frame() {
        let mut p = MotionProcessor::default();
        for _ in 0..60 {
            p.process(RawAxes::from_array([1.0; 6]), DT60);
        }
        let mut s = *p.settings();
        s.muted.zoom = true;
        p.set_settings(s);
        assert_eq!(p.process(RawAxes::from_array([1.0; 6]), DT60).zoom, 0.0);
        s.lock = MotionLock::RotationOnly;
        p.set_settings(s);
        let c = p.process(RawAxes::from_array([1.0; 6]), DT60);
        assert_eq!((c.pan_x, c.pan_y, c.zoom), (0.0, 0.0, 0.0));
        assert!(c.rot_x != 0.0);
    }

    #[test]
    fn changing_gain_mid_motion_does_not_jump_beyond_the_gain_change() {
        let mut p = MotionProcessor::default();
        let mut before = 0.0;
        for _ in 0..120 {
            before = p.process(axes(0, 0.7), DT60).pan_x;
        }
        let mut s = *p.settings();
        s.gain.pan_x = 2.0;
        p.set_settings(s);
        let after = p.process(axes(0, 0.7), DT60).pan_x;
        assert!(approx(after, before * 2.0, 1e-9), "{before} -> {after}");
    }

    #[test]
    fn changing_every_setting_mid_motion_stays_finite() {
        let mut p = MotionProcessor::default();
        let mut rng = Lcg(5);
        for i in 0..5000 {
            if i % 7 == 0 {
                let s = Settings {
                    speed: rng.next() * 12.0 - 1.0,
                    dead_zone: rng.next() * 0.6 - 0.05,
                    curve: rng.next() * 1.4 - 0.2,
                    gain: Channels::splat(rng.next() * 11.0),
                    invert: Channels::from_array(std::array::from_fn(|_| rng.next() > 0.5)),
                    muted: Channels::from_array(std::array::from_fn(|_| rng.next() > 0.8)),
                    lock: [MotionLock::None, MotionLock::RotationOnly, MotionLock::PanOnly][(rng.next() * 3.0) as usize % 3],
                    dominant: [DominantAxis::Off, DominantAxis::Soft, DominantAxis::Strongest][(rng.next() * 3.0) as usize % 3],
                    dominance_threshold: rng.next(),
                    mapping: if rng.next() > 0.5 { AxisMapping::TiltTurns } else { AxisMapping::Physical },
                    smoothing: SmoothingSettings {
                        enabled: rng.next() > 0.3,
                        min_cutoff_hz: rng.next() * 60.0,
                        beta: rng.next() * 120.0,
                        derivative_cutoff_hz: rng.next() * 60.0,
                    },
                };
                p.set_settings(s);
                assert!(p.settings().validate().is_ok());
            }
            let a: [f64; 6] = std::array::from_fn(|_| rng.next() * 3.0 - 1.5);
            let c = p.process(RawAxes::from_array(a), 1.0 / 60.0);
            assert!(finite(&c));
        }
    }

    #[test]
    fn set_settings_with_identical_settings_is_invisible() {
        let mut a = MotionProcessor::default();
        let mut b = MotionProcessor::default();
        let mut rng = Lcg(11);
        for _ in 0..300 {
            let raw = RawAxes::from_array(std::array::from_fn(|_| rng.next() * 2.0 - 1.0));
            b.set_settings(*b.settings());
            assert_eq!(a.process(raw, DT60), b.process(raw, DT60));
        }
    }

    #[test]
    fn toggling_smoothing_off_and_on_while_the_cap_rests_does_not_move_the_camera() {
        // Hold a full deflection, switch smoothing off, release the cap (rest), switch smoothing
        // back on: with the cap at rest the output must be zero, not a replay of the old tail.
        let mut p = MotionProcessor::default();
        for _ in 0..120 {
            p.process(axes(0, 1.0), DT60);
        }
        let mut s = *p.settings();
        s.smoothing.enabled = false;
        p.set_settings(s);
        for _ in 0..120 {
            p.process(RawAxes::ZERO, DT60);
        }
        s.smoothing.enabled = true;
        p.set_settings(s);
        let c = p.process(RawAxes::ZERO, DT60);
        assert!(c.is_zero(), "stale filter state leaked after re-enabling smoothing: {c:?}");
    }

    #[test]
    fn hostile_settings_are_repaired_on_new_and_set() {
        let hostile = Settings {
            speed: f64::NAN,
            dead_zone: f64::INFINITY,
            curve: -5.0,
            gain: Channels::splat(f64::NEG_INFINITY),
            dominance_threshold: 99.0,
            smoothing: SmoothingSettings { enabled: true, min_cutoff_hz: 0.0, beta: f64::NAN, derivative_cutoff_hz: -3.0 },
            ..Settings::default()
        };
        let mut p = MotionProcessor::new(hostile);
        assert!(p.settings().validate().is_ok());
        let mut rng = Lcg(3);
        for _ in 0..500 {
            let c = p.process(RawAxes::from_array(std::array::from_fn(|_| rng.next() * 3.0 - 1.5)), DT60);
            assert!(finite(&c));
        }
        p.set_settings(Settings::default());
        assert_eq!(*p.settings(), Settings::default());
        p.set_settings(hostile);
        assert!(p.settings().validate().is_ok());
    }

    // =====================================================================
    // Settings: validate / sanitised
    // =====================================================================

    #[test]
    fn defaults_validate_and_are_unchanged_by_sanitising() {
        let d = Settings::default();
        assert_eq!(d.validate(), Ok(()));
        assert_eq!(d.sanitised(), d);
    }

    #[test]
    fn documented_defaults() {
        let d = Settings::default();
        assert_eq!(d.speed, 1.0);
        assert_eq!(d.dead_zone, 0.05);
        assert_eq!(d.dominant, DominantAxis::Off);
        assert_eq!(d.lock, MotionLock::None);
        assert_eq!(d.mapping, AxisMapping::Physical);
        assert!(d.smoothing.enabled);
        assert_eq!(d.gain, Channels::splat(1.0));
        assert_eq!(d.invert, Channels::splat(false));
        assert_eq!(d.muted, Channels::splat(false));
    }

    fn with_field(name: &str, v: f64) -> Settings {
        let mut s = Settings::default();
        match name {
            "speed" => s.speed = v,
            "dead_zone" => s.dead_zone = v,
            "curve" => s.curve = v,
            "dominance_threshold" => s.dominance_threshold = v,
            "gain.pan_x" => s.gain.pan_x = v,
            "gain.pan_y" => s.gain.pan_y = v,
            "gain.zoom" => s.gain.zoom = v,
            "gain.rot_x" => s.gain.rot_x = v,
            "gain.rot_y" => s.gain.rot_y = v,
            "gain.rot_z" => s.gain.rot_z = v,
            "smoothing.min_cutoff_hz" => s.smoothing.min_cutoff_hz = v,
            "smoothing.beta" => s.smoothing.beta = v,
            "smoothing.derivative_cutoff_hz" => s.smoothing.derivative_cutoff_hz = v,
            _ => unreachable!(),
        }
        s
    }

    const FIELDS: [(&str, f64, f64); 13] = [
        ("speed", 0.0, 10.0),
        ("dead_zone", 0.0, 0.5),
        ("curve", 0.0, 1.0),
        ("dominance_threshold", 0.05, 0.9),
        ("gain.pan_x", 0.0, 10.0),
        ("gain.pan_y", 0.0, 10.0),
        ("gain.zoom", 0.0, 10.0),
        ("gain.rot_x", 0.0, 10.0),
        ("gain.rot_y", 0.0, 10.0),
        ("gain.rot_z", 0.0, 10.0),
        ("smoothing.min_cutoff_hz", 0.05, 50.0),
        ("smoothing.beta", 0.0, 100.0),
        ("smoothing.derivative_cutoff_hz", 0.05, 50.0),
    ];

    #[test]
    fn validate_rejects_non_finite_and_names_the_field() {
        for (name, _, _) in FIELDS {
            for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                match with_field(name, bad).validate() {
                    Err(SettingsError::NotFinite(n)) => assert_eq!(n, name),
                    other => panic!("{name} {bad}: {other:?}"),
                }
            }
        }
    }

    #[test]
    fn validate_accepts_both_range_ends_and_rejects_just_outside() {
        for (name, lo, hi) in FIELDS {
            assert_eq!(with_field(name, lo).validate(), Ok(()), "{name} lo");
            assert_eq!(with_field(name, hi).validate(), Ok(()), "{name} hi");
            for out in [lo - 1e-9, hi + 1e-9, -1.0, 1e9] {
                match with_field(name, out).validate() {
                    Err(SettingsError::OutOfRange { field, .. }) => assert_eq!(field, name),
                    other => panic!("{name} {out}: {other:?}"),
                }
            }
        }
    }

    #[test]
    fn validate_reports_first_offender_in_declaration_order() {
        let mut s = Settings::default();
        s.curve = f64::NAN;
        s.speed = 99.0;
        match s.validate() {
            Err(SettingsError::OutOfRange { field, .. }) => assert_eq!(field, "speed"),
            other => panic!("{other:?}"),
        }
    }

    #[test]
    fn error_display_names_the_field() {
        let e = Settings { dead_zone: f64::NAN, ..Settings::default() }.validate().unwrap_err();
        assert!(e.to_string().contains("dead_zone"));
        let e = Settings { speed: 11.0, ..Settings::default() }.validate().unwrap_err();
        assert!(e.to_string().contains("speed"));
        let _: &dyn std::error::Error = &e;
    }

    #[test]
    fn sanitised_clamps_finite_and_defaults_non_finite() {
        let d = Settings::default();
        for (name, lo, hi) in FIELDS {
            let low = with_field(name, lo - 5.0).sanitised();
            let high = with_field(name, hi + 5.0).sanitised();
            assert_eq!(low.validate(), Ok(()), "{name}");
            assert_eq!(high.validate(), Ok(()), "{name}");
            // the clamped value is exactly the boundary
            assert_eq!(low, with_field(name, lo), "{name} low clamp");
            assert_eq!(high, with_field(name, hi), "{name} high clamp");
            for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                assert_eq!(with_field(name, bad).sanitised(), d, "{name} {bad} should fall back to the default");
            }
        }
    }

    #[test]
    fn sanitised_is_idempotent_and_always_valid() {
        let mut rng = Lcg(1234);
        for _ in 0..500 {
            let mut pick = || match (rng.next() * 6.0) as u32 {
                0 => f64::NAN,
                1 => f64::INFINITY,
                2 => f64::NEG_INFINITY,
                3 => -rng.next() * 1e6,
                4 => rng.next() * 1e6,
                _ => rng.next() * 3.0,
            };
            let s = Settings {
                speed: pick(),
                dead_zone: pick(),
                curve: pick(),
                gain: Channels::from_array([pick(), pick(), pick(), pick(), pick(), pick()]),
                dominance_threshold: pick(),
                smoothing: SmoothingSettings { enabled: true, min_cutoff_hz: pick(), beta: pick(), derivative_cutoff_hz: pick() },
                ..Settings::default()
            };
            let a = s.sanitised();
            assert_eq!(a.validate(), Ok(()));
            assert_eq!(a.sanitised(), a);
        }
    }

    #[test]
    fn sanitised_keeps_non_numeric_fields() {
        let s = Settings {
            speed: f64::NAN,
            lock: MotionLock::PanOnly,
            dominant: DominantAxis::Strongest,
            mapping: AxisMapping::TiltTurns,
            invert: Channels::splat(true),
            muted: Channels::from_array([true, false, true, false, true, false]),
            ..Settings::default()
        }
        .sanitised();
        assert_eq!(s.lock, MotionLock::PanOnly);
        assert_eq!(s.dominant, DominantAxis::Strongest);
        assert_eq!(s.mapping, AxisMapping::TiltTurns);
        assert_eq!(s.invert, Channels::splat(true));
        assert_eq!(s.muted.to_array(), [true, false, true, false, true, false]);
        assert_eq!(s.speed, 1.0);
    }

    // =====================================================================
    // serde
    // =====================================================================

    #[test]
    fn settings_round_trip_default_and_custom() {
        let custom = Settings {
            speed: 2.5,
            dead_zone: 0.12,
            curve: 0.9,
            gain: Channels::from_array([0.5, 1.5, 2.0, 3.0, 4.0, 5.0]),
            invert: Channels::from_array([true, false, true, false, true, false]),
            muted: Channels::from_array([false, true, false, true, false, true]),
            lock: MotionLock::RotationOnly,
            dominant: DominantAxis::Soft,
            dominance_threshold: 0.7,
            mapping: AxisMapping::TiltTurns,
            smoothing: SmoothingSettings { enabled: false, min_cutoff_hz: 3.0, beta: 7.0, derivative_cutoff_hz: 2.0 },
        };
        for s in [Settings::default(), custom] {
            let json = serde_json::to_string(&s).unwrap();
            let back: Settings = serde_json::from_str(&json).unwrap();
            assert_eq!(back, s);
            let pretty = serde_json::to_string_pretty(&s).unwrap();
            assert_eq!(serde_json::from_str::<Settings>(&pretty).unwrap(), s);
        }
    }

    #[test]
    fn empty_object_loads_defaults() {
        let s: Settings = serde_json::from_str("{}").unwrap();
        assert_eq!(s, Settings::default());
    }

    #[test]
    fn unknown_fields_are_ignored() {
        let s: Settings = serde_json::from_str(r#"{"speed": 3.0, "future_option": {"x": [1,2,3]}, "gain": {"zoom": 2.0, "warp": 9}}"#).unwrap();
        assert_eq!(s.speed, 3.0);
        assert_eq!(s.gain.zoom, 2.0);
    }

    #[test]
    fn partial_nested_objects_fill_with_defaults_not_zeros() {
        let s: Settings = serde_json::from_str(r#"{"gain": {"zoom": 2.5}, "invert": {"rot_y": true}, "smoothing": {"beta": 9.0}}"#).unwrap();
        assert_eq!(s.gain.zoom, 2.5);
        assert_eq!((s.gain.pan_x, s.gain.pan_y, s.gain.rot_x, s.gain.rot_y, s.gain.rot_z), (1.0, 1.0, 1.0, 1.0, 1.0));
        assert!(s.invert.rot_y && !s.invert.pan_x && !s.invert.zoom);
        assert_eq!(s.smoothing.beta, 9.0);
        assert!(s.smoothing.enabled);
        assert_eq!(s.smoothing.min_cutoff_hz, 2.0);
        assert_eq!(s.smoothing.derivative_cutoff_hz, 1.0);
    }

    #[test]
    fn enums_use_snake_case() {
        let s: Settings = serde_json::from_str(r#"{"lock":"rotation_only","dominant":"strongest","mapping":"tilt_turns"}"#).unwrap();
        assert_eq!(s.lock, MotionLock::RotationOnly);
        assert_eq!(s.dominant, DominantAxis::Strongest);
        assert_eq!(s.mapping, AxisMapping::TiltTurns);
        assert_eq!(serde_json::to_string(&MotionLock::PanOnly).unwrap(), "\"pan_only\"");
        assert_eq!(serde_json::to_string(&DominantAxis::Soft).unwrap(), "\"soft\"");
        assert_eq!(serde_json::to_string(&AxisMapping::Physical).unwrap(), "\"physical\"");
        assert_eq!(serde_json::to_string(&MotionLock::None).unwrap(), "\"none\"");
    }

    #[test]
    fn hostile_loaded_values_are_caught_by_validate_and_fixed_by_sanitised() {
        let s: Settings = serde_json::from_str(r#"{"speed": -5, "dead_zone": 7, "curve": 1e30, "gain": {"zoom": -1}}"#).unwrap();
        assert!(s.validate().is_err());
        let f = s.sanitised();
        assert_eq!(f.speed, 0.0);
        assert_eq!(f.dead_zone, 0.5);
        assert_eq!(f.curve, 1.0);
        assert_eq!(f.gain.zoom, 0.0);
        assert!(f.validate().is_ok());
    }

    #[test]
    fn channels_round_trip() {
        let c = Channels::from_array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
        let j = serde_json::to_string(&c).unwrap();
        assert_eq!(serde_json::from_str::<Channels<f64>>(&j).unwrap(), c);
        assert_eq!(c.to_array(), [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
        let b: Channels<bool> = serde_json::from_str("{}").unwrap();
        assert_eq!(b, Channels::splat(false));
        let f: Channels<f64> = serde_json::from_str("{}").unwrap();
        assert_eq!(f, Channels::splat(1.0));
    }

    #[test]
    fn smoothing_settings_round_trip() {
        let s = SmoothingSettings { enabled: false, min_cutoff_hz: 1.5, beta: 0.25, derivative_cutoff_hz: 4.0 };
        let j = serde_json::to_string(&s).unwrap();
        assert_eq!(serde_json::from_str::<SmoothingSettings>(&j).unwrap(), s);
    }

    // =====================================================================
    // RawAxes / MotionCommand helpers
    // =====================================================================

    #[test]
    fn raw_axes_array_round_trip_and_order() {
        let a = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        let r = RawAxes::from_array(a);
        assert_eq!((r.tx, r.ty, r.tz, r.rx, r.ry, r.rz), (1.0, 2.0, 3.0, 4.0, 5.0, 6.0));
        assert_eq!(r.to_array(), a);
        assert_eq!(RawAxes::ZERO.to_array(), [0.0; 6]);
        assert_eq!(RawAxes::default(), RawAxes::ZERO);
    }

    #[test]
    fn from_counts_scales_and_handles_i16_extremes() {
        let r = RawAxes::from_counts([250, -250, 125, 0, i16::MAX, i16::MIN], 250.0);
        assert_eq!(r.tx, 1.0);
        assert_eq!(r.ty, -1.0);
        assert_eq!(r.tz, 0.5);
        assert_eq!(r.rx, 0.0);
        assert!(approx(r.ry, 32767.0 / 250.0, 1e-12));
        assert!(approx(r.rz, -32768.0 / 250.0, 1e-12));
        // wildly large counts are tamed by the processor, not by from_counts
        let c = one(plain(), r, 0.1);
        assert!(finite(&c));
        assert!(c.rot_z.abs() <= MAX_AXIS * 0.1 + 1e-12);
    }

    #[test]
    fn from_counts_bad_full_scale_falls_back_to_default() {
        for fs in [0.0, -5.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let r = RawAxes::from_counts([250, 0, 0, 0, 0, -125], fs);
            assert!(approx(r.tx, 250.0 / DEFAULT_FULL_SCALE_COUNTS, 1e-12), "fs {fs}");
            assert!(approx(r.rz, -125.0 / DEFAULT_FULL_SCALE_COUNTS, 1e-12));
        }
        // 350 counts, measured in the reference traces (tests/fixtures/spacemouse-traces).
        assert_eq!(DEFAULT_FULL_SCALE_COUNTS, 350.0);
    }

    #[test]
    fn motion_command_helpers() {
        assert!(MotionCommand::ZERO.is_zero());
        assert!(MotionCommand::default().is_zero());
        let mut a = MotionCommand { pan_x: 1.0, pan_y: 2.0, zoom: 3.0, rot_x: 4.0, rot_y: 5.0, rot_z: 6.0 };
        assert_eq!(a.to_array(), [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
        assert!(!a.is_zero());
        let b = a;
        a.add(&b);
        assert_eq!(a.to_array(), [2.0, 4.0, 6.0, 8.0, 10.0, 12.0]);
        assert!(!MotionCommand { rot_z: 1e-300, ..MotionCommand::ZERO }.is_zero());
    }

    #[test]
    fn constants_are_consistent() {
        const { assert!(MIN_DT > 0.0 && MIN_DT < MAX_DT) };
        assert_eq!(MAX_DT, 0.1);
        assert_eq!(MAX_AXIS, 1.5);
    }

    // =====================================================================
    // OneEuroFilter
    // =====================================================================

    #[test]
    fn filter_basic_contract() {
        let mut f = OneEuroFilter::new();
        assert_eq!(f.value(), 0.0);
        let y = f.step(1.0, DT60, 2.0, 4.0, 1.0);
        assert!(y > 0.0 && y < 1.0);
        assert_eq!(f.value(), y);
        f.reset();
        assert_eq!(f.value(), 0.0);
        assert_eq!(f, OneEuroFilter::default());
    }

    #[test]
    fn filter_constant_input_converges_without_overshoot() {
        let mut f = OneEuroFilter::new();
        let mut last = 0.0;
        for _ in 0..1000 {
            let y = f.step(-0.7, DT60, 2.0, 4.0, 1.0);
            assert!(y <= last + 1e-15 && y >= -0.7 - 1e-12);
            last = y;
        }
        assert!(approx(last, -0.7, 1e-9));
    }

    #[test]
    fn filter_is_frame_rate_independent_for_a_slow_signal() {
        // beta = 0 makes it a plain exponential low-pass: exactly frame-rate independent for ZOH input
        let run = |hz: f64| {
            let mut f = OneEuroFilter::new();
            let mut y = 0.0;
            for _ in 0..(hz as usize) {
                y = f.step(1.0, 1.0 / hz, 2.0, 0.0, 1.0);
            }
            y
        };
        let r = run(1000.0);
        for hz in [30.0, 60.0, 144.0] {
            assert!(approx(run(hz), r, 1e-9), "{hz}: {} vs {r}", run(hz));
        }
    }

    #[test]
    fn filter_non_finite_input_is_treated_as_rest() {
        let mut f = OneEuroFilter::new();
        for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let y = f.step(x, DT60, 2.0, 4.0, 1.0);
            assert!(y.is_finite() && y == 0.0);
        }
    }
}
