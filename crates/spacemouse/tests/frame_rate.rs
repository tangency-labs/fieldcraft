//! Frame-rate independence: the same continuous input trace, sampled at 30, 60 and 144 Hz and with
//! jittered frame times, integrates to the same camera motion within 1 % (the pass mark of this crate).

use fieldcraft_spacemouse::{DominantAxis, MotionCommand, MotionProcessor, RawAxes, Settings};

/// Smoothstep ramp 0 -> 1 between t0 and t1.
fn ramp(t: f64, t0: f64, t1: f64) -> f64 {
    let u = ((t - t0) / (t1 - t0)).clamp(0.0, 1.0);
    u * u * (3.0 - 2.0 * u)
}

/// A pan right with a push forward, then a twist, each ramping up, holding and releasing; a
/// small simultaneous tilt. Back at rest long before the trace ends.
fn trace(t: f64) -> RawAxes {
    let env = |a: f64, b: f64, c: f64, d: f64| ramp(t, a, b) - ramp(t, c, d);
    RawAxes::from_array([
        0.85 * env(0.10, 0.45, 1.20, 1.55),
        -0.60 * env(0.30, 0.60, 1.40, 1.70),
        0.0,
        -0.40 * env(0.50, 0.80, 1.00, 1.30),
        0.0,
        1.10 * env(0.80, 1.10, 1.90, 2.20),
    ])
}

/// Deterministic jitter in [-1, 1].
fn jitter(state: &mut u64) -> f64 {
    *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*state >> 33) as f64) / f64::from(1u32 << 30) - 1.0
}

const DURATION: f64 = 6.0;

fn integrate(settings: Settings, fps: f64, jitter_frac: f64) -> MotionCommand {
    let mut p = MotionProcessor::new(settings);
    let mut total = MotionCommand::ZERO;
    let mut t = 0.0;
    let mut seed = 99_u64;
    while t < DURATION {
        let dt = (1.0 / fps) * (1.0 + jitter_frac * jitter(&mut seed));
        t += dt;
        total.add(&p.process(trace(t), dt));
    }
    total
}

fn max_relative_difference(a: &MotionCommand, b: &MotionCommand) -> f64 {
    let (a, b) = (a.to_array(), b.to_array());
    // A non-finite command is a failure, never a small difference (NaN compares as nothing).
    if !a.iter().chain(b.iter()).all(|x| x.is_finite()) {
        return f64::INFINITY;
    }
    let scale = a.iter().chain(b.iter()).fold(0.0_f64, |m, x| m.max(x.abs()));
    a.iter().zip(b).map(|(x, y)| (x - y).abs() / scale).fold(0.0, f64::max)
}

fn check(settings: Settings, label: &str) {
    let reference = integrate(settings, 1000.0, 0.0);
    assert!(reference.to_array().iter().any(|v| v.abs() > 0.05), "trace must move the camera");
    let runs = [
        ("30 Hz", integrate(settings, 30.0, 0.0)),
        ("60 Hz", integrate(settings, 60.0, 0.0)),
        ("144 Hz", integrate(settings, 144.0, 0.0)),
        ("60 Hz +-30% jitter", integrate(settings, 60.0, 0.3)),
        ("144 Hz +-30% jitter", integrate(settings, 144.0, 0.3)),
    ];
    for (name, r) in &runs {
        let d = max_relative_difference(r, &reference);
        eprintln!("frame-rate independence [{label}] {name}: max channel difference vs 1 kHz = {:.4} %", d * 100.0);
        assert!(d < 0.01, "{label} {name}: {:.3} %", d * 100.0);
    }
    for i in 0..runs.len() {
        for j in i + 1..runs.len() {
            let d = max_relative_difference(&runs[i].1, &runs[j].1);
            assert!(d < 0.01, "{label} {} vs {}: {:.3} %", runs[i].0, runs[j].0, d * 100.0);
        }
    }
}

#[test]
fn default_settings_are_frame_rate_independent() {
    check(Settings::default(), "default");
}

#[test]
fn soft_dominance_and_linear_curve_are_frame_rate_independent() {
    check(Settings { dominant: DominantAxis::Soft, curve: 0.0, ..Settings::default() }, "soft-linear");
}

#[test]
fn smoothing_off_is_frame_rate_independent() {
    let mut s = Settings::default();
    s.smoothing.enabled = false;
    check(s, "no smoothing");
}

#[test]
fn rest_after_the_trace_is_exactly_zero_at_every_rate() {
    for fps in [30.0, 60.0, 144.0] {
        let mut p = MotionProcessor::default();
        let mut t = 0.0;
        while t < DURATION {
            t += 1.0 / fps;
            let c = p.process(trace(t), 1.0 / fps);
            // Every frame of the rest window, not their sum (opposite motions could cancel).
            if t > 4.5 {
                assert!(c.is_zero(), "{fps} Hz at {t:.3} s: {c:?}");
            }
        }
    }
}
