//! SpaceMouse replay smoothness harness.
//!
//! Replays recorded device traces (`tests/fixtures/spacemouse-traces/*.json`, 17 takes recorded on a SpaceMouse Wireless)
//! and synthetic ones generated here through the real chain with **no device attached**:
//!
//! ```text
//! report samples -> sample-and-hold at the frame times (what Nav does once per frame)
//!   -> spacemouse-hid normalisation (DEFAULT_FULL_SCALE, REST_TIMEOUT staleness)
//!   -> fieldcraft-spacemouse MotionProcessor (default settings)
//!   -> ui-egui spacemouse::apply on a Camera
//! ```
//!
//! at 30, 60 and 144 Hz, each also with frame times jittered by +-30 %. Everything is measured
//! in **screen space**: the pixels of three model points (the pivot and two points near it) of an
//! 800 x 600 viewport, the way the camera tests in `ui-egui/src/spacemouse.rs` measure.
//!
//! # Metrics (per trace and frame rate)
//!
//! | key | meaning |
//! |---|---|
//! | `jitter_cv` | coefficient of variation (std / mean) of the screen speed during the steady part of the take (longest run of reports at least half of the peak, first 0.3 s skipped) |
//! | `jitter_gain` | `jitter_cv` of the real pipeline divided by that of the same pipeline with smoothing switched off: below 1 means the filter calms the hand, above 1 means it adds jitter |
//! | `latency_ms` | extra delay the smoothing adds: the time the screen speed reaches 90 % of the steady speed, minus the time the unsmoothed pipeline reaches it |
//! | `rest_ms` | time from the last report above the dead zone to the first frame after which the processor output is exactly zero for good |
//! | `tail_frac` | share of all the motion (screen path length) that happens after that release: the coast |
//! | `reversals_tail` | sign changes of the screen velocity during the coast (it must decay, never come back); `reversals_all` on synthetic takes whose input never changes sign |
//! | `accel_rel` | largest frame-to-frame change of screen speed, per second, relative to the peak speed (jerk) |
//! | `drift_px` | screen travel after last report + [`REST_TIMEOUT`] + [`REST_LIMIT`]: must be exactly 0 |
//! | `fps_err` / `fps_err_ortho` | screen distance between the final pose and that of the 144 Hz run without jitter, relative to the motion (path length, at least 10 % of the view height); perspective / orthographic |
//! | `pivot_err_px` | (pure rotation take only) largest screen movement of the pivot |
//!
//! # Pass marks
//!
//! Two kinds, both checked by [`replay_smoothness_meets_the_pass_marks`]:
//!
//! 1. **Absolute marks** written below (consts) for what must hold on any input: drift exactly 0,
//!    rest within [`REST_LIMIT`], no sign reversal in the coast, frame-rate error under
//!    [`FPS_ERR_SYNTHETIC`] on the synthetic takes, pivot error under [`PIVOT_ERR_PX`]. The frame
//!    cost (99.9th percentile and slowest frame) is printed against [`FRAME_BUDGET`] and
//!    [`FRAME_WORST`] but not enforced: it is a wall clock.
//! 2. **Frozen values** in `tests/fixtures/spacemouse-traces/smoothness.json`: every metric of
//!    every take and frame rate with the value measured at the time and the limit a later run must
//!    stay under (1.5 x the value plus a small absolute floor, see [`limit_for`]). A change in
//!    the motion code that makes the camera jerkier, laggier, overshoot more or depend more on the
//!    frame rate fails here.
//!
//! # Re-blessing
//!
//! When the motion code is changed on purpose (new smoothing, new response curve, new
//! defaults), look at the printed table (`cargo test -p fieldcraft-ui-egui --test spacemouse_replay
//! -- --nocapture`), decide the change is wanted, then rewrite the fixture:
//!
//! ```text
//! FIELDCRAFT_BLESS=1 cargo test -p fieldcraft-ui-egui --test spacemouse_replay
//! ```
//!
//! and review the diff of `smoothness.json` like any other change. The absolute marks are not
//! blessed; they are changed in this file, with a reason.
//!
//! Nav's per-frame logic (`Nav::step`, private) is mirrored in [`Frame::step`]; keep the two in
//! step when one changes.
#![cfg(not(target_arch = "wasm32"))]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use fieldcraft_render::{Camera, Vec3};
use fieldcraft_spacemouse::{Channels, DEFAULT_FULL_SCALE_COUNTS, MAX_DT, MIN_DT, MotionCommand, MotionProcessor, RawAxes, Settings};
use fieldcraft_spacemouse_hid::report::DEFAULT_FULL_SCALE;
use fieldcraft_spacemouse_hid::{MotionSample, REST_TIMEOUT};
use fieldcraft_ui_egui::spacemouse::apply;

const W: f64 = 800.0;
const H: f64 = 600.0;
const RADIUS: f64 = 10.0;

/// The model point the camera turns and zooms about: off the target, so its depth is not the
/// camera distance (as in the frame-rate tests of `ui-egui/src/spacemouse.rs`).
const PIVOT: Vec3 = Vec3::new(1.0, 2.0, 0.5);

/// Seconds of silence after the last report, so every smoothing tail has long finished.
const SILENCE: f64 = 5.0;

/// Absolute mark: the camera is exactly at rest this long after the last report plus
/// [`REST_TIMEOUT`] (the smoothing tail), seconds.
const REST_LIMIT: f64 = 1.0;

/// Absolute mark: frame-rate error (final pose, 30/60/144 Hz and jittered, against the 144 Hz run),
/// relative to the motion, on the synthetic takes: under 1 %, the frame-rate pass mark of the motion crate.
const FPS_ERR_SYNTHETIC: f64 = 0.01;

/// Absolute mark: the pivot's screen movement during a pure rotation, pixels.
const PIVOT_ERR_PX: f64 = 1e-6;

/// References for the per-frame cost of the pipeline (processor + camera + the three
/// projections), seconds, printed beside the measured 99.9th percentile and slowest frame:
/// 0.5 ms (about a fourteenth of a 144 Hz frame of 6.9 ms; measured well under a hundredth of a
/// millisecond) and 25 ms. They are wall clocks on a shared machine, where a scheduler pause can
/// make any frame slow (136 ms was seen on CI), so they are a diagnostic for a person reading the
/// table, never a pass mark: a check that can flake on CI checks nothing.
const FRAME_BUDGET: f64 = 0.0005;
const FRAME_WORST: f64 = 0.025;

/// The dead zone the "last report above it" tests use (the processor default, 0.05 of full scale).
const DEAD_ZONE: f64 = 0.05;

/// Frame rates replayed, with the jitter fraction.
const CONFIGS: [(f64, f64); 6] = [(30.0, 0.0), (60.0, 0.0), (144.0, 0.0), (30.0, 0.3), (60.0, 0.3), (144.0, 0.3)];

/// The run every other is compared with.
const REFERENCE: (f64, f64) = (144.0, 0.0);

// --------------------------------------------------------------------------------- the traces

/// One take: reports in time order (seconds since the start, raw counts).
struct Trace {
    name: String,
    reports: Vec<(f64, [i16; 6])>,
    /// Seconds to replay at least (a rest take has no reports).
    min_seconds: f64,
    synthetic: bool,
    /// The input never changes sign on any axis: the output must not either.
    monotone: bool,
    /// A pure rotation about the pivot: the pivot must not move on screen.
    pure_rotation: bool,
}

impl Trace {
    fn last_report(&self) -> f64 {
        self.reports.last().map_or(0.0, |r| r.0)
    }

    /// Largest axis of a report as a fraction of full scale.
    fn magnitude(axes: &[i16; 6]) -> f64 {
        axes.iter().map(|a| f64::from(a.unsigned_abs())).fold(0.0, f64::max) / DEFAULT_FULL_SCALE
    }

    fn peak(&self) -> f64 {
        self.reports.iter().map(|r| Self::magnitude(&r.1)).fold(0.0, f64::max)
    }

    /// The last report above the dead zone: the hand let go there.
    fn release(&self) -> Option<f64> {
        self.reports.iter().rev().find(|r| Self::magnitude(&r.1) >= DEAD_ZONE).map(|r| r.0)
    }

    /// The first report that is clearly a push (a tenth of the peak, and past the dead zone).
    fn onset(&self) -> Option<f64> {
        let floor = (0.1 * self.peak()).max(DEAD_ZONE);
        self.reports.iter().find(|r| Self::magnitude(&r.1) >= floor).map(|r| r.0)
    }

    /// The steady part: the longest run of reports (no gap of [`REST_TIMEOUT`]) at least half of
    /// the peak, from 0.3 s after it starts (the smoothing settles) to its end; `None` when that is
    /// shorter than 0.3 s.
    fn steady(&self) -> Option<(f64, f64)> {
        let floor = 0.5 * self.peak();
        if floor < DEAD_ZONE {
            return None;
        }
        let gap = REST_TIMEOUT.as_secs_f64();
        let mut best: Option<(f64, f64)> = None;
        let mut run: Option<(f64, f64)> = None;
        for &(t, axes) in &self.reports {
            let strong = Self::magnitude(&axes) >= floor;
            run = match (run, strong) {
                (Some((s, e)), true) if t - e <= gap => Some((s, t)),
                (_, true) => Some((t, t)),
                (_, false) => None,
            };
            if let Some((s, e)) = run
                && best.is_none_or(|(bs, be)| e - s > be - bs)
            {
                best = Some((s, e));
            }
        }
        best.map(|(s, e)| (s + 0.3, e)).filter(|(s, e)| e - s >= 0.3)
    }
}

fn trace_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/spacemouse-traces")
}

/// The recorded takes, sorted by name.
fn recorded_traces() -> Vec<Trace> {
    let mut paths: Vec<PathBuf> = std::fs::read_dir(trace_dir())
        .expect("trace folder")
        .map(|e| e.expect("entry").path())
        .filter(|p| p.extension().is_some_and(|e| e == "json") && p.file_name().is_some_and(|n| n != "smoothness.json"))
        .collect();
    paths.sort();
    paths
        .iter()
        .map(|p| {
            let v: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(p).expect("read trace")).expect("trace JSON");
            assert_eq!(v["format_version"], 1, "{}", p.display());
            // Motion rows only: the recorder writes a button edge as a row without `seq`, with
            // the last axes copied in. Fed as motion it would refresh the stale-report watchdog
            // that live input never refreshes (no motion report arrived), so it is left out. Every
            // motion row of every committed take carries `seq`.
            let reports = v["samples"]
                .as_array()
                .expect("samples")
                .iter()
                .filter(|s| s.get("seq").is_some())
                .map(|s| {
                    let mut axes = [0_i16; 6];
                    for (a, j) in axes.iter_mut().zip(s["axes"].as_array().expect("axes")) {
                        *a = i16::try_from(j.as_i64().expect("count")).expect("i16 count");
                    }
                    (s["t_ms"].as_f64().expect("t_ms") / 1000.0, axes)
                })
                .collect();
            Trace {
                name: v["take"].as_str().expect("take").to_owned(),
                reports,
                min_seconds: 0.0,
                synthetic: false,
                monotone: false,
                pure_rotation: false,
            }
        })
        .collect()
}

/// Report period of the synthetic takes: the Universal Receiver's ~83 Hz.
const REPORT_PERIOD: f64 = 0.012;

/// A synthetic take: `f(t)` is the six axes as fractions of full scale; reports every
/// [`REPORT_PERIOD`] while any axis rounds to a non-zero count, then one all-zero report (the
/// device sends the release) and silence.
fn synth(name: &str, seconds: f64, monotone: bool, pure_rotation: bool, f: impl Fn(f64) -> [f64; 6]) -> Trace {
    let mut reports: Vec<(f64, [i16; 6])> = Vec::new();
    let mut k = 0_u32;
    loop {
        let t = f64::from(k) * REPORT_PERIOD;
        if t > seconds {
            break;
        }
        let axes = f(t).map(|v| (v * DEFAULT_FULL_SCALE).round() as i16);
        // Reports while pushed, then the one zero report of the release.
        if axes != [0; 6] || reports.last().is_some_and(|r| r.1 != [0; 6]) {
            reports.push((t, axes));
        }
        k += 1;
    }
    Trace { name: format!("syn-{name}"), reports, min_seconds: 0.0, synthetic: true, monotone, pure_rotation }
}

/// Smooth-ish ramp up, hold, ramp down of `level` on one axis between the times.
fn envelope(t: f64, start: f64, up: f64, hold_until: f64, down: f64, level: f64) -> f64 {
    if t < start || t > hold_until + down {
        0.0
    } else if t < start + up {
        level * (t - start) / up
    } else if t <= hold_until {
        level
    } else {
        level * (1.0 - (t - hold_until) / down)
    }
}

/// Deterministic noise in [-1, 1].
fn noise(k: u64) -> f64 {
    let x = k.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    let x = (x ^ (x >> 29)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    (x >> 33) as f64 / f64::from(1u32 << 30) - 1.0
}

fn synthetic_traces() -> Vec<Trace> {
    let mut out = Vec::new();
    // A hard step to 0.8 and back: the cleanest latency and release.
    //
    // The holds are 4 s and more on purpose: a sample-and-hold camera sees each edge up to one
    // frame late (33 ms at 30 Hz), so two runs at different rates differ by up to a frame of
    // motion however good the code is; that is under 1 % only when the push lasts 3.5 s or more.
    out.push(synth("step-tx", 5.5, true, false, |t| [if (0.5..5.0).contains(&t) { 0.8 } else { 0.0 }, 0., 0., 0., 0., 0.]));
    // Ramp, hold, release (lift: a vertical pan): the jerk and coast take.
    out.push(synth("ramp-tz", 5.5, true, false, |t| [0., 0., envelope(t, 0.5, 0.6, 4.5, 0.4, 0.7), 0., 0., 0.]));
    // A held push with a steady hand's tremor (+-4 counts) on every axis.
    out.push(synth("hold-noisy-tx", 5.5, false, false, |t| {
        let k = (t / REPORT_PERIOD).round() as u64;
        let n = |i: u64| noise(k * 8 + i) * 4.0 / DEFAULT_FULL_SCALE;
        let base = envelope(t, 0.5, 0.3, 4.5, 0.2, 0.6);
        [base + n(0), n(1), n(2), n(3), n(4), n(5)]
    }));
    // Pure rotation about the pivot: yaw with a little pitch (the pitch stays clear of the poles).
    out.push(synth("rot-yaw-pitch", 5.0, true, true, |t| {
        [0., 0., 0., envelope(t, 0.5, 0.4, 4.0, 0.3, 0.05), envelope(t, 0.5, 0.4, 4.0, 0.3, 0.7), 0.]
    }));
    // Push forward gently, held, then released: zoom in (distance 20 shrinks about 3x, not to the clamp).
    out.push(synth("zoom-ty", 5.5, true, false, |t| [0., envelope(t, 0.5, 0.4, 4.5, 0.3, -0.3), 0., 0., 0., 0.]));
    // Everything at once.
    out.push(synth("combined", 5.5, true, false, |t| {
        let e = envelope(t, 0.5, 0.5, 4.5, 0.4, 0.8);
        [0.5 * e, -0.6 * e, -0.4 * e, 0.3 * e, 0.0, -0.5 * e]
    }));
    // A cap that is untouched but noisy (+-6 counts, under the dead zone) for a minute.
    let mut rest = synth("rest-noise", 60.0, false, false, |t| {
        let k = (t / REPORT_PERIOD).round() as u64;
        std::array::from_fn(|i| noise(k * 8 + i as u64) * 6.0 / DEFAULT_FULL_SCALE)
    });
    rest.min_seconds = 60.0;
    out.push(rest);
    // No reports at all for a minute.
    out.push(Trace { name: "syn-rest-silent".into(), reports: Vec::new(), min_seconds: 60.0, synthetic: true, monotone: true, pure_rotation: false });
    out
}

// ---------------------------------------------------------------------------------- the replay

/// Frame times (seconds since the start) at `hz` with each period scaled by up to +-`jitter` (a
/// fraction), the last one past `seconds`. The same generator as the frame-rate tests of `ui-egui/src/spacemouse.rs`.
fn frame_times(seconds: f64, hz: f64, jitter: f64) -> Vec<f64> {
    let (mut t, mut seed, mut out) = (0.0, 7_u64, Vec::new());
    while t < seconds {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        let u = (seed >> 33) as f64 / f64::from(1u32 << 31) * 2.0 - 1.0;
        t += (1.0 + u * jitter) / hz;
        out.push(t);
    }
    out
}

/// What `Nav::step` does each frame, without the window and the device (focus is always on).
struct Frame {
    processor: MotionProcessor,
    last: Option<MotionSample>,
    last_frame: Option<Instant>,
    resting: bool,
}

impl Frame {
    fn new(settings: Settings) -> Self {
        // As `Nav`'s turntable processor: the camera has no roll, so the roll channel is out of
        // the processor (and of the dominant-axis choice).
        let mut processor = MotionProcessor::new(settings);
        processor.set_unsupported_channels(Channels { rot_z: true, ..Channels::splat(false) });
        Frame { processor, last: None, last_frame: None, resting: true }
    }

    /// One frame at `now` with the report that arrived since the previous frame, if any.
    fn step(&mut self, sample: Option<MotionSample>, now: Instant) -> Option<MotionCommand> {
        if sample.is_some() {
            self.last = sample;
        }
        let since = match (self.resting, self.last.map(|s| s.at), self.last_frame) {
            (true, Some(report), Some(frame)) => Some(report.max(frame)),
            (true, report, frame) => report.or(frame),
            (false, _, frame) => frame,
        };
        let dt = since.map_or(0.0, |t| now.saturating_duration_since(t).as_secs_f64()).min(MAX_DT);
        if dt < MIN_DT {
            return None;
        }
        self.last_frame = Some(now);
        let raw = self.last.map_or(RawAxes::ZERO, |s| RawAxes::from_array(s.normalised_at(now, DEFAULT_FULL_SCALE_COUNTS)));
        let m = self.processor.process(raw, dt);
        self.resting = m.is_zero();
        if self.resting { None } else { Some(m) }
    }
}

/// The model points whose pixels are tracked.
fn tracked() -> [Vec3; 3] {
    [PIVOT, PIVOT + Vec3::new(0.5, -0.5, 0.3), PIVOT + Vec3::new(-0.4, 0.2, -0.6)]
}

fn pixels(c: &Camera) -> [[f64; 2]; 3] {
    tracked().map(|p| c.to_screen(p, W, H, RADIUS).map_or([f64::NAN; 2], |(x, y, _)| [x, y]))
}

/// One replay of a trace.
struct Run {
    /// Frame times, seconds.
    t: Vec<f64>,
    /// Screen speed per frame (mean over the tracked points), pixels per second; NaN when a point
    /// is not on the projection.
    speed: Vec<f64>,
    /// Screen velocity per frame, x and y of each tracked point, pixels per second.
    vel: Vec<[f64; 6]>,
    /// The processor output was exactly zero (the camera was not touched).
    still: Vec<bool>,
    /// Seconds per frame of the pipeline.
    cost: Vec<f64>,
    start: Camera,
    end: Camera,
    /// Largest screen distance of the pivot from where it started.
    pivot_err: f64,
    /// Whether the pivot could not be projected on some frame (its error is then unknown, which
    /// fails a pure rotation rather than reading as 0).
    pivot_lost: bool,
}

fn replay(trace: &Trace, settings: &Settings, hz: f64, jitter: f64, fov: f64) -> Run {
    let seconds = trace.min_seconds.max(trace.last_report() + REST_TIMEOUT.as_secs_f64() + SILENCE);
    let base = Instant::now();
    let at = |t: f64| base + Duration::from_secs_f64(t);
    let start = Camera { distance: 20.0, fov, ..Camera::default() };
    let mut cam = start;
    let mut frame = Frame::new(*settings);
    let (mut next, mut sequence) = (0_usize, 0_u64);
    let times = frame_times(seconds, hz, jitter);
    let first = pixels(&start);
    let mut prev = first;
    let mut prev_t = 0.0;
    let mut run = Run {
        t: times.clone(),
        speed: Vec::new(),
        vel: Vec::new(),
        still: Vec::new(),
        cost: Vec::new(),
        start,
        end: start,
        pivot_err: 0.0,
        pivot_lost: false,
    };
    for &t in &times {
        // Sample and hold: the newest report that arrived by this frame (Nav::poll keeps the
        // newest sample; the device layer stamps it with its arrival time).
        let mut sample = None;
        while next < trace.reports.len() && trace.reports[next].0 <= t {
            let (rt, axes) = trace.reports[next];
            sequence += 1;
            sample = Some(MotionSample { axes, buttons: 0, at: at(rt), sequence });
            next += 1;
        }
        let began = Instant::now();
        let m = frame.step(sample, at(t));
        if let Some(m) = &m {
            cam = apply(&cam, m, Some(PIVOT));
        }
        let now = pixels(&cam);
        run.cost.push(began.elapsed().as_secs_f64());
        let dt = t - prev_t;
        let mut v = [0.0; 6];
        let mut speed = 0.0;
        for i in 0..3 {
            let (dx, dy) = ((now[i][0] - prev[i][0]) / dt, (now[i][1] - prev[i][1]) / dt);
            v[2 * i] = dx;
            v[2 * i + 1] = dy;
            speed += dx.hypot(dy) / 3.0;
        }
        run.speed.push(speed);
        run.vel.push(v);
        run.still.push(m.is_none());
        let moved = (now[0][0] - first[0][0]).hypot(now[0][1] - first[0][1]);
        if moved.is_nan() {
            run.pivot_lost = true;
        } else {
            run.pivot_err = run.pivot_err.max(moved);
        }
        prev = now;
        prev_t = t;
    }
    run.end = cam;
    run
}

// ------------------------------------------------------------------------------------ metrics

fn finite(x: f64) -> Option<f64> {
    x.is_finite().then_some(x)
}

/// Total screen path, pixels, of the frames selected by `keep` (non-finite speeds count as 0).
fn path(run: &Run, keep: impl Fn(f64) -> bool) -> f64 {
    let mut prev = 0.0;
    let mut total = 0.0;
    for (&t, &s) in run.t.iter().zip(&run.speed) {
        if keep(t) {
            total += finite(s).unwrap_or(0.0) * (t - prev);
        }
        prev = t;
    }
    total
}

fn mean_std(xs: &[f64]) -> Option<(f64, f64)> {
    let xs: Vec<f64> = xs.iter().copied().filter(|x| x.is_finite()).collect();
    if xs.len() < 3 {
        return None;
    }
    let mean = xs.iter().sum::<f64>() / xs.len() as f64;
    Some((mean, (xs.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / xs.len() as f64).sqrt()))
}

fn median(mut xs: Vec<f64>) -> Option<f64> {
    xs.retain(|x| x.is_finite());
    xs.sort_by(f64::total_cmp);
    xs.get(xs.len() / 2).copied()
}

/// Coefficient of variation of the screen speed over the frames within `window`.
fn cv(run: &Run, window: (f64, f64)) -> Option<f64> {
    let xs: Vec<f64> = run.t.iter().zip(&run.speed).filter(|(t, _)| **t >= window.0 && **t <= window.1).map(|(_, s)| *s).collect();
    let (mean, std) = mean_std(&xs)?;
    (mean > 1e-9).then(|| std / mean)
}

/// First frame time at or after `from` where the speed reaches `level`.
fn first_reaching(run: &Run, from: f64, level: f64) -> Option<f64> {
    run.t.iter().zip(&run.speed).find(|(t, s)| **t >= from && **s >= level).map(|(t, _)| *t)
}

/// Sign changes of the velocity components between `from` and `until` (a component only counts
/// above 2 % of the largest velocity of any component in the whole run, so the last decaying
/// crumbs and the numeric dust of a component that should be zero do not). The sign starts
/// fresh at `from`: on a recorded take the hand may reverse the cap just before letting go, and
/// the filter's lag then carries that reversal across the release, which is the hand's motion,
/// not an overshoot of the coast.
fn reversals(run: &Run, from: f64, until: f64) -> u32 {
    let mut count = 0;
    let peak = run.vel.iter().flatten().map(|x| x.abs()).filter(|x| x.is_finite()).fold(0.0, f64::max);
    let dead = 0.02 * peak;
    for c in 0..6 {
        let mut sign = 0.0_f64;
        for (t, v) in run.t.iter().zip(&run.vel) {
            if *t < from || *t > until || !v[c].is_finite() || v[c].abs() <= dead {
                continue;
            }
            if sign != 0.0 && v[c].signum() != sign {
                count += 1;
            }
            sign = v[c].signum();
        }
    }
    count
}

/// Largest distance on screen between the points of two cameras (the projectable ones).
fn screen_error(a: &Camera, b: &Camera) -> Option<f64> {
    let (pa, pb) = (pixels(a), pixels(b));
    let e = pa.iter().zip(&pb).map(|(p, q)| (p[0] - q[0]).hypot(p[1] - q[1])).fold(0.0_f64, |m, e| if e.is_nan() { m } else { m.max(e) });
    let none = pa.iter().zip(&pb).all(|(p, q)| p[0].is_nan() || q[0].is_nan());
    (!none).then_some(e)
}

type Metrics = BTreeMap<&'static str, f64>;

/// What the replays of one trace at one frame rate say. `reference` is the 144 Hz run without
/// jitter in the same projection pair (perspective, orthographic).
fn measure(trace: &Trace, settings: &Settings, cfg: (f64, f64), reference: &[Run; 2], failures: &mut Vec<String>) -> (Metrics, Run) {
    let (hz, jitter) = cfg;
    let mut m = Metrics::new();
    let real = replay(trace, settings, hz, jitter, 0.6);
    let unsmoothed = Settings { smoothing: fieldcraft_spacemouse::SmoothingSettings { enabled: false, ..settings.smoothing }, ..*settings };
    let ideal = replay(trace, &unsmoothed, hz, jitter, 0.6);
    let label = format!("{} at {hz} Hz{}", trace.name, if jitter > 0.0 { " +-30 %" } else { "" });

    // Jitter and latency, on a steady push.
    if let Some((s, e)) = trace.steady() {
        if let (Some(real_cv), Some(ideal_cv)) = (cv(&real, (s, e)), cv(&ideal, (s, e))) {
            m.insert("jitter_cv", real_cv);
            if ideal_cv > 1e-6 {
                m.insert("jitter_gain", real_cv / ideal_cv);
            }
        }
        let plateau = median(ideal.t.iter().zip(&ideal.speed).filter(|(t, _)| **t >= s && **t <= e).map(|(_, v)| *v).collect());
        if let (Some(plateau), Some(onset)) = (plateau, trace.onset())
            && plateau > 1e-9
            && let (Some(a), Some(b)) = (first_reaching(&real, onset, 0.9 * plateau), first_reaching(&ideal, onset, 0.9 * plateau))
        {
            m.insert("latency_ms", (a - b) * 1000.0);
        }
    }

    // Release, coast and rest.
    let still_from = trace.last_report() + REST_TIMEOUT.as_secs_f64() + REST_LIMIT;
    let drift = path(&real, |t| t >= still_from);
    m.insert("drift_px", drift);
    if drift != 0.0 {
        failures.push(format!("{label}: drift {drift} px after the rest limit (must be exactly 0)"));
    }
    if let Some(release) = trace.release() {
        let last_moving = real.still.iter().rposition(|s| !s);
        let rest = match last_moving {
            Some(k) if k + 1 < real.t.len() => (real.t[k + 1] - release).max(0.0),
            Some(_) => f64::INFINITY,
            None => 0.0,
        };
        m.insert("rest_ms", rest * 1000.0);
        if !(rest <= REST_TIMEOUT.as_secs_f64() + REST_LIMIT) {
            failures.push(format!("{label}: still moving {rest:.3} s after release (limit {:.3} s)", REST_TIMEOUT.as_secs_f64() + REST_LIMIT));
        }
        let total = path(&real, |_| true);
        if total > 1e-9 {
            m.insert("tail_frac", path(&real, |t| t > release) / total);
        }
        let reversed = reversals(&real, release, f64::INFINITY);
        m.insert("reversals_tail", f64::from(reversed));
        if reversed > 0 {
            failures.push(format!("{label}: {reversed} sign reversal(s) in the coast after release"));
        }
    } else if real.still.iter().any(|s| !s) {
        failures.push(format!("{label}: the camera moved although the cap never left the dead zone"));
    }
    if trace.monotone && trace.synthetic {
        let reversed = reversals(&real, 0.0, f64::INFINITY);
        m.insert("reversals_all", f64::from(reversed));
        if reversed > 0 {
            failures.push(format!("{label}: {reversed} sign reversal(s) on a take whose input never reverses"));
        }
    }

    // Jerk: the largest change of speed per second, relative to the peak speed.
    let peak = real.speed.iter().copied().filter(|s| s.is_finite()).fold(0.0, f64::max);
    if peak > 1e-9 {
        let mut worst = 0.0_f64;
        for k in 1..real.t.len() {
            let (a, b) = (real.speed[k - 1], real.speed[k]);
            if a.is_finite() && b.is_finite() {
                worst = worst.max((b - a).abs() / (real.t[k] - real.t[k - 1]) / peak);
            }
        }
        m.insert("accel_rel", worst);
    }

    // Frame-rate independence: final pose against the reference run.
    if cfg != REFERENCE {
        let motion = path(&real, |_| true).max(0.1 * H);
        if let Some(e) = screen_error(&real.end, &reference[0].end) {
            m.insert("fps_err", e / motion);
        }
        let ortho = replay(trace, settings, hz, jitter, 0.0);
        let ortho_motion = path(&ortho, |_| true).max(0.1 * H);
        if let Some(e) = screen_error(&ortho.end, &reference[1].end) {
            m.insert("fps_err_ortho", e / ortho_motion);
        }
        for key in ["fps_err", "fps_err_ortho"] {
            if trace.synthetic
                && let Some(&e) = m.get(key)
                && e >= FPS_ERR_SYNTHETIC
            {
                failures.push(format!("{label}: {key} {:.3} % (mark {:.1} %)", e * 100.0, FPS_ERR_SYNTHETIC * 100.0));
            }
        }
    }

    if trace.pure_rotation {
        m.insert("pivot_err_px", real.pivot_err);
        if real.pivot_lost {
            failures.push(format!("{label}: the pivot left the view during a pure rotation"));
        } else if real.pivot_err >= PIVOT_ERR_PX {
            failures.push(format!("{label}: the pivot moved {:.3e} px during a pure rotation (mark {PIVOT_ERR_PX:e})", real.pivot_err));
        }
    }
    (m, real)
}

// ------------------------------------------------------------------------------- the fixture

/// The limit a later run has to stay under for a metric measured as `value`: 1.5 times the value
/// plus an absolute floor in the metric's own unit (so a value near zero is not a hair trigger).
/// Counts and the exact-zero drift get no headroom.
fn limit_for(key: &str, value: f64) -> f64 {
    let floor = match key {
        "jitter_cv" => 0.02,
        "jitter_gain" => 0.1,
        "latency_ms" => 5.0,
        "rest_ms" => 25.0,
        "tail_frac" => 0.02,
        "accel_rel" => 0.5,
        "fps_err" | "fps_err_ortho" => 0.002,
        "pivot_err_px" => 1e-9,
        _ => return value,
    };
    value.abs() * 1.5 + floor
}

/// Six significant digits, so a blessed file does not churn with the last bits.
fn round6(x: f64) -> f64 {
    format!("{x:.5e}").parse().unwrap_or(x)
}

fn fixture_path() -> PathBuf {
    trace_dir().join("smoothness.json")
}

type Frozen = BTreeMap<String, BTreeMap<String, BTreeMap<String, [f64; 2]>>>;

fn freeze(all: &BTreeMap<String, BTreeMap<String, Metrics>>) -> Frozen {
    all.iter()
        .map(|(t, cfgs)| {
            let cfgs = cfgs
                .iter()
                .map(|(c, ms)| (c.clone(), ms.iter().map(|(k, v)| ((*k).to_owned(), [round6(*v), round6(limit_for(k, *v))])).collect()))
                .collect();
            (t.clone(), cfgs)
        })
        .collect()
}

/// The fixture as text: one line per metric, `"key": [measured, limit]`, so a re-bless reads as a
/// short diff.
fn fixture_text(frozen: &Frozen) -> String {
    let about = "Frozen results of crates/ui-egui/tests/spacemouse_replay.rs: per trace and frame rate, [measured, limit] for every metric (see the module docs there). Rewrite with FIELDCRAFT_BLESS=1 only on a deliberate change of the motion code.";
    let mut out = format!("{{\n  \"format_version\": 1,\n  \"about\": {},\n  \"traces\": {{\n", serde_json::json!(about));
    let traces: Vec<String> = frozen
        .iter()
        .map(|(trace, cfgs)| {
            let cfgs: Vec<String> = cfgs
                .iter()
                .map(|(cfg, ms)| {
                    let ms: Vec<String> = ms.iter().map(|(k, [v, l])| format!("        \"{k}\": [{v:e}, {l:e}]")).collect();
                    format!("      \"{cfg}\": {{\n{}\n      }}", ms.join(",\n"))
                })
                .collect();
            format!("    \"{trace}\": {{\n{}\n    }}", cfgs.join(",\n"))
        })
        .collect();
    out.push_str(&traces.join(",\n"));
    out.push_str("\n  }\n}\n");
    out
}

fn cfg_key(cfg: (f64, f64)) -> String {
    format!("{}hz{}", cfg.0, if cfg.1 > 0.0 { "-jitter" } else { "" })
}

// ----------------------------------------------------------------------------------- the tests

fn all_traces() -> Vec<Trace> {
    let mut t = recorded_traces();
    t.extend(synthetic_traces());
    t
}

/// Prints the tables for people: the 60 Hz run, and the worst case over the six frame rates. A `*`
/// marks a recorded take that ends with the cap still pushed (the recorder's time limit): its
/// release figures (rest, coast, jerk) measure the device layer's stale-report cut, not a hand.
fn print_table(all: &BTreeMap<String, BTreeMap<String, Metrics>>, cut: &[String], p999_cost: f64, worst_cost: f64) {
    let pick = |cfgs: &BTreeMap<String, Metrics>, key: &str, only: Option<&str>| {
        cfgs.iter()
            .filter(|(c, _)| only.is_none_or(|o| c.as_str() == o))
            .filter_map(|(_, m)| m.get(key))
            .copied()
            .fold(None, |a: Option<f64>, v| Some(a.map_or(v, |a| a.max(v))))
    };
    let cell = |v: Option<f64>, scale: f64, prec: usize| v.map_or("-".to_owned(), |v| format!("{:.prec$}", v * scale));
    for (title, only) in [("at 60 Hz", Some("60hz")), ("worst case over 30/60/144 Hz and +-30 % jitter", None)] {
        println!("\nSpaceMouse replay smoothness, {title}");
        println!(
            "{:<19} {:>9} {:>6} {:>11} {:>8} {:>7} {:>4} {:>7} {:>9} {:>11}",
            "trace", "jitter_cv", "gain", "latency_ms", "rest_ms", "tail_%", "rev", "accel", "fps_err_%", "fps_ortho_%"
        );
        for (name, cfgs) in all {
            let label = if cut.contains(name) { format!("{name}*") } else { name.clone() };
            println!(
                "{:<19} {:>9} {:>6} {:>11} {:>8} {:>7} {:>4} {:>7} {:>9} {:>11}",
                label,
                cell(pick(cfgs, "jitter_cv", only), 1.0, 3),
                cell(pick(cfgs, "jitter_gain", only), 1.0, 2),
                cell(pick(cfgs, "latency_ms", only), 1.0, 1),
                cell(pick(cfgs, "rest_ms", only), 1.0, 0),
                cell(pick(cfgs, "tail_frac", only), 100.0, 1),
                cell(pick(cfgs, "reversals_tail", only), 1.0, 0),
                cell(pick(cfgs, "accel_rel", only), 1.0, 1),
                cell(pick(cfgs, "fps_err", only), 100.0, 3),
                cell(pick(cfgs, "fps_err_ortho", only), 100.0, 3),
            );
        }
    }
    println!(
        "frame cost (diagnostic, not checked): p99.9 {:.1} us (reference {:.0} us), worst {:.1} us (reference {:.0} us)\n",
        p999_cost * 1e6,
        FRAME_BUDGET * 1e6,
        worst_cost * 1e6,
        FRAME_WORST * 1e6
    );
}

#[test]
fn replay_smoothness_meets_the_pass_marks() {
    let settings = Settings::default();
    let mut failures = Vec::new();
    let mut all: BTreeMap<String, BTreeMap<String, Metrics>> = BTreeMap::new();
    let mut costs = Vec::new();
    let traces = all_traces();
    for trace in &traces {
        let reference = [replay(trace, &settings, REFERENCE.0, REFERENCE.1, 0.6), replay(trace, &settings, REFERENCE.0, REFERENCE.1, 0.0)];
        let mut per_cfg = BTreeMap::new();
        for cfg in CONFIGS {
            let (m, run) = measure(trace, &settings, cfg, &reference, &mut failures);
            costs.extend(run.cost.iter().copied());
            per_cfg.insert(cfg_key(cfg), m);
        }
        all.insert(trace.name.clone(), per_cfg);
    }
    costs.sort_by(f64::total_cmp);
    let (p999, worst) = (costs[costs.len() * 999 / 1000], costs[costs.len() - 1]);
    let cut: Vec<String> =
        traces.iter().filter(|t| t.reports.last().is_some_and(|r| Trace::magnitude(&r.1) >= 0.1)).map(|t| t.name.clone()).collect();
    print_table(&all, &cut, p999, worst);

    // The frozen values.
    let measured = freeze(&all);
    if std::env::var_os("FIELDCRAFT_BLESS").is_some() {
        // A run that misses an absolute pass mark is never frozen as the new baseline.
        if failures.is_empty() {
            std::fs::write(fixture_path(), fixture_text(&measured)).expect("write fixture");
            println!("blessed {}", fixture_path().display());
        } else {
            println!("not blessed: {} pass mark(s) failed", failures.len());
        }
    } else {
        let text =
            std::fs::read_to_string(fixture_path()).unwrap_or_else(|e| panic!("{}: {e} (FIELDCRAFT_BLESS=1 writes it)", fixture_path().display()));
        let doc: serde_json::Value = serde_json::from_str(&text).expect("fixture JSON");
        let frozen: Frozen = serde_json::from_value(doc["traces"].clone()).expect("fixture traces");
        if frozen.keys().ne(measured.keys()) {
            failures.push(format!(
                "the fixture and the traces disagree: fixture {:?}, traces {:?} (FIELDCRAFT_BLESS=1 rewrites it)",
                frozen.keys().collect::<Vec<_>>(),
                measured.keys().collect::<Vec<_>>()
            ));
        }
        for (trace, cfgs) in &all {
            for (cfg, ms) in cfgs {
                let Some(old) = frozen.get(trace).and_then(|c| c.get(cfg)) else {
                    failures.push(format!("{trace} at {cfg}: not in the fixture (FIELDCRAFT_BLESS=1 writes it)"));
                    continue;
                };
                for (key, value) in ms {
                    match old.get(*key) {
                        None => failures.push(format!("{trace} at {cfg}: {key} = {value} is new (FIELDCRAFT_BLESS=1 writes it)")),
                        Some([was, limit]) if !(*value <= *limit) => {
                            failures.push(format!("{trace} at {cfg}: {key} = {value:.6} is over its limit {limit:.6} (frozen at {was:.6})"));
                        }
                        Some(_) => {}
                    }
                }
                for key in old.keys() {
                    if !ms.keys().any(|k| k == key) {
                        failures.push(format!("{trace} at {cfg}: {key} is in the fixture but was not measured"));
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "{} replay mark(s) failed:\n{}", failures.len(), failures.join("\n"));
}

/// The harness itself: the takes are the 17 recorded ones, are in time order, and are in range of
/// the measured full scale; the staleness rule and normalisation match the device layer.
#[test]
fn the_recorded_takes_are_what_the_harness_assumes() {
    let traces = recorded_traces();
    assert_eq!(traces.len(), 17, "{:?}", traces.iter().map(|t| &t.name).collect::<Vec<_>>());
    for t in &traces {
        assert!(t.reports.windows(2).all(|w| w[0].0 <= w[1].0), "{} is not in time order", t.name);
        assert!(t.peak() <= 1.5, "{} peaks at {} of full scale", t.name, t.peak());
    }
    assert!(traces.iter().all(|t| t.name != "rest" || t.reports.is_empty()));
    // 350 counts is full deflection on this device, in the device layer and in the processor.
    assert_eq!(DEFAULT_FULL_SCALE, 350.0);
    assert_eq!(DEFAULT_FULL_SCALE_COUNTS, DEFAULT_FULL_SCALE);
    let best = traces.iter().map(Trace::peak).fold(0.0, f64::max);
    assert!((0.95..=1.05).contains(&best), "no take reaches full scale 350: best {best}");
    // A report older than REST_TIMEOUT is zero (what the replay relies on at the end of a take).
    let now = Instant::now();
    let s = MotionSample { axes: [350; 6], buttons: 0, at: now, sequence: 1 };
    assert_eq!(s.axes_at(now + REST_TIMEOUT / 2), [350; 6]);
    assert_eq!(s.axes_at(now + REST_TIMEOUT), [0; 6]);
}

/// A take with no reports, and one of noise under the dead zone, never move the camera, at any
/// frame rate (the floor of "no drift").
#[test]
fn an_untouched_cap_never_moves_the_camera() {
    let settings = Settings::default();
    for trace in synthetic_traces().iter().filter(|t| t.name.starts_with("syn-rest")) {
        for (hz, jitter) in CONFIGS {
            let run = replay(trace, &settings, hz, jitter, 0.6);
            assert!(run.still.iter().all(|s| *s), "{} at {hz} Hz moved the camera", trace.name);
            assert_eq!(run.end, run.start, "{} at {hz} Hz", trace.name);
        }
    }
}

/// The recorded `buttons` take of the owner's two-button SpaceMouse Wireless (Universal Receiver,
/// 256f:c652): left, right, left, right, then left held for four seconds. Replayed as the button
/// events the device layer makes of it (bit n = button n + 1, `changed` = what differs from the
/// previous sample), the device's defaults (no measured table: button 1 the menu, button 2 fit)
/// give one action per press, none for a release and none while the left button is held.
#[test]
fn the_recorded_button_take_gives_one_action_per_press() {
    use fieldcraft_spacemouse::{ButtonAction, ButtonMap, presses};
    let defaults = fieldcraft_ui_egui::spacemouse::device_defaults(0x256f, 0xc652);
    let v: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(trace_dir().join("buttons.json")).expect("read trace")).expect("trace JSON");
    assert_eq!((v["device"]["vid"].as_u64(), v["device"]["pid"].as_u64()), (Some(0x256f), Some(0xc652)));
    let mut previous = 0_u32;
    let mut actions = Vec::new();
    for s in v["samples"].as_array().expect("samples") {
        let state = u32::try_from(s["buttons"].as_u64().expect("buttons")).expect("a 32-bit mask");
        let changed = state ^ previous;
        previous = state;
        actions.extend(presses(state, changed).map(|n| ButtonMap::EMPTY.action(n, &defaults)));
    }
    use ButtonAction::{Fit, Menu};
    assert_eq!(actions, [Menu, Fit, Menu, Fit, Menu]);
}
