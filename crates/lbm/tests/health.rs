//! Health samples: a run the scheme's own instability would end is stopped before, sampling changes no bit, a resumed
//! run stops where the uninterrupted one does, and what cannot be sampled is refused.

mod common;

use common::*;
use fieldcraft_lbm::health::{Growth, Health, Limit, Quantity, Report, hard_mach};
use fieldcraft_lbm::solve::{run_watched, solve_fluid_watched};
use fieldcraft_lbm::{Error, Flow, FluidResult, Limits, Setup, checkpoint::Store, solve_fluid};
use fieldcraft_model::{BoxFace, FaceCondition, FluidDomain, Model, Procedure};

const GROWTH: Option<Growth> = Some(Growth { window: 8, horizon: None });

fn periodic(side: usize) -> FluidDomain {
    let mut d = domain([0.0; 3], [side as f64; 3], 1.0);
    for f in BoxFace::ALL {
        *d.faces.get_mut(f) = FaceCondition::Periodic {};
    }
    d
}

fn steps(n: u64) -> Procedure {
    step(n as f64, 1.0, None)
}

/// An 8³ periodic box in a stream of 0.1 along x and y at τ⁺ = 0.505, past the collision's linear stability limit
/// (`trt_stability.rs`), started with a small fixed disturbance.
fn unstable_stream() -> (Setup, Flow) {
    let mut d = periodic(8);
    d.initial_velocity = [0.1, 0.1, 0.0];
    let (setup, mut flow) = prepare(&model(1.0, 0.005 / 3.0, d, steps(4000)), &[]);
    flow.set_equilibrium(|cell| {
        let noise = |a: u64| 1e-3 * (((cell as u64 * (2_654_435_761 + 2 * a)) % 1000) as f64 / 1000.0 - 0.5);
        (1.0, [0.1 + noise(0), 0.1 + noise(1), noise(2)])
    });
    (setup, flow)
}

#[test]
fn a_growing_instability_is_stopped_before_the_flow_blows_up() {
    let (setup, mut flow) = unstable_stream();
    assert!(matches!(fieldcraft_lbm::run(&setup, &mut flow, &Limits::default()), Err(Error::Unstable(_))));
    let blown = flow.steps_done();
    let watched = |growth| {
        let (setup, mut flow) = unstable_stream();
        run_watched(&setup, &mut flow, &Limits::default(), &Health { every: Some(10), growth, ..Health::default() }).unwrap()
    };
    let (result, report) = watched(GROWTH);
    let stop = report.stop.unwrap();
    println!("blows up at step {blown}; stopped at {}, Mach {}, {:?}", stop.at.step, stop.at.value, stop.growth);
    assert_eq!((stop.quantity, stop.at.step), (Quantity::Mach, result.stats.steps));
    assert!(stop.at.step + 10 <= blown && stop.at.value < hard_mach(), "{stop:?} {blown}");
    assert!(stop.growth.is_some_and(|(rate, at)| rate > 0.0 && at > stop.at.step));
    // The frames so far, and one where it stopped.
    assert_eq!(result.frames.last().unwrap().step, stop.at.step);
    assert!(result.warnings.iter().any(|w| w.contains("grows exponentially")), "{:?}", result.warnings);
    // Told to look further ahead it stops sooner.
    let (_, far) = watched(Some(Growth { window: 8, horizon: Some(200) }));
    assert!(far.stop.unwrap().at.step < stop.at.step, "{:?}", far.stop);
}

/// A lid-driven box: from rest, closed, stable.
fn lid(n: u64) -> Model {
    let mut d = domain([0.0; 3], [4.0; 3], 1.0);
    d.faces.y_max = FaceCondition::MovingWall { velocity: [0.05, 0.0, 0.0] };
    model(1.0, 0.1, d, steps(n))
}

#[test]
fn a_stable_run_goes_on_and_sampling_changes_no_bit() {
    let m = lid(1000);
    let plain = solve_fluid(&m, None, &[], &Limits::default()).unwrap();
    // 37 divides neither the histories' step nor the progress count's.
    let health = Health { every: Some(37), growth: GROWTH, ..Health::default() };
    let (watched, report) = solve_fluid_watched(&m, None, &[], &Limits::default(), None, &health).unwrap();
    assert_eq!(watched, plain);
    assert_eq!((report.stop, report.samples, report.every), (None, 27, 37));
    let [mach, density, mass] = report.tracks;
    assert!(mach.largest.is_some_and(|e| e.value > 0.0 && e.value < 0.1 && e.cell.is_some()), "{mach:?}");
    assert!(density.largest.is_some_and(|e| e.value > 0.0 && e.cell.is_some()), "{density:?}");
    // Closed: the mass stays to round-off.
    assert!(mass.largest.is_some_and(|e| e.value < 1e-10 && e.cell.is_none()), "{mass:?}");
}

#[test]
fn limits_warn_once_and_stop() {
    // A body force on a periodic box: u = a t, so the Mach number is √3 a t.
    let mut d = periodic(3);
    d.acceleration = [1e-4, 0.0, 0.0];
    let m = model(1.0, 0.1, d, steps(1000));
    let limit = Limit { warn: Some(0.02), stop: Some(0.05) };
    let health = Health { every: Some(10), mach: limit, ..Health::default() };
    let (result, report) = solve_fluid_watched(&m, None, &[], &Limits::default(), None, &health).unwrap();
    let passes = |v: f64| (1u64..).map(|i| 10 * i).find(|k| 3f64.sqrt() * 1e-4 * *k as f64 > v).unwrap();
    let stop = report.stop.unwrap();
    // The velocity carries half a step's force: a sample either way.
    assert!(stop.at.step.abs_diff(passes(0.05)) <= 10, "{stop:?}");
    assert_eq!((result.stats.steps, stop.growth, stop.limit), (stop.at.step, None, 0.05));
    let track = report.tracks[0];
    assert!(track.first_warned.is_some_and(|k| k.abs_diff(passes(0.02)) <= 10), "{track:?}");
    assert_eq!(track.warned, (stop.at.step - track.first_warned.unwrap()) / 10 + 1);
    assert_eq!(result.warnings.iter().filter(|w| w.starts_with("health:")).count(), 1, "{:?}", result.warnings);
}

/// Keeps the last checkpoint in memory, and fails after `stop_after` of them.
#[derive(Default)]
struct Memory {
    bytes: Vec<u8>,
    resume: bool,
    stop_after: usize,
    writes: usize,
    last: u64,
}

impl Store for Memory {
    fn every(&self) -> u64 {
        75
    }
    fn load(&mut self, f: &mut dyn FnMut(&mut dyn std::io::Read) -> fieldcraft_lbm::Result<u64>) -> fieldcraft_lbm::Result<bool> {
        if self.resume {
            f(&mut std::io::Cursor::new(&self.bytes))?;
        }
        Ok(std::mem::take(&mut self.resume))
    }
    fn save(&mut self, step: u64, f: &mut dyn FnMut(&mut dyn std::io::Write) -> fieldcraft_lbm::Result<()>) -> fieldcraft_lbm::Result<()> {
        let mut next = Vec::new();
        f(&mut next)?;
        (self.bytes, self.last) = (next, step);
        self.writes += 1;
        if self.writes == self.stop_after { Err(Error::Invalid("interrupted".into())) } else { Ok(()) }
    }
}

#[test]
fn a_resumed_run_stops_at_the_same_step_and_saves_no_unhealthy_state() {
    let mut d = periodic(3);
    d.acceleration = [1e-4, 0.0, 0.0];
    let m = model(1.0, 0.1, d, steps(1000));
    let health = Health { every: Some(10), mach: Limit { warn: Some(0.02), stop: Some(0.05) }, growth: GROWTH, ..Health::default() };
    let run = |store: &mut Memory| -> fieldcraft_lbm::Result<(FluidResult, Report)> {
        solve_fluid_watched(&m, None, &[], &Limits::default(), Some(store), &health)
    };
    let whole = solve_fluid_watched(&m, None, &[], &Limits::default(), None, &health).unwrap();
    let mut store = Memory::default();
    assert_eq!(run(&mut store).unwrap(), whole);
    let stopped = whole.1.stop.unwrap().at.step;
    assert!(store.last < stopped, "{} {stopped}", store.last);
    // Interrupted after the first warning.
    let mut store = Memory { stop_after: 2, ..Memory::default() };
    assert!(run(&mut store).is_err());
    assert_eq!(store.last, 150);
    (store.resume, store.stop_after) = (true, 0);
    assert_eq!(run(&mut store).unwrap(), whole);
}

/// A steady finish on a sampled step takes that step's sample, which the checkpoint it saves counts.
#[test]
fn a_steady_finish_takes_the_sample_of_its_step() {
    let mut p = steps(67);
    if let Procedure::Fluid { steady, .. } = &mut p {
        *steady = Some(fieldcraft_model::Steady {
            window: Some(16.0),
            tolerance: 1e-6,
            min_time: None,
            divergence: None,
            monitors: vec![],
            averaging: None,
        });
    }
    let m = model(1.0, 0.1, domain([0.0; 3], [2.0; 3], 1.0), p);
    for every in [1, 16] {
        let health = Health { every: Some(every), ..Health::default() };
        let whole = solve_fluid_watched(&m, None, &[], &Limits::default(), None, &health).unwrap();
        assert_eq!((whole.0.stats.steps, whole.1.samples, whole.1.stop), (32, 32 / every, None));
        let mut store = Memory::default();
        assert_eq!(solve_fluid_watched(&m, None, &[], &Limits::default(), Some(&mut store), &health).unwrap(), whole);
        assert_eq!(store.last, 32);
    }
}

#[test]
fn what_cannot_be_sampled_is_refused() {
    let m = lid(100);
    let refused = |m: &Model, health: Health| solve_fluid_watched(m, None, &[], &Limits::default(), None, &health).is_err();
    for every in [0, 101, u64::MAX] {
        assert!(refused(&m, Health { every: Some(every), ..Health::default() }), "{every}");
    }
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        for limit in [Limit { warn: Some(bad), stop: None }, Limit { warn: None, stop: Some(bad) }] {
            assert!(refused(&m, Health { density: limit, ..Health::default() }), "{limit:?}");
        }
    }
    assert!(refused(&m, Health { density: Limit { warn: Some(0.2), stop: Some(0.1) }, ..Health::default() }));
    assert!(refused(&m, Health { mach: Limit { warn: None, stop: Some(1.0) }, ..Health::default() }), "above the run's own guard");
    for (window, every, horizon) in [(3, 1, None), (1001, 1, None), (8, 13, None), (8, 1, Some(0))] {
        let growth = Some(Growth { window, horizon });
        assert!(refused(&m, Health { every: Some(every), growth, ..Health::default() }), "{window} {every} {horizon:?}");
    }
    // Mass flows through an inlet and an outlet.
    let mut d = domain([0.0; 3], [4.0; 3], 1.0);
    d.faces.x_min = FaceCondition::Velocity { velocity: [0.01, 0.0, 0.0], profile: fieldcraft_model::Profile::Uniform };
    d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: fieldcraft_model::Outflow::Uniform, sigma: None };
    let open = model(1.0, 0.1, d, steps(100));
    assert!(refused(&open, Health { mass: Limit { warn: Some(1e-3), stop: None }, ..Health::default() }));
    let (_, report) = solve_fluid_watched(&open, None, &[], &Limits::default(), None, &Health::default()).unwrap();
    assert_eq!((report.every, report.samples, report.tracks[2].largest), (1, 100, None));
}
