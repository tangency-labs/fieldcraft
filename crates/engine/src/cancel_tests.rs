//! A cancelled job ([`fieldcraft_model::progress::Progress::cancel`]) stops every solver and
//! mesher promptly with `cancelled` and leaves the model as it was.

use std::sync::{Arc, OnceLock};
use std::time::{Duration, Instant};

use fieldcraft_geometry::sample::Plate;
use fieldcraft_model::progress::{self, Progress};
use serde_json::{Value, json};

use crate::Session;
use crate::sample::impact_mesh;

/// How long a cancelled command may keep running: one increment, time step or pass, far
/// below the minutes the runs below would take uncancelled.
const PROMPT: Duration = Duration::from_secs(5);

/// Run `command` on `s` under a job's reporter that cancels at the first report of the stage `stage` with some of it done
/// (mid-run), or before it starts (`None`): it must fail with `cancelled`, soon after, leaving
/// the model and the journal as they were.
fn cancel(s: &mut Session, command: &str, params: Value, stage: Option<&str>) {
    let stage = stage.map(str::to_string);
    cancel_when(s, command, params, stage.map(|stage| move |now: &progress::State| now.stage.starts_with(&stage) && now.done > 0.0));
}

/// [`cancel`] at the first report that passes `when` (before it starts with `None`).
fn cancel_when(s: &mut Session, command: &str, params: Value, when: Option<impl Fn(&progress::State) -> bool + Send + Sync + 'static>) {
    let (model, journal) = (s.model.clone(), s.journal.len());
    let design = s.design.as_ref().map(|d| d.bodies.iter().map(|b| b.name.clone()).collect::<Vec<_>>());
    let at: Arc<OnceLock<Instant>> = Arc::default();
    let p = match when {
        Some(when) => {
            let at = at.clone();
            Progress::cancelling_when(move |now| {
                let reached = when(now);
                if reached {
                    at.get_or_init(Instant::now);
                }
                reached
            })
        }
        None => {
            let p = Progress::new();
            p.cancel();
            p
        }
    };
    let start = Instant::now();
    let r = progress::scoped(Some(p.clone()), || s.execute(command, &params));
    assert!(p.is_cancelled(), "{command}: never reached the stage ({:?})", p.snapshot());
    let waited = at.get().unwrap_or(&start).elapsed();
    let e = r.expect_err(&format!("{command}: ran to the end although cancelled"));
    assert!(e.is_cancelled(), "{command}: {e}");
    assert_eq!(e.to_string(), "cancelled", "{command}");
    assert!(waited < PROMPT, "{command}: stopped {waited:?} after the cancel");
    assert!(s.model == model, "{command}: the model changed");
    assert_eq!(s.journal.len(), journal, "{command}: journalled");
    assert_eq!(s.design.as_ref().map(|d| d.bodies.iter().map(|b| b.name.clone()).collect::<Vec<_>>()), design, "{command}: the design changed");
}

/// A sample's script run on a fresh session.
fn session(script: &Value) -> Session {
    let mut s = Session::default();
    s.run_script(script).unwrap();
    s
}

fn plate() -> (crate::tests::TempDir, Session) {
    let (dir, path) = crate::tests::sample_design_file(&Plate::default());
    let mut s = Session::default();
    s.execute("geometry.open", &json!({"path": path})).unwrap();
    (dir, s)
}

#[test]
fn explicit_stops_between_time_steps() {
    // A hundred times as long as the sample: hundreds of thousands of increments.
    let mut script = impact_mesh();
    for c in script.as_array_mut().unwrap() {
        if c["command"] == "model.step.create" {
            let p = &mut c["params"]["procedure"];
            (p["end_time"], p["output_interval"], p["history_interval"]) = (json!(4e-3), json!(4e-4), json!(2e-5));
        }
    }
    let mut s = session(&script);
    cancel(&mut s, "solve.explicit", json!({}), Some("Time"));
}

#[test]
fn fluid_stops_between_lattice_steps() {
    let mut s = Session::default();
    s.execute("file.sample", &json!({"name": "flow-past"})).unwrap();
    cancel(&mut s, "solve.fluid", json!({}), Some("Fluid steps"));
}

#[test]
fn the_outlet_reflection_check_stops_between_lattice_steps() {
    cancel(&mut Session::default(), "solve.outlet_reflection", json!({"sigma": 0.25}), None);
}

#[test]
fn nonlinear_stops_between_increments() {
    let mut s = Session::default();
    s.execute("file.sample", &json!({"name": "rubber-seal"})).unwrap();
    cancel(&mut s, "solve.nonlinear", json!({}), Some("Load factor"));
}

#[test]
fn transient_heat_stops_between_increments() {
    let mut s = Session::default();
    s.execute("file.sample", &json!({"name": "heated-bracket"})).unwrap();
    s.execute(
        "model.step.create",
        &json!({"name": "Warm", "procedure": {"type": "heat_transfer", "transient": {"end_time": 1e5, "increment": 1}},
            "boundary_conditions": ["Heater"], "loads": ["Air"]}),
    )
    .unwrap();
    cancel(&mut s, "solve.heat", json!({"step": "Warm"}), Some("Time increment"));
}

/// A harmonic sweep of 10 000 frequencies stops between two of them.
#[test]
fn harmonic_stops_between_frequencies() {
    let mut s = Session::default();
    crate::cmd::solve::tests::cantilever(&mut s);
    s.execute(
        "model.step.create",
        &json!({"name": "Shake", "procedure": {"type": "harmonic", "start_hz": 0.01, "stop_hz": 1, "points": 10_000,
            "damping": {"structural": 0.02}}, "boundary_conditions": ["clamp"], "loads": ["push"]}),
    )
    .unwrap();
    cancel(&mut s, "solve.harmonic", json!({"step": "Shake"}), Some("Frequency"));
}

#[test]
fn static_frequency_and_solve_all_stop_at_the_factorization() {
    let mut s = Session::default();
    s.execute("file.sample", &json!({"name": "cantilever"})).unwrap();
    cancel(&mut s, "solve.static", json!({}), None);
    cancel(&mut s, "solve.frequency", json!({}), None);
    cancel(&mut s, "solve.run", json!({}), None);
}

#[test]
fn meshers_stop_and_leave_no_mesh() {
    let (_dir, mut s) = plate();
    cancel(&mut s, "mesh.tet.generate", json!({"body": "Body1", "size": 0.4}), Some("Refinement round"));
    cancel(&mut s, "mesh.tet.generate", json!({"body": "Body1", "size": 2.5}), None);
    cancel(&mut s, "mesh.hex.generate", json!({"body": "Body1", "size": 2.5}), None);
    cancel(&mut s, "mesh.hex.octree", json!({"body": "Body1", "size": 5.0, "max_depth": 2}), None);
    assert!(s.model.nodes().is_empty());
}

/// The partition, the cells mesher and the plan's apply (#545) stop at their stages: between
/// the kernel's cuts, between cells, between the projection's phases.
#[test]
fn partition_cells_and_plan_apply_stop_and_change_nothing() {
    let (_dir, mut s) = plate();
    s.execute("geometry.datum", &json!({"name": "X30", "by": {"type": "offset", "plane": "yz", "offset": 30}})).unwrap();
    s.execute("geometry.datum", &json!({"name": "Y5", "by": {"type": "offset", "plane": "zx", "offset": 5}})).unwrap();
    let plan = s.execute("mesh.plan", &json!({"body": "Body1"})).unwrap();
    cancel(&mut s, "mesh.plan.apply", json!({"plan": plan["name"]}), None);
    cancel_when(&mut s, "mesh.plan.apply", json!({"plan": plan["name"]}), Some(|now: &progress::State| now.stage.starts_with("Projection: ")));
    cancel(&mut s, "geometry.partition", json!({"name": "Half", "datum": "X30"}), None);
    s.execute("geometry.partition", &json!({"name": "Half", "datum": "X30"})).unwrap();
    // The second partition cuts again by both: cancelled once the first cut is made.
    cancel(&mut s, "geometry.partition", json!({"name": "Strip", "datum": "Y5"}), Some("Partition cuts"));
    let cells = json!({"bodies": ["Body1/a", "Body1/b"], "default": "tet", "size": 0.5});
    cancel(&mut s, "mesh.cells", cells.clone(), None);
    // Inside a cell's tet mesher: the cancel reaches the command, never a fallback.
    cancel(&mut s, "mesh.cells", cells, Some("Refinement round"));
    assert!(s.model.nodes().is_empty());
}

/// The section solver runs on the thread pool with its own job's reporter, so its own cancel
/// reaches it (and no other job's does).
#[test]
fn a_section_computation_is_cancelled_by_its_own_job() {
    let square = json!({"outline": [[0, 0], [10, 0], [10, 10], [0, 10]], "size": 1});
    cancel(&mut Session::default(), "model.section.compute", square, None);
}

/// A cancelled job yielding on a shared Rayon worker pool must not leak its thread-local
/// `Progress` onto peer work running without a cancellation scope.
#[test]
fn cancelled_background_run_never_leaks_to_section_compute() {
    use std::sync::atomic::{AtomicBool, Ordering};
    use std::sync::{Arc, Condvar, Mutex};
    use std::time::{Duration, Instant};

    struct Release<'a>(&'a (Mutex<bool>, Condvar));
    impl Drop for Release<'_> {
        fn drop(&mut self) {
            let (lock, cvar) = self.0;
            *lock.lock().unwrap() = true;
            cvar.notify_all();
        }
    }

    crate::cmd::solve::init_parallel_progress();

    let p = Progress::new();
    p.cancel();

    let k1_started = Arc::new(AtomicBool::new(false));
    let k1_saw_cancelled = Arc::new(AtomicBool::new(false));
    let done = Arc::new((Mutex::new(false), Condvar::new()));

    std::thread::scope(|scope| {
        let holder = {
            let k1_started = k1_started.clone();
            let k1_saw_cancelled = k1_saw_cancelled.clone();
            let done = done.clone();
            let p = p.clone();
            scope.spawn(move || {
                fieldcraft_parallel::with_threads(2, || {
                    progress::scoped(Some(p), || {
                        fieldcraft_parallel::map(2, |k| {
                            if k == 1 {
                                let saw = progress::current().is_some_and(|cur| cur.is_cancelled());
                                k1_saw_cancelled.store(saw, Ordering::Release);
                                k1_started.store(true, Ordering::Release);
                                let (lock, cvar) = &*done;
                                let mut guard = lock.lock().unwrap();
                                let deadline = Instant::now() + Duration::from_secs(5);
                                while !*guard {
                                    let Some(left) = deadline.checked_duration_since(Instant::now()) else {
                                        break;
                                    };
                                    let (next, _) = cvar.wait_timeout(guard, left).unwrap();
                                    guard = next;
                                }
                            } else {
                                let t0 = Instant::now();
                                while !k1_started.load(Ordering::Acquire) && t0.elapsed() < Duration::from_millis(500) {
                                    std::thread::yield_now();
                                }
                            }
                        });
                    });
                });
            })
        };
        let _release = Release(&done);

        let wait_start = Instant::now();
        while !k1_started.load(Ordering::Acquire) && wait_start.elapsed() < Duration::from_secs(5) {
            std::thread::yield_now();
        }
        assert!(k1_started.load(Ordering::Acquire), "holder worker k=1 did not start");

        // Fails on develop without context isolation: the idle worker holds the cancelled reporter
        // in TLS while waiting on k=1.
        for _ in 0..8 {
            assert!(fieldcraft_parallel::with_threads(2, progress::current).is_none());
        }

        let rect = json!({"outline": [[0.0, 0.0], [20.0, 0.0], [20.0, 60.0], [0.0, 60.0]], "size": 5.0});
        for _ in 0..8 {
            let mut s = Session::default();
            s.limits.threads = 2;
            s.execute("model.section.compute", &rect).unwrap();
        }

        drop(_release);
        holder.join().unwrap();
        assert!(k1_saw_cancelled.load(Ordering::Acquire), "holder worker must see the cancelled progress via capture/enter");
    });
}
