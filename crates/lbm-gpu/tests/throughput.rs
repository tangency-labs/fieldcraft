//! Throughput of the GPU backend (ignored; run with
//! `cargo test --release -p fieldcraft-lbm-gpu --test throughput -- --ignored --nocapture`),
//! on the cases of `fieldcraft-lbm`'s throughput test, with both collisions, streaming in place
//! and with two buffers (what `Streaming::Auto` picks on this device is marked). `FIELDCRAFT_LBM_GPU_PROFILE=1`
//! adds each kernel's GPU time (timestamp queries; the throughput is then not representative).

#[path = "../../lbm/tests/common/mod.rs"]
mod common;

use common::*;
use fieldcraft_gpu::select::{Policy, gpu_required};
use fieldcraft_lbm::Error;
use fieldcraft_lbm::backend::Backend;
use fieldcraft_lbm_gpu::{GpuFlow, Options, Streaming};
use fieldcraft_model::{BoxFace, FaceCondition};
use std::sync::{Mutex, MutexGuard, PoisonError};

/// Only one benchmark in this binary owns the shared device at a time (#800). Take the
/// turn before setup so time spent waiting never counts towards `fixed_cost_per_solve`.
/// `verification` exercises concurrent uploads and readbacks separately.
fn benchmark_turn() -> MutexGuard<'static, ()> {
    static TURN: Mutex<()> = Mutex::new(());
    TURN.lock().unwrap_or_else(PoisonError::into_inner)
}

/// A required device or a failed setup must never turn a benchmark into a passing no-op.
fn admit_gpu<T>(result: fieldcraft_lbm::Result<T>, required: bool) -> fieldcraft_lbm::Result<Option<T>> {
    match result {
        Ok(gpu) => Ok(Some(gpu)),
        Err(Error::NoDevice) if !required => Ok(None),
        Err(error) => Err(error),
    }
}

fn benchmark_gpu(flow: &fieldcraft_lbm::Flow, options: Options) -> Option<GpuFlow> {
    let policy = Policy::from_env().expect("FIELDCRAFT_GPU names a policy");
    let gpu = admit_gpu(GpuFlow::with_options(flow, policy, options), gpu_required()).expect("GPU throughput setup failed");
    if gpu.is_none() {
        println!("skipping: no GPU device");
    }
    gpu
}

#[test]
fn gpu_setup_skips_only_a_missing_optional_device() {
    assert_eq!(admit_gpu::<()>(Err(Error::NoDevice), false), Ok(None));
    assert_eq!(admit_gpu::<()>(Err(Error::NoDevice), true), Err(Error::NoDevice));
    for required in [false, true] {
        assert_eq!(admit_gpu(Ok(17), required).unwrap(), Some(17));
    }
}

#[test]
fn gpu_setup_preserves_unexpected_errors() {
    for error in [
        Error::Backend("shader compilation failed".into()),
        Error::Backend("the device did not answer".into()),
        Error::Backend("no GPU device".into()), // Wording alone must never authorize a skip.
        Error::Limit("not enough memory".into()),
        Error::Invalid("invalid setup".into()),
    ] {
        for required in [false, true] {
            assert_eq!(admit_gpu::<()>(Err(error.clone()), required), Err(error.clone()));
        }
    }
}

#[test]
fn gpu_setup_reports_no_device_for_cpu_policy() {
    let m = model(1.0, 0.1, domain([0.0; 3], [1.0; 3], 0.25), step(1.0, 0.01, None));
    let (_, flow) = prepare(&m, &[]);
    assert!(matches!(GpuFlow::with_options(&flow, Policy::Cpu, Options::default()), Err(Error::NoDevice)));
}

/// Real-device cost of zone momentum forcing and of the optional diagnostic readback. Fan
/// feedback itself stays on the device; only this explicit zones() call reads its sample.
#[test]
#[ignore = "a real-device throughput measurement"]
fn zone_throughput_and_diagnostic_cost() {
    use fieldcraft_model::{Axis, Fan, FanDirection, PorousZone, Resistance};
    let _turn = benchmark_turn();
    for kind in ["none", "porous", "fan + porous"] {
        let mut d = domain([0.0; 3], [64.0; 3], 1.0);
        for face in BoxFace::ALL {
            *d.faces.get_mut(face) = FaceCondition::Periodic {};
        }
        d.acceleration = [1e-6, 0.0, 0.0];
        if kind != "none" {
            d.porous = vec![PorousZone {
                name: "Vent".into(),
                min: [30.0, 0.0, 0.0],
                max: [34.0, 64.0, 64.0],
                axis: Axis::X,
                resistance: Resistance::DarcyForchheimer { permeability: 5.0, inertial: 2.0 },
            }];
        }
        if kind == "fan + porous" {
            d.fans = vec![Fan {
                name: "Fan".into(),
                min: [5.0, 0.0, 0.0],
                max: [7.0, 64.0, 64.0],
                direction: FanDirection::XPlus,
                curve: vec![[0.0, 0.002], [100.0, 0.0]],
                relaxation: Some(0.01),
            }];
        }
        let m = model(1.0, 0.1, d, step(232.0, 1.0, None));
        let (_, flow) = prepare(&m, &[]);
        let Some(mut device) = benchmark_gpu(&flow, Options { streaming: Streaming::InPlace, profile: false }) else { return };
        device.advance(32).unwrap();
        let start = std::time::Instant::now();
        device.advance(200).unwrap();
        let seconds = start.elapsed().as_secs_f64();
        let start = std::time::Instant::now();
        for _ in 0..10 {
            let _ = device.zones().unwrap();
        }
        let sample_ms = start.elapsed().as_secs_f64() * 100.0;
        println!(
            "{kind}: {}: {} cells, {:.2} M updates/s, {:.4} s/200 steps; zone diagnostic {:.3} ms/query; {} bytes/query",
            device.adapter_name(),
            device.fluid_cells(),
            device.fluid_cells() as f64 * 200.0 / seconds / 1e6,
            seconds,
            sample_ms,
            flow.zones().len() * 16
        );
    }
}

#[test]
#[ignore]
fn cell_updates_per_second() {
    let _turn = benchmark_turn();
    let cases = [("periodic box", 64usize, 0.0), ("periodic box", 128, 0.0), ("box with a sphere", 128, 32.0)];
    for ((name, l, sphere_radius), collision) in cases.into_iter().flat_map(|c| COLLISIONS.map(move |k| (c, k))) {
        let side = l as f64;
        let mut d = domain([0.0; 3], [side; 3], 1.0);
        for f in BoxFace::ALL {
            *d.faces.get_mut(f) = FaceCondition::Periodic {};
        }
        d.acceleration = [1e-6, 0.0, 0.0];
        let mut obstacles = Vec::new();
        if sphere_radius > 0.0 {
            d.obstacles = vec!["Ball".into()];
            obstacles.push(obstacle("Ball", sphere([side / 2.0; 3], sphere_radius, 4), &["skin"]));
        }
        let steps = 200;
        let m = model(
            1.0,
            1.0 / 6.0,
            d,
            fieldcraft_model::Procedure::Fluid {
                domain: "Flow".into(),
                end_time: None,
                steps: Some(steps),
                time_step: Some(1.0),
                frames: 1,
                magic: None,
                sigma: None,
                collision: Some(collision),
                turbulence: None,
                steady: None,
                walls: Default::default(),
                inlet_ramp: None,
                trace_bulk_one: false,
            },
        );
        let (_, flow) = prepare(&m, &obstacles);
        let profile = std::env::var("FIELDCRAFT_LBM_GPU_PROFILE").is_ok_and(|v| v == "1");
        let Some(auto) = benchmark_gpu(&flow, Options::default()) else { continue };
        let picked = auto.streams_in_place();
        drop(auto);
        for (streaming, in_place) in [(Streaming::InPlace, true), (Streaming::TwoBuffers, false)] {
            let Some(mut gpu) = benchmark_gpu(&flow, Options { streaming, profile }) else { continue };
            // One warm-up chunk, then the timed run: the chunk's steps are one submission.
            gpu.advance(1).unwrap();
            let start = std::time::Instant::now();
            gpu.advance(steps).unwrap();
            let _ = gpu.mass().unwrap();
            let s = start.elapsed().as_secs_f64();
            println!(
                "{name}, {l}³, {collision:?} on {}, {}{}: {:.1} M cell updates/s (pipelines {:.2} s)",
                gpu.adapter_name(),
                if in_place { "in place" } else { "two buffers" },
                if in_place == picked { " (auto)" } else { "" },
                (gpu.fluid_cells() as f64 * steps as f64) / s / 1e6,
                gpu.pipeline_seconds()
            );
            for (kernel, t) in gpu.kernel_times().unwrap_or_default() {
                println!("    {kernel}: {} dispatches, {:.3} ms each", t.dispatches, 1e3 * t.seconds / t.dispatches.max(1) as f64);
            }
        }
    }
}

/// The process's peak resident memory so far (Linux `VmHWM`), bytes; 0 elsewhere.
fn peak_resident() -> u64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| s.lines().find(|l| l.starts_with("VmHWM:")).and_then(|l| l.split_whitespace().nth(1)).and_then(|v| v.parse::<u64>().ok()))
        .map_or(0, |kb| kb * 1024)
}

/// Conjugate heat transfer, CPU against GPU: air past a powered conducting base with six
/// conducting fin plates in a channel (`side` cells across, twice as long), heat on. Steady
/// state does not matter here: a fixed number of steps of the full CHT step on each backend,
/// and the host's peak memory around building the device flow. Set `FIELDCRAFT_CHT_SIDE`
/// (default 64) for a bigger grid.
#[test]
#[ignore]
fn conjugate_cell_updates_per_second() {
    let _turn = benchmark_turn();
    let side: usize = std::env::var("FIELDCRAFT_CHT_SIDE").ok().and_then(|v| v.parse().ok()).unwrap_or(64);
    let (l, h) = (2.0 * side as f64, side as f64);
    let mut d = domain([0.0; 3], [l, h, h], 1.0);
    d.faces.x_min = FaceCondition::Velocity { velocity: [0.05, 0.0, 0.0], profile: fieldcraft_model::Profile::Uniform };
    d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: fieldcraft_model::Outflow::Convective, sigma: None };
    let mut solids = vec![conducting("Base", 1.0)];
    let mut obstacles = vec![obstacle("Base", cuboid([0.3 * l, 0.25 * h, 0.0], [0.6 * l, 0.75 * h, 0.1 * h]), &CUBOID_FACES)];
    for k in 0..6 {
        let y = 0.28 * h + k as f64 * 0.08 * h;
        let name = format!("Fin{k}");
        obstacles.push(obstacle(&name, cuboid([0.3 * l, y, 0.1 * h], [0.6 * l, y + 0.03 * h, 0.6 * h]), &CUBOID_FACES));
        solids.push(conducting(&name, 0.0));
    }
    d.obstacles = obstacles.iter().map(|o| o.body.clone()).collect();
    d.thermal = Some(fieldcraft_model::FluidThermal { initial_temperature: kelvin(20.0), solids, ..Default::default() });
    let steps = 100;
    let procedure = fieldcraft_model::Procedure::Fluid {
        domain: "Flow".into(),
        end_time: None,
        steps: Some(steps),
        time_step: Some(1.0),
        frames: 1,
        magic: None,
        sigma: None,
        collision: Some(fieldcraft_model::Collision::Regularized),
        turbulence: None,
        steady: None,
        walls: Default::default(),
        inlet_ramp: None,
        trace_bulk_one: false,
    };
    let m = cht_model([1.0, 0.02, 0.03], (2.0, [2.0; 3], 1.0), d, procedure);
    let (_, mut cpu) = prepare(&m, &obstacles);
    let cells = cpu.grid().len();
    let conducting: usize = Backend::conducting(&cpu).iter().map(Vec::len).sum();
    let before = peak_resident();
    let Some(mut gpu) = benchmark_gpu(&cpu, Options::default()) else { return };
    let after = peak_resident();
    gpu.advance(1).unwrap();
    let start = std::time::Instant::now();
    gpu.advance(steps).unwrap();
    let _ = gpu.heat().unwrap();
    let g = start.elapsed().as_secs_f64();
    let cpu_steps = (steps / 10).max(5);
    let start = std::time::Instant::now();
    cpu.advance(cpu_steps).unwrap();
    let c = start.elapsed().as_secs_f64();
    let rate = |steps: u64, s: f64| cells as f64 * steps as f64 / s / 1e6;
    println!(
        "conjugate, {cells} cells ({conducting} conducting) on {}: GPU {:.1} M cell updates/s, CPU {:.1} ({} threads): {:.1}x; host peak {:.0} B/cell before the device flow, +{:.0} B/cell building it",
        gpu.adapter_name(),
        rate(steps, g),
        rate(cpu_steps, c),
        std::thread::available_parallelism().map_or(1, |n| n.get()),
        rate(steps, g) / rate(cpu_steps, c),
        before as f64 / cells as f64,
        after.saturating_sub(before) as f64 / cells as f64,
    );
}

/// The fixed cost of a GPU solve: three solves in a row of one step of a small heated channel
/// with a conducting block (every kernel), each building its device flow from the start as
/// `solve.fluid` does, timed from the build to the wall heat read back (#588).
#[test]
#[ignore]
fn fixed_cost_per_solve() {
    let _turn = benchmark_turn();
    let (l, h) = (32.0, 16.0);
    let mut d = domain([0.0; 3], [l, h, h], 1.0);
    d.faces.x_min = FaceCondition::Velocity { velocity: [0.05, 0.0, 0.0], profile: fieldcraft_model::Profile::Uniform };
    d.faces.x_max = FaceCondition::Pressure { pressure: 0.0, outflow: fieldcraft_model::Outflow::Convective, sigma: None };
    let obstacles = vec![obstacle("Block", cuboid([8.0, 4.0, 0.0], [16.0, 12.0, 4.0]), &CUBOID_FACES)];
    d.obstacles = vec!["Block".into()];
    d.thermal =
        Some(fieldcraft_model::FluidThermal { initial_temperature: kelvin(20.0), solids: vec![conducting("Block", 1.0)], ..Default::default() });
    let procedure = fieldcraft_model::Procedure::Fluid {
        domain: "Flow".into(),
        end_time: None,
        steps: Some(1),
        time_step: Some(1.0),
        frames: 1,
        magic: None,
        sigma: None,
        collision: None,
        turbulence: None,
        steady: None,
        walls: Default::default(),
        inlet_ramp: None,
        trace_bulk_one: false,
    };
    let m = cht_model([1.0, 0.02, 0.03], (2.0, [2.0; 3], 1.0), d, procedure);
    let (_, flow) = prepare(&m, &obstacles);
    for solve in 1..=3 {
        let start = std::time::Instant::now();
        let Some(mut gpu) = benchmark_gpu(&flow, Options::default()) else { return };
        gpu.advance(1).unwrap();
        let _ = gpu.heat().unwrap();
        println!(
            "solve {solve} on {}: {:.3} s from the build to the first step's heat (pipelines {:.3} s)",
            gpu.adapter_name(),
            start.elapsed().as_secs_f64(),
            gpu.pipeline_seconds()
        );
    }
}

/// What Smagorinsky's model costs on the GPU (#665): a periodic 128³ box stirred by a body force,
/// both collisions, with the model off and on, without and with heat, streaming as `Auto` picks;
/// the best of three runs of 1000 steps.
#[test]
#[ignore]
fn smagorinsky_cost() {
    let _turn = benchmark_turn();
    let l = 128usize;
    for collision in COLLISIONS {
        for heat in [false, true] {
            let mut rates = Vec::new();
            for turbulence in
                [None, Some(fieldcraft_model::Turbulence::Smagorinsky { constant: 0.17, prandtl: 0.9, van_driest: None, wall_model: None })]
            {
                let side = l as f64;
                let mut d = domain([0.0; 3], [side; 3], 1.0);
                for f in BoxFace::ALL {
                    *d.faces.get_mut(f) = FaceCondition::Periodic {};
                }
                d.acceleration = [1e-6, 0.0, 0.0];
                let steps = 1000;
                let p = fieldcraft_model::Procedure::Fluid {
                    domain: "Flow".into(),
                    end_time: None,
                    steps: Some(steps),
                    time_step: Some(1.0),
                    frames: 1,
                    magic: None,
                    sigma: None,
                    collision: Some(collision),
                    turbulence,
                    steady: None,
                    walls: Default::default(),
                    inlet_ramp: None,
                    trace_bulk_one: false,
                };
                let m = if heat {
                    d.thermal = Some(fieldcraft_model::FluidThermal { initial_temperature: kelvin(20.0), ..Default::default() });
                    hot_model(1.0, 1.0 / 6.0, 1.0 / 6.0, d, p)
                } else {
                    model(1.0, 1.0 / 6.0, d, p)
                };
                let (_, flow) = prepare(&m, &[]);
                let Some(mut gpu) = benchmark_gpu(&flow, Options::default()) else { return };
                gpu.advance(1).unwrap();
                // The best of three runs: a laptop's clocks wander.
                let mut rate: f64 = 0.0;
                for _ in 0..3 {
                    let start = std::time::Instant::now();
                    gpu.advance(steps).unwrap();
                    let _ = gpu.mass().unwrap();
                    rate = rate.max((gpu.fluid_cells() as f64 * steps as f64) / start.elapsed().as_secs_f64() / 1e6);
                }
                println!(
                    "{l}³ {collision:?}, heat {}, model {}: {rate:.1} M cell updates/s on {} ({})",
                    if heat { "on" } else { "off" },
                    if turbulence.is_some() { "on" } else { "off" },
                    gpu.adapter_name(),
                    if gpu.streams_in_place() { "in place" } else { "two buffers" }
                );
                rates.push(rate);
            }
            println!("  the model costs {:+.1}%", 100.0 * (rates[0] / rates[1] - 1.0));
        }
    }
}

/// What the hybrid collision, Vreman's model and dynamic σ cost on the GPU: the recursive
/// regularised collision (`rr`), the hybrid one at σ 0.99 (`hrr`), with Vreman's model
/// (`hrr+vreman`, C_s 0.18) and with dynamic σ from it (`hrr+dynamic`), on a periodic 128³ box
/// and the box with a sphere of radius 32, in place and with two buffers. Each starts from a
/// three-dimensional field of lattice speed 0.05 (so the gradient, the eddy viscosity and σ are
/// not zero), warms up one step and times 500. `FIELDCRAFT_LES_VARIANT` runs one variant only,
/// so the variants can be run alternately as separate processes (median of several).
#[test]
#[ignore]
fn les_cost() {
    use fieldcraft_model::{Collision, HrrSigma, Turbulence};
    let _turn = benchmark_turn();
    let vreman = Some(Turbulence::Vreman { constant: 0.18, prandtl: 0.9, wall_model: None });
    let variants: [(&str, Collision, Option<HrrSigma>, Option<Turbulence>); 4] = [
        ("rr", Collision::Regularized, None, None),
        ("hrr", Collision::Hrr, Some(HrrSigma::Value(0.99)), None),
        ("hrr+vreman", Collision::Hrr, Some(HrrSigma::Value(0.99)), vreman),
        ("hrr+dynamic", Collision::Hrr, Some(HrrSigma::Dynamic), vreman),
    ];
    let only = std::env::var("FIELDCRAFT_LES_VARIANT").ok();
    let l = 128usize;
    for (case, radius) in [("periodic", 0.0), ("sphere", 32.0)] {
        for &(name, collision, sigma, turbulence) in variants.iter().filter(|v| only.as_deref().is_none_or(|o| o == v.0)) {
            let side = l as f64;
            let mut d = domain([0.0; 3], [side; 3], 1.0);
            for f in BoxFace::ALL {
                *d.faces.get_mut(f) = FaceCondition::Periodic {};
            }
            d.acceleration = [1e-6, 0.0, 0.0];
            let mut obstacles = Vec::new();
            if radius > 0.0 {
                d.obstacles = vec!["Ball".into()];
                obstacles.push(obstacle("Ball", sphere([side / 2.0; 3], radius, 4), &["skin"]));
            }
            let steps = 500;
            let p = fieldcraft_model::Procedure::Fluid {
                domain: "Flow".into(),
                end_time: None,
                steps: Some(steps),
                time_step: Some(1.0),
                frames: 1,
                magic: None,
                sigma,
                collision: Some(collision),
                turbulence,
                steady: None,
                walls: Default::default(),
                inlet_ramp: None,
                trace_bulk_one: false,
            };
            let (_, mut flow) = prepare(&model(1.0, 0.002, d, p), &obstacles);
            let grid = *flow.grid();
            let k = 2.0 * std::f64::consts::PI / side;
            flow.set_equilibrium(|cell| {
                let [x, y, z] = grid.centre(cell);
                (1.0, [0.05 * (k * y).sin() * (k * z).cos(), 0.05 * (k * z).sin() * (k * x).cos(), 0.05 * (k * x).sin() * (k * y).cos()])
            });
            for (streaming, label) in [(Streaming::InPlace, "in place"), (Streaming::TwoBuffers, "two buffers")] {
                let Some(mut gpu) = benchmark_gpu(&flow, Options { streaming, profile: false }) else { return };
                gpu.advance(1).unwrap();
                let start = std::time::Instant::now();
                gpu.advance(steps).unwrap();
                let _ = gpu.mass().unwrap();
                let rate = (gpu.fluid_cells() as f64 * steps as f64) / start.elapsed().as_secs_f64() / 1e6;
                println!("LES {case} {l}³ {name} {label}: {rate:.1} M cell updates/s on {}", gpu.adapter_name());
            }
        }
    }
}
