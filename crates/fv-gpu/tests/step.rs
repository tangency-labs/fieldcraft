//! The device step against the CPU step, and the zone's refusals and limits.
mod common;

#[path = "../../fv/tests/common/mod.rs"]
mod fv_common;

use common::bound::{gradient_norm, imposed_of, max_stencil, step_errors};
use common::cases::{self, Case};
use common::matrix::apply;
use common::or_skip;
use fieldcraft_fv::boundary::{Boundaries, Condition, Start};
use fieldcraft_fv::pressure::mass;
use fieldcraft_fv::step::{Fluid, Solver, State};
use fieldcraft_fv::{Error as FvError, Limits};
use fieldcraft_fv_gpu::layout::NO_CELL;
use fieldcraft_fv_gpu::native::{Field, Options};
use fieldcraft_fv_gpu::tables::TAU;
use fieldcraft_fv_gpu::{Error, GpuZone};
use fieldcraft_gpu::select::{Policy, gpu_required};
use fieldcraft_model::ElementKind;
use fieldcraft_model::progress::{Progress, scoped};
use fv_common::{Wrap, X0, X1, Y0, Y1, box_mesh, fluid, max_abs};

/// The case's zone on the device `FIELDCRAFT_GPU` picks. `None` (with a note) only when there is no device and none
/// is required; every other failure panics.
fn zone_of(case: &Case, limits: &Limits) -> Option<GpuZone> {
    let policy = Policy::from_env().expect("FIELDCRAFT_GPU names a policy");
    or_skip(GpuZone::new(&case.mesh, &case.boundaries(), case.fluid, case.dt, &*case.initial, limits, policy, Options::default()))
}

fn mass_of(case: &Case, state: &State) -> f64 {
    case.mesh.volumes().iter().zip(&state.density).map(|(v, r)| v * r).sum()
}

fn run(case: &Case) {
    let limits = Limits::default();
    let boundaries = case.boundaries();
    let mesh = &case.mesh;
    let Some(mut zone) = zone_of(case, &limits) else { return };
    let mut solver = Solver::new(mesh, &boundaries, case.fluid, case.dt, &*case.initial, &limits).expect("solver");
    let viscous_dt = Solver::viscous_time_step(mesh, &boundaries, &case.fluid).expect("viscous limit");
    let k_grad = gradient_norm(mesh, &boundaries).expect("gradient norm");
    let stencil = max_stencil(mesh, &boundaries).expect("stencil size");
    let rho_ref = case.fluid.density;
    let masses = mass(mesh, case.fluid.sound_speed, case.dt);
    let cell_of_slot = zone.layout().cell_of_slot().to_vec();

    let initial = solver.state().clone();
    let mass_before = mass_of(case, &initial);
    let rho_prime = |s: &State| max_abs(s.density.iter().map(|r| r - rho_ref));
    let m_max = |s: &State| max_abs(s.momentum.iter().flatten().copied());
    let mut b_rho = TAU * rho_prime(&initial);
    let mut b_m = TAU * m_max(&initial);
    let (mut worst_rho, mut worst_m, mut worst_delta) = (0.0f64, 0.0f64, 0.0f64);
    let mut last = (0.0, 0.0);
    let mut earlier: Option<State> = None;
    for n in 0..case.steps {
        let before = solver.state().clone();
        solver.step().expect("cpu step");
        zone.advance(1).expect("gpu step");
        let after = solver.state();
        let ours = zone.state().expect("gpu state");

        let device = zone.device();
        let mut b = vec![0.0; mesh.cells()];
        let mut x = vec![0.0; mesh.cells()];
        let (rhs, xa) = (device.read(Field::Rhs).expect("rhs"), device.read(Field::Xa).expect("xa"));
        for (slot, &cell) in cell_of_slot.iter().enumerate() {
            if cell != NO_CELL {
                b[cell as usize] = f64::from(rhs[slot]);
                x[cell as usize] = f64::from(xa[slot]);
            }
        }
        let ax = apply(mesh, &boundaries, &masses, &x);
        let delta_s = max_abs(b.iter().zip(&ax).zip(&masses).map(|((b, ax), m)| (b - ax) / m));
        worst_delta = worst_delta.max(delta_s / max_abs(x.iter().copied()).max(f64::MIN_POSITIVE));
        let imposed = imposed_of(mesh, &boundaries, case.dt, &before, earlier.as_ref());
        let (e_rho, e_m) = step_errors(TAU, mesh, &case.fluid, case.dt, viscous_dt, k_grad, stencil, &before, after, delta_s, &imposed);
        b_rho += e_rho;
        b_m += e_m;

        for (c, (g, r)) in ours.density.iter().zip(&after.density).enumerate() {
            let d = (g - r).abs();
            assert!(
                d <= b_rho,
                "{}: step {n}, cell {c}: ρ gpu {g:e}, cpu {r:e}, |Δ| {d:e} past {b_rho:e} (ε_ρ sum, B_ρ0 {:e})",
                case.name,
                TAU * rho_prime(&initial)
            );
            worst_rho = worst_rho.max(d / b_rho);
        }
        for (c, (g, r)) in ours.momentum.iter().zip(&after.momentum).enumerate() {
            for k in 0..3 {
                let d = (g[k] - r[k]).abs();
                assert!(d <= b_m, "{}: step {n}, cell {c}, component {k}: m gpu {:e}, cpu {:e}, |Δ| {d:e} past {b_m:e}", case.name, g[k], r[k]);
                worst_m = worst_m.max(d / b_m);
            }
        }
        last = (b_rho, b_m);
        earlier = Some(before);
    }
    let end = zone.state().expect("gpu state");
    let speed = max_abs(solver.state().momentum.iter().flatten().copied()) / rho_ref;
    println!(
        "{} on {}: ρ_line {:.3}, k {}, bound/ρ_ref {:.2e} (/ρ_ref·U {:.2e}), measured/bound ρ′ {:.2e} m {:.2e}, largest δ_s/max|x̂| {:.2e}, mass {:.9e} -> {:.9e}",
        case.name,
        zone.device().adapter_name(),
        zone.rho(),
        zone.iterations(),
        last.0 / rho_ref,
        last.0 / (rho_ref * speed.max(f64::MIN_POSITIVE)),
        worst_rho,
        worst_m,
        worst_delta,
        mass_before,
        mass_of(case, &end)
    );
}

#[test]
fn the_step_follows_the_cpu() {
    for case in cases::all() {
        run(&case);
    }
}

fn states_equal_bits(a: &State, b: &State) -> bool {
    let bits = |s: &State| -> Vec<u64> {
        s.density.iter().copied().chain(s.momentum.iter().flatten().copied()).chain(s.flux.iter().copied()).map(f64::to_bits).collect()
    };
    bits(a) == bits(b)
}

/// Advancing `total` steps in one call, in single steps and in two chunks (`split` then the rest) gives the same bits.
fn chunks_agree(case: &Case, split: u64, total: u64) {
    let limits = Limits::default();
    let Some(mut once) = zone_of(case, &limits) else { return };
    let mut single = zone_of(case, &limits).expect("second zone");
    let mut uneven = zone_of(case, &limits).expect("third zone");
    once.advance(total).expect("one call");
    for _ in 0..total {
        single.advance(1).expect("1");
    }
    uneven.advance(split).expect("first chunk");
    uneven.advance(total - split).expect("second chunk");
    let (a, b, c) = (once.state().expect("state"), single.state().expect("state"), uneven.state().expect("state"));
    assert!(states_equal_bits(&a, &b), "{}: one call differs from single steps", case.name);
    assert!(states_equal_bits(&a, &c), "{}: one call differs from {split} + {}", case.name, total - split);
}

/// Advancing in one call, in single steps and in uneven chunks gives the same bits. The ramped channel's clock runs
/// across the chunk boundary: a clock written once per submission fails it.
#[test]
fn chunks_do_not_change_the_result() {
    chunks_agree(&cases::taylor_green(), 7, 20);
    chunks_agree(&cases::ramped_channel(), 7, 40);
}

/// Two fresh zones of the cavity give the same bits after 40 steps.
#[test]
fn two_runs_are_bit_identical() {
    let case = cases::cavity();
    let limits = Limits::default();
    let Some(mut a) = zone_of(&case, &limits) else { return };
    let mut b = zone_of(&case, &limits).expect("second zone");
    a.advance(40).expect("advance");
    b.advance(40).expect("advance");
    assert!(states_equal_bits(&a.state().expect("state"), &b.state().expect("state")));
}

/// A receiver port is refused with "not supported yet", before any device is opened.
#[test]
fn a_port_is_not_supported_yet() {
    let mesh = box_mesh(ElementKind::Hex8, [1.0; 3], [4, 4, 4], Wrap { x: false, y: true, z: true }, 0.0);
    let boundaries = Boundaries::new(&mesh, vec![(X0, Condition::Port), (X1, Condition::Outflow { pressure: 0.0 })]).expect("boundaries");
    let result = GpuZone::new(&mesh, &boundaries, fluid(2.0, 0.02), 1e-3, &|_| (1.0, [0.0; 3]), &Limits::default(), Policy::Auto, Options::default());
    match result {
        Err(error) => assert!(error.to_string().starts_with("not supported yet"), "port: {error}"),
        Ok(_) => panic!("port: the zone was built"),
    }
}

/// A slip wall is refused with "not supported yet", by name, before any device is opened.
#[test]
fn a_slip_wall_is_not_supported_yet() {
    let mesh = box_mesh(ElementKind::Hex8, [1.0; 3], [4, 4, 4], Wrap { x: true, y: false, z: true }, 0.0);
    let boundaries = Boundaries::new(&mesh, vec![(Y0, Condition::wall([0.0; 3])), (Y1, Condition::Slip)]).expect("boundaries");
    let result = GpuZone::new(&mesh, &boundaries, fluid(2.0, 0.02), 1e-3, &|_| (1.0, [0.0; 3]), &Limits::default(), Policy::Auto, Options::default());
    match result {
        Err(error) => assert!(error.to_string().starts_with("not supported yet: a slip wall on patch"), "slip: {error}"),
        Ok(_) => panic!("slip: the zone was built"),
    }
}

/// Started inflows of different start-up times are refused with "not supported yet": one clock serves a zone.
#[test]
fn inflows_of_different_start_up_times_are_refused() {
    let mesh = box_mesh(ElementKind::Hex8, [1.0; 3], [4, 4, 4], Wrap { x: false, y: false, z: true }, 0.0);
    let started = |ramp: f64| Condition::Inflow { velocity: Box::new(|_: [f64; 3]| [1.0, 0.0, 0.0]), start: Some(Start { ramp, gust: [0.0; 3] }) };
    let boundaries = Boundaries::new(
        &mesh,
        vec![(X0, started(1.0)), (Y0, started(2.0)), (X1, Condition::Outflow { pressure: 0.0 }), (Y1, Condition::wall([0.0; 3]))],
    )
    .expect("boundaries");
    let result = GpuZone::new(&mesh, &boundaries, fluid(2.0, 0.02), 1e-3, &|_| (1.0, [0.0; 3]), &Limits::default(), Policy::Auto, Options::default());
    match result {
        Err(error) => assert!(error.to_string().starts_with("not supported yet"), "{error}"),
        Ok(_) => panic!("the zone was built with two start-up times"),
    }
}

/// A momentum value that is not finite stops the run with an error, not a result.
#[test]
fn a_value_that_is_not_finite_stops_the_run() {
    let case = cases::taylor_green();
    let Some(mut zone) = zone_of(&case, &Limits::default()) else { return };
    zone.advance(2).expect("advance");
    let mut cells = zone.device().read(Field::State(0)).expect("read");
    let slot = zone.layout().slot_of_cell()[0] as usize;
    cells[4 * slot] = f32::NAN;
    zone.device().write(Field::State(0), &cells).expect("write");
    let error = zone.advance(1).expect_err("a NaN must stop the run");
    assert!(error.to_string().contains("stopped being finite"), "{error}");
}

/// The step limit is kept: the run stops at `max_steps` with a limit error.
#[test]
fn the_step_limit_is_kept() {
    let case = cases::taylor_green();
    let limits = Limits { max_steps: 3, ..Limits::default() };
    let Some(mut zone) = zone_of(&case, &limits) else { return };
    zone.advance(3).expect("three steps");
    assert!(matches!(zone.advance(1), Err(Error::Fv(FvError::Limit(_)))));
}

/// A run that goes non-finite stops after the submission that did it, not after every queued chunk.
#[test]
fn a_non_finite_run_stops_after_its_chunk() {
    let case = cases::taylor_green();
    let Some(mut zone) = zone_of(&case, &Limits::default()) else { return };
    zone.advance(2).expect("advance");
    let mut cells = zone.device().read(Field::State(0)).expect("read");
    let slot = zone.layout().slot_of_cell()[0] as usize;
    cells[4 * slot] = f32::NAN;
    zone.device().write(Field::State(0), &cells).expect("write");
    zone.advance(200).expect_err("a NaN must stop the run");
    assert_eq!(zone.steps_done(), 2 + 64);
}

/// A cancelled command stops the run between submissions: the first step's chunk, then the cancel error.
#[test]
fn a_cancelled_run_stops_between_chunks() {
    let case = cases::taylor_green();
    let Some(mut zone) = zone_of(&case, &Limits::default()) else { return };
    let progress = Progress::new();
    let result = scoped(Some(progress.clone()), || {
        progress.cancel();
        zone.advance(200)
    });
    assert!(matches!(result, Err(Error::Cancelled(_))), "{result:?}");
    assert_eq!(zone.steps_done(), 1);
}

/// What the device cannot hold in single precision is refused at upload, naming it: a reference density past f32's range
/// (a constant), and an initial density whose deviation from it is past that range (the state).
#[test]
fn values_past_single_precision_are_refused() {
    let case = cases::taylor_green();
    let policy = Policy::from_env().expect("FIELDCRAFT_GPU names a policy");
    let open = |fluid: Fluid, initial: &dyn Fn([f64; 3]) -> (f64, [f64; 3])| {
        GpuZone::new(&case.mesh, &case.boundaries(), fluid, case.dt, initial, &Limits::default(), policy, Options::default())
    };
    let heavy = Fluid { density: 1e39, ..case.fluid };
    match open(heavy, &|_| (1e39, [0.0; 3])) {
        Err(Error::NoDevice) if !gpu_required() => return,
        Err(Error::Invalid(m)) => assert!(m.contains("rho_ref") && m.contains("single precision"), "{m}"),
        other => panic!("a reference density past f32 opened: {:?}", other.map(|_| ())),
    }
    match open(case.fluid, &|_| (1e39, [0.0; 3])) {
        Err(Error::Invalid(m)) => assert!(m.contains("single precision"), "{m}"),
        other => panic!("a density past f32 opened: {:?}", other.map(|_| ())),
    }
}
