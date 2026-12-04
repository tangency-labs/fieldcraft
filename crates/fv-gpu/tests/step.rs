//! The device step against the CPU step (x3 §5 T4, T5), and the zone's refusals and limits.
mod common;

#[path = "../../fv/tests/common/mod.rs"]
mod fv_common;

use common::bound::{gradient_norm, step_errors};
use common::cases::{self, Case};
use common::matrix::{apply, mass};
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::step::{Solver, State};
use fieldcraft_fv::{Error as FvError, Limits};
use fieldcraft_fv_gpu::layout::NO_CELL;
use fieldcraft_fv_gpu::native::{Field, Options};
use fieldcraft_fv_gpu::{Error, GpuZone};
use fieldcraft_gpu::select::{Policy, gpu_required};
use fieldcraft_model::ElementKind;
use fv_common::{Wrap, X0, X1, box_mesh, fluid};

/// The f32 unit round-off: the device's arithmetic.
const U: f64 = 1.0 / (1u64 << 24) as f64;

fn max_abs(values: impl IntoIterator<Item = f64>) -> f64 {
    values.into_iter().fold(0.0, |a, x| a.max(x.abs()))
}

/// The case's zone on the device `FIELDCRAFT_GPU` picks. `None` (with a note) only when there is no device and none
/// is required; every other failure panics.
fn zone_of(case: &Case, limits: &Limits) -> Option<GpuZone> {
    let policy = Policy::from_env().expect("FIELDCRAFT_GPU names a policy");
    match GpuZone::new(&case.mesh, &case.boundaries(), case.fluid, case.dt, &*case.initial, limits, policy, Options::default()) {
        Ok(zone) => Some(zone),
        Err(Error::NoDevice) if !gpu_required() => {
            println!("skipping: no GPU device");
            None
        }
        Err(error) => panic!("GPU set-up failed: {error}"),
    }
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
    let rho_ref = case.fluid.density;
    let masses = mass(mesh, case.fluid.sound_speed, case.dt);
    let cell_of_slot = zone.tables().layout.cell_of_slot().to_vec();

    let initial = solver.state().clone();
    let mass_before = mass_of(case, &initial);
    let rho_prime = |s: &State| max_abs(s.density.iter().map(|r| r - rho_ref));
    let m_max = |s: &State| max_abs(s.momentum.iter().flatten().copied());
    let mut b_rho = U * rho_prime(&initial);
    let mut b_m = U * m_max(&initial);
    let (mut worst_rho, mut worst_m, mut worst_delta) = (0.0f64, 0.0f64, 0.0f64);
    let mut last = (0.0, 0.0);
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
        let delta_s = b.iter().zip(&ax).zip(&masses).fold(0.0f64, |a, ((b, ax), m)| a.max((b - ax).abs() / m));
        worst_delta = worst_delta.max(delta_s / max_abs(x.iter().copied()).max(f64::MIN_POSITIVE));
        let (e_rho, e_m) = step_errors(U, mesh, &case.fluid, case.dt, viscous_dt, k_grad, &before, after, delta_s);
        b_rho += e_rho;
        b_m += e_m;

        for (c, (g, r)) in ours.density.iter().zip(&after.density).enumerate() {
            let d = (g - r).abs();
            assert!(
                d <= b_rho,
                "{}: step {n}, cell {c}: ρ gpu {g:e}, cpu {r:e}, |Δ| {d:e} past {b_rho:e} (ε_ρ sum, B_ρ0 {:e})",
                case.name,
                U * rho_prime(&initial)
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

/// Advancing in one call, in single steps and in two uneven chunks gives the same bits.
#[test]
fn chunks_do_not_change_the_result() {
    let case = cases::taylor_green();
    let limits = Limits::default();
    let Some(mut once) = zone_of(&case, &limits) else { return };
    let mut single = zone_of(&case, &limits).expect("second zone");
    let mut split = zone_of(&case, &limits).expect("third zone");
    once.advance(20).expect("20");
    for _ in 0..20 {
        single.advance(1).expect("1");
    }
    split.advance(7).expect("7");
    split.advance(13).expect("13");
    let (a, b, c) = (once.state().expect("state"), single.state().expect("state"), split.state().expect("state"));
    assert!(states_equal_bits(&a, &b), "one call differs from single steps");
    assert!(states_equal_bits(&a, &c), "one call differs from 7 + 13");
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

/// An inflow and a receiver port are refused with "not supported yet", before any device is opened.
#[test]
fn an_inflow_and_a_port_are_not_supported_yet() {
    let mesh = box_mesh(ElementKind::Hex8, [1.0; 3], [4, 4, 4], Wrap { x: false, y: true, z: true }, 0.0);
    for (name, inlet) in [("inflow", Condition::Inflow { velocity: Box::new(|_, _| [1.0, 0.0, 0.0]) }), ("port", Condition::Port)] {
        let boundaries = Boundaries::new(&mesh, vec![(X0, inlet), (X1, Condition::Outflow { pressure: 0.0 })]).expect("boundaries");
        let result =
            GpuZone::new(&mesh, &boundaries, fluid(2.0, 0.02), 1e-3, &|_| (1.0, [0.0; 3]), &Limits::default(), Policy::Auto, Options::default());
        match result {
            Err(error) => assert!(error.to_string().starts_with("not supported yet"), "{name}: {error}"),
            Ok(_) => panic!("{name}: the zone was built"),
        }
    }
}

/// A momentum value that is not finite stops the run with an error, not a result.
#[test]
fn a_value_that_is_not_finite_stops_the_run() {
    let case = cases::taylor_green();
    let Some(mut zone) = zone_of(&case, &Limits::default()) else { return };
    zone.advance(2).expect("advance");
    let mut cells = zone.device().read(Field::State(0)).expect("read");
    let slot = zone.tables().layout.slot_of_cell()[0] as usize;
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
