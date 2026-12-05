//! The registered finite-volume stepper: the device zone behind `fieldcraft_fv::backend`.
mod common;

#[path = "../../fv/tests/common/mod.rs"]
mod fv_common;

use common::cases;
use common::or_skip;
use fieldcraft_fv::Error as FvError;
use fieldcraft_fv::Limits;
use fieldcraft_fv::backend::backend_factory;
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::step::State;
use fieldcraft_fv_gpu::native::Options;
use fieldcraft_fv_gpu::{GpuZone, register};
use fieldcraft_gpu::select::{Policy, gpu_required};
use fieldcraft_model::ElementKind;
use fieldcraft_model::progress::{Progress, scoped};
use fv_common::{Wrap, X0, X1, box_mesh, fluid};

fn states_equal_bits(a: &State, b: &State) -> bool {
    let bits = |s: &State| -> Vec<u64> {
        std::iter::once(s.time)
            .chain(s.density.iter().copied())
            .chain(s.momentum.iter().flatten().copied())
            .chain(s.flux.iter().copied())
            .map(f64::to_bits)
            .collect()
    };
    bits(a) == bits(b)
}

/// The registered stepper advances a case exactly as the device zone it wraps: the same device, the same work, the
/// same bits.
#[test]
fn the_gpu_stepper_matches_the_zone() {
    register();
    let case = cases::cavity();
    let limits = Limits::default();
    let boundaries = case.boundaries();
    let initial: &dyn Fn([f64; 3]) -> (f64, [f64; 3]) = &*case.initial;
    let Some(make) = backend_factory() else { panic!("register() installs the factory") };
    let mut stepper = match make(&case.mesh, &boundaries, case.fluid, case.dt, initial, &limits) {
        Ok(s) => s,
        Err(FvError::NotSupported(_)) if !gpu_required() => {
            println!("skipping: no GPU device");
            return;
        }
        Err(e) => panic!("the factory refused the cavity: {e}"),
    };
    let policy = Policy::from_env().expect("FIELDCRAFT_GPU names a policy");
    let Some(mut zone) = or_skip(GpuZone::new(&case.mesh, &boundaries, case.fluid, case.dt, initial, &limits, policy, Options::default())) else {
        return;
    };
    stepper.advance(10).expect("stepper advance");
    zone.advance(10).expect("zone advance");
    assert_eq!(stepper.steps_done(), 10);
    let via_stepper = stepper.state().expect("stepper state");
    let via_zone = zone.state().expect("zone state");
    assert!(states_equal_bits(&via_stepper, &via_zone), "the registered stepper differs from its zone");
}

/// A receiver port is refused as "not supported yet" by the registered factory, so the automatic choice falls back.
#[test]
fn the_factory_refuses_a_port_as_not_supported() {
    register();
    let make = backend_factory().expect("register() installs the factory");
    let mesh = box_mesh(ElementKind::Hex8, [1.0; 3], [4, 4, 4], Wrap { x: false, y: true, z: true }, 0.0);
    let boundaries = Boundaries::new(&mesh, vec![(X0, Condition::Port), (X1, Condition::Outflow { pressure: 0.0 })]).expect("boundaries");
    match make(&mesh, &boundaries, fluid(2.0, 0.02), 1e-3, &|_| (1.0, [0.0; 3]), &Limits::default()) {
        Err(FvError::NotSupported(_)) => {}
        Err(e) => panic!("the port should be not supported, got {e}"),
        Ok(_) => panic!("the factory built a zone with a port"),
    }
}

/// Cancelling the caller's progress stops the registered stepper's advance with `Cancelled`.
#[test]
fn cancel_reaches_the_stepper() {
    register();
    let case = cases::cavity();
    let limits = Limits::default();
    let boundaries = case.boundaries();
    let initial: &dyn Fn([f64; 3]) -> (f64, [f64; 3]) = &*case.initial;
    let Some(make) = backend_factory() else { panic!("register() installs the factory") };
    let mut stepper = match make(&case.mesh, &boundaries, case.fluid, case.dt, initial, &limits) {
        Ok(s) => s,
        Err(FvError::NotSupported(_)) if !gpu_required() => {
            println!("skipping: no GPU device");
            return;
        }
        Err(e) => panic!("the factory refused the cavity: {e}"),
    };
    let progress = Progress::new();
    progress.cancel();
    let result = scoped(Some(progress), || stepper.advance(5));
    assert_eq!(result, Err(FvError::Cancelled));
}
