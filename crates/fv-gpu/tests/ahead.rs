//! The zone's steps that do not wait for the device: the status check a chunk late and the staged state copy.
mod common;

#[path = "../../fv/tests/common/mod.rs"]
mod fv_common;

use common::cases::{self, Case};
use common::or_skip;
use fieldcraft_fv::step::State;
use fieldcraft_fv::{Error as FvError, Limits};
use fieldcraft_fv_gpu::native::{Field, Options};
use fieldcraft_fv_gpu::{Error, GpuZone};
use fieldcraft_gpu::select::Policy;

fn zone_of(case: &Case) -> Option<GpuZone> {
    let policy = Policy::from_env().expect("FIELDCRAFT_GPU names a policy");
    or_skip(GpuZone::new(&case.mesh, &case.boundaries(), case.fluid, case.dt, &*case.initial, &Limits::default(), policy, Options::default()))
}

fn bits(s: &State) -> Vec<u64> {
    s.density.iter().copied().chain(s.momentum.iter().flatten().copied()).chain(s.flux.iter().copied()).chain([s.time]).map(f64::to_bits).collect()
}

/// `advance_ahead` reaches the same bits as `advance`, over chunks of uneven length.
#[test]
fn advancing_ahead_gives_the_same_state() {
    let case = cases::ramped_channel();
    let Some(mut ahead) = zone_of(&case) else { return };
    let mut strict = zone_of(&case).expect("second zone");
    for steps in [1, 7, 70, 3] {
        ahead.advance_ahead(steps).expect("ahead");
        strict.advance(steps).expect("strict");
    }
    assert_eq!(bits(&ahead.take_state().expect("take")), bits(&strict.state().expect("state")));
}

/// A non-finite run is reported by `advance_ahead` within one chunk of the one `advance` stops after, and by the state
/// that follows when its last chunk was the bad one.
#[test]
fn a_non_finite_run_is_reported_one_chunk_late() {
    let case = cases::taylor_green();
    let Some(mut zone) = zone_of(&case) else { return };
    zone.advance(2).expect("advance");
    let mut cells = zone.device().read(Field::State(0)).expect("read");
    cells[4 * zone.layout().slot_of_cell()[0] as usize] = f32::NAN;
    zone.device().write(Field::State(0), &cells).expect("write");
    let error = zone.advance_ahead(200).expect_err("a NaN must stop the run");
    assert!(matches!(error, Error::Fv(FvError::Unstable(_))), "{error}");
    assert_eq!(zone.steps_done(), 2 + 128);

    let Some(mut last) = zone_of(&case) else { return };
    last.advance(2).expect("advance");
    last.device().write(Field::State(0), &cells).expect("write");
    last.advance_ahead(1).expect("the check of the only chunk is still pending");
    let error = last.take_state().expect_err("the state settles the check");
    assert!(matches!(error, Error::Fv(FvError::Unstable(_))), "{error}");
}

/// A requested state is the state at the request, whatever ran after it, and equals the synchronous read.
#[test]
fn a_requested_state_is_the_state_at_the_request() {
    let case = cases::ramped_channel();
    let Some(mut zone) = zone_of(&case) else { return };
    zone.advance_ahead(10).expect("advance");
    let synchronous = zone.state().expect("state");
    zone.request_state().expect("request");
    zone.advance_ahead(20).expect("advance past the request");
    let staged = zone.take_state().expect("take");
    assert_eq!(bits(&staged), bits(&synchronous));
    let now = zone.take_state().expect("the state now");
    assert_eq!(now.time.to_bits(), zone.state().expect("state").time.to_bits());
    assert_ne!(bits(&now), bits(&staged));
}
