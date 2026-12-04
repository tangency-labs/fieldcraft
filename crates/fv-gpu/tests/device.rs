//! The device machinery: fields, the state check, the calibration copy.
mod common;

#[path = "../../fv/tests/common/mod.rs"]
mod fv_common;

use fieldcraft_fv::Limits;
use fieldcraft_fv::boundary::Boundaries;
use fieldcraft_fv_gpu::Error;
use fieldcraft_fv_gpu::native::{Device, Dispatch, Field, Options, Over};
use fieldcraft_fv_gpu::tables::Tables;
use fieldcraft_gpu::select::{self, Policy};
use fieldcraft_model::ElementKind;

const CHECK: Dispatch = Dispatch { kernel: "check_state", bind: 0, over: Over::Slots };

/// A fully periodic hex box of `n` cells a side with the step of half the viscous limit.
fn tables_of(n: usize) -> Tables {
    let mesh = fv_common::box_mesh(ElementKind::Hex8, [1.0; 3], [n; 3], fv_common::ALL, 0.0);
    let boundaries = Boundaries::new(&mesh, Vec::new()).expect("boundaries");
    let fluid = fv_common::fluid(2.0, 0.02);
    let dt = 0.5 * fieldcraft_fv::step::Solver::viscous_time_step(&mesh, &boundaries, &fluid).expect("viscous limit");
    Tables::new(&mesh, &boundaries, fluid, dt, &Limits::default()).expect("tables")
}

fn tables() -> Tables {
    tables_of(4)
}

/// A fixed-seed stream of values in [-1, 1).
fn lcg(count: usize, seed: u64) -> Vec<f32> {
    let mut s = seed;
    (0..count)
        .map(|_| {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((s >> 40) as f32) / (1u32 << 23) as f32 - 1.0
        })
        .collect()
}

/// Every field reads back the bits written; a wrong length is `Invalid`.
#[test]
fn fields_round_trip() {
    let t = tables();
    let Some(device) = common::open(&t, Options::default()) else { return };
    let fields = [
        (Field::State(0), 4 * t.slots),
        (Field::State(1), 4 * t.slots),
        (Field::Flux(0), t.faces),
        (Field::Flux(1), t.faces),
        (Field::Grad, 16 * t.slots),
        (Field::Pred, 16 * t.slots),
        (Field::Own, 16 * t.slots),
        (Field::Rhs, t.slots),
        (Field::Xa, t.slots),
        (Field::Xb, t.slots),
        (Field::Yy, t.slots),
    ];
    for (k, (field, count)) in fields.into_iter().enumerate() {
        let values = lcg(count, 17 + k as u64);
        device.write(field, &values).expect("write");
        let back = device.read(field).expect("read");
        assert!(values.iter().zip(&back).all(|(a, b)| a.to_bits() == b.to_bits()), "{field:?}");
        assert!(matches!(device.write(field, &values[1..]), Err(Error::Invalid(_))), "{field:?}");
    }
}

/// `check_state` flags a NaN, an infinity and a non-positive density, and the status clears when read.
#[test]
fn check_state_flags_bad_values() {
    let t = tables();
    let Some(device) = common::open(&t, Options::default()) else { return };
    let rho_ref = t.constants.rho_ref as f32;
    let mut good = lcg(4 * t.slots, 5);
    for cell in good.chunks_mut(4) {
        cell[3] = 0.0;
    }
    let check = |values: &[f32]| {
        device.write(Field::State(1), values).expect("write");
        device.run(&[CHECK]).expect("run");
        device.take_status().expect("status")
    };
    assert_eq!(check(&good), 0);
    for (what, at, value) in [("NaN", 1, f32::NAN), ("negative density", 3, -2.0 * rho_ref), ("infinity", 2, f32::INFINITY)] {
        let mut bad = good.clone();
        bad[4 * 3 + at] = value;
        assert_ne!(check(&bad), 0, "{what}");
    }
    assert_eq!(device.take_status().expect("status"), 0, "the status clears");
}

/// The calibration `copy` copies `cal_a` to `cal_b` and, profiled, is timed (64 passes: Metal reads zero ticks across one short pass).
#[test]
fn copy_copies() {
    let t = tables_of(32);
    let Some((adapter, _)) = select::adapter(Policy::from_env().expect("policy")).expect("adapter") else {
        println!("skipping: no GPU device");
        return;
    };
    if !adapter.features().contains(fieldcraft_gpu::wgpu::Features::TIMESTAMP_QUERY) {
        println!("skipping: the adapter has no timestamp queries");
        return;
    }
    let Some(device) = common::open(&t, Options { profile: true }) else { return };
    let values = lcg(4 * t.slots, 9);
    device.write(Field::CalA, &values).expect("write");
    let repeats = 64;
    device.run(&vec![Dispatch { kernel: "copy", bind: 0, over: Over::Slots }; repeats]).expect("run");
    let back = device.read(Field::CalB).expect("read");
    assert!(values.iter().zip(&back).all(|(a, b)| a.to_bits() == b.to_bits()));
    let times = device.kernel_times().expect("profiling");
    let copy = times.get("copy").expect("copy timed");
    println!("copy: {} dispatches, {:e} s", copy.dispatches, copy.seconds);
    assert_eq!(copy.dispatches, repeats as u64);
    assert!(copy.seconds > 0.0, "{}", copy.seconds);
}

/// The CPU policy has no device: its own error.
#[test]
fn no_device_is_its_own_error() {
    assert!(matches!(Device::open(&tables(), Policy::Cpu, Options::default()), Err(Error::NoDevice)));
}
