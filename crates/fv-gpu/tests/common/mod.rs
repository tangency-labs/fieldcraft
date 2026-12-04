//! Shared set-up of the device tests.
#![allow(dead_code)]

pub mod bound;
pub mod cases;
pub mod matrix;
pub mod num;
pub mod twin;

use fieldcraft_fv_gpu::Error;
use fieldcraft_fv_gpu::native::{Device, Options};
use fieldcraft_fv_gpu::tables::Tables;
use fieldcraft_gpu::select::{Policy, gpu_required};

/// The value of a device set-up. `None` (with a note) only when there is no device and none is required; every
/// other failure panics, so a required device or a failed set-up never becomes a pass.
pub fn or_skip<T>(opened: Result<T, Error>) -> Option<T> {
    match opened {
        Ok(value) => Some(value),
        Err(Error::NoDevice) if !gpu_required() => {
            println!("skipping: no GPU device");
            None
        }
        Err(error) => panic!("GPU set-up failed: {error}"),
    }
}

/// The device of `tables` on the adapter `FIELDCRAFT_GPU` picks ([`or_skip`]).
pub fn open(tables: &Tables, options: Options) -> Option<Device> {
    let policy = Policy::from_env().expect("FIELDCRAFT_GPU names a policy");
    or_skip(Device::open(tables, policy, options))
}

/// A fixed-seed stream of f32 in [-1, 1).
pub struct Lcg(pub u64);

impl Lcg {
    pub fn next_unit(&mut self) -> f32 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 40) as f32) / (1u32 << 23) as f32 - 1.0
    }

    /// `count` values.
    pub fn take(&mut self, count: usize) -> Vec<f32> {
        (0..count).map(|_| self.next_unit()).collect()
    }
}
