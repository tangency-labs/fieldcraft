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

/// The zone on the device `FIELDCRAFT_GPU` picks. `None` (with a note) only when there is no device and none is
/// required; every other failure panics, so a required device or a failed set-up never becomes a pass.
pub fn open(tables: &Tables, options: Options) -> Option<Device> {
    let policy = Policy::from_env().expect("FIELDCRAFT_GPU names a policy");
    match Device::open(tables, policy, options) {
        Ok(device) => Some(device),
        Err(Error::NoDevice) if !gpu_required() => {
            println!("skipping: no GPU device");
            None
        }
        Err(error) => panic!("GPU set-up failed: {error}"),
    }
}
