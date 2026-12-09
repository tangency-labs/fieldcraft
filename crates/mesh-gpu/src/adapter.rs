//! What both devices share: the adapter and compute device they open, and how long they wait.

use std::sync::Arc;
use std::time::Duration;

use fieldcraft_gpu::compute::{self, ComputeDevice, Request};
use fieldcraft_gpu::select::{self, Policy};
use fieldcraft_mesh::{Error, Result};

/// How long one wait for the device may take before the work gives up on it.
pub(crate) const DEVICE_TIMEOUT: Duration = Duration::from_secs(120);

/// The compute device `policy` picks, opened for `storage_buffers` bindings per stage, and the
/// adapter's name for reports. Without an adapter the error says "no GPU device" and then
/// `instead` (what to do); other failures go through `fail`.
pub(crate) fn open(policy: Policy, storage_buffers: u32, instead: &str, fail: impl Fn(String) -> Error) -> Result<(Arc<ComputeDevice>, String)> {
    let Some((adapter, tier)) = select::adapter(policy).map_err(|e| fail(e.to_string()))? else {
        let why = if policy == Policy::Cpu { format!("{}=cpu", select::ENV) } else { format!("no adapter matches {}={policy:?}", select::ENV) };
        return Err(Error::Invalid(format!("{why}: no GPU device; {instead}")));
    };
    let info = adapter.get_info();
    let (compute, _) = compute::open(&adapter, Request { features: wgpu::Features::empty(), storage_buffers }).map_err(|e| fail(e.to_string()))?;
    let name = format!("{}{}", info.name, if tier == select::Tier::Software { " (software)" } else { "" });
    Ok((compute, name))
}
