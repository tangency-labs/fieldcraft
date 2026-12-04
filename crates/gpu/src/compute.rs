//! The process's compute devices, one per adapter and feature set, shared by every solver. A device is
//! opened with the adapter's buffer sizes and the most storage buffers per compute stage any solver asked
//! for, at least WebGPU's default; a later request for more reopens it with the larger count. What a solver
//! compiles for a device lives in the device's cache ([`ComputeDevice::with_cache`]) and goes with it.

use std::any::Any;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex, PoisonError};
use std::time::Duration;

use crate::{GpuError, Result};

/// What a solver needs from a compute device.
#[derive(Clone, Copy, Debug)]
pub struct Request {
    pub features: wgpu::Features,
    /// Storage bindings the solver's busiest compute stage uses.
    pub storage_buffers: u32,
}

/// An open compute device with its queue, shared by every solver that asks for it.
pub struct ComputeDevice {
    key: String,
    device: wgpu::Device,
    queue: wgpu::Queue,
    /// Set by the device-lost callback: the next request opens a new device.
    lost: Arc<AtomicBool>,
    features: wgpu::Features,
    storage_buffers: u32,
    /// One value per type, made by the solvers that use this device (their compiled kernels).
    cache: Mutex<Vec<Box<dyn Any + Send>>>,
}

impl ComputeDevice {
    /// Runs `f` on this device's value of type `T`, made with `T::default()` on first use. Calls on one
    /// device are serialised.
    pub fn with_cache<T: Any + Default + Send, R>(&self, f: impl FnOnce(&mut T) -> R) -> R {
        let mut cache = self.cache.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some(value) = cache.iter_mut().find_map(|v| v.downcast_mut::<T>()) {
            return f(value);
        }
        let mut value = Box::new(T::default());
        let out = f(&mut value);
        cache.push(value);
        out
    }

    pub fn device(&self) -> &wgpu::Device {
        &self.device
    }

    pub fn queue(&self) -> &wgpu::Queue {
        &self.queue
    }

    pub fn is_lost(&self) -> bool {
        self.lost.load(Ordering::Acquire)
    }

    pub fn storage_buffers(&self) -> u32 {
        self.storage_buffers
    }

    /// `size` bytes of `src` from `offset` back to the host, bounded by `timeout`. The copy's
    /// size is rounded as [`readback_size`] rounds it.
    pub fn read(&self, src: &wgpu::Buffer, offset: u64, size: u64, timeout: Duration) -> Result<Vec<u8>> {
        let enc = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("fieldcraft readback") });
        self.read_after(enc, src, offset, size, timeout)
    }

    /// [`ComputeDevice::read`] with the copy recorded after the work already in `enc`, submitted with it.
    pub fn read_after(&self, mut enc: wgpu::CommandEncoder, src: &wgpu::Buffer, offset: u64, size: u64, timeout: Duration) -> Result<Vec<u8>> {
        if !offset.is_multiple_of(wgpu::COPY_BUFFER_ALIGNMENT) {
            return Err(compute_error(format!("a readback from offset {offset} bytes is not a multiple of {} bytes", wgpu::COPY_BUFFER_ALIGNMENT)));
        }
        let size = readback_size(offset, size, src.size())
            .ok_or_else(|| compute_error(format!("a readback of {size} bytes at offset {offset} from a buffer of {} bytes", src.size())))?;
        if size == 0 {
            self.queue.submit([enc.finish()]);
            return Ok(Vec::new());
        }
        let staging = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("fieldcraft readback"),
            size,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        enc.copy_buffer_to_buffer(src, offset, &staging, 0, size);
        let copied = self.queue.submit([enc.finish()]);
        let slice = staging.slice(..);
        let (tx, rx) = std::sync::mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        // Bounded. Another solver's poll on the shared device may collect this mapping's callback, so the
        // callback itself is waited for; each poll waits for this copy's submission only.
        wait_for_readback(&rx, timeout, |left| {
            self.device
                .poll(wgpu::PollType::Wait { submission_index: Some(copied.clone()), timeout: Some(left) })
                .map(|_| ())
                .map_err(|e| compute_error(format!("the device did not answer within {} s: {e}", timeout.as_secs())))
        })?;
        let bytes = slice.get_mapped_range().map_err(compute_error)?.to_vec();
        staging.unmap();
        Ok(bytes)
    }

    /// `count` single-precision values from `offset`, as [`ComputeDevice::read`].
    pub fn read_f32(&self, src: &wgpu::Buffer, offset: u64, count: usize, timeout: Duration) -> Result<Vec<f32>> {
        let bytes = self.read(src, offset, 4 * count as u64, timeout)?;
        Ok(bytes.as_chunks::<4>().0.iter().take(count).map(|b| f32::from_le_bytes(*b)).collect())
    }

    /// Runs `build` with an out-of-memory and a validation error scope around it; the first error
    /// the scopes caught is returned instead of `build`'s value.
    pub fn scoped<T>(&self, build: impl FnOnce(&wgpu::Device) -> T) -> Result<T> {
        let scopes = [wgpu::ErrorFilter::OutOfMemory, wgpu::ErrorFilter::Validation].map(|f| self.device.push_error_scope(f));
        let value = build(&self.device);
        for scope in scopes.into_iter().rev() {
            if let Some(e) = pollster::block_on(scope.pop()) {
                return Err(compute_error(e));
            }
        }
        Ok(value)
    }
}

/// The devices kept: one per adapter and feature set, the most recent open for each.
struct Registry {
    devices: Mutex<Vec<Arc<ComputeDevice>>>,
}

/// The process's registry; tests make their own so other tests' requests do not reopen their devices.
static REGISTRY: Registry = Registry { devices: Mutex::new(Vec::new()) };
/// Successful device creations in this process, including devices since lost or replaced.
static DEVICES_OPENED: AtomicU64 = AtomicU64::new(0);

/// How long a readback waits for its mapping callback before it polls the device again.
const CALLBACK_WAIT: Duration = Duration::from_millis(10);

/// The kept device for `adapter` with exactly `request`'s features when it has the storage bindings, or a
/// new one (with the larger of the two binding counts, replacing the kept one). Returns whether this call
/// opened it. Devices of other feature sets are separate, so a profiling solve never replaces the plain
/// device and the kernels compiled on it.
pub fn open(adapter: &wgpu::Adapter, request: Request) -> Result<(Arc<ComputeDevice>, bool)> {
    REGISTRY.open(adapter, request)
}

impl Registry {
    fn open(&self, adapter: &wgpu::Adapter, request: Request) -> Result<(Arc<ComputeDevice>, bool)> {
        let info = adapter.get_info();
        let key = format!("{:?} {} {:04x}:{:04x} {:?} {}", info.backend, info.name, info.vendor, info.device, info.device_type, info.driver);
        let mut devices = self.devices.lock().unwrap_or_else(PoisonError::into_inner);
        devices.retain(|d| !d.is_lost());
        let kept = devices.iter().position(|d| d.key == key && d.features == request.features);
        if let Some(i) = kept
            && devices[i].storage_buffers >= request.storage_buffers
        {
            return Ok((devices[i].clone(), false));
        }
        let kept_storage = kept.map_or(0, |i| devices[i].storage_buffers);
        let features = request.features;
        let have = adapter.limits();
        // At least WebGPU's default (the bound every FieldCraft kernel keeps to, so the registry never reopens
        // for one of them and drops the kernels compiled on the kept device), or the adapter's own when lower.
        let floor = wgpu::Limits::default().max_storage_buffers_per_shader_stage.min(have.max_storage_buffers_per_shader_stage);
        let storage_buffers = request.storage_buffers.max(kept_storage).max(floor);
        let mut limits = wgpu::Limits::default().using_resolution(have.clone());
        limits.max_buffer_size = have.max_buffer_size;
        limits.max_storage_buffer_binding_size = have.max_storage_buffer_binding_size;
        // No more than asked, so every device (the CI's lavapipe too) proves the kernels fit WebGPU's default.
        limits.max_storage_buffers_per_shader_stage = storage_buffers;
        let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
            label: Some("fieldcraft compute"),
            required_features: features,
            required_limits: limits,
            ..Default::default()
        }))
        .map_err(compute_error)?;
        DEVICES_OPENED.fetch_add(1, Ordering::Relaxed);
        let lost = Arc::new(AtomicBool::new(false));
        let flag = lost.clone();
        device.set_device_lost_callback(move |reason, message| {
            log::warn!("a FieldCraft compute device was lost ({reason:?}): {message}");
            flag.store(true, Ordering::Release);
        });
        let new = Arc::new(ComputeDevice { key, device, queue, lost, features, storage_buffers, cache: Mutex::new(Vec::new()) });
        match kept {
            Some(i) => devices[i] = new.clone(),
            None => devices.push(new.clone()),
        }
        Ok((new, true))
    }
}

/// Compute devices opened by [`open`] in this process, including ones lost or replaced since.
pub fn devices_opened() -> u64 {
    DEVICES_OPENED.load(Ordering::Relaxed)
}

/// The most bytes one storage buffer may hold under `limits`.
pub fn buffer_cap(limits: &wgpu::Limits) -> u64 {
    limits.max_storage_buffer_binding_size.min(limits.max_buffer_size)
}

/// The bytes a readback of `size` bytes at `offset` copies from a buffer of `source` bytes: `size`
/// rounded up to the copy alignment (`wgpu::COPY_BUFFER_ALIGNMENT`), within the source (whose size is
/// a multiple of it, so the rounding fits). `None` when more is asked than the buffer holds.
fn readback_size(offset: u64, size: u64, source: u64) -> Option<u64> {
    let end = offset.checked_add(size)?;
    (end <= source).then(|| size.next_multiple_of(wgpu::COPY_BUFFER_ALIGNMENT).min(source - offset))
}

fn compute_error(e: impl std::fmt::Display) -> GpuError {
    GpuError::Compute(e.to_string())
}

/// Waits for the mapping callback itself, not just the submission: another thread's poll may have
/// collected it without running it yet. `poll` is a closure so the wait is testable without a GPU.
fn wait_for_readback(
    rx: &std::sync::mpsc::Receiver<std::result::Result<(), wgpu::BufferAsyncError>>,
    timeout: Duration,
    mut poll: impl FnMut(Duration) -> Result<()>,
) -> Result<()> {
    let start = std::time::Instant::now();
    let deadline = start + timeout;
    loop {
        let left = deadline.saturating_duration_since(std::time::Instant::now());
        poll(left)?;
        match rx.recv_timeout(CALLBACK_WAIT.min(left)) {
            Ok(mapped) => return mapped.map_err(compute_error),
            Err(std::sync::mpsc::RecvTimeoutError::Timeout) if std::time::Instant::now() < deadline => {}
            Err(std::sync::mpsc::RecvTimeoutError::Timeout) => {
                return Err(compute_error(format!("the readback did not complete: mapping callback timed out after {} s", timeout.as_secs())));
            }
            Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => {
                return Err(compute_error(format!(
                    "the readback did not complete: mapping callback disconnected after {:.3} s",
                    start.elapsed().as_secs_f64()
                )));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::select::{self, Policy};

    /// Requests up to WebGPU's default binding count share one device on an adapter; a larger one reopens it
    /// with the larger count, which later smaller requests keep.
    #[test]
    fn one_adapter_one_device_with_the_largest_binding_count() {
        let Ok(Some((adapter, _))) = select::adapter(Policy::from_env().unwrap_or_default()) else {
            assert!(!select::gpu_required(), "no adapter");
            return;
        };
        let have = adapter.limits().max_storage_buffers_per_shader_stage;
        let floor = wgpu::Limits::default().max_storage_buffers_per_shader_stage.min(have);
        let registry = Registry { devices: Mutex::new(Vec::new()) };
        let request = |storage_buffers| registry.open(&adapter, Request { features: wgpu::Features::empty(), storage_buffers }).unwrap();
        let (a, _) = request(1);
        assert_eq!(a.storage_buffers(), floor);
        assert_eq!(a.device().limits().max_storage_buffers_per_shader_stage, floor);
        let (b, opened) = request(floor);
        assert!(!opened);
        assert!(Arc::ptr_eq(&a, &b));
        if have > floor {
            let (c, opened) = request(floor + 1);
            assert!(opened);
            assert_eq!(c.device().limits().max_storage_buffers_per_shader_stage, floor + 1);
            let (d, opened) = request(1);
            assert!(!opened);
            assert!(Arc::ptr_eq(&c, &d));
        }
    }

    /// A request with other features opens its own device, leaving the plain one and its cache in place.
    #[test]
    fn a_feature_set_has_its_own_device_and_cache() {
        let Ok(Some((adapter, _))) = select::adapter(Policy::from_env().unwrap_or_default()) else {
            assert!(!select::gpu_required(), "no adapter");
            return;
        };
        let profile = wgpu::Features::TIMESTAMP_QUERY;
        if !adapter.features().contains(profile) {
            return;
        }
        let registry = Registry { devices: Mutex::new(Vec::new()) };
        let open_with = |features| registry.open(&adapter, Request { features, storage_buffers: 1 }).unwrap().0;
        let plain = open_with(wgpu::Features::empty());
        plain.with_cache(|n: &mut u32| *n = 7);
        let timed = open_with(profile);
        assert!(!Arc::ptr_eq(&plain, &timed));
        assert!(timed.device().features().contains(profile));
        assert_eq!(timed.with_cache(|n: &mut u32| *n), 0);
        let again = open_with(wgpu::Features::empty());
        assert!(Arc::ptr_eq(&plain, &again));
        assert_eq!(again.with_cache(|n: &mut u32| *n), 7);
        assert!(Arc::ptr_eq(&timed, &open_with(profile)));
    }

    /// A readback stays within its source and its alignment, reads nothing from an empty buffer, and refuses
    /// to read more than the buffer holds, from an offset too.
    #[test]
    fn a_readback_stays_within_its_source_and_its_alignment() {
        let align = wgpu::COPY_BUFFER_ALIGNMENT;
        assert_eq!(readback_size(0, 12, 12), Some(12));
        assert_eq!(readback_size(0, 0, 0), Some(0));
        assert_eq!(readback_size(0, 0, 64), Some(0));
        assert_eq!(readback_size(align, 4, 2 * align), Some(align));
        assert_eq!(readback_size(align, align, 2 * align), Some(align));
        assert_eq!(readback_size(align, 2 * align, 2 * align), None);
        assert_eq!(readback_size(u64::MAX, 1, u64::MAX), None);
        for source in (0..=64).map(|k| k * align) {
            for offset in (0..=source).step_by(align as usize) {
                for size in 0..=source - offset + 2 * align {
                    match readback_size(offset, size, source) {
                        Some(got) => assert!(
                            size <= source - offset && got >= size && got <= source - offset && got.is_multiple_of(align),
                            "size {size} at {offset} of {source}: {got}"
                        ),
                        None => assert!(size > source - offset, "size {size} at {offset} of {source}"),
                    }
                }
            }
        }
    }

    /// The test deadline for waits that must not expire.
    const WAIT: Duration = Duration::from_secs(120);

    /// A callback another poll collected: the first poll returns before it is delivered, the second delivers it.
    #[test]
    fn readback_waits_for_a_callback_collected_by_another_poll() {
        let (tx, rx) = std::sync::mpsc::channel();
        let mut polls = 0;
        wait_for_readback(&rx, Duration::from_secs(5), |_| {
            polls += 1;
            if polls == 2 {
                tx.send(Ok(())).unwrap();
            }
            Ok(())
        })
        .unwrap();
        assert_eq!(polls, 2);
    }

    #[test]
    fn readback_reports_a_dropped_callback() {
        let (tx, rx) = std::sync::mpsc::channel();
        drop(tx);
        let error = wait_for_readback(&rx, WAIT, |_| Ok(())).unwrap_err().to_string();
        assert!(error.contains("disconnected"), "{error}");
        assert!(!error.contains("timed out"), "{error}");
    }

    #[test]
    fn readback_reports_callback_deadline_expiration() {
        let (tx, rx) = std::sync::mpsc::channel();
        let mut polls = 0;
        let error = wait_for_readback(&rx, Duration::ZERO, |_| {
            polls += 1;
            Ok(())
        })
        .unwrap_err()
        .to_string();
        drop(tx);
        assert_eq!(polls, 1);
        assert!(error.contains("timed out"), "{error}");
        assert!(!error.contains("disconnected"), "{error}");
    }

    #[test]
    fn readback_preserves_mapping_errors() {
        let (tx, rx) = std::sync::mpsc::channel();
        tx.send(Err(wgpu::BufferAsyncError)).unwrap();
        let error = wait_for_readback(&rx, WAIT, |_| Ok(())).unwrap_err();
        assert_eq!(error, GpuError::Compute(wgpu::BufferAsyncError.to_string()));
    }

    #[test]
    fn readback_preserves_poll_errors() {
        let (tx, rx) = std::sync::mpsc::channel();
        let expected = GpuError::Compute("controlled poll failure".into());
        let error = wait_for_readback(&rx, WAIT, |_| Err(expected.clone())).unwrap_err();
        drop(tx);
        assert_eq!(error, expected);
    }

    #[test]
    fn readback_accepts_a_callback_ready_at_the_deadline() {
        let (tx, rx) = std::sync::mpsc::channel();
        tx.send(Ok(())).unwrap();
        wait_for_readback(&rx, Duration::ZERO, |_| Ok(())).unwrap();
    }
}
