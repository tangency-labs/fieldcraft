//! The process's compute devices, one per adapter and feature set, shared by every solver. A device is
//! opened with the adapter's buffer sizes and the most storage buffers per compute stage any solver asked
//! for, at least WebGPU's default; a later request for more reopens it with the larger count. What a solver
//! compiles for a device lives in the device's cache ([`ComputeDevice::with_cache`]) and goes with it.

use std::any::Any;
use std::borrow::Borrow;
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

    fn check_device(&self) -> Result<()> {
        if self.is_lost() { Err(compute_error("the shared compute device was lost")) } else { Ok(()) }
    }

    /// Deliver a pending device-lost callback when there is no mapping to wait for.
    fn poll_for_loss(&self) -> Result<()> {
        self.device.poll(wgpu::PollType::Poll).map_err(compute_error)?;
        self.check_device()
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
    pub fn read_after(&self, enc: wgpu::CommandEncoder, src: &wgpu::Buffer, offset: u64, size: u64, timeout: Duration) -> Result<Vec<u8>> {
        let mut parts = self.read_regions_after(enc, &[(src, offset, size)], timeout)?;
        parts.pop().ok_or_else(|| compute_error("a readback returned no data"))
    }

    /// One readback of several `(buffer, offset, size)` regions after the work in `enc`: one staging buffer, one
    /// submission and one wait. Each region comes back rounded as [`readback_size`] rounds it.
    pub fn read_regions_after(
        &self,
        mut enc: wgpu::CommandEncoder,
        regions: &[(&wgpu::Buffer, u64, u64)],
        timeout: Duration,
    ) -> Result<Vec<Vec<u8>>> {
        self.check_device()?;
        let mut sizes = Vec::with_capacity(regions.len());
        for &(src, offset, size) in regions {
            if !offset.is_multiple_of(wgpu::COPY_BUFFER_ALIGNMENT) {
                return Err(compute_error(format!(
                    "a readback from offset {offset} bytes is not a multiple of {} bytes",
                    wgpu::COPY_BUFFER_ALIGNMENT
                )));
            }
            sizes.push(
                readback_size(offset, size, src.size())
                    .ok_or_else(|| compute_error(format!("a readback of {size} bytes at offset {offset} from a buffer of {} bytes", src.size())))?,
            );
        }
        let total = sizes.iter().try_fold(0u64, |a, &s| a.checked_add(s));
        let cap = self.device.limits().max_buffer_size;
        let total = match total {
            Some(t) if t <= cap => t,
            _ => return Err(compute_error(format!("a readback of {} regions exceeds the device's largest buffer ({cap} bytes)", regions.len()))),
        };
        if total == 0 {
            self.scoped(|_| self.queue.submit([enc.finish()]))?;
            self.poll_for_loss()?;
            return Ok(vec![Vec::new(); regions.len()]);
        }
        // Scoped: as large as the data read, it can fail with the memory full, and an error outside a
        // scope goes to wgpu's uncaptured-error handler, which panics.
        let staging = self.scoped(|device| {
            device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("fieldcraft readback"),
                size: total,
                usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            })
        })?;
        let slice = staging.slice(..);
        let (tx, rx) = std::sync::mpsc::channel();
        // wgpu can return an invalid staging buffer before it delivers the device-lost
        // callback. The validation error then comes from finish, submit or map_async (#800).
        let copied = self.scoped(|_| {
            let mut at = 0;
            for (&(src, offset, _), &size) in regions.iter().zip(&sizes) {
                enc.copy_buffer_to_buffer(src, offset, &staging, at, size);
                at += size;
            }
            let copied = self.queue.submit([enc.finish()]);
            slice.map_async(wgpu::MapMode::Read, move |r| {
                let _ = tx.send(r);
            });
            copied
        });
        let copied = match copied {
            Ok(index) => index,
            Err(error) => {
                self.poll_for_loss()?;
                return Err(error);
            }
        };
        // Bounded. Another solver's poll on the shared device may collect this mapping's callback, so the
        // callback itself is waited for; each poll waits for this copy's submission only.
        wait_for_readback(&rx, timeout, |left| {
            self.device
                .poll(wgpu::PollType::Wait { submission_index: Some(copied.clone()), timeout: Some(left) })
                .map_err(|e| compute_error(format!("the device did not answer within {} s: {e}", timeout.as_secs())))?;
            self.check_device()
        })?;
        let mapped = slice.get_mapped_range().map_err(compute_error)?;
        let mut parts = Vec::with_capacity(regions.len());
        let mut at = 0usize;
        for &size in &sizes {
            let end = at + size as usize;
            parts.push(mapped.get(at..end).ok_or_else(|| compute_error("a readback came back short"))?.to_vec());
            at = end;
        }
        drop(mapped);
        staging.unmap();
        Ok(parts)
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

/// What a kernel took over a run.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct KernelTime {
    pub dispatches: u64,
    pub seconds: f64,
}

/// Seconds in a nanosecond: GPU timestamp periods are in nanoseconds (wgpu).
const NANOSECOND: f64 = 1e-9; // unit-factors: wall-clock profiling time, not a model quantity

impl ComputeDevice {
    /// Records `count` passes with `pass(compute_pass, i)` and times each with timestamp queries (the
    /// device needs `TIMESTAMP_QUERY`). Passes go in submissions of as many as one query set holds; each
    /// submission is read back before the next. Returns each pass's GPU seconds. `map` turns a device error
    /// into the caller's `E`.
    pub fn timed<E>(
        &self,
        label: &str,
        count: usize,
        timeout: Duration,
        mut pass: impl FnMut(&mut wgpu::ComputePass<'_>, usize) -> std::result::Result<(), E>,
        map: impl Fn(GpuError) -> E,
    ) -> std::result::Result<Vec<f64>, E> {
        const PER_SUBMISSION: usize = (wgpu::QUERY_SET_MAX_QUERIES / 2) as usize;
        let mut seconds = Vec::with_capacity(count);
        for first in (0..count).step_by(PER_SUBMISSION) {
            self.check_device().map_err(&map)?;
            let n = PER_SUBMISSION.min(count - first);
            let queries = u32::try_from(2 * n).map_err(|_| map(compute_error("too many timestamp queries")))?;
            let mut enc = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some(label) });
            let (query, result) = self
                .scoped(|device| {
                    let query =
                        device.create_query_set(&wgpu::QuerySetDescriptor { label: Some(label), ty: wgpu::QueryType::Timestamp, count: queries });
                    let result = device.create_buffer(&wgpu::BufferDescriptor {
                        label: Some(label),
                        size: u64::from(queries) * 8,
                        usage: wgpu::BufferUsages::QUERY_RESOLVE | wgpu::BufferUsages::COPY_SRC,
                        mapped_at_creation: false,
                    });
                    (query, result)
                })
                .map_err(&map)?;
            for i in 0..n {
                let mut compute_pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor {
                    label: Some(label),
                    timestamp_writes: Some(wgpu::ComputePassTimestampWrites {
                        query_set: &query,
                        beginning_of_pass_write_index: Some(2 * i as u32),
                        end_of_pass_write_index: Some(2 * i as u32 + 1),
                    }),
                });
                pass(&mut compute_pass, first + i)?;
            }
            enc.resolve_query_set(&query, 0..queries, &result, 0);
            let bytes = self.read_after(enc, &result, 0, u64::from(queries) * 8, timeout).map_err(&map)?;
            let period = f64::from(self.queue.get_timestamp_period());
            for pair in bytes.as_chunks::<16>().0 {
                let [begin, end] = pair.as_chunks::<8>().0 else { return Err(map(compute_error("invalid timestamp pair"))) };
                let ticks =
                    u64::from_le_bytes(*end).checked_sub(u64::from_le_bytes(*begin)).ok_or_else(|| map(compute_error("invalid GPU timestamps")))?;
                seconds.push(ticks as f64 * period * NANOSECOND);
            }
        }
        Ok(seconds)
    }
}

/// The buffer bindings each compute entry point uses, read from a WGSL shader (naga's analysis of which
/// globals an entry point reaches), so a kernel's bind group holds only those.
pub struct Reflection {
    /// Per kernel its name and (binding, type) in binding order.
    pub kernels: Vec<(String, Vec<(u32, wgpu::BufferBindingType)>)>,
    /// The most storage buffers one kernel binds.
    pub storage_buffers: u32,
}

/// Reflects `shader`'s compute entry points, or only `entry_points`, in that order. Every binding must be a
/// buffer in group 0.
pub fn reflect(shader: &str, entry_points: Option<&[&str]>) -> Result<Reflection> {
    use wgpu::naga;
    let fail = |e: String| compute_error(format!("the shader does not parse: {e}"));
    let module = naga::front::wgsl::parse_str(shader).map_err(|e| fail(e.emit_to_string(shader)))?;
    let info = naga::valid::Validator::new(naga::valid::ValidationFlags::all(), naga::valid::Capabilities::all())
        .validate(&module)
        .map_err(|e| fail(e.emit_to_string(shader)))?;
    let indices: Vec<usize> = match entry_points {
        Some(names) => names
            .iter()
            .map(|name| module.entry_points.iter().position(|e| e.name == *name).ok_or_else(|| fail(format!("no entry point {name}"))))
            .collect::<Result<_>>()?,
        None => (0..module.entry_points.len()).filter(|&i| module.entry_points[i].stage == naga::ShaderStage::Compute).collect(),
    };
    let mut kernels = Vec::with_capacity(indices.len());
    for index in indices {
        let name = module.entry_points[index].name.as_str();
        let uses = info.get_entry_point(index);
        let mut bindings = Vec::new();
        for (handle, var) in module.global_variables.iter() {
            let (Some(binding), false) = (&var.binding, uses[handle].is_empty()) else { continue };
            let ty = match var.space {
                naga::AddressSpace::Uniform => wgpu::BufferBindingType::Uniform,
                naga::AddressSpace::Storage { access } => {
                    wgpu::BufferBindingType::Storage { read_only: !access.contains(naga::StorageAccess::STORE) }
                }
                _ => return Err(fail(format!("{name}: binding {} is not a buffer", binding.binding))),
            };
            if binding.group != 0 {
                return Err(fail(format!("{name}: binding {} is not in group 0", binding.binding)));
            }
            bindings.push((binding.binding, ty));
        }
        bindings.sort_by_key(|(b, _)| *b);
        kernels.push((name.to_string(), bindings));
    }
    let storage = |b: &[(u32, wgpu::BufferBindingType)]| b.iter().filter(|(_, t)| matches!(t, wgpu::BufferBindingType::Storage { .. })).count();
    let storage_buffers = kernels.iter().map(|(_, b)| storage(b)).max().unwrap_or(0) as u32;
    Ok(Reflection { kernels, storage_buffers })
}

/// Refuses an adapter that allows fewer storage buffers per compute stage than a kernel binds, before
/// anything is built, with what to do instead.
pub fn check_storage_buffers(backend: wgpu::Backend, have: u32, need: u32) -> Result<()> {
    if have >= need {
        return Ok(());
    }
    let backend = match backend {
        wgpu::Backend::Gl => "OpenGL",
        wgpu::Backend::Vulkan => "Vulkan",
        wgpu::Backend::Metal => "Metal",
        wgpu::Backend::Dx12 => "DX12",
        wgpu::Backend::BrowserWebGpu => "WebGPU",
        wgpu::Backend::Noop => "no-op",
    };
    Err(compute_error(format!(
        "this GPU's {backend} backend allows {have} storage buffers per compute stage and the fluid solver needs {need}: solve with `backend: \"cpu\"`, or use a Vulkan, Metal or DX12 adapter (`WGPU_BACKEND`)"
    )))
}

/// Workgroups in one row of a dispatch: a dispatch of several rows is exactly this wide, so a shader can
/// flatten its workgroups with this one width.
pub const MAX_GROUPS_X: u32 = 32768;

/// Most workgroup rows a dispatch may have (WebGPU's per-dimension limit).
const MAX_GROUP_ROWS: u32 = 65535;

/// The workgroup grid (x, y) of a dispatch of `workgroups` workgroups (at least one): one row of up to
/// [`MAX_GROUPS_X`], or rows of exactly that many.
pub fn groups(workgroups: usize) -> Result<(u32, u32)> {
    let too_many = || GpuError::Size("too many workgroups for one dispatch".into());
    let total = u32::try_from(workgroups.max(1)).map_err(|_| too_many())?;
    let gx = total.min(MAX_GROUPS_X);
    let gy = total.div_ceil(gx);
    if gy > MAX_GROUP_ROWS {
        return Err(too_many());
    }
    Ok((gx, gy))
}

/// [`groups`] for `items` work items of `workgroup_size` per workgroup.
pub fn groups_for_items(items: usize, workgroup_size: usize) -> Result<(u32, u32)> {
    groups(items.div_ceil(workgroup_size.max(1)))
}

/// Little-endian bytes of single-precision values.
pub fn bytes_f32<T: Borrow<f32>>(values: impl IntoIterator<Item = T>) -> Vec<u8> {
    values.into_iter().flat_map(|v| v.borrow().to_le_bytes()).collect()
}

/// Little-endian bytes of 32-bit words.
pub fn bytes_u32<T: Borrow<u32>>(values: impl IntoIterator<Item = T>) -> Vec<u8> {
    values.into_iter().flat_map(|v| v.borrow().to_le_bytes()).collect()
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

    /// A second solve can still hold the old device when the registry replaces it (#800).
    /// Destroy only this test's logical device, not the process-wide one.
    #[test]
    fn a_readback_on_a_lost_device_fails_and_the_next_solve_reads_on_a_new_one() {
        let Ok(Some((adapter, _))) = select::adapter(Policy::from_env().unwrap_or_default()) else {
            assert!(!select::gpu_required(), "no adapter");
            return;
        };
        let registry = Registry { devices: Mutex::new(Vec::new()) };
        let request = Request { features: adapter.features() & wgpu::Features::TIMESTAMP_QUERY, storage_buffers: 1 };
        let (device, _) = registry.open(&adapter, request).unwrap();
        let (peer, _) = registry.open(&adapter, request).unwrap();
        let buffer = |d: &ComputeDevice| {
            d.device().create_buffer(&wgpu::BufferDescriptor {
                label: None,
                size: 4,
                usage: wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            })
        };
        // A bad source is a submission error, not a lost device. The same peer still works.
        let discarded = buffer(&device);
        discarded.destroy();
        let error = peer.read(&discarded, 0, 4, WAIT).unwrap_err();
        assert!(!error.to_string().contains("lost"), "{error}");
        let src = buffer(&device);
        device.queue().write_buffer(&src, 0, &[1, 2, 3, 4]);
        assert_eq!(peer.read(&src, 0, 4, WAIT).unwrap(), [1, 2, 3, 4]);
        let enc = peer.device().create_command_encoder(&Default::default());
        device.device().destroy();
        // No poll between the loss and finishing an encoder made before it.
        let error = peer.read_after(enc, &src, 0, 4, WAIT).unwrap_err();
        assert!(error.to_string().contains("lost"), "{error}");
        for size in [0, 4] {
            let error = peer.read(&src, 0, size, WAIT).unwrap_err();
            assert!(error.to_string().contains("lost"), "{error}");
        }
        if request.features.contains(wgpu::Features::TIMESTAMP_QUERY) {
            let mut ran = false;
            let error = peer
                .timed(
                    "timing",
                    1,
                    WAIT,
                    |_, _| {
                        ran = true;
                        Ok(())
                    },
                    |e| e,
                )
                .unwrap_err();
            assert!(!ran && error.to_string().contains("lost"), "{error}");
        }
        let (next, opened) = registry.open(&adapter, request).unwrap();
        assert!(opened);
        let fresh = buffer(&next);
        next.queue().write_buffer(&fresh, 0, &[5, 6, 7, 8]);
        assert_eq!(next.read(&fresh, 0, 4, WAIT).unwrap(), [5, 6, 7, 8]);
    }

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

    /// Rows of a multi-row dispatch are exactly `MAX_GROUPS_X` wide and cover every item.
    #[test]
    fn dispatches_cover_their_items_in_full_rows() {
        let row = MAX_GROUPS_X as usize;
        for count in [0, 1, 2, 63, 64, 65, row - 1, row, row + 1, 3 * row - 7] {
            let (gx, gy) = groups(count).unwrap();
            assert!(gy == 1 || gx == MAX_GROUPS_X, "{count}");
            assert!(gx as usize * gy as usize >= count.max(1), "{count}");
        }
        assert!(groups(usize::MAX).is_err());
        assert!(groups(MAX_GROUPS_X as usize * 65536).is_err());
        assert_eq!(groups_for_items(65, 64).unwrap(), (2, 1));
    }

    /// An adapter that allows fewer is refused before anything is built, saying what to do.
    #[test]
    fn an_adapter_with_too_few_storage_buffers_is_refused_clearly() {
        assert!(check_storage_buffers(wgpu::Backend::Gl, 16, 7).is_ok());
        let e = check_storage_buffers(wgpu::Backend::Gl, 4, 7).unwrap_err();
        assert!(matches!(&e, GpuError::Compute(_)));
        let e = e.to_string();
        println!("{e}");
        for part in ["OpenGL backend allows 4 storage buffers", "needs 7", "backend: \"cpu\"", "WGPU_BACKEND"] {
            assert!(e.contains(part), "{e}");
        }
    }
}
