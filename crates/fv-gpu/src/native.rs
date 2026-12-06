//! The zone on a wgpu device: buffers from the host tables, the kernels of the step's shader, their
//! bind groups and dispatch. Kernels are every compute entry point of the shader; a kernel binds only the
//! buffers it uses, found by reflection.

use std::collections::{BTreeMap, HashMap};
use std::num::NonZeroU64;
use std::sync::{Arc, Mutex, OnceLock, PoisonError};
use std::time::Duration;

pub use fieldcraft_gpu::compute::KernelTime;
use fieldcraft_gpu::compute::{self, ComputeDevice, Reflection, Request, bytes_f32, bytes_u32};
use fieldcraft_gpu::select::{self, Policy, Tier};

use crate::tables::Tables;
use crate::{Error, Result, to_u32};

/// The shader: every kernel's source after the shared declarations.
const SHADER: &str = concat!(
    include_str!("common.wgsl"),
    "\n",
    include_str!("check.wgsl"),
    "\n",
    include_str!("sweep.wgsl"),
    "\n",
    include_str!("explicit.wgsl"),
    "\n",
    include_str!("project.wgsl")
);

/// How long one wait for the device may take before the run gives up on it.
const DEVICE_TIMEOUT: Duration = Duration::from_secs(120);

/// Bytes of the status word's buffer.
const STATUS_BYTES: u64 = 16;

/// How long one wait for a mapping callback lasts before the poll is repeated.
const CALLBACK_WAIT: Duration = Duration::from_millis(5);

/// A host-readable buffer a copy lands in: a slot of a ring, reused once its [`Pending`] is collected.
#[derive(Clone)]
pub struct Staging(wgpu::Buffer);

/// A copy into a [`Staging`] buffer in flight: it holds what the queue held when it was issued.
#[must_use = "a pending copy keeps its staging buffer mapped until collected"]
pub struct Pending {
    staging: wgpu::Buffer,
    submission: wgpu::SubmissionIndex,
    rx: std::sync::mpsc::Receiver<std::result::Result<(), wgpu::BufferAsyncError>>,
    regions: Vec<u64>,
}

/// Bytes of the `Params` uniform (the field order of `common.wgsl`).
const PARAMS_BYTES: usize = 112;

/// Byte offset of `ab_now`, `ab_before` in `Params`.
const AB_AT: u64 = 64;

/// Bytes of one `Coef` record.
const COEF_BYTES: u64 = 16;

/// Steps of one submission the clock holds a record for.
pub const CLOCK_STEPS: usize = 64;

/// Bytes of one `Clock` record.
const CLOCK_BYTES: u64 = 16;

/// Options of a device.
#[derive(Debug, Clone, Copy, Default)]
pub struct Options {
    /// Time every dispatch on the device (one compute pass each).
    pub profile: bool,
}

/// A device buffer that changes during a run. `State(i)`, `Flux(i)`: buffer i of the pair.
/// `CalA`, `CalB` exist only on a profiling device.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Field {
    State(usize),
    Flux(usize),
    Grad,
    Pred,
    Own,
    Rhs,
    Xa,
    Xb,
    Yy,
    CalA,
    CalB,
}

/// How many workgroups a dispatch covers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Over {
    Slots,
    Chunks,
}

/// One dispatch: the kernel, its bind group index and what it covers.
#[derive(Debug, Clone, Copy)]
pub struct Dispatch {
    pub kernel: &'static str,
    pub bind: usize,
    pub over: Over,
}

/// The `iterations` sweeps of a pressure solve, one dispatch each.
pub fn sweeps(iterations: usize) -> impl Iterator<Item = Dispatch> {
    (0..iterations).map(|bind| Dispatch { kernel: "sweep", bind, over: Over::Chunks })
}

/// A dispatch with its pipeline, bind group and grid looked up, so a submission does no lookups.
#[derive(Clone)]
pub struct Resolved {
    kernel: &'static str,
    pipeline: wgpu::ComputePipeline,
    group: wgpu::BindGroup,
    grid: (u32, u32),
}

fn gpu_error(e: impl std::fmt::Display) -> Error {
    Error::Device(e.to_string())
}

/// The shader's buffers by binding number (`common.wgsl`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Slot {
    Params,
    CellFaces,
    FaceGeo,
    CellGeo,
    St,
    StAlt,
    Fl,
    FlAlt,
    Grad,
    Pred,
    Own,
    Rhs,
    Xa,
    XCur,
    XNext,
    Yy,
    SweepF,
    SweepI,
    LineTbl,
    Status,
    Coef,
    CalA,
    CalB,
    Vtx,
    Clock,
}

fn slot_of_binding(binding: u32) -> Option<Slot> {
    Some(match binding {
        0 => Slot::Params,
        1 => Slot::CellFaces,
        2 => Slot::FaceGeo,
        3 => Slot::CellGeo,
        4 => Slot::St,
        5 => Slot::StAlt,
        6 => Slot::Fl,
        7 => Slot::FlAlt,
        8 => Slot::Grad,
        9 => Slot::Pred,
        10 => Slot::Own,
        11 => Slot::Rhs,
        12 => Slot::Xa,
        13 => Slot::XCur,
        14 => Slot::XNext,
        15 => Slot::Yy,
        16 => Slot::SweepF,
        17 => Slot::SweepI,
        18 => Slot::LineTbl,
        19 => Slot::Status,
        20 => Slot::Coef,
        21 => Slot::CalA,
        22 => Slot::CalB,
        23 => Slot::Vtx,
        24 => Slot::Clock,
        _ => return None,
    })
}

/// The bindings each kernel uses, read from the shader, each one a buffer of the zone ([`slot_of_binding`]).
fn reflection() -> Result<&'static Reflection> {
    static REFLECTION: OnceLock<std::result::Result<Reflection, String>> = OnceLock::new();
    REFLECTION
        .get_or_init(|| {
            let r = compute::reflect(SHADER, None).map_err(|e| e.to_string())?;
            for (name, bindings) in &r.kernels {
                if let Some((binding, _)) = bindings.iter().find(|(b, _)| slot_of_binding(*b).is_none()) {
                    return Err(format!("{name}: binding {binding} is not one of the zone's buffers"));
                }
            }
            Ok(r)
        })
        .as_ref()
        .map_err(|e| gpu_error(format!("the finite-volume shader: {e}")))
}

struct Kernel {
    pipeline: wgpu::ComputePipeline,
    layout: wgpu::BindGroupLayout,
    bindings: Vec<(u32, wgpu::BufferBindingType)>,
}

type Kernels = HashMap<String, Kernel>;

/// The kernels compiled on one device, kept in its cache.
#[derive(Default)]
struct Compiled(Option<Arc<Kernels>>);

fn compile(device: &wgpu::Device) -> Result<Kernels> {
    let module =
        device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("fieldcraft fv"), source: wgpu::ShaderSource::Wgsl(SHADER.into()) });
    let mut kernels = HashMap::new();
    for (name, bindings) in &reflection()?.kernels {
        let entries: Vec<wgpu::BindGroupLayoutEntry> = bindings
            .iter()
            .map(|&(binding, ty)| wgpu::BindGroupLayoutEntry {
                binding,
                visibility: wgpu::ShaderStages::COMPUTE,
                ty: wgpu::BindingType::Buffer { ty, has_dynamic_offset: false, min_binding_size: None },
                count: None,
            })
            .collect();
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor { label: Some(name), entries: &entries });
        let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some(name),
            bind_group_layouts: &[Some(&layout)],
            immediate_size: 0,
        });
        let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some(name),
            layout: Some(&pipeline_layout),
            module: &module,
            entry_point: Some(name),
            compilation_options: wgpu::PipelineCompilationOptions::default(),
            cache: None,
        });
        kernels.insert(name.clone(), Kernel { pipeline, layout, bindings: bindings.clone() });
    }
    Ok(kernels)
}

/// The kernels on `device`, compiled by the first zone that needs them (pipelines cannot outlive their device).
fn kernels(device: &ComputeDevice) -> Result<Arc<Kernels>> {
    device.with_cache(|built: &mut Compiled| {
        if let Some(k) = &built.0 {
            return Ok(k.clone());
        }
        let kernels = Arc::new(device.scoped(compile).map_err(gpu_error)??);
        built.0 = Some(kernels.clone());
        Ok(kernels)
    })
}

/// A buffer size in bytes: a multiple of 4, at least 16.
fn padded(bytes: u64) -> u64 {
    bytes.div_ceil(4).saturating_mul(4).max(16)
}

/// Every buffer of a zone.
struct Buffers {
    params: wgpu::Buffer,
    cell_faces: wgpu::Buffer,
    vtx: wgpu::Buffer,
    face_geo: wgpu::Buffer,
    cell_geo: wgpu::Buffer,
    state: [wgpu::Buffer; 2],
    flux: [wgpu::Buffer; 2],
    grad: wgpu::Buffer,
    pred: wgpu::Buffer,
    own: wgpu::Buffer,
    rhs: wgpu::Buffer,
    xa: wgpu::Buffer,
    xb: wgpu::Buffer,
    yy: wgpu::Buffer,
    sweep_f: wgpu::Buffer,
    sweep_i: wgpu::Buffer,
    line_tbl: wgpu::Buffer,
    status: wgpu::Buffer,
    coef: wgpu::Buffer,
    /// Bytes between the sweeps' records in `coef`: the device's uniform offset alignment.
    coef_stride: u64,
    /// The start-up records of a submission's steps, one per step at `clock_stride`.
    clock: wgpu::Buffer,
    clock_stride: u64,
    cal: Option<[wgpu::Buffer; 2]>,
}

impl Buffers {
    /// The buffer a binding of a kernel's bind group `bind` reads or writes, `None` when it does not exist
    /// for this kernel (profiling buffers without profiling, sweep buffers outside the sweep).
    fn resource(&self, slot: Slot, bind: usize, sweep: Option<(usize, usize)>) -> Option<wgpu::BindingResource<'_>> {
        let parity = if sweep.is_some() { 0 } else { bind % 2 };
        let buffer = match slot {
            Slot::Params => &self.params,
            Slot::CellFaces => &self.cell_faces,
            Slot::Vtx => &self.vtx,
            Slot::FaceGeo => &self.face_geo,
            Slot::CellGeo => &self.cell_geo,
            Slot::St => &self.state[parity],
            Slot::StAlt => &self.state[1 - parity],
            Slot::Fl => &self.flux[parity],
            Slot::FlAlt => &self.flux[1 - parity],
            Slot::Grad => &self.grad,
            Slot::Pred => &self.pred,
            Slot::Own => &self.own,
            Slot::Rhs => &self.rhs,
            Slot::Xa => &self.xa,
            Slot::XCur | Slot::XNext => {
                let (iterations, i) = sweep?;
                let next_is_a = (iterations - 1 - i) % 2 == 0;
                if (slot == Slot::XNext) == next_is_a { &self.xa } else { &self.xb }
            }
            Slot::Yy => &self.yy,
            Slot::SweepF => &self.sweep_f,
            Slot::SweepI => &self.sweep_i,
            Slot::LineTbl => &self.line_tbl,
            Slot::Status => &self.status,
            Slot::Coef => {
                let (_, i) = sweep?;
                return Some(wgpu::BindingResource::Buffer(wgpu::BufferBinding {
                    buffer: &self.coef,
                    offset: i as u64 * self.coef_stride,
                    size: NonZeroU64::new(COEF_BYTES),
                }));
            }
            Slot::Clock => {
                return Some(wgpu::BindingResource::Buffer(wgpu::BufferBinding {
                    buffer: &self.clock,
                    offset: (bind / 2) as u64 * self.clock_stride,
                    size: NonZeroU64::new(CLOCK_BYTES),
                }));
            }
            Slot::CalA => self.cal.as_ref().map(|c| &c[0])?,
            Slot::CalB => self.cal.as_ref().map(|c| &c[1])?,
        };
        Some(buffer.as_entire_binding())
    }
}

/// Bytes a field holds and its f32 count, for the field's length check.
struct Sizes {
    slots: usize,
    faces: usize,
    profile: bool,
}

impl Sizes {
    fn count(&self, field: Field) -> Option<usize> {
        match field {
            Field::State(i) if i < 2 => Some(4 * self.slots),
            Field::Flux(i) if i < 2 => Some(self.faces),
            Field::State(_) | Field::Flux(_) => None,
            Field::Grad | Field::Pred | Field::Own => Some(16 * self.slots),
            Field::Rhs | Field::Xa | Field::Xb | Field::Yy => Some(self.slots),
            Field::CalA | Field::CalB => self.profile.then_some(4 * self.slots),
        }
    }
}

/// The zone on a device: the static tables uploaded once, the fields of the step, the kernels and their bind groups.
pub struct Device {
    compute: Arc<ComputeDevice>,
    kernels: Arc<Kernels>,
    buffers: Buffers,
    groups: HashMap<String, Vec<wgpu::BindGroup>>,
    sizes: Sizes,
    slot_groups: (u32, u32),
    chunk_groups: (u32, u32),
    resident: u64,
    times: Option<Mutex<BTreeMap<String, KernelTime>>>,
    name: String,
    software: bool,
}

impl Device {
    /// The zone of `tables` on the device `policy` picks. [`Error::NoDevice`] when there is none.
    pub fn open(tables: &Tables, policy: Policy, options: Options) -> Result<Device> {
        let Some((adapter, tier)) = select::adapter(policy).map_err(gpu_error)? else {
            return Err(Error::NoDevice);
        };
        let info = adapter.get_info();
        let features = if options.profile { wgpu::Features::TIMESTAMP_QUERY } else { wgpu::Features::empty() };
        if !adapter.features().contains(features) {
            return Err(gpu_error("profiling needs timestamp queries, which this adapter does not offer"));
        }
        let storage_buffers = reflection()?.storage_buffers;
        compute::check_storage_buffers(info.backend, adapter.limits().max_storage_buffers_per_shader_stage, storage_buffers).map_err(gpu_error)?;
        let (compute, _) = compute::open(&adapter, Request { features, storage_buffers }).map_err(gpu_error)?;
        let limits = compute.device().limits();
        let cap = compute::buffer_cap(&limits);
        let alignment = u64::from(limits.min_uniform_buffer_offset_alignment).max(COEF_BYTES);
        let slot_groups = compute::groups_for_items(tables.slots, crate::layout::LANES).map_err(gpu_error)?;
        let chunk_groups = compute::groups(tables.layout.chunks().len()).map_err(gpu_error)?;
        let params = params_bytes(tables, slot_groups.0, chunk_groups.0)?;
        let kernels = kernels(&compute)?;
        let iterations = tables.iterations();
        let (buffers, resident) =
            compute.scoped(|device| make_buffers(device, compute.queue(), tables, &params, alignment, cap, options.profile)).map_err(gpu_error)??;
        let groups = compute
            .scoped(|device| {
                kernels
                    .iter()
                    .map(|(name, kernel)| (name.clone(), bind_groups(device, name, kernel, &buffers, iterations)))
                    .collect::<HashMap<_, _>>()
            })
            .map_err(gpu_error)?;
        Ok(Device {
            compute,
            kernels,
            buffers,
            groups,
            sizes: Sizes { slots: tables.slots, faces: tables.faces, profile: options.profile },
            slot_groups,
            chunk_groups,
            resident,
            times: options.profile.then(|| Mutex::new(BTreeMap::new())),
            name: info.name,
            software: tier == Tier::Software,
        })
    }

    fn buffer(&self, field: Field) -> Result<&wgpu::Buffer> {
        let found = match field {
            Field::State(i) => self.buffers.state.get(i),
            Field::Flux(i) => self.buffers.flux.get(i),
            Field::Grad => Some(&self.buffers.grad),
            Field::Pred => Some(&self.buffers.pred),
            Field::Own => Some(&self.buffers.own),
            Field::Rhs => Some(&self.buffers.rhs),
            Field::Xa => Some(&self.buffers.xa),
            Field::Xb => Some(&self.buffers.xb),
            Field::Yy => Some(&self.buffers.yy),
            Field::CalA => self.buffers.cal.as_ref().map(|c| &c[0]),
            Field::CalB => self.buffers.cal.as_ref().map(|c| &c[1]),
        };
        found.ok_or_else(|| Error::Invalid(format!("the device has no field {field:?}")))
    }

    /// Replaces a field's whole content.
    pub fn write(&self, field: Field, values: &[f32]) -> Result<()> {
        let buffer = self.buffer(field)?;
        let count = self.sizes.count(field).ok_or_else(|| Error::Invalid(format!("the device has no field {field:?}")))?;
        if values.len() != count {
            return Err(Error::Invalid(format!("{field:?} holds {count} values, not {}", values.len())));
        }
        self.compute.queue().write_buffer(buffer, 0, &bytes_f32(values.iter().copied()));
        Ok(())
    }

    /// A field's content, read back (this waits for everything submitted).
    pub fn read(&self, field: Field) -> Result<Vec<f32>> {
        let buffer = self.buffer(field)?;
        let count = self.sizes.count(field).ok_or_else(|| Error::Invalid(format!("the device has no field {field:?}")))?;
        self.compute.read_f32(buffer, 0, count, DEVICE_TIMEOUT).map_err(gpu_error)
    }

    /// The clock of the next submission's steps, in order: (rise, gust) at each step's start and end.
    pub fn set_clock(&self, steps: &[[f32; 4]]) -> Result<()> {
        if steps.len() > CLOCK_STEPS {
            return Err(Error::Invalid(format!("{} clock records; a submission holds {CLOCK_STEPS} steps", steps.len())));
        }
        self.compute.queue().write_buffer(&self.buffers.clock, 0, &clock_bytes(steps, self.buffers.clock_stride));
        Ok(())
    }

    /// The Adams–Bashforth weights: (1, 0) for a first step, (1.5, 0.5) otherwise.
    pub fn set_first_step(&self, first: bool) {
        let (now, before) = if first { (1.0f32, 0.0f32) } else { (1.5, 0.5) };
        self.compute.queue().write_buffer(&self.buffers.params, AB_AT, &bytes_f32([now, before]));
    }

    /// Looks up what each of `commands` runs.
    pub fn resolve(&self, commands: &[Dispatch]) -> Result<Vec<Resolved>> {
        commands
            .iter()
            .map(|&command| {
                let name = command.kernel;
                let kernel = self.kernels.get(name).ok_or_else(|| gpu_error(format!("no kernel {name}")))?;
                let group = self
                    .groups
                    .get(name)
                    .and_then(|g| g.get(command.bind))
                    .ok_or_else(|| gpu_error(format!("no bind group {} for kernel {name}", command.bind)))?;
                let grid = match command.over {
                    Over::Slots => self.slot_groups,
                    Over::Chunks => self.chunk_groups,
                };
                Ok(Resolved { kernel: name, pipeline: kernel.pipeline.clone(), group: group.clone(), grid })
            })
            .collect()
    }

    /// One submission of `commands` in order, without waiting.
    pub fn run(&self, commands: &[Dispatch]) -> Result<()> {
        self.submit(&[&self.resolve(commands)?])
    }

    /// One submission of the resolved `parts` in order, without waiting. A pipeline that repeats is not set again.
    /// Profiling puts each dispatch in its own timed pass.
    pub fn submit(&self, parts: &[&[Resolved]]) -> Result<()> {
        let Some(times) = &self.times else {
            self.compute.queue().submit([self.encode(parts).finish()]);
            return Ok(());
        };
        let steps: Vec<&Resolved> = parts.iter().flat_map(|p| p.iter()).collect();
        let seconds = self.compute.timed(
            "fv step timed",
            steps.len(),
            DEVICE_TIMEOUT,
            |pass, i| {
                let step = steps[i];
                pass.set_pipeline(&step.pipeline);
                pass.set_bind_group(0, &step.group, &[]);
                pass.dispatch_workgroups(step.grid.0, step.grid.1, 1);
                Ok(())
            },
            gpu_error,
        )?;
        let mut totals = times.lock().unwrap_or_else(PoisonError::into_inner);
        for (step, seconds) in steps.iter().zip(seconds) {
            let total = totals.entry(step.kernel.to_string()).or_default();
            total.dispatches += 1;
            total.seconds += seconds;
        }
        Ok(())
    }

    /// The command encoder of the resolved `parts` in order, one pass; a pipeline that repeats is not set again.
    fn encode(&self, parts: &[&[Resolved]]) -> wgpu::CommandEncoder {
        let mut enc = self.compute.device().create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("fv step") });
        {
            let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("fv step"), timestamp_writes: None });
            let mut previous = None;
            for step in parts.iter().flat_map(|p| p.iter()) {
                if previous != Some(step.kernel) {
                    pass.set_pipeline(&step.pipeline);
                    previous = Some(step.kernel);
                }
                pass.set_bind_group(0, &step.group, &[]);
                pass.dispatch_workgroups(step.grid.0, step.grid.1, 1);
            }
        }
        enc
    }

    /// A host-readable buffer for `fields` (or the status word) to be copied into.
    pub fn staging(&self, fields: &[Field]) -> Result<Staging> {
        let mut bytes = 0u64;
        for &field in fields {
            bytes += 4 * self.sizes.count(field).ok_or_else(|| Error::Invalid(format!("the device has no field {field:?}")))? as u64;
        }
        Ok(self.staging_of(bytes))
    }

    /// A staging buffer for the status word.
    pub fn status_staging(&self) -> Staging {
        self.staging_of(STATUS_BYTES)
    }

    fn staging_of(&self, bytes: u64) -> Staging {
        Staging(self.compute.device().create_buffer(&wgpu::BufferDescriptor {
            label: Some("fv staging"),
            size: padded(bytes),
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        }))
    }

    /// Submits `encoder` and maps `staging`, without waiting; `regions` are the byte lengths copied into it, in order.
    fn watch(&self, encoder: wgpu::CommandEncoder, staging: &Staging, regions: Vec<u64>) -> Pending {
        let submission = self.compute.queue().submit([encoder.finish()]);
        let (tx, rx) = std::sync::mpsc::channel();
        staging.0.slice(..).map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        Pending { staging: staging.0.clone(), submission, rx, regions }
    }

    /// [`Device::submit`] with a copy of the status word into `status` queued behind it, mapped without waiting: the
    /// word as the submission left it. `status` must not be in flight.
    pub fn submit_watched(&self, parts: &[&[Resolved]], status: &Staging) -> Result<Pending> {
        let mut enc = if self.times.is_some() {
            self.submit(parts)?;
            self.compute.device().create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("fv status") })
        } else {
            self.encode(parts)
        };
        enc.copy_buffer_to_buffer(&self.buffers.status, 0, &status.0, 0, STATUS_BYTES);
        Ok(self.watch(enc, status, vec![STATUS_BYTES]))
    }

    /// A copy of `fields` into `into`, queued behind the work submitted so far and mapped without waiting. `into` must
    /// come from [`Device::staging`] of the same fields and not be in flight.
    pub fn request(&self, fields: &[Field], into: &Staging) -> Result<Pending> {
        let mut enc = self.compute.device().create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("fv staged readback") });
        let (mut at, mut regions) = (0u64, Vec::with_capacity(fields.len()));
        for &field in fields {
            let count = self.sizes.count(field).ok_or_else(|| Error::Invalid(format!("the device has no field {field:?}")))?;
            let bytes = 4 * count as u64;
            if at + bytes > into.0.size() {
                return Err(Error::Invalid("the staging buffer is smaller than the fields".into()));
            }
            enc.copy_buffer_to_buffer(self.buffer(field)?, 0, &into.0, at, bytes);
            at += bytes;
            regions.push(bytes);
        }
        Ok(self.watch(enc, into, regions))
    }

    /// The bytes of each region of a pending copy, waiting for it (and for nothing submitted after it).
    pub fn collect(&self, pending: Pending) -> Result<Vec<Vec<u8>>> {
        let deadline = std::time::Instant::now() + DEVICE_TIMEOUT;
        loop {
            let left = deadline.saturating_duration_since(std::time::Instant::now());
            self.compute
                .device()
                .poll(wgpu::PollType::Wait { submission_index: Some(pending.submission.clone()), timeout: Some(left) })
                .map_err(gpu_error)?;
            // Another thread's poll may have collected the callback without running it yet.
            match pending.rx.recv_timeout(CALLBACK_WAIT.min(left)) {
                Ok(mapped) => {
                    mapped.map_err(gpu_error)?;
                    break;
                }
                Err(std::sync::mpsc::RecvTimeoutError::Timeout) if std::time::Instant::now() < deadline => {}
                Err(e) => return Err(gpu_error(format!("the staged readback did not complete: {e}"))),
            }
        }
        let mapped = pending.staging.slice(..).get_mapped_range().map_err(gpu_error)?;
        let (mut at, mut parts) = (0usize, Vec::with_capacity(pending.regions.len()));
        for &bytes in &pending.regions {
            let end = at + bytes as usize;
            parts.push(mapped.get(at..end).ok_or_else(|| gpu_error("a staged readback came back short"))?.to_vec());
            at = end;
        }
        drop(mapped);
        pending.staging.unmap();
        Ok(parts)
    }

    /// Copies field `from` over field `to` on the device (both of the same size).
    pub fn copy(&self, from: Field, to: Field) -> Result<()> {
        if from == to {
            return Err(Error::Invalid(format!("cannot copy field {from:?} onto itself")));
        }
        let (source, target) = (self.buffer(from)?, self.buffer(to)?);
        let count = |f: Field| self.sizes.count(f).ok_or_else(|| Error::Invalid(format!("the device has no field {f:?}")));
        let (n_from, n_to) = (count(from)?, count(to)?);
        if n_from != n_to {
            return Err(Error::Invalid(format!("cannot copy field {from:?} ({n_from} values) onto {to:?} ({n_to} values)")));
        }
        let bytes = padded(4 * n_from as u64);
        let mut enc = self.compute.device().create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("fv copy") });
        enc.copy_buffer_to_buffer(source, 0, target, 0, bytes);
        self.compute.queue().submit([enc.finish()]);
        Ok(())
    }

    /// Several fields' contents in one readback (this waits for everything submitted).
    pub fn read_fields(&self, fields: &[Field]) -> Result<Vec<Vec<f32>>> {
        let mut regions = Vec::with_capacity(fields.len());
        let mut counts = Vec::with_capacity(fields.len());
        for &field in fields {
            let count = self.sizes.count(field).ok_or_else(|| Error::Invalid(format!("the device has no field {field:?}")))?;
            regions.push((self.buffer(field)?, 0, 4 * count as u64));
            counts.push(count);
        }
        let enc = self.compute.device().create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("fv readback") });
        let parts = self.compute.read_regions_after(enc, &regions, DEVICE_TIMEOUT).map_err(gpu_error)?;
        Ok(parts
            .iter()
            .zip(counts)
            .map(|(bytes, count)| bytes.as_chunks::<4>().0.iter().take(count).map(|b| f32::from_le_bytes(*b)).collect())
            .collect())
    }

    /// The status word of a collected status copy.
    pub fn status_word(parts: &[Vec<u8>]) -> Result<u32> {
        let word = parts.first().and_then(|b| b.first_chunk::<4>()).ok_or_else(|| gpu_error("short status readback"))?;
        Ok(u32::from_le_bytes(*word))
    }

    /// The status word, read back (this waits for everything submitted) and cleared.
    pub fn take_status(&self) -> Result<u32> {
        let bytes = self.compute.read(&self.buffers.status, 0, 16, DEVICE_TIMEOUT).map_err(gpu_error)?;
        self.compute.queue().write_buffer(&self.buffers.status, 0, &[0u8; 16]);
        let word = bytes.first_chunk::<4>().ok_or_else(|| gpu_error("short status readback"))?;
        Ok(u32::from_le_bytes(*word))
    }

    pub fn adapter_name(&self) -> &str {
        &self.name
    }

    pub fn is_software(&self) -> bool {
        self.software
    }

    /// Bytes of all buffers.
    pub fn resident_bytes(&self) -> u64 {
        self.resident
    }

    /// Per kernel, the dispatches and GPU seconds so far; `None` without profiling.
    pub fn kernel_times(&self) -> Option<BTreeMap<String, KernelTime>> {
        self.times.as_ref().map(|t| t.lock().unwrap_or_else(PoisonError::into_inner).clone())
    }
}

/// `Params` as the shader reads it: every f64 rounded once to f32.
fn params_bytes(tables: &Tables, slot_gx: u32, chunk_gx: u32) -> Result<Vec<u8>> {
    let c = &tables.constants;
    let words = [
        to_u32(tables.slots, "slots")?,
        to_u32(tables.faces, "faces")?,
        slot_gx * crate::layout::LANES as u32,
        to_u32(tables.layout.chunks().len(), "chunks")?,
        chunk_gx,
        to_u32(tables.slots + 1, "entries offset")?,
        to_u32(3 * tables.faces, "boundary record offset")?,
        to_u32(tables.vtx_at, "vertex offsets")?,
    ];
    let path_words = [to_u32(tables.path_at, "path offsets")?, to_u32(3 * tables.faces + tables.boundary_faces, "gust record offset")?, 0, 0];
    let mut bytes = bytes_u32(words);
    let named = [
        ("dt", c.dt),
        ("dt/2", c.half_dt),
        ("2/dt", c.two_over_dt),
        ("c^2", c.c2),
        ("1/c^2", c.inv_c2),
        ("rho_ref", c.rho_ref),
        ("mu", c.mu),
        ("bulk viscosity term", c.bulk),
        ("body force x", c.body[0]),
        ("body force y", c.body[1]),
        ("body force z", c.body[2]),
    ];
    if let Some((name, v)) = named.iter().find(|(_, v)| !(*v as f32).is_finite()) {
        return Err(Error::Invalid(format!("the constant {name} = {v:e} is not finite in single precision")));
    }
    let floats = [
        c.dt,
        c.half_dt,
        c.two_over_dt,
        c.c2,
        c.inv_c2,
        c.rho_ref,
        c.mu,
        c.bulk, // the first step's weights (1, 0):
        1.0,
        0.0,
        0.0,
        0.0,
        c.body[0],
        c.body[1],
        c.body[2],
        0.0,
    ];
    bytes.extend(bytes_f32(floats.iter().map(|&v| v as f32)));
    bytes.extend(bytes_u32(path_words));
    if bytes.len() != PARAMS_BYTES {
        return Err(Error::Invalid(format!("the parameter block is {} bytes, not {PARAMS_BYTES}", bytes.len())));
    }
    Ok(bytes)
}

fn make_buffers(
    device: &wgpu::Device,
    queue: &wgpu::Queue,
    t: &Tables,
    params: &[u8],
    alignment: u64,
    cap: u64,
    profile: bool,
) -> Result<(Buffers, u64)> {
    let mut resident = 0u64;
    let mut make = |label: &str, bytes: u64, usage: wgpu::BufferUsages, data: &[u8]| -> Result<wgpu::Buffer> {
        let size = padded(bytes);
        if size > cap {
            return Err(Error::Limit(format!("the zone needs a buffer of {size} bytes and this device allows {cap}: fewer cells")));
        }
        resident += size;
        let buffer = device.create_buffer(&wgpu::BufferDescriptor { label: Some(label), size, usage, mapped_at_creation: false });
        if !data.is_empty() {
            queue.write_buffer(&buffer, 0, data);
        }
        Ok(buffer)
    };
    let storage = wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST;
    let uniform = wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST;
    let vec4 = |v: &[[f64; 4]]| bytes_f32(v.iter().flatten().map(|&x| x as f32));
    let slots = t.slots as u64;
    let faces = t.faces as u64;
    let iterations = t.iterations() as u64;
    let mut coef = vec![0u8; (iterations * alignment) as usize];
    for (i, &(beta, alpha)) in t.coef.iter().enumerate() {
        let record = bytes_f32([beta as f32, alpha as f32]).into_iter().chain(bytes_u32([u32::from(i == 0), u32::from(i <= 1)]));
        for (k, b) in record.enumerate() {
            if let Some(at) = coef.get_mut(i * alignment as usize + k) {
                *at = b;
            }
        }
    }
    let state =
        |label: &str, make: &mut dyn FnMut(&str, u64, wgpu::BufferUsages, &[u8]) -> Result<wgpu::Buffer>| make(label, 16 * slots, storage, &[]);
    let buffers = Buffers {
        params: make("params", PARAMS_BYTES as u64, uniform, params)?,
        cell_faces: make("cell_faces", 4 * t.cell_faces.len() as u64, storage, &bytes_u32(&t.cell_faces))?,
        vtx: make(
            "vtx",
            16 * t.vtx.len() as u64,
            storage,
            &bytes_f32(t.vtx.iter().flat_map(|&(_, d)| [d[0] as f32, d[1] as f32, d[2] as f32, 0.0])),
        )?,
        face_geo: make("face_geo", 16 * t.face_geo.len() as u64, storage, &vec4(&t.face_geo))?,
        cell_geo: make("cell_geo", 16 * t.cell_geo.len() as u64, storage, &vec4(&t.cell_geo))?,
        state: [state("state0", &mut make)?, state("state1", &mut make)?],
        flux: [make("flux0", 4 * faces, storage, &[])?, make("flux1", 4 * faces, storage, &[])?],
        grad: make("grad", 64 * slots, storage, &[])?,
        pred: make("pred", 64 * slots, storage, &[])?,
        own: make("own", 64 * slots, storage, &[])?,
        rhs: make("rhs", 4 * slots, storage, &[])?,
        xa: make("xa", 4 * slots, storage, &[])?,
        xb: make("xb", 4 * slots, storage, &[])?,
        yy: make("yy", 4 * slots, storage, &[])?,
        sweep_f: make("sweep_f", 16 * t.sweep_f.len() as u64, storage, &vec4(&t.sweep_f))?,
        sweep_i: make("sweep_i", 4 * t.sweep_i.len() as u64, storage, &bytes_u32(&t.sweep_i))?,
        line_tbl: make("line_tbl", 4 * t.line_tbl.len() as u64, storage, &bytes_u32(&t.line_tbl))?,
        status: make("status", 16, storage, &[])?,
        coef: make("coef", iterations * alignment, uniform, &coef)?,
        coef_stride: alignment,
        clock: make("clock", CLOCK_STEPS as u64 * alignment, uniform, &clock_bytes(&[[1.0, 0.0, 1.0, 0.0]; CLOCK_STEPS], alignment))?,
        clock_stride: alignment,
        cal: if profile { Some([make("cal_a", 16 * slots, storage, &[])?, make("cal_b", 16 * slots, storage, &[])?]) } else { None },
    };
    Ok((buffers, resident))
}

/// The clock records at the buffer's stride.
fn clock_bytes(steps: &[[f32; 4]], stride: u64) -> Vec<u8> {
    let mut bytes = vec![0u8; CLOCK_STEPS * stride as usize];
    for (i, record) in steps.iter().enumerate() {
        for (k, b) in bytes_f32(record.iter().copied()).into_iter().enumerate() {
            if let Some(at) = bytes.get_mut(i * stride as usize + k) {
                *at = b;
            }
        }
    }
    bytes
}

/// A kernel's bind groups: one per sweep for `sweep`, one per step parity and step of a submission for the kernels
/// that read the clock, one per step parity for the others; none when a buffer it binds does not exist on this device.
fn bind_groups(device: &wgpu::Device, name: &str, kernel: &Kernel, buffers: &Buffers, iterations: usize) -> Vec<wgpu::BindGroup> {
    let clocked = kernel.bindings.iter().any(|&(b, _)| slot_of_binding(b) == Some(Slot::Clock));
    let count = if name == "sweep" {
        iterations
    } else if clocked {
        2 * CLOCK_STEPS
    } else {
        2
    };
    let mut groups = Vec::with_capacity(count);
    for bind in 0..count {
        let sweep = (name == "sweep").then_some((iterations, bind));
        let mut entries = Vec::with_capacity(kernel.bindings.len());
        for &(binding, _) in &kernel.bindings {
            let Some(resource) = slot_of_binding(binding).and_then(|slot| buffers.resource(slot, bind, sweep)) else {
                return Vec::new();
            };
            entries.push(wgpu::BindGroupEntry { binding, resource });
        }
        groups.push(device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some(name), layout: &kernel.layout, entries: &entries }));
    }
    groups
}

#[cfg(test)]
mod tests {
    use wgpu::naga;

    use super::*;

    /// The concatenated shader parses and validates, and holds the state check and the copy kernel.
    #[test]
    fn the_shader_validates() {
        let r = reflection().expect("shader");
        for name in ["check_state", "copy"] {
            assert!(r.kernels.iter().any(|(k, _)| k == name), "no kernel {name}");
        }
    }

    /// Every kernel binds at most WebGPU's default of eight storage buffers.
    #[test]
    fn every_kernel_binds_at_most_eight_storage_buffers() {
        let r = reflection().expect("shader");
        assert!(r.kernels.iter().all(|(_, b)| !b.is_empty()));
        assert!((1..=8).contains(&r.storage_buffers), "{}", r.storage_buffers);
    }

    /// `WG` in the shader is the layout's chunk width, and every kernel's workgroup is that wide.
    #[test]
    fn the_workgroup_is_a_chunk() {
        let module = naga::front::wgsl::parse_str(SHADER).expect("parse");
        let wg = module.constants.iter().find(|(_, c)| c.name.as_deref() == Some("WG")).map(|(_, c)| c.init).expect("WG");
        assert!(matches!(module.global_expressions[wg], naga::Expression::Literal(naga::Literal::U32(n)) if n as usize == crate::layout::LANES));
        for e in &module.entry_points {
            assert_eq!(e.workgroup_size[0] as usize, crate::layout::LANES, "{}", e.name);
        }
    }
}
