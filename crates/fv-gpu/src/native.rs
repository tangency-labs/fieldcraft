//! The zone on a wgpu device: buffers from the host tables, the kernels of the step's shader, their
//! bind groups and dispatch. Kernels are every compute entry point of the shader; a kernel binds only the
//! buffers it uses, found by reflection.

use std::collections::{BTreeMap, HashMap};
use std::num::NonZeroU64;
use std::sync::{Arc, Mutex, OnceLock, PoisonError};
use std::time::Duration;

use fieldcraft_gpu::compute::{self, ComputeDevice, Request};
use fieldcraft_gpu::select::{self, Policy, Tier};

use crate::tables::Tables;
use crate::{Error, Result};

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

/// Workgroups in one row of a dispatch: a dispatch of several rows is exactly this wide.
const MAX_GROUPS_X: u32 = 32768;

/// Most workgroup rows a dispatch may have (WebGPU's per-dimension limit).
const MAX_GROUP_ROWS: u32 = 65535;

/// Seconds in a nanosecond: GPU timestamp periods are in nanoseconds (wgpu).
const NANOSECOND: f64 = 1e-9; // unit-factors: wall-clock profiling time, not a model quantity

/// Bytes of the `Params` uniform (the field order of `common.wgsl`).
const PARAMS_BYTES: usize = 96;

/// Byte offset of `ab_now`, `ab_before` in `Params`.
const AB_AT: u64 = 64;

/// Bytes of one `Coef` record.
const COEF_BYTES: u64 = 16;

/// Options of a device.
#[derive(Debug, Clone, Copy, Default)]
pub struct Options {
    /// Time every dispatch on the device (one compute pass each).
    pub profile: bool,
}

/// What a kernel took over a run.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct KernelTime {
    pub dispatches: u64,
    pub seconds: f64,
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

fn gpu_error(e: impl std::fmt::Display) -> Error {
    Error::Device(e.to_string())
}

/// The workgroup grid (x, y) of a dispatch of `workgroups` workgroups, full rows of `MAX_GROUPS_X`.
fn groups(workgroups: usize) -> Result<(u32, u32)> {
    let total = u32::try_from(workgroups.max(1)).map_err(|_| Error::Limit("too many workgroups for one dispatch".into()))?;
    let gx = total.min(MAX_GROUPS_X);
    let gy = total.div_ceil(gx);
    if gy > MAX_GROUP_ROWS {
        return Err(Error::Limit("too many workgroups for one dispatch".into()));
    }
    Ok((gx, gy))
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
        _ => return None,
    })
}

/// The bindings each kernel uses, read from the shader (naga's analysis of which globals an entry point reaches).
struct Reflection {
    kernels: Vec<(String, Vec<(u32, wgpu::BufferBindingType)>)>,
    /// The most storage buffers one kernel binds.
    storage_buffers: u32,
}

fn reflection() -> Result<&'static Reflection> {
    static REFLECTION: OnceLock<std::result::Result<Reflection, String>> = OnceLock::new();
    REFLECTION.get_or_init(reflect).as_ref().map_err(|e| gpu_error(format!("the finite-volume shader does not parse: {e}")))
}

fn reflect() -> std::result::Result<Reflection, String> {
    use wgpu::naga;
    let module = naga::front::wgsl::parse_str(SHADER).map_err(|e| e.emit_to_string(SHADER))?;
    let info = naga::valid::Validator::new(naga::valid::ValidationFlags::all(), naga::valid::Capabilities::all())
        .validate(&module)
        .map_err(|e| e.emit_to_string(SHADER))?;
    let mut kernels = Vec::new();
    for (index, entry) in module.entry_points.iter().enumerate() {
        if entry.stage != naga::ShaderStage::Compute {
            continue;
        }
        let name = entry.name.as_str();
        let uses = info.get_entry_point(index);
        let mut bindings = Vec::new();
        for (handle, var) in module.global_variables.iter() {
            let (Some(binding), false) = (&var.binding, uses[handle].is_empty()) else { continue };
            let ty = match var.space {
                naga::AddressSpace::Uniform => wgpu::BufferBindingType::Uniform,
                naga::AddressSpace::Storage { access } => {
                    wgpu::BufferBindingType::Storage { read_only: !access.contains(naga::StorageAccess::STORE) }
                }
                _ => return Err(format!("{name}: binding {} is not a buffer", binding.binding)),
            };
            if binding.group != 0 {
                return Err(format!("{name}: binding {} is not in group 0", binding.binding));
            }
            if slot_of_binding(binding.binding).is_none() {
                return Err(format!("{name}: binding {} is not one of the zone's buffers", binding.binding));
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

/// Refuse an adapter that allows fewer storage buffers per compute stage than a kernel binds.
fn check_storage_buffers(have: u32, need: u32) -> Result<()> {
    if have >= need {
        return Ok(());
    }
    Err(Error::Device(format!("this GPU allows {have} storage buffers per compute stage and the finite-volume step needs {need}")))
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

fn bytes_f32(values: impl IntoIterator<Item = f32>) -> Vec<u8> {
    values.into_iter().flat_map(f32::to_le_bytes).collect()
}

fn bytes_u32(values: &[u32]) -> Vec<u8> {
    values.iter().flat_map(|v| v.to_le_bytes()).collect()
}

fn to_u32(n: usize, what: &str) -> Result<u32> {
    u32::try_from(n).map_err(|_| Error::Limit(format!("{what}: {n} does not fit the device's 32-bit indices")))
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
    cal: Option<[wgpu::Buffer; 2]>,
}

impl Buffers {
    /// The buffer a binding of a kernel's bind group `bind` reads or writes, `None` when it does not exist
    /// for this kernel (profiling buffers without profiling, sweep buffers outside the sweep).
    fn resource(&self, slot: Slot, bind: usize, sweep: Option<(usize, usize)>) -> Option<wgpu::BindingResource<'_>> {
        let parity = if sweep.is_some() { 0 } else { bind };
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
        check_storage_buffers(adapter.limits().max_storage_buffers_per_shader_stage, storage_buffers)?;
        let (compute, _) = compute::open(&adapter, Request { features, storage_buffers }).map_err(gpu_error)?;
        let limits = compute.device().limits();
        let cap = compute::buffer_cap(&limits);
        let alignment = u64::from(limits.min_uniform_buffer_offset_alignment).max(COEF_BYTES);
        let slot_groups = groups(tables.slots.div_ceil(crate::layout::LANES))?;
        let chunk_groups = groups(tables.layout.chunks().len())?;
        let params = params_bytes(tables, slot_groups.0, chunk_groups.0)?;
        let kernels = kernels(&compute)?;
        let iterations = tables.coef.len();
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

    /// The Adams–Bashforth weights: (1, 0) for a first step, (1.5, 0.5) otherwise.
    pub fn set_first_step(&self, first: bool) {
        let (now, before) = if first { (1.0f32, 0.0f32) } else { (1.5, 0.5) };
        self.compute.queue().write_buffer(&self.buffers.params, AB_AT, &bytes_f32([now, before]));
    }

    fn dispatch(&self, pass: &mut wgpu::ComputePass<'_>, command: Dispatch) -> Result<()> {
        let name = command.kernel;
        let kernel = self.kernels.get(name).ok_or_else(|| gpu_error(format!("no kernel {name}")))?;
        let group = self
            .groups
            .get(name)
            .and_then(|g| g.get(command.bind))
            .ok_or_else(|| gpu_error(format!("no bind group {} for kernel {name}", command.bind)))?;
        let (gx, gy) = match command.over {
            Over::Slots => self.slot_groups,
            Over::Chunks => self.chunk_groups,
        };
        pass.set_bind_group(0, group, &[]);
        pass.set_pipeline(&kernel.pipeline);
        pass.dispatch_workgroups(gx, gy, 1);
        Ok(())
    }

    /// One submission of `commands` in order, without waiting. Profiling puts each dispatch in its own timed pass.
    pub fn run(&self, commands: &[Dispatch]) -> Result<()> {
        let Some(times) = &self.times else {
            let mut enc = self.compute.device().create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("fv step") });
            {
                let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("fv step"), timestamp_writes: None });
                for &command in commands {
                    self.dispatch(&mut pass, command)?;
                }
            }
            self.compute.queue().submit([enc.finish()]);
            return Ok(());
        };
        for part in commands.chunks((wgpu::QUERY_SET_MAX_QUERIES / 2) as usize) {
            self.run_timed(times, part)?;
        }
        Ok(())
    }

    fn run_timed(&self, times: &Mutex<BTreeMap<String, KernelTime>>, commands: &[Dispatch]) -> Result<()> {
        let count = u32::try_from(commands.len() * 2).map_err(|_| gpu_error("too many timestamp queries"))?;
        if count == 0 {
            return Ok(());
        }
        let device = self.compute.device();
        let mut enc = device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("fv step timed") });
        let query = device.create_query_set(&wgpu::QuerySetDescriptor { label: Some("fv timestamps"), ty: wgpu::QueryType::Timestamp, count });
        let result = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("fv timestamps"),
            size: u64::from(count) * 8,
            usage: wgpu::BufferUsages::QUERY_RESOLVE | wgpu::BufferUsages::COPY_SRC,
            mapped_at_creation: false,
        });
        for (i, &command) in commands.iter().enumerate() {
            let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor {
                label: Some(command.kernel),
                timestamp_writes: Some(wgpu::ComputePassTimestampWrites {
                    query_set: &query,
                    beginning_of_pass_write_index: Some(2 * i as u32),
                    end_of_pass_write_index: Some(2 * i as u32 + 1),
                }),
            });
            self.dispatch(&mut pass, command)?;
        }
        enc.resolve_query_set(&query, 0..count, &result, 0);
        self.compute.queue().submit([enc.finish()]);
        let bytes = self.compute.read(&result, 0, u64::from(count) * 8, DEVICE_TIMEOUT).map_err(gpu_error)?;
        let period = f64::from(self.compute.queue().get_timestamp_period());
        let mut totals = times.lock().unwrap_or_else(PoisonError::into_inner);
        for (command, pair) in commands.iter().zip(bytes.as_chunks::<16>().0) {
            let [begin, end] = pair.as_chunks::<8>().0 else { return Err(gpu_error("invalid timestamp pair")) };
            let ticks = u64::from_le_bytes(*end).checked_sub(u64::from_le_bytes(*begin)).ok_or_else(|| gpu_error("invalid GPU timestamps"))?;
            let total = totals.entry(command.kernel.to_string()).or_default();
            total.dispatches += 1;
            total.seconds += ticks as f64 * period * NANOSECOND;
        }
        Ok(())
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
    let mut bytes = bytes_u32(&words);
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
    debug_assert_eq!(bytes.len(), PARAMS_BYTES);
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
    let iterations = t.coef.len() as u64;
    let mut coef = vec![0u8; (iterations * alignment) as usize];
    for (i, &(beta, alpha)) in t.coef.iter().enumerate() {
        let record = bytes_f32([beta as f32, alpha as f32]).into_iter().chain(bytes_u32(&[u32::from(i == 0), u32::from(i <= 1)]));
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
        cal: if profile { Some([make("cal_a", 16 * slots, storage, &[])?, make("cal_b", 16 * slots, storage, &[])?]) } else { None },
    };
    Ok((buffers, resident))
}

/// A kernel's bind groups: one per sweep for `sweep`, one per step parity for the others; none when a
/// buffer it binds does not exist on this device.
fn bind_groups(device: &wgpu::Device, name: &str, kernel: &Kernel, buffers: &Buffers, iterations: usize) -> Vec<wgpu::BindGroup> {
    let count = if name == "sweep" { iterations } else { 2 };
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

    /// The concatenated shader parses and validates, and holds the two kernels of this piece.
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

    /// Rows of a multi-row dispatch are exactly `MAX_GROUPS_X` wide and cover every workgroup (a chunk is one).
    #[test]
    fn dispatches_cover_their_workgroups_in_full_rows() {
        let row = MAX_GROUPS_X as usize;
        for count in [0, 1, 2, 4, 63, 64, 65, row - 1, row, row + 1, 3 * row - 7] {
            let (gx, gy) = groups(count).expect("groups");
            assert!(gy == 1 || gx == MAX_GROUPS_X);
            assert!(gx as usize * gy as usize >= count.max(1), "{count} workgroups");
        }
    }
}
