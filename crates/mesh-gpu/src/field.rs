//! The shell fields' device on wgpu (see the crate docs).

use std::sync::Arc;

use fieldcraft_gpu::compute::{self, ComputeDevice};
use fieldcraft_gpu::select::Policy;
use fieldcraft_mesh::shell::field::Pin;
use fieldcraft_mesh::shell::field::device::{DeviceLevel, Field, FieldDevice, register_field_device};
use fieldcraft_mesh::{Error, Result};
use wgpu::util::DeviceExt;

const SHADER: &str = include_str!("field.wgsl");

/// Threads per workgroup of the phases, and vertices per workgroup of the sum (`field.wgsl`).
const GROUP: usize = 64;
const REDUCE: usize = 256;

/// Storage bindings of `field.wgsl` (every `var<storage>`; its kernels share one layout).
const STORAGE_BUFFERS: u32 = 8;

/// Bytes of `Params` in `field.wgsl`.
const PARAMS: u64 = 32;

use crate::adapter::DEVICE_TIMEOUT;

type P = [f64; 3];

fn gpu_error(e: impl std::fmt::Display) -> Error {
    Error::Failed(format!("GPU fields: {e}"))
}

fn index(n: usize, what: &str) -> Result<u32> {
    u32::try_from(n).map_err(|_| Error::Limit(format!("{n} {what} are more than the GPU fields index")))
}

fn f32x4(p: P, w: f32) -> [f32; 4] {
    [p[0] as f32, p[1] as f32, p[2] as f32, w]
}

/// The lattice spacing in single precision. The shader divides by it and compares distances
/// squared, so one whose square is below the smallest normal number (about 1e-19 and less) is
/// refused: it would divide by zero, or tell no two lattice points apart.
fn single_spacing(size: f64) -> Result<f32> {
    let h = size as f32;
    if (h * h).is_normal() {
        Ok(h)
    } else {
        Err(Error::invalid(fieldcraft_mesh::message![
            "a lattice spacing of ",
            fieldcraft_mesh::message::length(size),
            " is out of the GPU's single precision: mesh with `backend: \"cpu\"`"
        ]))
    }
}

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Register the GPU as the process's field device (an application does this once at start).
pub fn register() {
    register_field_device(Box::new(|| GpuField::from_env().map(|g| Box::new(g) as Box<dyn FieldDevice>)));
}

/// The compiled kernels of one compute device, kept with it ([`ComputeDevice::with_cache`]).
#[derive(Default)]
struct Kernels(Option<Compiled>);

#[derive(Clone)]
struct Compiled {
    layout: wgpu::BindGroupLayout,
    orient: wgpu::ComputePipeline,
    position: wgpu::ComputePipeline,
    sum: wgpu::ComputePipeline,
}

/// The level a device holds.
struct Loaded {
    field: Field,
    bind: wgpu::BindGroup,
    state: wgpu::Buffer,
    partials: wgpu::Buffer,
    /// Per phase its dynamic offset in the parameter buffer and its vertex count.
    phases: Vec<(u32, u32)>,
    /// The sum's dynamic offset, and its workgroups.
    sum_offset: u32,
    groups: usize,
}

/// An encoder for the fields' work.
fn new_encoder(device: &wgpu::Device) -> wgpu::CommandEncoder {
    device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("fieldcraft fields") })
}

/// The fields' colour phases on a GPU.
pub struct GpuField {
    compute: Arc<ComputeDevice>,
    adapter: String,
    kernels: Compiled,
    level: Option<Loaded>,
    /// The phases recorded since the last sum, submitted with it.
    pending: Option<wgpu::CommandEncoder>,
}

impl GpuField {
    /// The device `FIELDCRAFT_GPU` picks.
    pub fn from_env() -> Result<GpuField> {
        GpuField::new(Policy::from_env().map_err(gpu_error)?)
    }

    /// The device `policy` picks.
    pub fn new(policy: Policy) -> Result<GpuField> {
        let (compute, adapter_name) = crate::adapter::open(policy, STORAGE_BUFFERS, "mesh with `backend: \"cpu\"`", gpu_error)?;
        let kernels = compute.with_cache(|k: &mut Kernels| -> Result<Compiled> {
            if let Some(c) = &k.0 {
                return Ok(c.clone());
            }
            let c = compute.scoped(compile).map_err(gpu_error)?;
            k.0 = Some(c.clone());
            Ok(c)
        })?;
        Ok(GpuField { compute, adapter: adapter_name, kernels, level: None, pending: None })
    }

    /// Workgroups `(x, y)` for `items` items of `size` per workgroup.
    fn grid(items: usize, size: usize) -> Result<(u32, u32)> {
        compute::groups_for_items(items, size).map_err(gpu_error)
    }
}

fn compile(device: &wgpu::Device) -> Compiled {
    let module = device
        .create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("fieldcraft fields"), source: wgpu::ShaderSource::Wgsl(SHADER.into()) });
    let entry = |binding: u32, ty: wgpu::BufferBindingType, dynamic: bool| wgpu::BindGroupLayoutEntry {
        binding,
        visibility: wgpu::ShaderStages::COMPUTE,
        ty: wgpu::BindingType::Buffer { ty, has_dynamic_offset: dynamic, min_binding_size: wgpu::BufferSize::new(if dynamic { PARAMS } else { 0 }) },
        count: None,
    };
    let read = wgpu::BufferBindingType::Storage { read_only: true };
    let write = wgpu::BufferBindingType::Storage { read_only: false };
    let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
        label: Some("fieldcraft fields"),
        entries: &[
            entry(0, wgpu::BufferBindingType::Uniform, true),
            entry(1, read, false),
            entry(2, read, false),
            entry(3, read, false),
            entry(4, write, false),
            entry(5, read, false),
            entry(6, write, false),
            entry(7, write, false),
            entry(8, read, false),
        ],
    });
    let pl = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
        label: Some("fieldcraft fields"),
        bind_group_layouts: &[Some(&layout)],
        immediate_size: 0,
    });
    let pipeline = |name: &str| {
        device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some(name),
            layout: Some(&pl),
            module: &module,
            entry_point: Some(name),
            compilation_options: wgpu::PipelineCompilationOptions::default(),
            cache: None,
        })
    };
    Compiled { orient: pipeline("orient_phase"), position: pipeline("position_phase"), sum: pipeline("sum_moves"), layout }
}

/// The uniform of one dispatch (`Params` in `field.wgsl`).
fn params(start: u32, count: u32, n: u32, links: u32, size: f32) -> [u32; 8] {
    [start, count, n, links, size.to_bits(), 0, 0, 0]
}

impl FieldDevice for GpuField {
    fn name(&self) -> String {
        self.adapter.clone()
    }

    fn load(&mut self, level: &DeviceLevel, state: &[P]) -> Result<()> {
        self.pending = None;
        self.level = None;
        let field = level.field();
        let n = level.len();
        if state.len() != n {
            return Err(gpu_error(format!("{} values for {n} vertices", state.len())));
        }
        let (start, items) = level.rows();
        let (points, normals) = (level.points(), level.normals());
        let position = matches!(field, Field::Position { .. });
        let at = |v: usize| points.get(v).copied().unwrap_or([0.0; 3]);

        // `ids`: the row starts, the neighbour numbers, then the phases' vertices.
        let mut ids: Vec<u32> = Vec::with_capacity(n + 1 + items.len() + n);
        for &s in start {
            ids.push(index(s, "neighbour references")?);
        }
        if ids.len() != n + 1 {
            return Err(gpu_error(format!("{} row starts for {n} vertices", ids.len())));
        }
        let links_at = index(ids.len(), "vertices")?;
        // The weights, and for the position field the vector to each neighbour (made in double
        // precision).
        let mut weights: Vec<f32> = Vec::with_capacity(items.len());
        let mut links: Vec<[f32; 4]> = Vec::with_capacity(if position { items.len() } else { 0 });
        for v in 0..n {
            let (a, b) = (start.get(v).copied().unwrap_or(0), start.get(v + 1).copied().unwrap_or(0));
            for &(u, w) in items.get(a..b).unwrap_or(&[]) {
                ids.push(u);
                weights.push(w as f32);
                if position {
                    links.push(f32x4(sub(at(u as usize), at(v)), 0.0));
                }
            }
        }
        let size = match field {
            Field::Orientation => 0.0,
            Field::Position { size } => single_spacing(size)?,
        };
        let align = u64::from(self.compute.device().limits().min_uniform_buffer_offset_alignment).max(PARAMS);
        let mut uniform: Vec<u32> = Vec::new();
        let slot = |uniform: &mut Vec<u32>, p: [u32; 8]| -> Result<u32> {
            let offset = index(4 * uniform.len(), "parameter bytes")?;
            uniform.extend(p);
            uniform.resize(uniform.len() + (align as usize - PARAMS as usize) / 4, 0);
            Ok(offset)
        };
        let nn = index(n, "vertices")?;
        let mut phases = Vec::with_capacity(level.phases().len());
        for phase in level.phases() {
            let first = index(ids.len(), "phase vertices")?;
            let count = index(phase.len(), "phase vertices")?;
            ids.extend_from_slice(phase);
            phases.push((slot(&mut uniform, params(first, count, nn, links_at, size))?, count));
        }
        let sum_offset = slot(&mut uniform, params(0, nn, nn, links_at, size))?;

        let state_rows: Vec<[f32; 4]> = match field {
            Field::Orientation => state.iter().map(|&d| f32x4(d, 0.0)).collect(),
            Field::Position { .. } => state.iter().enumerate().map(|(v, &p)| f32x4(sub(p, at(v)), 0.0)).collect(),
        };
        // The position field's frames: every vertex's direction `o` first (what its neighbours
        // read; `n × o` is made in the shader), then two rows per vertex for its pin.
        let mut frame: Vec<[f32; 4]> = Vec::new();
        if position {
            frame.reserve(3 * n);
            frame.extend((0..n as u32).map(|v| f32x4(level.axes(v).map_or([1.0, 0.0, 0.0], |(o, _)| o), 0.0)));
            for v in 0..n as u32 {
                let here = at(v as usize);
                let (c, kind, t) = match level.pin(v) {
                    Pin::Free => ([0.0; 3], 0.0, [0.0; 3]),
                    Pin::Line(c, t) => (sub(c, here), 1.0, t),
                    Pin::Point(c) => (sub(c, here), 2.0, [0.0; 3]),
                };
                frame.extend([f32x4(c, kind), f32x4(t, 0.0)]);
            }
        }
        let normal_rows: Vec<[f32; 4]> = normals.iter().map(|&m| f32x4(m, 0.0)).collect();
        let groups = n.div_ceil(REDUCE).max(1);

        let cap = compute::buffer_cap(&self.compute.device().limits());
        for (what, bytes) in
            [("neighbour lists", 4 * ids.len()), ("links", 16 * links.len()), ("vertex frames", 16 * frame.len()), ("normals", 16 * n)]
        {
            if bytes as u64 > cap {
                return Err(Error::Limit(format!("the {what} need {} MB; this GPU allows {} MB per buffer", bytes >> 20, cap >> 20)));
            }
        }
        let flat = |rows: &[[f32; 4]]| compute::bytes_f32(rows.iter().flatten());
        let kernels = &self.kernels;
        let loaded = self
            .compute
            .scoped(|device| {
                let storage = |label: &str, bytes: &[u8], usage: wgpu::BufferUsages| {
                    device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                        label: Some(label),
                        contents: if bytes.is_empty() { &[0u8; 16][..] } else { bytes },
                        usage: wgpu::BufferUsages::STORAGE | usage,
                    })
                };
                // Zeroed by wgpu, nothing uploaded.
                let zeroed = |label: &str, bytes: usize, usage: wgpu::BufferUsages| {
                    device.create_buffer(&wgpu::BufferDescriptor {
                        label: Some(label),
                        size: (bytes as u64).max(16),
                        usage: wgpu::BufferUsages::STORAGE | usage,
                        mapped_at_creation: false,
                    })
                };
                let none = wgpu::BufferUsages::empty();
                let copy = wgpu::BufferUsages::COPY_SRC;
                let params = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                    label: Some("field params"),
                    contents: &compute::bytes_u32(&uniform),
                    usage: wgpu::BufferUsages::UNIFORM,
                });
                let ids = storage("field neighbours", &compute::bytes_u32(&ids), none);
                let links = storage("field links", &flat(&links), none);
                let weights = storage("field weights", &compute::bytes_f32(&weights), none);
                let normals = storage("field normals", &flat(&normal_rows), none);
                let state = storage("field state", &flat(&state_rows), copy);
                let frame = storage("field frames", &flat(&frame), none);
                let moves = zeroed("field moves", 4 * n, none);
                let partials = zeroed("field sums", 4 * groups, copy);
                let bind = device.create_bind_group(&wgpu::BindGroupDescriptor {
                    label: Some("fieldcraft fields"),
                    layout: &kernels.layout,
                    entries: &[
                        wgpu::BindGroupEntry {
                            binding: 0,
                            resource: wgpu::BindingResource::Buffer(wgpu::BufferBinding {
                                buffer: &params,
                                offset: 0,
                                size: wgpu::BufferSize::new(PARAMS),
                            }),
                        },
                        wgpu::BindGroupEntry { binding: 1, resource: ids.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 2, resource: links.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 3, resource: normals.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 4, resource: state.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 5, resource: frame.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 6, resource: moves.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 7, resource: partials.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 8, resource: weights.as_entire_binding() },
                    ],
                });
                (bind, state, partials)
            })
            .map_err(gpu_error)?;
        let (bind, state, partials) = loaded;
        self.level = Some(Loaded { field, bind, state, partials, phases, sum_offset, groups });
        Ok(())
    }

    fn phase(&mut self, _level: &DeviceLevel, phase: usize) -> Result<()> {
        let l = self.level.as_ref().ok_or_else(|| gpu_error("no level is loaded"))?;
        let &(offset, count) = l.phases.get(phase).ok_or_else(|| gpu_error(format!("no phase {phase}")))?;
        if count == 0 {
            return Ok(());
        }
        let (gx, gy) = GpuField::grid(count as usize, GROUP)?;
        let pipeline = match l.field {
            Field::Orientation => &self.kernels.orient,
            Field::Position { .. } => &self.kernels.position,
        };
        let enc = self.pending.get_or_insert_with(|| new_encoder(self.compute.device()));
        // One pass per phase: the next phase reads what this one wrote.
        let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("field phase"), timestamp_writes: None });
        pass.set_pipeline(pipeline);
        pass.set_bind_group(0, &l.bind, &[offset]);
        pass.dispatch_workgroups(gx, gy, 1);
        Ok(())
    }

    fn moved(&mut self) -> Result<f64> {
        let l = self.level.as_ref().ok_or_else(|| gpu_error("no level is loaded"))?;
        let groups = l.groups;
        let (gx, gy) = GpuField::grid(groups, 1)?;
        let mut enc = self.pending.take().unwrap_or_else(|| new_encoder(self.compute.device()));
        {
            let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("field moves"), timestamp_writes: None });
            pass.set_pipeline(&self.kernels.sum);
            pass.set_bind_group(0, &l.bind, &[l.sum_offset]);
            pass.dispatch_workgroups(gx, gy, 1);
        }
        let bytes = self.compute.read_after(enc, &l.partials, 0, 4 * groups as u64, DEVICE_TIMEOUT).map_err(gpu_error)?;
        // The workgroups' sums added in their order.
        Ok(bytes.as_chunks::<4>().0.iter().take(groups).map(|b| f64::from(f32::from_le_bytes(*b))).sum())
    }

    fn state(&mut self, level: &DeviceLevel) -> Result<Vec<P>> {
        // The level goes with this read: its buffers are not kept past it.
        let l = self.level.take().ok_or_else(|| gpu_error("no level is loaded"))?;
        let n = level.len();
        let enc = self.pending.take().unwrap_or_else(|| new_encoder(self.compute.device()));
        let bytes = self.compute.read_after(enc, &l.state, 0, 16 * n as u64, DEVICE_TIMEOUT).map_err(gpu_error)?;
        let rows = bytes.as_chunks::<16>().0;
        if rows.len() < n {
            return Err(gpu_error(format!("{} values came back for {n} vertices", rows.len())));
        }
        let (points, normals) = (level.points(), level.normals());
        // Back to double precision, and into the tangent plane there: a direction at unit length
        // in it, a lattice point in it about its vertex.
        let out = rows
            .iter()
            .take(n)
            .enumerate()
            .map(|(v, r)| {
                let f = |k: usize| r.as_chunks::<4>().0.get(k).map_or(0.0, |b| f64::from(f32::from_le_bytes(*b)));
                let x = [f(0), f(1), f(2)];
                let m = normals.get(v).copied().unwrap_or([0.0, 0.0, 1.0]);
                let flat = sub(x, [m[0] * dot(x, m), m[1] * dot(x, m), m[2] * dot(x, m)]);
                match l.field {
                    Field::Orientation => {
                        let len = dot(flat, flat).sqrt();
                        if len > 0.0 && len.is_finite() { [flat[0] / len, flat[1] / len, flat[2] / len] } else { x }
                    }
                    Field::Position { .. } => {
                        let p = points.get(v).copied().unwrap_or([0.0; 3]);
                        [p[0] + flat[0], p[1] + flat[1], p[2] + flat[2]]
                    }
                }
            })
            .collect();
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_spacing_single_precision_cannot_square_is_refused() {
        for size in [1e-50, 1e-40, 1e-20, 1e30, f64::NAN] {
            let out = super::single_spacing(size);
            let e = out.unwrap_err();
            assert_eq!(e.kind(), Some(fieldcraft_mesh::Kind::Invalid), "{size:e}: {e}");
            assert!(e.to_string().contains("backend: \"cpu\""), "{size:e}: {e}");
        }
        for size in [1e-18, 1e-3, 1.0, 1e9] {
            assert_eq!(super::single_spacing(size).unwrap(), size as f32);
        }
    }

    /// The shader's storage bindings are the ones the device is opened for.
    #[test]
    fn the_shader_binds_the_storage_buffers_the_device_is_opened_for() {
        assert_eq!(super::SHADER.matches("var<storage").count(), super::STORAGE_BUFFERS as usize);
    }

    /// The shader parses and validates, and every kernel the device builds is in it.
    #[test]
    fn the_shader_compiles_with_its_kernels() {
        let r = fieldcraft_gpu::compute::reflect(super::SHADER, Some(&["orient_phase", "position_phase", "sum_moves"])).unwrap();
        assert!(r.storage_buffers <= super::STORAGE_BUFFERS, "{}", r.storage_buffers);
    }
}
