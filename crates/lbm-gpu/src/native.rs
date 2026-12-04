//! The device backend (native targets).

use std::collections::HashMap;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

use fieldcraft_gpu::select::{self, Policy};
use fieldcraft_lbm::backend::{Backend, Fields};
use fieldcraft_lbm::lattice::{C, Q, W};
use fieldcraft_lbm::memory::DEVICE_WORKGROUP_SIZE as WG;
use fieldcraft_lbm::outlet::UNKNOWN;
use fieldcraft_lbm::setup::MAX_LATTICE_SPEED;
use fieldcraft_lbm::{Error, Flow, Group, Result, Rule, Target};
use fieldcraft_model::ThermalCondition;
use wgpu::util::DeviceExt;

const SHADER: &str = include_str!("lbm.wgsl");
/// The widest row of workgroups. A dispatch wider than one row is exactly this wide ([`groups`]),
/// so the shader flattens every dispatch's workgroups with this one row width.
const MAX_GROUPS_X: u32 = 32768;
const KIND_PULL: u32 = 0;
const KIND_BOUNCE: u32 = 1;
const KIND_REFLECT: u32 = 2;
const KIND_OPEN: u32 = 3;
/// Marks a link into a cell whose scalar populations the open boundary sets (see lbm.wgsl). This and the
/// link flags below reach the shader as overrides, so each is written once.
const RESET: u32 = 1 << 24;
/// Marks a bounce link that interpolates where the obstacle's surface crosses it (see lbm.wgsl).
const INTERP: u32 = 1 << 25;
/// Marks an interpolated link that takes the quadratic form (see lbm.wgsl).
const QUAD: u32 = 1 << 26;
/// Floats per open cell in the outlet buffer (see lbm.wgsl).
const OUTLET: usize = fieldcraft_lbm::memory::DEVICE_OUTLET_WORDS;
/// The flag word of a boundary node of the on-node wall-function bounce: it streams, but it is not
/// fluid (lbm.wgsl, `is_fluid`).
const NODE: u32 = 2;
/// The floats of one wall model wall cell in `walls`: four rows (lbm.wgsl).
const WALL_ROW: usize = 16;
/// The scalar lattice's directions (the first seven of D3Q19) and weights.
const QT: usize = 7;
const WT: [f64; QT] = [0.25, 0.125, 0.125, 0.125, 0.125, 0.125, 0.125];

/// Check before staging or creating the pressure buffer: in a two-cell-thick box it can be
/// larger than the population buffer, whose device-limit check is therefore insufficient.
fn outlet_words(cells: usize, cap: u64) -> Result<usize> {
    let words = cells.checked_mul(OUTLET).ok_or_else(|| Error::Limit("too many GPU outlet cells".into()))?;
    let bytes = (words as u64).saturating_mul(4);
    if bytes > cap {
        return Err(Error::Limit(format!("GPU pressure outlets need {bytes} bytes; this device allows {cap} per buffer")));
    }
    Ok(words)
}

fn gpu_error(e: impl std::fmt::Display) -> Error {
    update_diagnostic_phase(None);
    Error::Backend(format!("GPU: {e}"))
}

/// Fail fast once wgpu's device-lost callback has fired for this shared device, so a live solve
/// stops issuing work or polling on a dead device.
fn check_device_alive(lost: &AtomicBool) -> Result<()> {
    if lost.load(Ordering::Acquire) {
        return Err(gpu_error("the device was lost"));
    }
    Ok(())
}

fn diagnostic_limits(limits: &wgpu::Limits) -> fieldcraft_model::progress::BackendLimits {
    fieldcraft_model::progress::BackendLimits {
        max_storage_buffers_per_shader_stage: limits.max_storage_buffers_per_shader_stage,
        max_buffer_size: limits.max_buffer_size,
        max_storage_buffer_binding_size: limits.max_storage_buffer_binding_size,
    }
}

/// Setup/failure boundaries only. A reporter belongs to one command, so concurrent solves
/// cannot overwrite one another's adapter details. Process counter scopes stay explicit.
fn update_diagnostic_phase(phase: Option<&str>) {
    if let Some(progress) = fieldcraft_model::progress::current()
        && let Some(mut context) = progress.backend_diagnostic()
    {
        if let Some(phase) = phase {
            context.phase = phase.to_string();
        }
        context.devices_opened = Some(DEVICES_OPENED.load(Ordering::Relaxed));
        context.instances_opened = Some(select::instances_opened());
        progress.set_backend_diagnostic(Some(context));
    }
}

/// Steps per submission: the stability check and a cancel take effect between submissions.
const MAX_CHUNK: u64 = 64;

/// How long one wait for the device may take before the solve gives up on it.
const DEVICE_TIMEOUT: std::time::Duration = std::time::Duration::from_secs(120);

/// How long a readback waits for its mapping callback before it polls the device again.
const CALLBACK_WAIT: std::time::Duration = std::time::Duration::from_millis(10);

/// Wait for the mapping callback itself, not just the submission: another thread may have
/// collected the callback in its poll but not invoked it yet (#800). The polling closure keeps
/// this wait testable without a GPU or a scheduler-dependent race.
fn wait_for_readback(
    rx: &std::sync::mpsc::Receiver<std::result::Result<(), wgpu::BufferAsyncError>>,
    timeout: std::time::Duration,
    mut poll: impl FnMut(std::time::Duration) -> Result<()>,
) -> Result<()> {
    let start = std::time::Instant::now();
    let deadline = start + timeout;
    loop {
        let left = deadline.saturating_duration_since(std::time::Instant::now());
        poll(left)?;
        match rx.recv_timeout(CALLBACK_WAIT.min(left)) {
            Ok(mapped) => return mapped.map_err(gpu_error),
            Err(std::sync::mpsc::RecvTimeoutError::Timeout) if std::time::Instant::now() < deadline => {}
            Err(std::sync::mpsc::RecvTimeoutError::Timeout) => {
                return Err(gpu_error(format!("the readback did not complete: mapping callback timed out after {} s", timeout.as_secs())));
            }
            Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => {
                return Err(gpu_error(format!(
                    "the readback did not complete: mapping callback disconnected after {:.3} s",
                    start.elapsed().as_secs_f64()
                )));
            }
        }
    }
}

/// Seconds in a nanosecond: GPU timestamp periods are in nanoseconds (wgpu).
const NANOSECOND: f64 = 1e-9; // unit-factors: wall-clock profiling time, not a model quantity

/// How many workgroups a dispatch runs: a count known to the host, or the count the device left at a byte offset
/// of the Spalart–Allmaras gate buffer (`sa_gate` in lbm.wgsl), read by an indirect dispatch.
#[derive(Clone, Copy, Debug)]
enum Groups {
    Fixed((u32, u32)),
    SaGate(u64),
}

/// A bounded chunk's dispatches, shared by the normal and timestamped paths.
type Dispatch = (usize, &'static str, Groups);

/// A vector of `len` copies of `value`, or [`Error::Limit`] when memory runs out (the host
/// arrays are sized by the grid: 16 M cells is over a gigabyte of populations).
fn filled<T: Clone>(len: usize, value: T, what: &str) -> Result<Vec<T>> {
    let mut v = Vec::new();
    v.try_reserve_exact(len).map_err(|_| Error::Limit(format!("not enough memory for the {what} ({len} entries)")))?;
    v.resize(len, value);
    Ok(v)
}

/// An empty vector with room for `len`, or [`Error::Limit`].
fn reserved<T>(len: usize, what: &str) -> Result<Vec<T>> {
    let mut v = Vec::new();
    v.try_reserve_exact(len).map_err(|_| Error::Limit(format!("not enough memory for the {what} ({len} entries)")))?;
    Ok(v)
}

/// Workgroup counts (x, y) covering `count` items: one row of up to [`MAX_GROUPS_X`], or rows of
/// exactly that many.
fn groups(count: usize) -> Result<(u32, u32)> {
    let total = u32::try_from(count.div_ceil(WG as usize).max(1)).map_err(|_| Error::Limit("too many cells for one dispatch".into()))?;
    let gx = total.min(MAX_GROUPS_X);
    let gy = total.div_ceil(gx);
    if gy > 65535 {
        return Err(Error::Limit("too many cells for one dispatch".into()));
    }
    Ok((gx, gy))
}

fn bytes_u32(v: &[u32]) -> Vec<u8> {
    v.iter().flat_map(|x| x.to_le_bytes()).collect()
}

fn bytes_f32(v: &[f32]) -> Vec<u8> {
    v.iter().flat_map(|x| x.to_le_bytes()).collect()
}

/// Register this backend with `fieldcraft_lbm` (an application does this once at start), so
/// `solve.fluid` with `backend: "gpu"` steps on the device `FIELDCRAFT_GPU` picks.
pub fn register() {
    fieldcraft_lbm::register_backend(
        Box::new(|flow, _setup| GpuFlow::from_env(flow).map(|g| Box::new(g) as Box<dyn Backend>)),
        Box::new(buffer_limit),
    );
}

/// The most bytes one storage buffer may hold under `limits`.
fn buffer_cap(limits: &wgpu::Limits) -> u64 {
    limits.max_storage_buffer_binding_size.min(limits.max_buffer_size)
}

/// The most bytes one storage buffer may hold on the adapter `FIELDCRAFT_GPU` picks (the
/// device is requested with the adapter's own limits, see [`GpuFlow::with_options`]): asked once
/// per process, since enumerating adapters is slow.
fn buffer_limit() -> Option<u64> {
    static LIMIT: std::sync::OnceLock<Option<u64>> = std::sync::OnceLock::new();
    *LIMIT.get_or_init(|| {
        let policy = Policy::from_env().ok()?;
        let (adapter, _) = select::adapter(policy).ok()??;
        Some(buffer_cap(&adapter.limits()))
    })
}

/// How the momentum populations stream (see `lbm.wgsl`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Streaming {
    /// In place: measured faster on every device tried (RTX 4090, GB10, M4 Max; #563).
    #[default]
    Auto,
    /// One population buffer, collided and streamed in place (the AA pattern).
    InPlace,
    /// Two population buffers: collide in place, then pull into the other (A–B).
    TwoBuffers,
}

/// How a [`GpuFlow`] runs; the defaults are what a solve uses.
#[derive(Clone, Copy, Debug, Default)]
pub struct Options {
    pub streaming: Streaming,
    /// Time every kernel with timestamp queries ([`GpuFlow::kernel_times`]). Each dispatch then
    /// gets its own pass and every chunk waits for its timestamps: for measurements, not solves.
    pub profile: bool,
}

/// GPU time per kernel, summed over the dispatches since the flow was created (with
/// [`Options::profile`]).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct KernelTime {
    pub dispatches: u64,
    pub seconds: f64,
}

/// A prepared flow on the device.
pub struct GpuFlow {
    device: wgpu::Device,
    queue: wgpu::Queue,
    lost: Arc<AtomicBool>,
    /// With [`Options::profile`]: the GPU time of each kernel so far.
    kernel_times: Option<std::cell::RefCell<std::collections::BTreeMap<&'static str, KernelTime>>>,
    /// How long compiling the kernels took for this flow (zero when the process had compiled
    /// them on this device before).
    pipeline_seconds: f64,
    /// The open-target buffer, its host copy at the full velocities, which open cells are velocity faces (the rows an
    /// inlet ramp moves each step, see `write_ramp_targets`), the lattice velocity the ramp starts from, and the bytes
    /// written each ramped step (kept, so the ramp allocates nothing per step).
    open_targets: wgpu::Buffer,
    open_host: Vec<f32>,
    open_velocity: Vec<bool>,
    inlet_from: [f64; 3],
    open_bytes: Vec<u8>,
    /// The steps over which the velocity faces rise from the initial field (0: none).
    inlet_ramp_steps: u64,
    aa: bool,
    adapter: String,
    /// The kernels, shared with every flow on this device that uses the same variant.
    kernels: Arc<Kernels>,
    /// Each kernel's two bind groups: AB swaps populations; AA keeps one population buffer and
    /// changes its orientation. Both modes swap the separate scalar lattice buffers.
    bind: HashMap<&'static str, [wgpu::BindGroup; 2]>,
    /// Which bind group's `f` holds the state.
    current: usize,
    n: usize,
    cells: (u32, u32),
    link_count: usize,
    links_groups: (u32, u32),
    /// The wall model's sample dispatch, when there are modelled wall cells, and its buffer.
    wall_groups: Option<(u32, u32)>,
    /// Whether the wall rows are the halfway wall-function bounce's (`bounce_sample`).
    wall_bounce: bool,
    /// Whether they are the on-node bounce's boundary nodes (`bounce_sample`, `node_bounce`).
    on_node: bool,
    /// Whether the Spalart–Allmaras model's own wall law runs on them (`sa_impose`).
    sa_law: bool,
    /// Whether the collision takes the finite-difference velocity gradient (the hybrid collision,
    /// Vreman's model): `gradient_velocity` runs before it.
    gradients: bool,
    walls: wgpu::Buffer,
    wall_count: usize,
    /// Van Driest's damping, when it has wall cells.
    damping: Option<Damping>,
    /// The uniforms of the two phases (the body acceleration can change between steps).
    params: [wgpu::Buffer; 2],
    open_count: usize,
    open_groups: (u32, u32),
    /// Whether a pressure face needs the preparatory outlet pass.
    prepare_outlets: bool,
    /// TRT velocity-inlet reconstruction has staged residuals.
    inlets: bool,
    group_count: usize,
    force_groups: (u32, u32),
    stats: wgpu::Buffer,
    moments: wgpu::Buffer,
    forces: wgpu::Buffer,
    partials: wgpu::Buffer,
    partial_count: usize,
    /// Where the fans and porous zones are in the flags buffer ([`crate::zones`]).
    zones: crate::zones::Layout,
    /// The workgroups of `fan_partials` (one per `WG` entries of the fans' cell lists).
    fan_groups: (u32, u32),
    /// The scalar populations remain A–B with heat; and T₀ they are shifted by.
    thermal: Option<[wgpu::Buffer; 2]>,
    initial_temperature: f64,
    fluid: Vec<bool>,
    fluid_cells: usize,
    groups: Vec<Group>,
    empty_obstacles: Vec<String>,
    /// With interpolated walls, how the obstacles' links bounce back (the flow's).
    wall_links: Option<fieldcraft_lbm::WallLinks>,
    steps_done: u64,
    // Last uploaded uniform acceleration, used only by the momentum diagnostic.
    diagnostic_acceleration: [f64; 3],
    /// With Smagorinsky's model: the fluid's own viscosity (lattice units), and the largest eddy
    /// viscosity of the last chunk over it.
    nu0: f64,
    eddy_ratio: f64,
    /// The momentum (xyz) and heat (w) each group received in the last step, once read back
    /// (zero before the first step).
    exchange_cache: Option<Vec<[f64; 4]>>,
    /// Each group's share of the momentum from the populations' weights, which the kernel leaves
    /// out (`link_forces` sums the deviations): added to what it reads back.
    weight_forces: Vec<[f64; 3]>,
    /// The conducting solids, when there are any.
    solid: Option<Solids>,
    /// The Spalart–Allmaras model, when the flow has it, and its per-cell vorticity and wall
    /// distance buffer.
    sa: Option<SaDevice>,
    sa_cells: Option<wgpu::Buffer>,
}

/// The Spalart–Allmaras model on the device (see `lbm.wgsl`): its ν̃ buffer, the gate of its sub-step passes and
/// what its sub-stepping last did. The device chooses each sub-step's dt from that sub-step's largest coefficient
/// sum, as `SaField::advance` does (`sa_plan`).
struct SaDevice {
    nu_tilde: wgpu::Buffer,
    /// The workgroup counts of the gated passes (`sa_gate`): `sa_plan` writes them, indirect dispatches read them.
    gate: wgpu::Buffer,
    /// A fixed sub-step count ([`GpuFlow::fix_sa_substeps`]); none: as many as the monotone bound needs.
    fixed: Option<u32>,
    /// The last chunk's sub-stepping; none before the first chunk.
    last: Option<SaChunk>,
}

/// What ν̃'s sub-stepping did in one chunk.
#[derive(Clone, Copy, Debug)]
struct SaChunk {
    /// The most sub-steps one lattice step took.
    substeps: u32,
    /// The largest sub-step dt × coefficient sum (the monotone bound is 1).
    bound: f64,
}

impl SaDevice {
    /// The sub-step slots encoded per lattice step: the fixed count, or the most a lattice step may take.
    fn slots(&self) -> u32 {
        self.fixed.unwrap_or(SA_MAX_SUBSTEPS)
    }
}

/// The Spalart–Allmaras sub-steps per lattice step, at most (`fieldcraft_lbm::sa::MAX_SUBSTEPS`).
const SA_MAX_SUBSTEPS: u32 = fieldcraft_lbm::sa::MAX_SUBSTEPS;
/// The most steps of the wall law's inversion on the device (lbm.wgsl, `sa_law_y_plus`): f32's mantissa bits. The
/// residual y⁺u⁺(y⁺) − Re is convex (for c_v1 below 7.15; the model's is 7.1), so Newton's steps from the bracket's
/// upper end come down on the root from above, and each cuts the distance to it by more than half (the residual's
/// slope at that end is within 3 % of its slope at the root): 24 steps would reach the last of 24 bits by halving
/// alone. It bounds the loop and is not reached (at most 8 evaluations for Re from 1e-8 to the largest it takes).
const SA_LAW_STEPS: u32 = f32::MANTISSA_DIGITS;

/// The largest Reynolds number U y / ν the wall law's inversion takes on the device: its y⁺ is at most Re, and
/// (κ y⁺)³ (f_v1's) is finite in f32 below ∛f32::MAX / κ, so the kernel forms no infinity. The lattice's own values
/// are below 1e5.
fn sa_law_re_max() -> f64 {
    f64::from(f32::MAX).cbrt() / fieldcraft_lbm::sa::KAPPA
}
/// `params.sa`'s byte offset in the uniforms, and the fixed sub-step count's within it (0: none).
const SA_PARAMS: u64 = 192;
const SA_FIXED: u64 = SA_PARAMS + 8;
/// The words of the `stats` buffer (lbm.wgsl) and, among them, those of ν̃'s sub-stepping.
const STATS_WORDS: usize = 16;
const STAT_SA_MOST: usize = 4;
const STAT_SA_NOT_FINITE: usize = 5;
const STAT_SA_STOP: usize = 6;
const STAT_SA_SUBSTEPS: usize = 7;
const STAT_SA_BOUND: usize = 12;
/// The byte offsets of the two gated passes' workgroup counts in `sa_gate` (three u32 each).
const SA_GATE_RATE: u64 = 0;
const SA_GATE_UPDATE: u64 = 12;

/// The Spalart–Allmaras model's box-face kinds for `lbm.wgsl` (2 bits per face: 1 wall,
/// 2 inflow, 3 open), checked against every fluid cell's faces on the CPU: the device's rule is a
/// fluid neighbour, a boundary node of the on-node wall (a wall one cell away), a solid cell (a
/// halfway wall) or, beyond a face that is not periodic, that face's one kind. A face it cannot
/// reproduce (an inlet patch) is refused.
fn sa_faces(flow: &Flow, field: &fieldcraft_lbm::sa::SaField) -> Result<u32> {
    use fieldcraft_lbm::sa::Side;
    let refuse = |what: String| {
        Error::Invalid(format!("not supported yet: the Spalart–Allmaras model on the GPU with {what}; solve on the CPU (`backend: \"cpu\"`)"))
    };
    let grid = flow.grid();
    let periodic = flow.periodic();
    let edge = |p: [usize; 3], k: usize| {
        let axis = k / 2;
        let at = if k % 2 == 1 { p[axis] + 1 == grid.cells[axis] } else { p[axis] == 0 };
        at && !periodic[axis]
    };
    let mut kinds = [None::<u32>; 6];
    for (cell, sides) in field.sides().iter().enumerate() {
        if !flow.is_fluid(cell) {
            continue;
        }
        let p = grid.coords(cell);
        for (k, side) in sides.iter().enumerate() {
            if !edge(p, k) {
                continue;
            }
            let kind = match side {
                Side::Wall => 1,
                Side::Inflow => 2,
                Side::Open => 3,
                other => return Err(refuse(format!("a box face whose cells meet {other:?}"))),
            };
            match kinds.get_mut(k) {
                Some(slot @ None) => *slot = Some(kind),
                Some(Some(prev)) if *prev != kind => return Err(refuse("two kinds of face on one box face (an inlet patch)".into())),
                _ => {}
            }
        }
    }
    // The boundary nodes of the on-node wall, in cell order (lbm.wgsl, `sa_side`: flag NODE).
    let nodes = flow.wall_nodes().map_or(&[][..], |n| n.nodes());
    for (cell, sides) in field.sides().iter().enumerate() {
        if !flow.is_fluid(cell) {
            continue;
        }
        let p = grid.coords(cell);
        for (k, side) in sides.iter().enumerate() {
            let (axis, up) = (k / 2, k % 2 == 1);
            let device = if edge(p, k) {
                match kinds.get(k).copied().flatten() {
                    Some(1) => Side::Wall,
                    Some(2) => Side::Inflow,
                    _ => Side::Open,
                }
            } else {
                let n = grid.cells[axis];
                let mut q = p;
                q[axis] = if up { (p[axis] + 1) % n } else { (p[axis] + n - 1) % n };
                let nb = grid.index(q);
                if flow.is_fluid(nb) {
                    Side::Cell(u32::try_from(nb).map_err(|_| Error::Limit("too many cells for the GPU solver".into()))?)
                } else if nodes.binary_search_by_key(&nb, |w| w.cell as usize).is_ok() {
                    Side::Node
                } else {
                    Side::Wall
                }
            };
            if device != *side {
                return Err(refuse(format!(
                    "a face the device's neighbour rule does not reproduce (cell {cell}: {side:?}, the device's {device:?})"
                )));
            }
        }
    }
    Ok(kinds.iter().enumerate().fold(0u32, |bits, (k, kind)| bits | kind.unwrap_or(3) << (2 * k)))
}

/// Van Driest's damping on the device (see `lbm.wgsl`, `damping`).
struct Damping {
    /// The friction velocities first, then the wall cells' rows and the cells' distances.
    buffer: wgpu::Buffer,
    groups: (u32, u32),
    /// The wall cells' distances to their walls, and the fluid's viscosity (lattice units), for
    /// their y⁺.
    distances: Vec<f64>,
    nu: f64,
}

/// Van Driest's damping data in the layout of `lbm.wgsl`'s `damping`, and its wall cells'
/// distances: none without damping or without wall cells.
fn damping_data(flow: &Flow, n: usize) -> Result<Option<(Vec<f32>, Vec<f64>)>> {
    let Some(walls) = flow.walls().filter(|w| w.damped()) else { return Ok(None) };
    let distances: Vec<f64> = walls.wall_cells().map(|w| w.2).collect();
    let d = distances.len();
    if d == 0 {
        return Ok(None);
    }
    let too_many = || Error::Limit("too many cells for the GPU's wall distances".into());
    let len = n.checked_mul(2).and_then(|v| v.checked_add(9 * d)).filter(|v| u32::try_from(*v).is_ok()).ok_or_else(too_many)?;
    let mut data = reserved(len, "wall distances")?;
    data.resize(d, 0.0);
    for (cell, link, distance, velocity, _) in walls.wall_cells() {
        let c = fieldcraft_lbm::lattice::c(link);
        let norm = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
        data.extend(c.map(|v| (v / norm) as f32));
        data.push(distance as f32);
        data.extend(velocity.map(|v| v as f32));
        data.push(f32::from_bits(u32::try_from(cell).map_err(|_| too_many())?));
    }
    for cell in 0..n {
        match (walls.distance(cell), walls.owner(cell).and_then(|o| u32::try_from(o).ok())) {
            (Some(y), Some(owner)) => data.extend([y as f32, f32::from_bits(owner)]),
            _ => data.extend([0.0, f32::from_bits(u32::MAX)]),
        }
    }
    Ok(Some((data, distances)))
}

/// The conducting solids on the device (see `lbm.wgsl`, "Conducting solids").
struct Solids {
    /// Their state (the temperatures first, as θ = T − T₀).
    state: wgpu::Buffer,
    /// Their cells (grid indices) and each solid's cells.
    cells: Vec<u32>,
    by_solid: Vec<Vec<u32>>,
    /// Each solid's share of its power generated in the box (the CPU's).
    power_share: Vec<f64>,
    substeps: u32,
    cell_groups: (u32, u32),
    link_groups: (u32, u32),
}

/// A conducting cell's face kinds, as `lbm.wgsl` names them.
const FACE_NONE: u32 = 0;
const FACE_SOLID: u32 = 1;
const FACE_HELD: u32 = 2;
const FACE_FLUX: u32 = 3;

/// The conducting solids on the device: their data in the layouts `lbm.wgsl` reads ("Conducting
/// solids"), its params, and what the host keeps of them.
struct SolidUpload {
    u: Vec<u32>,
    f: Vec<f32>,
    state: Vec<f32>,
    params: [u32; 4],
    cells: Vec<u32>,
    by_solid: Vec<Vec<u32>>,
    power_share: Vec<f64>,
    substeps: u32,
}

/// The conducting solids' data, temperatures as θ relative to `t0`.
fn solid_data(solid: &fieldcraft_lbm::conduction::SolidHeat, t0: f64) -> Result<SolidUpload> {
    use fieldcraft_lbm::conduction::Face;
    let u = |v: usize| u32::try_from(v).map_err(|_| Error::Limit("too many conducting cells for the GPU".into()));
    let m = solid.cells.len();
    let k = solid.interface.len();
    // The interface links ordered by conducting cell (stable: the CPU's order within a cell),
    // and each cell's first one.
    let mut links: Vec<&fieldcraft_lbm::conduction::Interface> = solid.interface.iter().collect();
    links.sort_by_key(|l| l.solid);
    let mut count = vec![0usize; m + 1];
    for l in &links {
        if let Some(c) = count.get_mut(l.solid as usize + 1) {
            *c += 1;
        }
    }
    let mut su = reserved(2 * m + 1 + 4 * k + 12 * m, "conducting cells")?;
    su.extend_from_slice(&solid.cells);
    let mut start = 0usize;
    for c in &count[..m + 1] {
        start += c;
        su.push(u(start)?);
    }
    for l in &links {
        su.extend_from_slice(&[l.cell, u32::from(l.q), l.solid, l.link]);
    }
    let mut sf = reserved(14 * m + k, "conducting cells")?;
    sf.extend(solid.cell.iter().map(|c| c.capacity as f32));
    sf.extend(solid.cell.iter().map(|c| c.source as f32));
    for c in &solid.cell {
        for face in &c.faces {
            // A wall's `other` is its box face, where the heat it takes is counted.
            let (kind, other, g, value) = match *face {
                Face::None => (FACE_NONE, 0, 0.0, 0.0),
                Face::Solid { other, g } => (FACE_SOLID, other, g, 0.0),
                Face::Held { t, g, wall } => (FACE_HELD, u32::from(wall), g, t - t0),
                Face::Flux { q, wall } => (FACE_FLUX, u32::from(wall), 0.0, q),
            };
            su.extend_from_slice(&[kind, other]);
            sf.extend_from_slice(&[g as f32, value as f32]);
        }
    }
    sf.extend(links.iter().map(|l| l.weight as f32));
    let mut state = filled(11 * m + 3 * k, 0.0f32, "conducting state")?;
    for (slot, temp) in state.iter_mut().zip(&solid.temperature) {
        *slot = (temp - t0) as f32;
    }
    let substeps = solid.substeps.max(1);
    Ok(SolidUpload {
        u: su,
        f: sf,
        state,
        params: [u(m)?, u(k)?, 0, (1.0 / substeps as f32).to_bits()],
        cells: solid.cells.clone(),
        by_solid: solid.by_solid.clone(),
        power_share: solid.power_share.clone(),
        substeps,
    })
}

/// The entry points of `lbm.wgsl` a flow dispatches.
const KERNELS: [&str; 42] = [
    "clear_eddy",
    "gradient_velocity",
    "fan_partials",
    "fan_update",
    "zone_samples",
    "collide",
    "wall_sample",
    "damping_refresh",
    "bounce_sample",
    "node_bounce",
    "stream",
    "stream_links",
    "stream_links_exchange",
    "scatter_links",
    "outlet_convect",
    "inlet_prepare",
    "open_boundaries",
    "link_forces",
    "wall_forces",
    "group_forces",
    "cell_moments",
    "wall_moments",
    "mass",
    "mean_velocity",
    "collide_thermal",
    "stream_thermal",
    "stream_links_thermal",
    "open_thermal",
    "thermal_check",
    "solid_ab",
    "solid_sub0",
    "solid_sub1",
    "solid_copy",
    "solid_scatter",
    "solid_contrib",
    "solid_wall_heat",
    "sa_prepare",
    "sa_begin",
    "sa_rate",
    "sa_plan",
    "sa_update",
    "sa_impose",
];

/// The bindings each kernel uses, read from the shader (naga's analysis of which globals an entry
/// point reaches): each kernel gets a bind group of only those. One layout of all 26 buffers
/// needs 25 storage buffers per compute stage, more than GL's 16 (#640); the busiest kernel
/// (`collide`, with the gradient velocities of the hybrid collision and Vreman's model) needs 8,
/// WebGPU's default.
struct Reflection {
    kernels: Vec<(&'static str, Vec<(u32, wgpu::BufferBindingType)>)>,
    /// The most storage buffers one kernel binds.
    storage_buffers: u32,
}

fn reflection() -> Result<&'static Reflection> {
    static REFLECTION: OnceLock<std::result::Result<Reflection, String>> = OnceLock::new();
    REFLECTION.get_or_init(reflect).as_ref().map_err(|e| gpu_error(format!("the fluid shader does not parse: {e}")))
}

fn reflect() -> std::result::Result<Reflection, String> {
    use wgpu::naga;
    let module = naga::front::wgsl::parse_str(SHADER).map_err(|e| e.emit_to_string(SHADER))?;
    let info = naga::valid::Validator::new(naga::valid::ValidationFlags::all(), naga::valid::Capabilities::all())
        .validate(&module)
        .map_err(|e| e.emit_to_string(SHADER))?;
    let mut kernels = Vec::with_capacity(KERNELS.len());
    for name in KERNELS {
        let index = module.entry_points.iter().position(|e| e.name == name).ok_or_else(|| format!("no entry point {name}"))?;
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
            bindings.push((binding.binding, ty));
        }
        bindings.sort_by_key(|(b, _)| *b);
        kernels.push((name, bindings));
    }
    let storage = |b: &[(u32, wgpu::BufferBindingType)]| b.iter().filter(|(_, t)| matches!(t, wgpu::BufferBindingType::Storage { .. })).count();
    let storage_buffers = kernels.iter().map(|(_, b)| storage(b)).max().unwrap_or(0) as u32;
    Ok(Reflection { kernels, storage_buffers })
}

/// Refuse an adapter that allows fewer storage buffers per compute stage than a kernel binds,
/// before anything is built, with what to do instead.
fn check_storage_buffers(backend: wgpu::Backend, have: u32, need: u32) -> Result<()> {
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
    Err(Error::Backend(format!(
        "this GPU's {backend} backend allows {have} storage buffers per compute stage and the fluid solver needs {need}: solve with `backend: \"cpu\"`, or use a Vulkan, Metal or DX12 adapter (`WGPU_BACKEND`)"
    )))
}

/// The override constants a flow's kernels are compiled with.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Variant {
    aa: bool,
    inlets: bool,
    regularized: bool,
    mrt: bool,
    smagorinsky: bool,
    wall_model: bool,
    van_driest: bool,
    wall_bounce: bool,
    /// Han et al.'s on-node wall-function bounce (`node_bounce`).
    on_node: bool,
    /// The hybrid collision, Vreman's model, and the hybrid collision's dynamic σ.
    hrr: bool,
    vreman: bool,
    dynamic: bool,
    /// The hybrid collision's trace relaxation (`Flow::set_trace_bulk_one`).
    trace_bulk: bool,
    /// Fans or porous zones.
    zones: bool,
    /// Interpolated wall links.
    interpolated: bool,
    /// The Spalart–Allmaras model.
    sa: bool,
    /// Its own wall law on the on-node wall (`spalart_allmaras_bounce`).
    sa_law: bool,
    /// The matched on-node wall's layer rows per node (`LAYER_ROWS`; 0 without the matched wall).
    layer_rows: u32,
    /// Some of them take the quadratic form.
    quadratic: bool,
}

/// A compiled kernel: its pipeline, its bind group's layout and the bindings in it.
struct Kernel {
    pipeline: wgpu::ComputePipeline,
    layout: wgpu::BindGroupLayout,
    bindings: Vec<u32>,
}

type Kernels = HashMap<&'static str, Kernel>;

/// The values of `lbm.wgsl`'s override constants for `variant`: what every kernel of a flow is compiled with
/// (the switches, and the physical constants taken from `fieldcraft_lbm` so the device and the CPU share one source).
fn pipeline_constants(variant: Variant) -> Vec<(&'static str, f64)> {
    let fieldcraft_lbm::sa_law::Factors { p: [p1, p2], q: [q1, q2], a: [a1, a2], b: [b1, b2] } = fieldcraft_lbm::sa_law::factors();
    vec![
        ("WG", f64::from(WG)),
        ("KIND_PULL", f64::from(KIND_PULL)),
        ("KIND_BOUNCE", f64::from(KIND_BOUNCE)),
        ("KIND_REFLECT", f64::from(KIND_REFLECT)),
        ("KIND_OPEN", f64::from(KIND_OPEN)),
        ("OUTLET", OUTLET as f64),
        ("FACE_NONE", f64::from(FACE_NONE)),
        ("FACE_SOLID", f64::from(FACE_SOLID)),
        ("FACE_HELD", f64::from(FACE_HELD)),
        ("FACE_FLUX", f64::from(FACE_FLUX)),
        ("AA_MODE", if variant.aa { 1.0 } else { 0.0 }),
        ("INLETS", if variant.inlets { 1.0 } else { 0.0 }),
        ("REGULARIZED", if variant.regularized { 1.0 } else { 0.0 }),
        ("MRT", if variant.mrt { 1.0 } else { 0.0 }),
        ("SMAGORINSKY", if variant.smagorinsky { 1.0 } else { 0.0 }),
        ("WALL_MODEL", if variant.wall_model { 1.0 } else { 0.0 }),
        ("VAN_DRIEST", if variant.van_driest { 1.0 } else { 0.0 }),
        ("WALL_BOUNCE", if variant.wall_bounce { 1.0 } else { 0.0 }),
        ("ON_NODE", if variant.on_node { 1.0 } else { 0.0 }),
        ("HRR", if variant.hrr { 1.0 } else { 0.0 }),
        ("VREMAN", if variant.vreman { 1.0 } else { 0.0 }),
        ("DYNAMIC", if variant.dynamic { 1.0 } else { 0.0 }),
        ("TRACE_BULK", if variant.trace_bulk { 1.0 } else { 0.0 }),
        ("ZONES", if variant.zones { 1.0 } else { 0.0 }),
        ("INTERPOLATED", if variant.interpolated { 1.0 } else { 0.0 }),
        ("SA", if variant.sa { 1.0 } else { 0.0 }),
        ("SA_MAX_SUBSTEPS", f64::from(SA_MAX_SUBSTEPS)),
        ("SA_LAW", if variant.sa_law { 1.0 } else { 0.0 }),
        ("SA_KAPPA", fieldcraft_lbm::sa::KAPPA),
        ("SA_CV1_3", fieldcraft_lbm::sa::C_V1.powi(3)),
        ("NODE", f64::from(NODE)),
        ("LAYER_ROWS", f64::from(variant.layer_rows)),
        ("BOUNCE_KAPPA", fieldcraft_lbm::wall::BOUNCE_KAPPA),
        ("BOUNCE_B", fieldcraft_lbm::wall::BOUNCE_B),
        ("MIXING_KAPPA", fieldcraft_lbm::wall::MIXING_KAPPA),
        ("MIXING_A_PLUS", fieldcraft_lbm::wall::MIXING_A_PLUS),
        ("SPALDING_ITERATIONS", fieldcraft_lbm::wall::SPALDING_ITERATIONS as f64),
        ("RESET", f64::from(RESET)),
        ("INTERP", f64::from(INTERP)),
        ("QUAD", f64::from(QUAD)),
        ("SA_LAW_P1", p1),
        ("SA_LAW_Q1", q1),
        ("SA_LAW_A1", a1),
        ("SA_LAW_B1", b1),
        ("SA_LAW_P2", p2),
        ("SA_LAW_Q2", q2),
        ("SA_LAW_A2", a2),
        ("SA_LAW_B2", b2),
        ("SA_LAW_STEPS", f64::from(SA_LAW_STEPS)),
        ("SA_LAW_RE_MAX", sa_law_re_max()),
        ("QUADRATIC", if variant.quadratic { 1.0 } else { 0.0 }),
        ("MAX_SPEED", MAX_LATTICE_SPEED),
    ]
}

/// The kernels of `variant` on `device`, each with the layout of the bindings it uses.
fn compile(device: &wgpu::Device, variant: Variant) -> Result<Kernels> {
    let module =
        device.create_shader_module(wgpu::ShaderModuleDescriptor { label: Some("fieldcraft lbm"), source: wgpu::ShaderSource::Wgsl(SHADER.into()) });
    let constants = pipeline_constants(variant);
    let mut kernels = HashMap::with_capacity(KERNELS.len());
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
            compilation_options: wgpu::PipelineCompilationOptions { constants: &constants, ..Default::default() },
            cache: None,
        });
        kernels.insert(*name, Kernel { pipeline, layout, bindings: bindings.iter().map(|(b, _)| *b).collect() });
    }
    Ok(kernels)
}

/// A device opened for fluid solves, kept for the process with the kernels compiled on it, so a
/// solve after the first compiles nothing (#588: DX12 keeps its compiled shaders per device, and
/// recompiling them with FXC took 9 s per solve). Pipelines cannot outlive their device, so the
/// device is what is kept; wgpu's pipeline cache, which could keep them across runs, is unsafe
/// to create (and a stub on DX12).
struct Shared {
    /// The adapter and the features the device was opened with.
    key: String,
    device: wgpu::Device,
    queue: wgpu::Queue,
    /// Set by the device-lost callback: the next solve opens a new device.
    lost: Arc<AtomicBool>,
    kernels: Mutex<Vec<(Variant, Arc<Kernels>)>>,
}

/// The devices kept so far (one per adapter and feature set).
static DEVICES: Mutex<Vec<Arc<Shared>>> = Mutex::new(Vec::new());
/// Successful LBM compute-device creations, including devices subsequently lost/retired.
static DEVICES_OPENED: AtomicU64 = AtomicU64::new(0);

/// The kept device for `adapter` with `features`, or a new one, opened with the adapter's buffer
/// sizes and `storage_buffers` per compute stage.
fn shared_device(adapter: &wgpu::Adapter, features: wgpu::Features, storage_buffers: u32) -> Result<(Arc<Shared>, bool)> {
    let info = adapter.get_info();
    let key = format!("{:?} {} {:04x}:{:04x} {:?} {} {features:?}", info.backend, info.name, info.vendor, info.device, info.device_type, info.driver);
    let mut devices = DEVICES.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
    devices.retain(|d| !d.lost.load(Ordering::Acquire));
    if let Some(d) = devices.iter().find(|d| d.key == key) {
        return Ok((d.clone(), false));
    }
    let have = adapter.limits();
    let mut limits = wgpu::Limits::default().using_resolution(have.clone());
    limits.max_buffer_size = have.max_buffer_size;
    limits.max_storage_buffer_binding_size = have.max_storage_buffer_binding_size;
    // Exactly what the busiest kernel binds, so every device (the CI's lavapipe too) proves the
    // kernels fit an adapter that allows no more.
    limits.max_storage_buffers_per_shader_stage = storage_buffers;
    update_diagnostic_phase(Some("device_requested"));
    let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
        label: Some("fieldcraft lbm"),
        required_features: features,
        required_limits: limits,
        ..Default::default()
    }))
    .map_err(gpu_error)?;
    DEVICES_OPENED.fetch_add(1, Ordering::Relaxed);
    let lost = Arc::new(AtomicBool::new(false));
    let flag = lost.clone();
    device.set_device_lost_callback(move |reason, message| {
        log::warn!("the fluid solver's GPU device was lost ({reason:?}): {message}");
        flag.store(true, Ordering::Release);
    });
    let shared = Arc::new(Shared { key, device, queue, lost, kernels: Mutex::new(Vec::new()) });
    devices.push(shared.clone());
    Ok((shared, true))
}

impl Shared {
    /// The kernels of `variant`, compiled on the first solve that needs them; and how long that
    /// took (zero when they were compiled before).
    fn kernels(&self, variant: Variant) -> Result<(Arc<Kernels>, f64)> {
        let mut built = self.kernels.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some((_, k)) = built.iter().find(|(v, _)| *v == variant) {
            return Ok((k.clone(), 0.0));
        }
        fieldcraft_model::progress::stage("Compiling the GPU kernels", None, "");
        let start = std::time::Instant::now();
        let scope = self.device.push_error_scope(wgpu::ErrorFilter::Validation);
        let kernels = compile(&self.device, variant)?;
        // Kept only when they compiled.
        if let Some(e) = pollster::block_on(scope.pop()) {
            return Err(gpu_error(e));
        }
        let kernels = Arc::new(kernels);
        built.push((variant, kernels.clone()));
        Ok((kernels, start.elapsed().as_secs_f64()))
    }
}

impl GpuFlow {
    /// `flow` on the device `FIELDCRAFT_GPU` picks.
    pub fn from_env(flow: &Flow) -> Result<GpuFlow> {
        let policy = Policy::from_env().map_err(gpu_error)?;
        GpuFlow::new(flow, policy)
    }

    /// `flow` (its grid, rules and initial state: everything the step needs) on the device
    /// `policy` picks.
    pub fn new(flow: &Flow, policy: Policy) -> Result<GpuFlow> {
        GpuFlow::with_options(flow, policy, Options::default())
    }

    /// [`GpuFlow::new`] with `options`.
    pub fn with_options(flow: &Flow, policy: Policy, options: Options) -> Result<GpuFlow> {
        if flow.has_baffles() {
            return Err(Error::Invalid("baffles are not supported on the GPU yet: solve on the CPU".into()));
        }
        if flow.characteristic_outlet_cells() > 0 {
            return Err(Error::Invalid("the characteristic outlet is not supported on the GPU yet: solve on the CPU".into()));
        }
        if flow.rheology().is_some_and(|r| r.table.is_some()) {
            return Err(Error::Invalid(
                "the GPU backend does not follow a temperature-dependent viscosity (a viscosity table) yet: solve on the CPU (`backend: \"cpu\"`)"
                    .into(),
            ));
        }
        if let Some(r) = flow.rheology() {
            return Err(Error::Invalid(format!(
                "the GPU backend does not step a shear-dependent viscosity yet (a {} fluid): solve on the CPU (`backend: \"cpu\"`)",
                r.fluid.name()
            )));
        }
        if flow.phase_change() {
            return Err(Error::Invalid(
                "melting and freezing (a phase change in the fluid's material) are not on the GPU backend yet: solve on the CPU (`backend: \"cpu\"`)"
                    .into(),
            ));
        }
        if flow.free_surface() {
            return Err(Error::Invalid("a free surface is not on the GPU backend yet: solve on the CPU (`backend: \"cpu\"`)".into()));
        }
        if flow.radiates() {
            return Err(Error::Invalid(
                "radiation from conducting solids is not on the GPU backend yet: solve on the CPU (`backend: \"cpu\"`)".into(),
            ));
        }
        let sa_faces = match flow.spalart_allmaras() {
            None => None,
            Some(field) => {
                let refuse = |what: &str| {
                    Err(Error::Invalid(format!(
                        "not supported yet: the Spalart–Allmaras model on the GPU with {what}; solve on the CPU (`backend: \"cpu\"`)"
                    )))
                };
                if flow.sa_nu_tilde_held() {
                    return refuse("ν̃ held at a given field (a test mode)");
                }
                if flow.thermal().is_some() {
                    return refuse("heat");
                }
                if flow.hybrid_sigma() == Some(fieldcraft_model::HrrSigma::Dynamic) {
                    return refuse("the hybrid collision's dynamic σ");
                }
                if flow.sa_wall_distance().is_none_or(|d| d.len() != flow.grid().len()) {
                    return refuse("no wall distance");
                }
                Some(sa_faces(flow, field)?)
            }
        };
        fieldcraft_model::progress::backend_diagnostic(fieldcraft_model::progress::BackendDiagnostic {
            phase: "selecting_adapter".into(),
            devices_opened: Some(DEVICES_OPENED.load(Ordering::Relaxed)),
            instances_opened: Some(select::instances_opened()),
            counter_scope: "devices: successful LBM compute creations, including retired devices; viewport, meshing and external/driver devices are not counted. instances: gpu::select creations; external viewport and driver-internal instances are not counted.".into(),
            ..Default::default()
        });
        // Validate zone values before opening a device or doing device work.
        let n = flow.grid().len();
        let mut fluid_u32 = filled(n, 0u32, "cell flags")?;
        for (cell, flag) in fluid_u32.iter_mut().enumerate() {
            *flag = u32::from(flow.is_fluid(cell));
        }
        let zones = crate::zones::append(flow, &mut fluid_u32)?;
        if sa_faces.is_some() && zones.zones > 0 {
            return Err(Error::Invalid(
                "not supported yet: the Spalart–Allmaras model on the GPU with fans or porous zones; solve on the CPU (`backend: \"cpu\"`)".into(),
            ));
        }
        let Some((adapter, tier)) = select::adapter(policy).map_err(gpu_error)? else {
            return Err(Error::NoDevice);
        };
        let info = adapter.get_info();
        if sa_faces.is_some() && !adapter.get_downlevel_capabilities().flags.contains(wgpu::DownlevelFlags::INDIRECT_EXECUTION) {
            return Err(Error::Backend(
                "this GPU's backend has no indirect dispatch, which the Spalart–Allmaras model's sub-steps need: solve with `backend: \"cpu\"`"
                    .into(),
            ));
        }
        if let Some(progress) = fieldcraft_model::progress::current()
            && let Some(mut context) = progress.backend_diagnostic()
        {
            context.phase = "adapter_selected".into();
            context.backend = Some(format!("{:?}", info.backend));
            context.adapter = Some(info.name.clone());
            context.driver = Some(info.driver.clone());
            context.driver_info = Some(info.driver_info.clone());
            context.adapter_limits = Some(diagnostic_limits(&adapter.limits()));
            context.instances_opened = Some(select::instances_opened());
            progress.set_backend_diagnostic(Some(context));
        }
        let profile = options.profile;
        let features = if profile { wgpu::Features::TIMESTAMP_QUERY } else { wgpu::Features::empty() };
        if !adapter.features().contains(features) {
            return Err(gpu_error("profiling needs timestamp queries, which this adapter does not offer"));
        }
        let storage_buffers = reflection()?.storage_buffers;
        check_storage_buffers(info.backend, adapter.limits().max_storage_buffers_per_shader_stage, storage_buffers)?;
        let (shared, created) = shared_device(&adapter, features, storage_buffers)?;
        let (device, queue) = (&shared.device, &shared.queue);
        if let Some(progress) = fieldcraft_model::progress::current()
            && let Some(mut context) = progress.backend_diagnostic()
        {
            context.phase = if created { "device_created" } else { "device_reused" }.into();
            context.device_limits = Some(diagnostic_limits(&device.limits()));
            progress.set_backend_diagnostic(Some(context));
        }
        update_diagnostic_phase(None);
        let adapter_name = format!("{}{}", info.name, if tier == select::Tier::Software { " (software)" } else { "" });

        let aa = match options.streaming {
            Streaming::Auto | Streaming::InPlace => true,
            Streaming::TwoBuffers => false,
        };
        let elem = 4u64;
        let pop_bytes = elem * (Q * n) as u64;
        let cap = buffer_cap(&device.limits());
        if pop_bytes > cap {
            use fieldcraft_lbm::memory::megabytes;
            return Err(Error::Limit(format!(
                "{n} cells need {} of populations per buffer; this GPU allows {} per buffer: coarsen the spacing",
                megabytes(pop_bytes),
                megabytes(cap)
            )));
        }

        let flag_bytes = (fluid_u32.len() as u64).checked_mul(4).ok_or_else(|| Error::Limit("too much GPU zone data".into()))?;
        if flag_bytes > cap {
            return Err(Error::Limit(format!("GPU cell flags and fan/porous data need {flag_bytes} bytes; this device allows {cap} per buffer")));
        }

        // The state and the flags. The populations go up one direction at a time (below), so
        // the host never holds a whole single-precision copy of them beside the flow's.
        let thermal = flow.thermal();
        let t0 = thermal.map_or(0.0, |t| t.initial());
        let mut fluid = filled(n, false, "cell flags")?;
        for cell in 0..n {
            if let Some(b) = fluid.get_mut(cell) {
                *b = flow.is_fluid(cell);
            }
        }
        // The wall model's wall cells with a second cell: four rows each in `walls`, and in each
        // one's flag word its row (k + 1) past the fluid bit.
        let mut wall_rows: Vec<f32> = Vec::new();
        let nu0 = (1.0 / flow.omegas().0 - 0.5) / 3.0;
        // With the wall-function bounce instead, the wall cells on lattice planes (their distance
        // half a cell), with the cell itself where the second cell goes; their flags let link
        // streaming shift the populations reflected into them (`bounce_shift`).
        let bounce = flow.wall_bounce();
        if let Some(walls) = flow.walls().filter(|_| flow.wall_model() || bounce) {
            let links = flow.links();
            for (cell, link, distance, velocity, second) in walls.wall_cells() {
                let second = if bounce { (distance == 0.5).then_some(cell) } else { second };
                let Some(second) = second else { continue };
                let row = u32::try_from(wall_rows.len() / WALL_ROW + 1)
                    .ok()
                    .filter(|r| *r < 1 << 31)
                    .ok_or_else(|| Error::Limit("too many wall cells for the GPU's flags".into()))?;
                let second = u32::try_from(second).map_err(|_| Error::Limit("too many cells for the GPU solver".into()))?;
                if let Some(u) = fluid_u32.get_mut(cell) {
                    *u = 1 | row << 1;
                }
                let c = fieldcraft_lbm::lattice::c(link);
                let len = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
                wall_rows.extend(c.map(|v| (v / len) as f32));
                wall_rows.push(distance as f32);
                wall_rows.extend(velocity.map(|v| v as f32));
                wall_rows.push(f32::from_bits(second));
                wall_rows.extend(velocity.map(|v| v as f32));
                wall_rows.push((1.0 / (3.0 * nu0 + 0.5)) as f32);
                // Its nearest wall link (the links are in cell order), which takes the momentum
                // its reconstruction removes, as on the CPU.
                let first = links.partition_point(|l| (l.cell as usize) < cell);
                let nearest = links
                    .get(first..)
                    .unwrap_or_default()
                    .iter()
                    .take_while(|l| l.cell as usize == cell)
                    .position(|l| usize::from(l.q) == link)
                    .and_then(|i| u32::try_from(first + i).ok())
                    .ok_or_else(|| Error::Invalid(format!("wall cell {cell} has no link in its wall's direction")))?;
                wall_rows.extend([0.0, 0.0, 0.0, f32::from_bits(nearest)]);
            }
        }
        // Han et al.'s on-node bounce instead: its boundary nodes in `walls` (lbm.wgsl,
        // `node_bounce`), their flags NODE, and for each the link of its box face's group that
        // carries what the node took from the fluid (its link from outside the box along the
        // normal, an open placeholder with no exchange of its own).
        let mut node_links: Vec<(u32, u32)> = Vec::new();
        // The matched wall's layer rows per node: its sample is MATCHING_ROWS cells out, and the rows between
        // the interior node and the sample (rows 1 … rows − 1) relax with the mixing length.
        let layer_rows = flow.wall_nodes().map_or(0, |n| n.rows().saturating_sub(1));
        if let Some(nodes) = flow.wall_nodes() {
            let links = flow.links();
            let [nx, ny, _] = flow.grid().cells;
            let rows = nodes.rows();
            for (node, w) in nodes.nodes().iter().enumerate() {
                let (cell, axis) = (w.cell as usize, usize::from(w.axis).min(2));
                let mut normal = [0i32; 3];
                normal[axis] = i32::from(w.inward.signum());
                let q = C.iter().position(|c| *c == normal).ok_or_else(|| Error::Invalid(format!("boundary node {cell} has no normal")))?;
                if let Some(u) = fluid_u32.get_mut(cell) {
                    *u = NODE;
                }
                // The matched wall's layer cells, rows 1 … rows − 1 from the interior node (`layer_omega`):
                // each flag word holds its slot + 1, slot = node · layer_rows + row − 1.
                let stride = [1, nx, nx * ny][axis] as i64;
                for row in 0..layer_rows {
                    let slot = node * layer_rows + row;
                    let flag = u32::try_from(slot + 1)
                        .ok()
                        .filter(|s| *s < 1 << 31)
                        .ok_or_else(|| Error::Limit("too many layer cells for the GPU's flags".into()))?;
                    let layer = w.interior as i64 + i64::from(w.inward) * row as i64 * stride;
                    let word = usize::try_from(layer).ok().and_then(|c| fluid_u32.get_mut(c));
                    *word.ok_or_else(|| Error::Invalid(format!("boundary node {cell} has no layer cells inside the box")))? = 1 | flag << 1;
                }
                let first = links.partition_point(|l| (l.cell as usize) < cell);
                let link = links
                    .get(first..)
                    .unwrap_or_default()
                    .iter()
                    .take_while(|l| l.cell as usize == cell)
                    .position(|l| usize::from(l.q) == q && matches!(l.rule, Rule::Open))
                    .and_then(|i| u32::try_from(first + i).ok())
                    .ok_or_else(|| Error::Invalid(format!("boundary node {cell} has no link from outside the box")))?;
                wall_rows.extend(normal.map(|v| v as f32));
                wall_rows.push(rows as f32);
                wall_rows.extend([0.0, 0.0, 0.0, f32::from_bits(w.interior)]);
                wall_rows.extend([0.0; 4]);
                wall_rows.extend([0.0, 0.0, 0.0, f32::from_bits(link)]);
                node_links.push((w.group, link));
            }
        }
        let on_node = !node_links.is_empty();
        // The model's own wall law: the nodes' stress from it, and ν̃ set at their interior nodes.
        let sa_law = sa_faces.is_some() && flow.wall_nodes().is_some_and(|n| n.law() == fieldcraft_lbm::bounce::NodeLaw::SpalartAllmaras);
        let wall_count = wall_rows.len() / WALL_ROW;

        // The links, by cell, and the ones with a force by group.
        let links = flow.links();
        // With interpolated walls, also each link's fraction and each group's wall velocity
        // (lbm.wgsl, `link_f`).
        let interpolations = flow.interpolations();
        let interpolated = !interpolations.is_empty();
        let quadratic = interpolations.iter().any(|i| i.quadratic);
        // Four words per link, then with quadratic links each one's third node, four to an entry
        // (lbm.wgsl, `link_u`).
        let next2_words = if quadratic { links.len().div_ceil(4) * 4 } else { 0 };
        let mut link_u = reserved(4 * links.len() + next2_words, "links")?;
        let mut link_q = reserved(if interpolated { links.len() } else { 0 }, "link fractions")?;
        let mut link_next2 = reserved(next2_words, "link third nodes")?;
        let mut link_f = reserved(if interpolated { 2 * links.len() + 4 * flow.groups().len() } else { links.len() }, "links")?;
        let mut by_group: Vec<(u32, u32)> = reserved(links.len(), "links by group")?;
        let group_count = flow.groups().len();
        let mut weight_forces = filled(group_count, [0.0f64; 3], "force groups")?;
        let c = |q: u32| C.get(q as usize).copied().unwrap_or([0; 3]).map(f64::from);
        let w = |q: u32| W.get(q as usize).copied().unwrap_or(0.0);
        for (l, link) in links.iter().enumerate() {
            // The link's fraction q is ½ but for an interpolated link.
            let (kind, from, group, q2, du, frac) = match link.rule {
                Rule::Pull { from } => (KIND_PULL, from, 0, 0, 0.0, 0.5),
                Rule::Bounce { group, du } => (KIND_BOUNCE, 0, group, 0, du, 0.5),
                // A bounce flagged INTERP, its next cell in the second word.
                Rule::Interpolated { group, slot } => {
                    let i = interpolations.get(slot as usize).ok_or_else(|| Error::Invalid(format!("interpolated wall link {slot} is missing")))?;
                    (KIND_BOUNCE, i.next, group, 0, i.du, i.q)
                }
                Rule::Reflect { from, q, group } => (KIND_REFLECT, from, group, u32::from(q), 0.0, 0.5),
                Rule::Open => (KIND_OPEN, 0, 0, 0, 0.0, 0.5),
            };
            if interpolated {
                link_q.push(frac as f32);
            }
            let (quad, next2) = match link.rule {
                Rule::Interpolated { slot, .. } => interpolations.get(slot as usize).map_or((false, 0), |i| (i.quadratic, i.next2)),
                _ => (false, 0),
            };
            if quadratic {
                link_next2.push(next2);
            }
            // What the weights add to the link's exchange (see `link_forces`).
            let weight = match link.rule {
                // The interpolated exchange's weights cancel in out − back, as the halfway one's.
                Rule::Bounce { .. } | Rule::Interpolated { .. } => c(u32::from(link.q)).map(|x| -2.0 * w(u32::from(link.q)) * x),
                Rule::Reflect { .. } => std::array::from_fn(|a| (c(q2)[a] - c(u32::from(link.q))[a]) * w(q2)),
                _ => [0.0; 3],
            };
            if link.rule.wall_group().is_some() {
                by_group.push((group, l as u32));
                if let Some(g) = weight_forces.get_mut(group as usize) {
                    for (s, x) in g.iter_mut().zip(weight) {
                        *s += x;
                    }
                }
            }
            let reset = if thermal.is_some_and(|t| t.resets(link.cell)) { RESET } else { 0 };
            let interp = if matches!(link.rule, Rule::Interpolated { .. }) { INTERP } else { 0 };
            let quad = if quad { QUAD } else { 0 };
            link_u.extend_from_slice(&[u32::from(link.q) | (kind << 8) | (q2 << 16) | reset | interp | quad, from, group, link.cell]);
            link_f.push(du as f32);
        }
        if interpolated {
            link_f.extend_from_slice(&link_q);
            let velocities = flow.wall_velocities();
            for g in 0..group_count {
                let u = velocities.get(g).copied().unwrap_or([0.0; 3]);
                link_f.extend_from_slice(&[u[0] as f32, u[1] as f32, u[2] as f32, 0.0]);
            }
        }
        // The boundary nodes' links: the weights' share of what a node takes is −⅓ n (the
        // populations arriving from the fluid, −n/6, less those sent back, n/6).
        for (&(group, l), w) in node_links.iter().zip(flow.wall_nodes().map_or(&[][..], |n| n.nodes())) {
            by_group.push((group, l));
            if let Some(g) = weight_forces.get_mut(group as usize) {
                let axis = usize::from(w.axis).min(2);
                g[axis] -= f64::from(w.inward.signum()) / 3.0;
            }
        }
        by_group.sort();
        let mut group_start = filled(group_count + 1, 0u32, "force groups")?;
        for (group, _) in &by_group {
            if let Some(next) = group_start.get_mut(*group as usize + 1) {
                *next += 1;
            }
        }
        for g in 0..group_count {
            let prev = group_start.get(g).copied().unwrap_or(0);
            if let Some(next) = group_start.get_mut(g + 1) {
                *next += prev;
            }
        }
        let by_group: Vec<u32> = by_group.iter().map(|(_, l)| *l).collect();
        // Each group's thermal condition (held temperatures shifted by T₀).
        let mut group_t = reserved(4 * group_count, "thermal conditions")?;
        for g in 0..group_count {
            let (kind, value) = match thermal.and_then(|t| t.groups().get(g)).copied().unwrap_or_default() {
                ThermalCondition::Adiabatic {} => (0.0, 0.0),
                ThermalCondition::Temperature { value } => (1.0, (value - t0) as f32),
                ThermalCondition::Flux { value } => (2.0, value as f32),
            };
            group_t.extend_from_slice(&[kind, value, 0.0, 0.0]);
        }

        // Pressure cells each have a slot in the outlet buffer: convective history and
        // transient gathered populations for uniform-pressure extrapolation; with TRT inlet
        // reconstruction, velocity cells have one for their staged residuals (see lbm.wgsl).
        let open = flow.open_cells();
        let stencils = flow.inlet_stencils();
        let inlets = !stencils.is_empty();
        let inlet_ramp_steps = flow.inlet_ramp_steps();
        if inlet_ramp_steps > 0 && flow.steps_done() > 0 {
            return Err(Error::Invalid("not supported yet: the GPU takes an inlet ramp only from the flow's first step".into()));
        }
        let targets = flow.inlet_targets();
        let pressure_count = targets.iter().filter(|t| !matches!(t, Target::Velocity(_))).count();
        let open_words = open.len().checked_mul(if inlets { 16 } else { 4 }).ok_or_else(|| Error::Limit("too many GPU open cells".into()))?;
        if (open_words as u64).checked_mul(4).is_none_or(|bytes| bytes > cap) {
            return Err(Error::Limit("GPU boundary data exceeds the device's buffer limit".into()));
        }
        let mut open_u = reserved(open_words, "open cells")?;
        let mut open_host = reserved(4 * open.len(), "open cells")?;
        let mut open_velocity = Vec::with_capacity(open.len());
        let outlet_words = outlet_words(if inlets { open.len() } else { pressure_count }, cap)?;
        let mut outlet = reserved(outlet_words, "outlet cells")?;
        let states = flow.outlets().states();
        for (k, (oc, full)) in open.iter().zip(&targets).enumerate() {
            let (kind, target) = match *full {
                Target::Velocity(u) => (0u32, [u[0] as f32, u[1] as f32, u[2] as f32]),
                Target::Density(rho) => (1u32, [rho as f32, 0.0, 0.0]),
                Target::Convective(rho) => (2u32, [rho as f32, 0.0, 0.0]),
            };
            let slot = u32::try_from(outlet.len() / OUTLET).map_err(|_| Error::Limit("too many open cells for the GPU solver".into()))?;
            open_u.extend_from_slice(&[oc.cell, oc.axis as u32, kind, slot]);
            open_host.extend_from_slice(&[target[0], target[1], target[2], oc.inward as f32]);
            open_velocity.push(matches!(full, Target::Velocity(_)));
            if let Target::Convective(_) = full {
                let state = states.get(k).copied().unwrap_or_default();
                let dirs = fieldcraft_lbm::outlet::unknowns(oc.axis, oc.inward);
                outlet.extend(state.unknowns.iter().zip(dirs).map(|(v, q)| (v - W.get(q).copied().unwrap_or(0.0)) as f32));
                outlet.push(state.speed as f32);
                outlet.extend([0.0; OUTLET - UNKNOWN - 1]);
            } else if inlets || matches!(oc.target, Target::Density(_)) {
                // Transient pressure populations or inlet residuals, gathered before any open
                // cell is changed.
                outlet.extend([0.0; OUTLET]);
            }
        }
        // Headers precede all stencils; every open-cell kernel can still index its header.
        for stencil in stencils {
            open_u.extend(stencil.inner);
            open_u.extend(stencil.neighbours[0]);
            open_u.extend(stencil.neighbours[1]);
        }
        let prepare_outlets = pressure_count > 0;
        let mut open_t = reserved(4 * open.len(), "open cell temperatures")?;
        for k in 0..open.len() {
            match thermal.and_then(|t| t.open().get(k)).copied().flatten() {
                Some(value) => open_t.extend_from_slice(&[1.0, (value - t0) as f32, 0.0, 0.0]),
                None => open_t.extend_from_slice(&[0.0; 4]),
            }
        }

        let (omega_plus, omega_minus) = flow.omegas();
        let regularized = flow.collision().is_regularized();
        let acc = flow.acceleration();
        let forced = acc != [0.0; 3];
        let cells = groups(n)?;
        let links_groups = groups(links.len())?;
        let open_groups = groups(open.len())?;
        let force_groups = groups((group_count * WG as usize).max(1))?;
        let partial_count = (cells.0 as usize) * (cells.1 as usize);
        let mut params = Vec::with_capacity(64);
        let u = |v: usize| u32::try_from(v).map_err(|_| Error::Limit("too many cells for the GPU solver".into()));
        for v in [
            u(n)?,
            u(flow.grid().cells[0])?,
            u(flow.grid().cells[1])?,
            u(flow.grid().cells[2])?,
            MAX_GROUPS_X,
            u(links.len())?,
            u(open.len())?,
            u(group_count)?,
        ] {
            params.extend_from_slice(&v.to_le_bytes());
        }
        for v in [
            omega_plus as f32,
            omega_minus as f32,
            (1.0 - 0.5 * omega_plus) as f32,
            (1.0 - 0.5 * omega_minus) as f32,
            acc[0] as f32,
            acc[1] as f32,
            acc[2] as f32,
            if forced { 1.0 } else { 0.0 },
        ] {
            params.extend_from_slice(&v.to_le_bytes());
        }
        let buoyancy = thermal.map_or([0.0; 3], |t| t.buoyancy());
        for v in [
            buoyancy[0] as f32,
            buoyancy[1] as f32,
            buoyancy[2] as f32,
            if buoyancy != [0.0; 3] { 1.0 } else { 0.0 },
            thermal.map_or(0.0, |t| t.omegas().1) as f32,
            t0 as f32,
            if thermal.is_some() { 1.0 } else { 0.0 },
            thermal.map_or(0.0, |t| t.omegas().0) as f32,
        ] {
            params.extend_from_slice(&v.to_le_bytes());
        }

        // Buffers, with the device's out-of-memory errors caught.
        let scopes = [wgpu::ErrorFilter::OutOfMemory, wgpu::ErrorFilter::Validation].map(|f| device.push_error_scope(f));
        let storage = |label: &str, bytes: &[u8]| {
            device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some(label),
                contents: if bytes.is_empty() { &[0u8; 16][..] } else { bytes },
                usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST,
            })
        };
        let empty = |label: &str, size: u64| {
            device.create_buffer(&wgpu::BufferDescriptor {
                label: Some(label),
                size: size.max(16),
                usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            })
        };
        let solid = thermal.and_then(|t| t.solid()).map(|sh| solid_data(sh, t0)).transpose()?;
        let solid_params = solid.as_ref().map_or([0; 4], |sd| sd.params);
        // Smagorinsky's model (lbm.wgsl's `smag`): C², 1 / Pr_t, Λ, ν.
        let c = flow.smagorinsky();
        let prandtl = flow.turbulent_prandtl();
        let smag = [
            (c * c) as f32,
            if flow.turbulent() && thermal.is_some() && prandtl > 0.0 { (1.0 / prandtl) as f32 } else { 0.0 },
            ((1.0 / omega_plus - 0.5) * (1.0 / omega_minus - 0.5)) as f32,
            ((1.0 / omega_plus - 0.5) / 3.0) as f32,
        ];
        let damping = damping_data(flow, n)?;
        let damping_count = damping.as_ref().map_or(0, |(_, distances)| distances.len());
        let a_plus = flow.walls().and_then(|w| w.a_plus()).unwrap_or(1.0);
        let wall_params = [
            u32::try_from(wall_count).map_err(|_| Error::Limit("too many wall cells for the GPU solver".into()))?,
            0,
            u32::try_from(damping_count).map_err(|_| Error::Limit("too many wall cells for the GPU solver".into()))?,
            ((1.0 / a_plus) as f32).to_bits(),
        ];
        // The hybrid collision's fixed σ and Vreman's c (`les`), and the periodic axes.
        // A fixed σ of 1 is the recursive regularised collision exactly: it compiles to those
        // kernels (no blend, and no velocity pass without Vreman's model), so the GPU's `hrr` at
        // σ 1 is its `regularized` bit for bit (the hybrid kernels skip the blend there too, but
        // the driver rounds the rest differently: 1.5e-8 of 0.03 on the GB10).
        use fieldcraft_model::HrrSigma;
        let hybrid = flow.hybrid_sigma().filter(|s| *s != HrrSigma::Value(1.0));
        let fixed_sigma = match hybrid {
            Some(HrrSigma::Value(s)) => s,
            _ => 1.0,
        };
        // Dynamic σ's cap on the von Kármán length: the box's shortest extent in cells.
        let l_max = flow.grid().cells.iter().copied().min().unwrap_or(1) as f32;
        let les = [fixed_sigma as f32, flow.vreman() as f32, l_max, 0.0];
        let periodic = flow.periodic().map(u32::from);
        let sa_inflow = flow.spalart_allmaras().map_or(0.0, |f| f.inflow());
        let params = [0u32, 1].map(|phase| {
            let mut bytes = params.clone();
            bytes.extend_from_slice(&bytes_u32(&[phase, zones.zones, zones.fans, zones.fan_table]));
            bytes.extend_from_slice(&bytes_u32(&solid_params));
            bytes.extend_from_slice(&bytes_f32(&smag));
            bytes.extend_from_slice(&bytes_u32(&wall_params));
            bytes.extend_from_slice(&bytes_f32(&les));
            bytes.extend_from_slice(&bytes_u32(&[periodic[0], periodic[1], periodic[2], 0]));
            bytes.extend_from_slice(&bytes_u32(&[sa_faces.unwrap_or(0), (sa_inflow as f32).to_bits(), 0, 1]));
            device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("lbm params"),
                contents: &bytes,
                usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            })
        });
        let fluid_buf = storage("lbm fluid", &bytes_u32(&fluid_u32));
        let walls_buf = storage("lbm walls", &bytes_f32(&wall_rows));
        let damping_buf = storage("lbm wall damping", &bytes_f32(damping.as_ref().map_or(&[][..], |(data, _)| &data[..])));
        // Only the wall cells' distances stay on the host.
        let damping = damping.map(|(_, distances)| distances);
        // AA reuses binding g for boundary scratch only, never another full population field.
        let pops = [empty("lbm f", pop_bytes), empty("lbm g / AA boundary scratch", if aa { 4 * links.len() as u64 } else { pop_bytes })];
        // Populations as deviations (see lbm.wgsl), one direction at a time: `value(q, cell)` less
        // `offset(q)`, zero in solid cells. Each direction's write is submitted and waited for
        // before the next: a write's staging copy lives until its submission completes, so the
        // directions would otherwise pile up into a whole copy of the populations.
        let mut direction = filled(n, 0.0f32, "populations")?;
        // (The on-node bounce's boundary nodes hold populations too.)
        let holds = |cell: usize| fluid_u32.get(cell).is_some_and(|u| *u != 0);
        let mut upload = |buffer: &wgpu::Buffer, count: usize, offset: &dyn Fn(usize) -> f64, value: &dyn Fn(usize, usize) -> f64| -> Result<()> {
            for q in 0..count {
                let w = offset(q);
                for (cell, slot) in direction.iter_mut().enumerate() {
                    *slot = if holds(cell) { (value(q, cell) - w) as f32 } else { 0.0 };
                }
                check_device_alive(&shared.lost)?;
                queue.write_buffer(buffer, 4 * (q * n) as u64, &bytes_f32(&direction));
                let uploaded = queue.submit([]);
                device
                    .poll(wgpu::PollType::Wait { submission_index: Some(uploaded), timeout: Some(DEVICE_TIMEOUT) })
                    .map_err(|e| gpu_error(format!("the device did not answer within {} s: {e}", DEVICE_TIMEOUT.as_secs())))?;
            }
            Ok(())
        };
        upload(&pops[0], Q, &|q| fieldcraft_lbm::lattice::W.get(q).copied().unwrap_or(0.0), &|q, cell| flow.population(q, cell))?;
        link_next2.resize(next2_words, 0);
        link_u.extend_from_slice(&link_next2);
        let link_u = storage("lbm links", &bytes_u32(&link_u));
        let link_f = storage("lbm link du", &bytes_f32(&link_f));
        let open_u = storage("lbm open cells", &bytes_u32(&open_u));
        let open_f = storage("lbm open targets", &bytes_f32(&open_host));
        let outlet = storage("lbm outlet cells", &bytes_f32(&outlet));
        let moments = empty("lbm moments", 16 * n as u64);
        // With the hybrid collision or Vreman's model, every cell's velocity before the collision
        // (three f32 per cell) for the finite-difference gradient.
        let gradients = hybrid.is_some() || flow.vreman() > 0.0 || sa_faces.is_some();
        let velocity = empty("lbm gradient velocities", if gradients { 12 * n as u64 } else { 16 });
        let stats = storage("lbm stats", &bytes_u32(&[0; STATS_WORDS]));
        let (nu_tilde, sa_rates, sa_cell) = match (flow.spalart_allmaras(), flow.sa_wall_distance()) {
            (Some(field), Some(distance)) if sa_faces.is_some() => {
                let mut v = filled(n, 0.0f32, "Spalart–Allmaras ν̃")?;
                for (out, x) in v.iter_mut().zip(field.nu_tilde()) {
                    *out = *x as f32;
                }
                let nu_tilde = storage("lbm sa nu_tilde", &bytes_f32(&v));
                drop(v);
                let mut cell = filled(2 * n, 0.0f32, "Spalart–Allmaras wall distances")?;
                for (out, d) in cell.as_chunks_mut::<2>().0.iter_mut().zip(distance) {
                    out[1] = *d as f32;
                }
                let sa_cell = storage("lbm sa cells", &bytes_f32(&cell));
                (nu_tilde, empty("lbm sa rates", 8 * n as u64), sa_cell)
            }
            _ => (empty("lbm sa nu_tilde", 16), empty("lbm sa rates", 16), empty("lbm sa cells", 16)),
        };
        // The gate of ν̃'s sub-step passes (lbm.wgsl, `sa_gate`): closed, then the cells' workgroup counts.
        let sa_gate = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("lbm sa gate"),
            contents: &bytes_u32(&[0, 0, 0, 0, 0, 0, cells.0, cells.1]),
            usage: if sa_faces.is_some() { wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::INDIRECT } else { wgpu::BufferUsages::STORAGE },
        });
        let contrib = empty("lbm link forces", 16 * links.len() as u64);
        let by_group = storage("lbm links by group", &bytes_u32(&by_group));
        let group_start = storage("lbm group start", &bytes_u32(&group_start));
        let forces = empty("lbm forces", 16 * group_count as u64);
        // Also each zone's sample (4 floats) and each fan workgroup's flow (`fan_partials`).
        let partial_slots = partial_count.max(4 * zones.zones as usize).max(zones.fan_groups as usize);
        let partials = empty("lbm partials", 4 * partial_slots as u64);
        let therm_bytes = elem * (QT * n) as u64;
        let therm = if thermal.is_some() {
            let tb = [empty("lbm t", therm_bytes), empty("lbm t2", therm_bytes)];
            // The scalar populations as deviations from w_q T₀ (see lbm.wgsl).
            upload(&tb[0], QT, &|q| WT.get(q).copied().unwrap_or(0.0) * t0, &|q, cell| flow.thermal_population(q, cell))?;
            tb
        } else {
            [empty("lbm t", 16), empty("lbm t2", 16)]
        };
        let group_t = storage("lbm thermal conditions", &bytes_f32(&group_t));
        let open_t = storage("lbm open temperatures", &bytes_f32(&open_t));
        let (solid_u, solid_f, solid_s) = solid.as_ref().map_or((&[][..], &[][..], &[][..]), |sd| (&sd.u[..], &sd.f[..], &sd.state[..]));
        let solid_u_buf = storage("lbm solid data", &bytes_u32(solid_u));
        let solid_f_buf = storage("lbm solid values", &bytes_f32(solid_f));
        let solid_s_buf = storage("lbm solid state", &bytes_f32(solid_s));

        let (kernels, pipeline_seconds) = shared.kernels(Variant {
            aa,
            inlets,
            regularized,
            mrt: flow.collision() == fieldcraft_model::Collision::Mrt,
            smagorinsky: flow.smagorinsky() > 0.0,
            wall_model: wall_count > 0 && flow.wall_model(),
            van_driest: damping_count > 0,
            wall_bounce: wall_count > 0 && flow.wall_bounce(),
            on_node,
            hrr: hybrid.is_some(),
            vreman: flow.vreman() > 0.0,
            dynamic: hybrid == Some(HrrSigma::Dynamic),
            trace_bulk: flow.trace_bulk_one() && flow.hybrid_sigma().is_some(),
            zones: zones.zones > 0,
            interpolated,
            sa: sa_faces.is_some(),
            sa_law,
            layer_rows: u32::try_from(layer_rows).map_err(|_| Error::Limit("too many layer rows for the GPU solver".into()))?,
            quadratic,
        })?;
        // Every binding's buffer in bind group k (the two differ in the phase and the A–B swap).
        let resource = |binding: u32, k: usize| -> Option<&wgpu::Buffer> {
            Some(match binding {
                0 => &params[k],
                1 => &fluid_buf,
                2 => &pops[if aa { 0 } else { k }],
                3 => &pops[if aa { 1 } else { 1 - k }],
                4 => &outlet,
                5 => &link_u,
                6 => &link_f,
                7 => &open_u,
                8 => &open_f,
                9 => &moments,
                10 => &stats,
                11 => &contrib,
                12 => &by_group,
                13 => &group_start,
                14 => &forces,
                15 => &partials,
                16 => &therm[k],
                17 => &therm[1 - k],
                18 => &group_t,
                19 => &open_t,
                20 => &solid_u_buf,
                21 => &solid_f_buf,
                22 => &solid_s_buf,
                23 => &walls_buf,
                24 => &damping_buf,
                25 => &velocity,
                // The flags buffer again, writable, for `fan_update` alone (lbm.wgsl).
                26 => &fluid_buf,
                27 => &nu_tilde,
                28 => &sa_rates,
                29 => &sa_cell,
                30 => &sa_gate,
                _ => return None,
            })
        };
        let mut bind = HashMap::with_capacity(kernels.len());
        for (name, kernel) in kernels.iter() {
            let group = |k: usize| -> Result<wgpu::BindGroup> {
                let entries = kernel
                    .bindings
                    .iter()
                    .map(|&b| {
                        resource(b, k)
                            .map(|buffer| wgpu::BindGroupEntry { binding: b, resource: buffer.as_entire_binding() })
                            .ok_or_else(|| gpu_error(format!("{name}: no buffer for binding {b}")))
                    })
                    .collect::<Result<Vec<_>>>()?;
                Ok(device.create_bind_group(&wgpu::BindGroupDescriptor { label: Some(name), layout: &kernel.layout, entries: &entries }))
            };
            bind.insert(*name, [group(0)?, group(1)?]);
        }
        for scope in scopes.into_iter().rev() {
            if let Some(e) = pollster::block_on(scope.pop()) {
                return Err(gpu_error(e));
            }
        }
        Ok(GpuFlow {
            device: device.clone(),
            queue: queue.clone(),
            lost: shared.lost.clone(),
            kernel_times: profile.then(Default::default),
            pipeline_seconds,
            open_targets: open_f,
            open_host,
            open_velocity,
            inlet_from: flow.inlet_ramp_from(),
            open_bytes: Vec::with_capacity(16 * open.len()),
            inlet_ramp_steps,
            aa,
            adapter: adapter_name,
            kernels,
            bind,
            current: 0,
            n,
            cells,
            link_count: links.len(),
            links_groups,
            wall_groups: if wall_count > 0 { Some(groups(wall_count)?) } else { None },
            wall_bounce: bounce,
            on_node,
            sa_law,
            gradients,
            walls: walls_buf,
            wall_count,
            damping: match damping {
                Some(distances) => Some(Damping { buffer: damping_buf, groups: groups(distances.len())?, distances, nu: nu0 }),
                None => None,
            },
            params,
            open_count: open.len(),
            open_groups,
            prepare_outlets,
            inlets,
            group_count,
            force_groups,
            stats,
            moments,
            forces,
            partials,
            partial_count,
            zones,
            fan_groups: groups(zones.fan_groups as usize * WG as usize)?,
            thermal: thermal.map(|_| therm),
            initial_temperature: t0,
            fluid_cells: flow.fluid_cells(),
            fluid,
            groups: flow.groups().to_vec(),
            empty_obstacles: flow.empty_obstacles().to_vec(),
            wall_links: flow.wall_links(),
            steps_done: 0,
            diagnostic_acceleration: flow.acceleration().map(|a| f64::from(a as f32)),
            nu0: (1.0 / omega_plus - 0.5) / 3.0,
            eddy_ratio: 0.0,
            exchange_cache: Some(vec![[0.0; 4]; group_count]),
            weight_forces,
            solid: match solid {
                Some(sd) => Some(Solids {
                    state: solid_s_buf,
                    cell_groups: groups(sd.cells.len())?,
                    link_groups: groups(sd.params[1] as usize)?,
                    cells: sd.cells,
                    by_solid: sd.by_solid,
                    power_share: sd.power_share,
                    substeps: sd.substeps,
                }),
                None => None,
            },
            sa: sa_faces.map(|_| SaDevice { nu_tilde, gate: sa_gate, fixed: None, last: None }),
            sa_cells: sa_faces.map(|_| sa_cell),
        })
    }

    /// With the Spalart–Allmaras model: take exactly `n` sub-steps of ν̃ per lattice step from now
    /// on (1 to `fieldcraft_lbm::sa::MAX_SUBSTEPS`), as the CPU's [`Flow::set_sa_substeps`] does,
    /// for parity with it; a sub-step
    /// whose coefficients break the monotone bound then stops the run. `None`: as many as the bound needs again.
    #[doc(hidden)]
    pub fn fix_sa_substeps(&mut self, n: Option<u32>) -> Result<()> {
        let Some(sa) = &mut self.sa else { return Err(Error::Invalid("the flow has no Spalart–Allmaras model".into())) };
        if let Some(n) = n.filter(|n| !(1..=SA_MAX_SUBSTEPS).contains(n)) {
            return Err(Error::Invalid(format!("Spalart–Allmaras: {n} sub-steps; give 1 to {SA_MAX_SUBSTEPS}")));
        }
        sa.fixed = n;
        for p in &self.params {
            self.queue.write_buffer(p, SA_FIXED, &n.unwrap_or(0).to_le_bytes());
        }
        Ok(())
    }

    /// With the Spalart–Allmaras model: whether its sources act (on by default); off, ν̃ is only
    /// transported, as the CPU's [`Flow::set_sa_model`].
    #[doc(hidden)]
    pub fn set_sa_model(&mut self, on: bool) -> Result<()> {
        if self.sa.is_none() {
            return Err(Error::Invalid("the flow has no Spalart–Allmaras model".into()));
        }
        for p in &self.params {
            self.queue.write_buffer(p, SA_PARAMS + 12, &u32::from(on).to_le_bytes());
        }
        Ok(())
    }

    /// With the Spalart–Allmaras model, the wall distance each cell holds on the device (lattice
    /// units, uploaded once as f32).
    pub fn sa_wall_distance(&self) -> Result<Option<Vec<f64>>> {
        if self.sa.is_none() {
            return Ok(None);
        }
        let Some(cells) = self.sa_cells.as_ref() else { return Ok(None) };
        let v = self.read_f32(cells, 2 * self.n)?;
        Ok(Some(v.as_chunks::<2>().0.iter().map(|c| f64::from(c[1])).collect()))
    }

    /// With the Spalart–Allmaras model, the most sub-steps one lattice step of the last chunk took (none before the
    /// first chunk).
    pub fn sa_substeps(&self) -> Option<u32> {
        self.sa.as_ref().and_then(|s| s.last).map(|c| c.substeps)
    }

    /// With the Spalart–Allmaras model, the last chunk's largest sub-step dt × coefficient sum (the monotone bound is
    /// 1); none before the first chunk.
    #[doc(hidden)]
    pub fn sa_bound(&self) -> Option<f64> {
        self.sa.as_ref().and_then(|s| s.last).map(|c| c.bound)
    }

    /// The adapter's name.
    pub fn adapter_name(&self) -> &str {
        &self.adapter
    }

    /// Whether the populations stream in place (see [`Streaming`]).
    pub fn streams_in_place(&self) -> bool {
        self.aa
    }

    /// How long compiling the kernels took for this flow, in seconds: zero when this process had
    /// compiled them on this device before.
    pub fn pipeline_seconds(&self) -> f64 {
        self.pipeline_seconds
    }

    /// With [`Options::profile`], the GPU time of each kernel so far, by kernel name.
    pub fn kernel_times(&self) -> Option<std::collections::BTreeMap<&'static str, KernelTime>> {
        self.kernel_times.as_ref().map(|t| t.borrow().clone())
    }

    fn dispatch(&self, pass: &mut wgpu::ComputePass<'_>, bind: usize, name: &str, groups: Groups) -> Result<()> {
        let kernel = self.kernels.get(name).ok_or_else(|| gpu_error(format!("no kernel {name}")))?;
        let group = self.bind.get(name).and_then(|b| b.get(bind)).ok_or_else(|| gpu_error(format!("no bind group for {name}")))?;
        pass.set_bind_group(0, group, &[]);
        pass.set_pipeline(&kernel.pipeline);
        match groups {
            Groups::Fixed((gx, gy)) => pass.dispatch_workgroups(gx, gy, 1),
            Groups::SaGate(offset) => {
                let sa = self.sa.as_ref().ok_or_else(|| gpu_error(format!("{name}: no Spalart–Allmaras gate")))?;
                pass.dispatch_workgroups_indirect(&sa.gate, offset);
            }
        }
        Ok(())
    }

    fn check_device(&self) -> Result<()> {
        check_device_alive(&self.lost)
    }

    /// Timestamped passes are diagnostic: their extra pass boundaries and readback are not
    /// used for throughput measurements. Normally every chunk remains one compute pass.
    fn submit(&self, label: &str, commands: &[Dispatch]) -> Result<()> {
        self.check_device()?;
        let mut enc = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some(label) });
        let Some(times) = &self.kernel_times else {
            {
                let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some(label), timestamp_writes: None });
                for &(bind, name, groups) in commands {
                    self.dispatch(&mut pass, bind, name, groups)?;
                }
            }
            self.queue.submit([enc.finish()]);
            return Ok(());
        };
        let count = u32::try_from(commands.len() * 2).map_err(|_| gpu_error("too many timestamp queries"))?;
        if count == 0 || count > wgpu::QUERY_SET_MAX_QUERIES {
            return Err(gpu_error("timestamp query count is outside the device limit"));
        }
        let query = self.device.create_query_set(&wgpu::QuerySetDescriptor { label: Some(label), ty: wgpu::QueryType::Timestamp, count });
        let result = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("lbm timestamps"),
            size: u64::from(count) * 8,
            usage: wgpu::BufferUsages::QUERY_RESOLVE | wgpu::BufferUsages::COPY_SRC,
            mapped_at_creation: false,
        });
        for (i, &(bind, name, groups)) in commands.iter().enumerate() {
            let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor {
                label: Some(name),
                timestamp_writes: Some(wgpu::ComputePassTimestampWrites {
                    query_set: &query,
                    beginning_of_pass_write_index: Some(2 * i as u32),
                    end_of_pass_write_index: Some(2 * i as u32 + 1),
                }),
            });
            self.dispatch(&mut pass, bind, name, groups)?;
        }
        enc.resolve_query_set(&query, 0..count, &result, 0);
        self.queue.submit([enc.finish()]);
        let bytes = self.read(&result, u64::from(count) * 8)?;
        let period = f64::from(self.queue.get_timestamp_period());
        let mut totals = times.borrow_mut();
        for ((_, name, _), pair) in commands.iter().zip(bytes.as_chunks::<16>().0) {
            let [begin, end] = pair.as_chunks::<8>().0 else { return Err(gpu_error("invalid timestamp pair")) };
            let ticks = u64::from_le_bytes(*end).checked_sub(u64::from_le_bytes(*begin)).ok_or_else(|| gpu_error("invalid GPU timestamps"))?;
            let total = totals.entry(name).or_default();
            total.dispatches += 1;
            total.seconds += ticks as f64 * period * NANOSECOND;
        }
        Ok(())
    }

    /// Copy `size` bytes of `src` back to the host (a copy is a multiple of the copy alignment and within the
    /// source: a buffer of 3 floats gives its 12 bytes). Asking for more than the buffer holds is an error.
    fn read(&self, src: &wgpu::Buffer, size: u64) -> Result<Vec<u8>> {
        self.check_device()?;
        let size =
            readback_size(size, src.size()).ok_or_else(|| gpu_error(format!("a readback of {size} bytes from a buffer of {} bytes", src.size())))?;
        if size == 0 {
            return Ok(Vec::new());
        }
        let staging = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("lbm readback"),
            size,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let mut enc = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("lbm readback") });
        enc.copy_buffer_to_buffer(src, 0, &staging, 0, size);
        let copied = self.queue.submit([enc.finish()]);
        let slice = staging.slice(..);
        let (tx, rx) = std::sync::mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        // A bounded wait: a hung or lost device is an error, never a hang. The device is shared by
        // the solves of the process ([`DEVICES`]): another solve's poll can collect this mapping's
        // callback and run it just after this poll returns (#800), so the callback is waited for
        // too, polling again until it has run. Each poll waits for this copy's submission only, not
        // for whatever another solve submitted since.
        wait_for_readback(&rx, DEVICE_TIMEOUT, |left| {
            self.check_device()?;
            self.device
                .poll(wgpu::PollType::Wait { submission_index: Some(copied.clone()), timeout: Some(left) })
                .map(|_| ())
                .map_err(|e| gpu_error(format!("the device did not answer within {} s: {e}", DEVICE_TIMEOUT.as_secs())))
        })?;
        let bytes = slice.get_mapped_range().map_err(gpu_error)?.to_vec();
        staging.unmap();
        Ok(bytes)
    }

    fn read_f32(&self, src: &wgpu::Buffer, count: usize) -> Result<Vec<f32>> {
        let bytes = self.read(src, 4 * count as u64)?;
        Ok(bytes.as_chunks::<4>().0.iter().take(count).map(|b| f32::from_le_bytes(*b)).collect())
    }

    /// The momentum (xyz) and heat (w) each group received in the last step.
    fn exchange(&mut self) -> Result<&[[f64; 4]]> {
        if self.exchange_cache.is_none() {
            let v = self.read_f32(&self.forces, 4 * self.group_count)?;
            self.exchange_cache = Some(
                v.as_chunks::<4>()
                    .0
                    .iter()
                    .zip(&self.weight_forces)
                    .map(|(g, w)| [f64::from(g[0]) + w[0], f64::from(g[1]) + w[1], f64::from(g[2]) + w[2], f64::from(g[3])])
                    .collect(),
            );
        }
        Ok(self.exchange_cache.as_deref().unwrap_or_default())
    }

    /// The wall model's last sample: each modelled wall cell's grid cell, its modelled velocity
    /// and relaxation rate (lattice units), in the order of [`fieldcraft_lbm::wall::Walls::wall_cells`]
    /// that have a second cell. Empty without the wall model. With a wall-function bounce: each row's sampled stress
    /// and its friction velocity u_τ (the on-node bounce's rows in the order of its boundary nodes).
    pub fn wall_targets(&self) -> Result<Vec<([f64; 3], f64)>> {
        if self.wall_count == 0 {
            return Ok(Vec::new());
        }
        let rows = self.read_f32(&self.walls, WALL_ROW * self.wall_count)?;
        Ok(rows.as_chunks::<WALL_ROW>().0.iter().map(|r| ([f64::from(r[8]), f64::from(r[9]), f64::from(r[10])], f64::from(r[11]))).collect())
    }

    /// Stored population momentum before any wall-target substitution. Diagnostic only;
    /// currently restricted to closed, unheated boxes without zones or on-node boundaries.
    /// Uses the same current AA/AB orientation as the normal moments readback.
    pub fn population_momentum(&self) -> Result<[f64; 3]> {
        if self.thermal.is_some() || self.zones.zones != 0 || self.on_node || self.open_count != 0 {
            return Err(Error::Invalid("population momentum diagnostic supports only closed, unheated boxes without zones or on-node walls".into()));
        }
        self.compute_moments()?;
        let values = self.read_f32(&self.moments, 4 * self.n)?;
        let mut momentum = [0.0; 3];
        for (cell, row) in values.as_chunks::<4>().0.iter().enumerate() {
            if self.fluid.get(cell).copied().unwrap_or(false) {
                for (a, value) in momentum.iter_mut().enumerate() {
                    *value += f64::from(row[3]) * (f64::from(row[a]) - 0.5 * self.diagnostic_acceleration[a]);
                }
            }
        }
        if !momentum.iter().all(|v| v.is_finite()) {
            return Err(Error::Invalid("non-finite population momentum".into()));
        }
        Ok(momentum)
    }
    /// The moments of the current state into the moments buffer.
    fn compute_moments(&self) -> Result<()> {
        self.submit("lbm moments", &[(self.current, "cell_moments", Groups::Fixed(self.cells))])
    }
}

impl GpuFlow {
    /// The most dispatches one time step takes (the flow's, the scalar lattice's and the
    /// solids' with their sub-steps).
    fn dispatches_per_step(&self) -> usize {
        let solid = self.solid.as_ref().map_or(0, |sd| 3 + sd.substeps as usize);
        let sa = self.sa.as_ref().map_or(0, |s| 2 + 3 * s.slots() as usize + usize::from(self.sa_law));
        13 + solid + sa + if self.zones.fans > 0 { 2 } else { 0 }
    }

    /// One submission of `steps` (≤ MAX_CHUNK) time steps, then the stability check.
    /// Under an inlet ramp: the velocity faces' targets for the next step, u0 + r (u − u0) with u the full target, u0
    /// the initial field's velocity and r the ramp's share (`fieldcraft_lbm::inlet::ramp`), written to the device before
    /// that step; at a share of 1 the full target itself, as on the CPU.
    fn write_ramp_targets(&mut self) {
        let share = fieldcraft_lbm::inlet::ramp(self.steps_done + 1, self.inlet_ramp_steps);
        self.open_bytes.clear();
        for (row, &velocity) in self.open_host.as_chunks::<4>().0.iter().zip(&self.open_velocity) {
            for (c, &full) in row.iter().enumerate() {
                let value = if velocity && c < 3 && share < 1.0 {
                    let from = self.inlet_from[c];
                    (from + share * (f64::from(full) - from)) as f32
                } else {
                    full
                };
                self.open_bytes.extend_from_slice(&value.to_le_bytes());
            }
        }
        self.queue.write_buffer(&self.open_targets, 0, &self.open_bytes);
    }

    fn advance_chunk(&mut self, steps: u64) -> Result<()> {
        let sa_slots = self.sa.as_ref().map_or(0, SaDevice::slots);
        self.queue.write_buffer(&self.stats, 0, &bytes_u32(&[0; STATS_WORDS]));
        let mut commands = Vec::with_capacity(self.dispatches_per_step() * steps as usize + 7);
        for step in 0..steps {
            // Each fan's flow from the populations and its previous push, then its rise moved
            // toward its curve, before anything else in the step reads the push (as on the CPU).
            if self.zones.fans > 0 {
                if self.zones.fan_groups > 0 {
                    commands.push((self.current, "fan_partials", Groups::Fixed(self.fan_groups)));
                }
                commands.push((self.current, "fan_update", Groups::Fixed((self.zones.fans, 1))));
            }
            if step + 1 == steps {
                commands.push((self.current, "clear_eddy", Groups::Fixed((1, 1))));
            }
            if let Some(d) = &self.damping {
                commands.push((self.current, "damping_refresh", Groups::Fixed(d.groups)));
            }
            if let Some(groups) = self.wall_groups {
                commands.push((self.current, if self.wall_bounce || self.on_node { "bounce_sample" } else { "wall_sample" }, Groups::Fixed(groups)));
            }
            if self.gradients {
                commands.push((self.current, "gradient_velocity", Groups::Fixed(self.cells)));
            }
            if sa_slots > 0 {
                commands.push((self.current, "sa_prepare", Groups::Fixed(self.cells)));
                commands.push((self.current, "sa_begin", Groups::Fixed((1, 1))));
                // Each slot is one sub-step while the lattice step has time left; `sa_plan` closes the rest.
                for _ in 0..sa_slots {
                    commands.push((self.current, "sa_rate", Groups::SaGate(SA_GATE_RATE)));
                    commands.push((self.current, "sa_plan", Groups::Fixed((1, 1))));
                    commands.push((self.current, "sa_update", Groups::SaGate(SA_GATE_UPDATE)));
                }
                // The model's own wall law: ν̃ at the interior nodes, after its transport and before the collision.
                if let Some(groups) = self.wall_groups.filter(|_| self.sa_law) {
                    commands.push((self.current, "sa_impose", Groups::Fixed(groups)));
                }
            }
            commands.push((self.current, "collide", Groups::Fixed(self.cells)));
            if let Some(groups) = self.wall_groups.filter(|_| self.on_node) {
                commands.push((self.current, "node_bounce", Groups::Fixed(groups)));
            }
            if !self.aa {
                commands.push((self.current, "stream", Groups::Fixed(self.cells)));
            }
            if self.link_count > 0 {
                // The last step's momentum exchange is the one read back.
                let exchange = self.aa && step + 1 == steps;
                commands.push((self.current, if exchange { "stream_links_exchange" } else { "stream_links" }, Groups::Fixed(self.links_groups)));
                if self.aa {
                    commands.push((self.current, "scatter_links", Groups::Fixed(self.links_groups)));
                }
            }
            if self.inlets {
                commands.push((self.current, "inlet_prepare", Groups::Fixed(self.open_groups)));
            }
            if self.prepare_outlets {
                commands.push((self.current, "outlet_convect", Groups::Fixed(self.open_groups)));
            }
            if self.open_count > 0 {
                commands.push((self.current, "open_boundaries", Groups::Fixed(self.open_groups)));
            }
            if self.thermal.is_some() {
                commands.push((self.current, "collide_thermal", Groups::Fixed(self.cells)));
                commands.push((self.current, "stream_thermal", Groups::Fixed(self.cells)));
                if self.link_count > 0 {
                    commands.push((self.current, "stream_links_thermal", Groups::Fixed(self.links_groups)));
                }
                if let Some(sd) = &self.solid {
                    commands.push((self.current, "solid_ab", Groups::Fixed(sd.cell_groups)));
                    for k in 0..sd.substeps {
                        commands.push((self.current, if k % 2 == 0 { "solid_sub0" } else { "solid_sub1" }, Groups::Fixed(sd.cell_groups)));
                    }
                    if sd.substeps % 2 == 1 {
                        commands.push((self.current, "solid_copy", Groups::Fixed(sd.cell_groups)));
                    }
                    commands.push((self.current, "solid_scatter", Groups::Fixed(sd.link_groups)));
                }
                // After the interface, as on the CPU: an inlet holds its temperature on its
                // links into a solid too, and an outlet copies its neighbour's final populations.
                if self.open_count > 0 {
                    commands.push((self.current, "open_thermal", Groups::Fixed(self.open_groups)));
                }
            }
            self.current ^= 1;
        }
        // The momentum (and heat) exchange of the last step, from its post-collision
        // populations; with solids also without fluid links, for their heat into box faces.
        if (self.link_count > 0 || self.solid.is_some()) && self.group_count > 0 {
            commands.push((self.current ^ 1, "link_forces", Groups::Fixed(self.links_groups)));
            if let Some(groups) = self.wall_groups {
                commands.push((self.current ^ 1, "wall_forces", Groups::Fixed(groups)));
            }
            if let Some(sd) = &self.solid {
                commands.push((self.current ^ 1, "solid_contrib", Groups::Fixed(sd.link_groups)));
            }
            commands.push((self.current ^ 1, "group_forces", Groups::Fixed(self.force_groups)));
            if self.solid.is_some() {
                commands.push((self.current ^ 1, "solid_wall_heat", Groups::Fixed((6, 1))));
            }
        }
        if self.thermal.is_some() {
            commands.push((self.current, "thermal_check", Groups::Fixed(self.cells)));
        }
        self.submit("lbm steps", &commands)?;
        self.steps_done += steps;
        self.exchange_cache = None;
        let stats = self.read(&self.stats, 4 * STATS_WORDS as u64)?;
        let word = |k: usize| stats.get(4 * k..4 * k + 4).and_then(|b| b.try_into().ok()).map(u32::from_le_bytes).unwrap_or(0);
        let max_u2 = f32::from_bits(word(0));
        if word(1) != 0 || !(f64::from(max_u2) <= MAX_LATTICE_SPEED * MAX_LATTICE_SPEED) {
            return Err(Error::Unstable(format!(
                "the flow went unstable by time step {}: the lattice speed reached {:.3} (limit {MAX_LATTICE_SPEED}) or a density stopped being a positive number; lower the time step, refine the spacing or check the boundary conditions",
                self.steps_done,
                max_u2.sqrt()
            )));
        }
        if word(2) != 0 {
            return Err(Error::Unstable(format!(
                "the heat went unstable by time step {}: a temperature stopped being a number; lower the time step, refine the spacing or check the heat fluxes",
                self.steps_done
            )));
        }
        // The last step's largest eddy viscosity, as on the CPU.
        if self.nu0 > 0.0 {
            self.eddy_ratio = f64::from(f32::from_bits(word(3))) / self.nu0;
        }
        if let Some(sa) = &mut self.sa {
            // A ν̃ that stopped being finite comes first: the coefficients it spoils stop the sub-stepping next.
            if word(STAT_SA_NOT_FINITE) != 0 {
                return Err(Error::Unstable(format!("Spalart–Allmaras: ν̃ stopped being a finite number by time step {}", self.steps_done)));
            }
            let most = f64::from(f32::from_bits(word(STAT_SA_MOST)));
            // The codes are lbm.wgsl's SA_STOP_COEFFICIENTS, SA_STOP_SUBSTEPS and SA_STOP_FIXED.
            match word(STAT_SA_STOP) {
                0 => {}
                1 => {
                    return Err(Error::Unstable(format!(
                        "Spalart–Allmaras: ν̃'s transport coefficients are not finite (by time step {})",
                        self.steps_done
                    )));
                }
                2 => {
                    return Err(Error::Unstable(format!(
                        "Spalart–Allmaras: ν̃'s transport needs more than {SA_MAX_SUBSTEPS} sub-steps per lattice step: refine the grid or lower the inflow ν̃ (by time step {})",
                        self.steps_done
                    )));
                }
                3 => {
                    return Err(Error::Unstable(format!(
                        "Spalart–Allmaras: {} fixed sub-steps break ν̃'s monotone bound, which needs {} (by time step {})",
                        sa.fixed.unwrap_or(0),
                        most.ceil(),
                        self.steps_done
                    )));
                }
                code => return Err(gpu_error(format!("the Spalart–Allmaras sub-stepping stopped with an unknown code {code}"))),
            }
            sa.last = Some(SaChunk { substeps: word(STAT_SA_SUBSTEPS), bound: f64::from(f32::from_bits(word(STAT_SA_BOUND))) });
        }
        Ok(())
    }
}

impl Backend for GpuFlow {
    fn eddy_viscosity_ratio(&self) -> f64 {
        self.eddy_ratio
    }

    fn nu_tilde(&mut self) -> Result<Option<Vec<f64>>> {
        let Some(sa) = &self.sa else { return Ok(None) };
        Ok(Some(self.read_f32(&sa.nu_tilde, self.n)?.into_iter().map(f64::from).collect()))
    }

    fn wall_y_plus(&self) -> Option<f64> {
        let d = self.damping.as_ref()?;
        // The friction velocities lead the buffer; a device that does not answer reports none.
        let ut = self.read_f32(&d.buffer, d.distances.len()).ok()?;
        let y = d.distances.iter().zip(ut).map(|(y, ut)| y * f64::from(ut) / d.nu).fold(0.0f64, f64::max);
        Some(if y.is_finite() { y } else { 0.0 })
    }

    fn set_acceleration(&mut self, a: [f64; 3]) -> Result<()> {
        if !a.iter().all(|v| v.is_finite()) {
            return Err(Error::Invalid(format!("the body acceleration {a:?} is not a number")));
        }
        // `acc` follows the eight counts and the four rates: 48 bytes in.
        let acc = [a[0] as f32, a[1] as f32, a[2] as f32, if a != [0.0; 3] { 1.0 } else { 0.0 }];
        self.diagnostic_acceleration = a.map(|v| f64::from(v as f32));
        for p in &self.params {
            self.queue.write_buffer(p, 48, &bytes_f32(&acc));
        }
        Ok(())
    }

    fn name(&self) -> String {
        format!("gpu: {}, {} streaming", self.adapter, if self.aa { "in-place" } else { "two-buffer" })
    }

    fn advance(&mut self, steps: u64) -> Result<()> {
        // Submissions of at most MAX_CHUNK steps: the stability check runs after each, so a
        // run that blows up is caught within that many steps whatever the caller asks for.
        // With timestamps every dispatch takes two queries of one query set.
        let most = if self.kernel_times.is_some() {
            ((u64::from(wgpu::QUERY_SET_MAX_QUERIES) / 2).saturating_sub(6) / self.dispatches_per_step() as u64).clamp(1, MAX_CHUNK)
        } else {
            MAX_CHUNK
        };
        let mut left = steps;
        // Under an inlet ramp each step up to its end, and the one past it (as on the CPU), is its own submission.
        while left > 0 && self.inlet_ramp_steps > 0 && self.steps_done <= self.inlet_ramp_steps {
            self.write_ramp_targets();
            self.advance_chunk(1)?;
            left -= 1;
        }
        while left > 0 {
            let chunk = left.min(most);
            self.advance_chunk(chunk)?;
            left -= chunk;
        }
        Ok(())
    }

    fn steps_done(&self) -> u64 {
        self.steps_done
    }

    fn fields(&mut self) -> Result<Fields> {
        self.compute_moments()?;
        // The wall model's cells at the velocity their reconstruction imposes (as the CPU's).
        if self.wall_count > 0 && self.steps_done > 0 {
            self.submit("lbm wall moments", &[(self.current, "wall_moments", Groups::Fixed(self.cells))])?;
        }
        let m = self.read_f32(&self.moments, 4 * self.n)?;
        let density = m.as_chunks::<4>().0.iter().map(|v| f64::from(v[3])).collect();
        let velocity = m.as_chunks::<4>().0.iter().map(|v| [f64::from(v[0]), f64::from(v[1]), f64::from(v[2])]).collect();
        // The temperature from the scalar populations, summed on the host: T₀ + Σ t (T₀ in
        // solid cells, whose populations stay zero).
        let temperature = match &self.thermal {
            None => Vec::new(),
            Some(therm) => {
                let t = self.read_f32(therm.get(self.current).ok_or_else(|| gpu_error("no thermal buffer"))?, QT * self.n)?;
                let mut temperature: Vec<f64> = (0..self.n)
                    .map(|cell| self.initial_temperature + (0..QT).map(|q| t.get(q * self.n + cell).copied().map_or(0.0, f64::from)).sum::<f64>())
                    .collect();
                // The conducting cells' own temperatures.
                if let Some(sd) = &self.solid {
                    let theta = self.read_f32(&sd.state, sd.cells.len())?;
                    for (cell, th) in sd.cells.iter().zip(theta) {
                        if let Some(slot) = temperature.get_mut(*cell as usize) {
                            *slot = self.initial_temperature + f64::from(th);
                        }
                    }
                }
                temperature
            }
        };
        Ok(Fields { density, velocity, temperature, fill: Vec::new() })
    }

    fn heat(&mut self) -> Result<Vec<f64>> {
        if self.thermal.is_none() {
            return Ok(Vec::new());
        }
        Ok(self.exchange()?.iter().map(|g| g[3]).collect())
    }

    fn mass(&mut self) -> Result<f64> {
        self.compute_moments()?;
        self.submit("lbm mass", &[(self.current, "mass", Groups::Fixed(self.cells))])?;
        let partials = self.read_f32(&self.partials, self.partial_count)?;
        // Summed in a fixed order on the host, so the result is deterministic on this device.
        Ok(partials.iter().map(|v| f64::from(*v)).sum())
    }

    fn forces(&mut self) -> Result<Vec<[f64; 3]>> {
        Ok(self.exchange()?.iter().map(|g| [g[0], g[1], g[2]]).collect())
    }

    fn mean_velocity(&mut self, axis: usize) -> Result<f64> {
        let axis = u32::try_from(axis).ok().filter(|a| *a < 3).ok_or_else(|| Error::Invalid(format!("axis {axis} is not x, y or z")))?;
        // `wall.y` follows the eight counts, the five vectors before `smag` and `smag` itself and
        // the wall cells' count: 148 bytes in.
        for p in &self.params {
            self.queue.write_buffer(p, 148, &bytes_u32(&[axis]));
        }
        self.compute_moments()?;
        self.submit("lbm mean velocity", &[(self.current, "mean_velocity", Groups::Fixed(self.cells))])?;
        let partials = self.read_f32(&self.partials, self.partial_count)?;
        // Summed in a fixed order on the host, so the result is deterministic on this device.
        Ok(partials.iter().map(|v| f64::from(*v)).sum::<f64>() / self.fluid_cells.max(1) as f64)
    }

    fn zones(&mut self) -> Result<Vec<fieldcraft_lbm::ZoneSample>> {
        let count = self.zones.zones as usize;
        if count == 0 {
            return Ok(Vec::new());
        }
        self.compute_moments()?;
        self.submit("lbm zone samples", &[(self.current, "zone_samples", Groups::Fixed((self.zones.zones, 1)))])?;
        let samples = self.read_f32(&self.partials, 4 * count)?;
        Ok(samples
            .as_chunks::<4>()
            .0
            .iter()
            .map(|v| fieldcraft_lbm::ZoneSample { flow: f64::from(v[0]), pressure: f64::from(v[1]), fan_rise: f64::from(v[2]) })
            .collect())
    }

    fn groups(&self) -> &[Group] {
        &self.groups
    }

    fn fluid_cells(&self) -> usize {
        self.fluid_cells
    }

    fn is_fluid(&self, cell: usize) -> bool {
        self.fluid.get(cell).copied().unwrap_or(false)
    }

    fn empty_obstacles(&self) -> &[String] {
        &self.empty_obstacles
    }

    fn wall_links(&self) -> Option<fieldcraft_lbm::WallLinks> {
        self.wall_links
    }

    fn conducting(&self) -> &[Vec<u32>] {
        self.solid.as_ref().map_or(&[], |s| &s.by_solid)
    }

    fn power_share(&self) -> &[f64] {
        self.solid.as_ref().map_or(&[], |s| &s.power_share)
    }
}

/// The bytes a readback of `size` bytes copies from a buffer of `source` bytes: `size` rounded up to the copy
/// alignment (`wgpu::COPY_BUFFER_ALIGNMENT`), within the source (whose size is a multiple of it, so the rounding
/// fits). `None` when more is asked than the buffer holds.
fn readback_size(size: u64, source: u64) -> Option<u64> {
    (size <= source).then(|| size.next_multiple_of(wgpu::COPY_BUFFER_ALIGNMENT).min(source))
}

#[cfg(test)]
mod tests {
    #[test]
    fn shared_shader_constants_require_host_values() {
        use super::SHADER;
        use wgpu::naga::{Expression, front::wgsl};

        let module = wgsl::parse_str(SHADER).unwrap();
        for name in ["OUTLET", "WG", "KIND_PULL", "KIND_BOUNCE", "KIND_REFLECT", "KIND_OPEN", "FACE_NONE", "FACE_SOLID", "FACE_HELD", "FACE_FLUX"] {
            assert!(
                module.overrides.iter().any(|(_, value)| value.name.as_deref() == Some(name) && value.init.is_none()),
                "{name} must be a required pipeline override"
            );
        }
        for entry in &module.entry_points {
            match entry.workgroup_size_overrides {
                Some([Some(size), None, None]) => assert!(
                    matches!(module.global_expressions[size], Expression::Override(handle) if module.overrides[handle].name.as_deref() == Some("WG")),
                    "{} must use WG for its workgroup size",
                    entry.name
                ),
                None => assert_eq!(entry.workgroup_size, [1, 1, 1], "{} must use WG or a single lane", entry.name),
                _ => panic!("{} has unexpected workgroup size overrides", entry.name),
            }
        }
    }

    /// `lbm.wgsl` parses and validates with naga (wgpu's own front end and validator) with the override constants the
    /// collision variants are compiled with (`pipeline_constants`, the same list the device gets), so a WGSL error
    /// or an override left without a value shows up without a device.
    #[test]
    fn lbm_wgsl_validates_for_the_collision_variants() {
        use super::{SHADER, Variant, pipeline_constants};
        use wgpu::naga::{
            back::{PipelineConstants, pipeline_constants::process_overrides},
            front::wgsl,
            valid::{Capabilities, ValidationFlags, Validator},
        };
        let validate = |variant: Variant| -> std::result::Result<(), String> {
            let module = wgsl::parse_str(SHADER).map_err(|e| e.emit_to_string(SHADER))?;
            let info = Validator::new(ValidationFlags::all(), Capabilities::all()).validate(&module).map_err(|e| format!("{e:?}"))?;
            let mut constants = PipelineConstants::default();
            for (k, v) in pipeline_constants(variant) {
                constants.insert(k.to_string(), v);
            }
            let (module, _) = process_overrides(&module, &info, None, &constants).map_err(|e| format!("{e:?}"))?;
            Validator::new(ValidationFlags::all(), Capabilities::all()).validate(&module).map_err(|e| format!("{e:?}"))?;
            Ok(())
        };
        let plain = Variant {
            aa: false,
            inlets: false,
            regularized: false,
            mrt: false,
            smagorinsky: false,
            wall_model: false,
            van_driest: false,
            wall_bounce: false,
            on_node: false,
            hrr: false,
            vreman: false,
            dynamic: false,
            trace_bulk: false,
            zones: false,
            interpolated: false,
            sa: false,
            sa_law: false,
            layer_rows: 0,
            quadratic: false,
        };
        let hybrid = Variant { regularized: true, hrr: true, ..plain };
        let cases = [
            ("defaults", plain),
            ("hybrid", hybrid),
            ("hybrid with the trace relaxation", Variant { trace_bulk: true, ..hybrid }),
            ("hybrid at σ 1 (regularised kernel, HRR off) with the trace relaxation", Variant { regularized: true, trace_bulk: true, ..plain }),
            ("hybrid, trace relaxation, dynamic σ", Variant { dynamic: true, vreman: true, trace_bulk: true, ..hybrid }),
            ("hybrid, on-node wall and trace relaxation", Variant { on_node: true, trace_bulk: true, ..hybrid }),
        ];
        let failures: Vec<String> = cases.iter().filter_map(|(name, v)| validate(*v).err().map(|e| format!("{name}: {e}"))).collect();
        assert!(failures.is_empty(), "{}", failures.join("\n"));
    }

    /// A readback never copies past its source (a padding to 16 bytes overran a 3-float buffer, 12 bytes, and
    /// wgpu's validation panicked), keeps the copy alignment, reads nothing from an empty buffer, and refuses to
    /// read more than the buffer holds.
    #[test]
    fn a_readback_stays_within_its_source_and_its_alignment() {
        use super::readback_size;
        let align = wgpu::COPY_BUFFER_ALIGNMENT;
        assert_eq!(readback_size(12, 12), Some(12));
        assert_eq!(readback_size(0, 0), Some(0));
        assert_eq!(readback_size(0, 64), Some(0));
        for source in (0..=64).map(|k| k * align) {
            for size in 0..=source + 2 * align {
                match readback_size(size, source) {
                    Some(got) => {
                        assert!(size <= source && got >= size && got <= source && got.is_multiple_of(align), "size {size} of {source}: {got}")
                    }
                    None => assert!(size > source, "size {size} of {source}"),
                }
            }
        }
    }

    use super::*;

    /// Reproduce the ownership window from #800 deterministically: the first poll returns
    /// before another collector delivers the callback, and the next poll delivers it.
    #[test]
    fn readback_waits_for_a_callback_collected_by_another_poll() {
        let (tx, rx) = std::sync::mpsc::channel();
        let mut polls = 0;
        wait_for_readback(&rx, std::time::Duration::from_secs(5), |_| {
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
        let error = wait_for_readback(&rx, DEVICE_TIMEOUT, |_| Ok(())).unwrap_err().to_string();
        assert!(error.contains("disconnected"), "{error}");
        assert!(!error.contains("timed out"), "{error}");
    }

    #[test]
    fn readback_reports_callback_deadline_expiration() {
        let (tx, rx) = std::sync::mpsc::channel();
        let mut polls = 0;
        let error = wait_for_readback(&rx, std::time::Duration::ZERO, |_| {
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
        let error = wait_for_readback(&rx, DEVICE_TIMEOUT, |_| Ok(())).unwrap_err();
        assert_eq!(error, Error::Backend(format!("GPU: {}", wgpu::BufferAsyncError)));
    }

    #[test]
    fn readback_preserves_poll_errors() {
        let (tx, rx) = std::sync::mpsc::channel();
        let expected = Error::Backend("GPU: controlled poll failure".into());
        let error = wait_for_readback(&rx, DEVICE_TIMEOUT, |_| Err(expected.clone())).unwrap_err();
        drop(tx);
        assert_eq!(error, expected);
    }

    #[test]
    fn readback_accepts_a_callback_ready_at_the_deadline() {
        let (tx, rx) = std::sync::mpsc::channel();
        tx.send(Ok(())).unwrap();
        wait_for_readback(&rx, std::time::Duration::ZERO, |_| Ok(())).unwrap();
    }

    #[test]
    fn check_device_alive_refuses_a_lost_device() {
        let lost = AtomicBool::new(false);
        check_device_alive(&lost).unwrap();
        lost.store(true, Ordering::Release);
        let error = check_device_alive(&lost).unwrap_err().to_string();
        assert!(error.contains("the device was lost"), "{error}");
    }

    #[test]
    fn readback_stops_immediately_when_device_is_lost() {
        let (tx, rx) = std::sync::mpsc::channel();
        let lost = AtomicBool::new(true);
        let mut polls = 0;
        let error = wait_for_readback(&rx, DEVICE_TIMEOUT, |_| {
            polls += 1;
            check_device_alive(&lost)
        })
        .unwrap_err()
        .to_string();
        drop(tx);
        assert_eq!(polls, 1);
        assert!(error.contains("the device was lost"), "{error}");
    }

    #[test]
    fn pressure_staging_refuses_oversized_buffers_before_allocation() {
        assert_eq!(outlet_words(2, 160).unwrap(), 40);
        assert!(outlet_words(2, 159).unwrap_err().to_string().contains("pressure outlets"));
        assert!(outlet_words(usize::MAX, u64::MAX).is_err());
    }

    /// #640: each kernel binds only the buffers it uses, so the solver fits GL's 16 storage
    /// buffers per compute stage, and WebGPU's default of 8.
    #[test]
    fn every_kernel_binds_at_most_eight_storage_buffers() {
        let r = reflection().unwrap();
        assert_eq!(r.kernels.len(), KERNELS.len());
        assert!(r.kernels.iter().all(|(_, b)| !b.is_empty()));
        println!("the busiest kernel binds {} storage buffers", r.storage_buffers);
        assert!((1..=8).contains(&r.storage_buffers), "{}", r.storage_buffers);
    }

    /// An adapter that allows fewer is refused before anything is built, saying what to do.
    #[test]
    fn an_adapter_with_too_few_storage_buffers_is_refused_clearly() {
        assert!(check_storage_buffers(wgpu::Backend::Gl, 16, 7).is_ok());
        let e = check_storage_buffers(wgpu::Backend::Gl, 4, 7).unwrap_err();
        assert!(matches!(&e, Error::Backend(_)));
        let e = e.to_string();
        println!("{e}");
        for part in ["OpenGL backend allows 4 storage buffers", "needs 7", "backend: \"cpu\"", "WGPU_BACKEND"] {
            assert!(e.contains(part), "{e}");
        }
    }

    /// The shader flattens every dispatch with one row width: a dispatch of several rows must be
    /// exactly [`MAX_GROUPS_X`] wide, whatever the cell count (a link dispatch wider than the
    /// cells' row once overlapped itself and skipped links), and cover its items.
    #[test]
    fn every_dispatch_of_several_rows_is_max_groups_x_wide() {
        let row = (MAX_GROUPS_X * WG) as usize;
        let width = WG as usize;
        for count in [0, 1, width - 1, width, width + 1, row - 1, row, row + 1, 3 * row - 7, 5_120_000, 15_360_000, 190_000_000] {
            let (gx, gy) = groups(count).unwrap();
            assert!(gy == 1 || gx == MAX_GROUPS_X, "{count}: {gx} × {gy}");
            assert!((gx * gy * WG) as usize >= count, "{count}: {gx} × {gy}");
        }
    }
}
