//! The device step's cost: the full step on a million-cell wall shell against the owner's bar, the cells per second of
//! three cases, and where the time goes. The timed tests are heavy and need a hardware GPU; the zone's
//! report on a small periodic box runs in the gate.
mod common;
#[path = "../../fv/tests/common/mod.rs"]
mod fv_common;

use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::time::Instant;

use fieldcraft_fv::Limits;
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::mesh::{Mesh, Periodic};
use fieldcraft_fv::pressure::for_zone;
use fieldcraft_fv::step::{Fluid, initial_state};
use fieldcraft_fv_gpu::GpuZone;
use fieldcraft_fv_gpu::layout::{LANES, Layout, Order};
use fieldcraft_fv_gpu::native::{Dispatch, KernelTime, Options, Over};
use fieldcraft_fv_gpu::tables::{CHUNK_WORDS, TAU, Tables};
use fieldcraft_gpu::select::{self, Policy, Tier, gpu_required};
use fieldcraft_gpu::wgpu;
use fieldcraft_mesh::block::{Block, Curve, block};
use fieldcraft_model::ElementKind;
use fv_common::{ALL, box_mesh, fluid};

/// The cases' speed of sound: 10 times their peak speed of 1, a Mach number of 0.1 (weakly compressible).
const SOUND_SPEED: f64 = 10.0;
/// The owner's bar (2026-12-03): the step costs less than this on a real GPU, in nanoseconds per cell-step.
const BAR_NS: f64 = 1000.0;
/// The design target on the GB10: 3.2 kB per cell-step at the 85 GB/s the lattice realises there.
const TARGET_NS: f64 = 40.0;
/// Steps before the clock starts: the Euler first step and the pipelines' first use.
const WARM_UP: u64 = 8;
/// Steps timed for the million-cell shell (the bar's case).
const SHELL_STEPS: u64 = 64;
/// Calibration copies timed for the streaming reference W₀.
const COPIES: usize = 16;
/// Steps timed in the profile, after the warm-up.
const PROFILE_STEPS: u64 = 16;

/// A case: its mesh, conditions, fluid, time step and initial state.
struct Case {
    mesh: Mesh,
    boundaries: Boundaries,
    fluid: Fluid,
    dt: f64,
    initial: Box<dyn Fn([f64; 3]) -> (f64, [f64; 3])>,
}

/// An n³ periodic box with a Taylor–Green start, as `cost.rs`'s `per_cell_step`.
fn box_case(n: usize) -> Case {
    let l = 2.0 * PI;
    let mesh = box_mesh(ElementKind::Hex8, [l; 3], [n; 3], ALL, 0.0);
    let boundaries = Boundaries::new(&mesh, vec![]).expect("boundaries");
    let initial = |x: [f64; 3]| (1.0, [x[0].sin() * x[1].cos() * x[2].cos(), -x[0].cos() * x[1].sin() * x[2].cos(), 0.0]);
    Case { mesh, boundaries, fluid: fluid(SOUND_SPEED, 1e-3), dt: 0.1 * l / n as f64, initial: Box::new(initial) }
}

/// A full annulus r ∈ [1, 2], `layers` cells across, `around` around, `deep` along z (periodic, length `lz`), of
/// four quarter blocks (`cost.rs`'s shell with its depth as a parameter).
fn shell(layers: usize, around: usize, deep: usize, lz: f64) -> Mesh {
    let quarter = |k: usize| {
        let rot = |p: [f64; 3]| {
            let a = k as f64 * PI / 2.0;
            [p[0] * a.cos() - p[1] * a.sin(), p[0] * a.sin() + p[1] * a.cos(), p[2]]
        };
        let base = [[1.0, 0.0], [2.0, 0.0], [0.0, 2.0], [0.0, 1.0]];
        let corners: [[f64; 3]; 8] = std::array::from_fn(|i| rot([base[i % 4][0], base[i % 4][1], if i < 4 { 0.0 } else { lz }]));
        let b = Block {
            kind: ElementKind::Hex8,
            corners,
            divisions: [layers, around / 4, deep],
            bias: [1.0; 3],
            curves: vec![
                ([1, 2], Curve::Arc { center: [0.0, 0.0, 0.0] }),
                ([0, 3], Curve::Arc { center: [0.0, 0.0, 0.0] }),
                ([5, 6], Curve::Arc { center: [0.0, 0.0, lz] }),
                ([4, 7], Curve::Arc { center: [0.0, 0.0, lz] }),
            ],
        };
        block(&b).expect("quarter block")
    };
    let blocks: Vec<_> = (0..4).map(quarter).collect();
    let patch_of = vec![[0, 1, 9, 3, 9, 5]; 4];
    Mesh::from_blocks(&blocks, ElementKind::Hex8, &patch_of, &[Periodic { a: 0, b: 1, shift: [0.0, 0.0, lz] }], &Limits::default()).expect("shell")
}

/// The wall shell: 32 cells across, 1024 around, 32 along z (1 048 576 cells), walls on patch 3 at rest and on
/// patch 5 (r = 1) turning about z, at the acoustic CFL of the lines, at rest.
fn shell_case() -> Case {
    let (layers, around, deep) = (32, 1024, 32);
    let lz = deep as f64 * 2.0 * PI / around as f64;
    let mesh = shell(layers, around, deep, lz);
    let conditions = vec![(3, Condition::wall([0.0; 3])), (5, Condition::rotating_wall([0.0, 0.0, 1.0], [0.0; 3]))];
    let boundaries = Boundaries::new(&mesh, conditions).expect("boundaries");
    let dt = (2.0 * PI / around as f64) / (3f64.sqrt() * SOUND_SPEED);
    Case { mesh, boundaries, fluid: fluid(SOUND_SPEED, 1e-3), dt, initial: Box::new(|_| (1.0, [0.0; 3])) }
}

/// The hardware adapter the environment's policy picks; None (with the reason printed) when there is none or it is a
/// software adapter, and a panic when a GPU is required but there is no adapter.
fn hardware(software_reason: &str) -> Option<wgpu::Adapter> {
    let policy = Policy::from_env().expect("FIELDCRAFT_GPU names a policy");
    match select::adapter(policy).expect("adapter") {
        None => {
            assert!(!gpu_required(), "a GPU is required but there is none");
            println!("skipped: no GPU device");
            None
        }
        Some((_, Tier::Software)) => {
            println!("skipped: {software_reason}");
            None
        }
        Some((adapter, Tier::Hardware)) => Some(adapter),
    }
}

/// The zone of `case` in `order` on the device the environment picks; None when there is no device and none is required.
fn open(case: &Case, order: Order, options: Options) -> Option<GpuZone> {
    let limits = Limits::default();
    let policy = Policy::from_env().expect("FIELDCRAFT_GPU names a policy");
    let (lines, solve) = for_zone(&case.mesh, &case.boundaries, case.fluid.sound_speed, case.dt, TAU, &limits).expect("lines and solve");
    let layout = Layout::with_order(&case.mesh, &lines, order).expect("layout");
    let tables = Tables::with_layout(&case.mesh, &case.boundaries, case.fluid, case.dt, &limits, &solve, layout).expect("tables");
    let state = initial_state(&case.mesh, &case.boundaries, &*case.initial).expect("initial state");
    common::or_skip(GpuZone::with_tables(tables, &state, &limits, policy, options))
}

/// Entries and device faces per cell of the mesh (a boundary face has one entry, an interior face two).
fn entries_and_faces_per_cell(mesh: &Mesh) -> (f64, f64) {
    let cells = mesh.cells() as f64;
    let entries: usize = mesh.faces().iter().map(|f| if f.neighbour().is_some() { 2 } else { 1 }).sum();
    (entries as f64 / cells, mesh.faces().len() as f64 / cells)
}

/// Bytes per cell and step of each kernel, from the mesh's `entries` (e) and `faces` (f) per cell, and
/// `layers`, the mean layers per chunk. A stencil is CF 4 + 8e and FG 48f plus its fields; `flux_moments` and `flux_rhs` run twice and each
/// sweep 2k times per step. The line table's words are u32 (4 bytes each).
fn bytes_per_cell_step(entries: f64, faces: f64, layers: f64, k: usize) -> Vec<(&'static str, f64)> {
    let stencil = 4.0 + 8.0 * entries + 48.0 * faces;
    let sweep = 48.0 + 24.0 + 4.0 + (4.0 + 8.0) + 8.0 + 4.0 * CHUNK_WORDS as f64 / (LANES as f64 * layers);
    vec![
        ("gradients", stencil + 96.0 + 16.0 + 4.0 * faces + (16.0 + 32.0) + 64.0),
        ("forces", stencil + 96.0 + 16.0 + 16.0 + 64.0 + (48.0 + 32.0) + 64.0),
        ("flux_moments", 2.0 * (stencil + 96.0 + 32.0 + 32.0)),
        ("flux_rhs", 2.0 * (stencil + 16.0 + 32.0 + 16.0 + 16.0 + 8.0 * entries + 4.0 * faces + 4.0 * faces + 4.0)),
        ("pass_gradients", stencil + 96.0 + 16.0 + 4.0 + 64.0),
        ("pass_predict", stencil + 96.0 + 64.0 + 16.0 + 4.0 + (32.0 + 32.0) + 16.0),
        ("pass_convect", stencil + 16.0 + 4.0 * faces + (16.0 + 32.0) + 32.0 + 16.0),
        ("final_flux", stencil + 96.0 + 4.0 + 16.0 + 8.0 * faces + 64.0),
        ("final_state", stencil + 16.0 + 64.0 + 32.0 + 4.0 + (16.0 + 16.0)),
        ("sweep", 2.0 * k as f64 * sweep),
    ]
}

/// The per-kernel difference of two profile snapshots (`None` without profiling).
fn delta(before: Option<BTreeMap<String, KernelTime>>, after: Option<BTreeMap<String, KernelTime>>) -> Option<BTreeMap<String, KernelTime>> {
    let (before, after) = (before.unwrap_or_default(), after?);
    Some(
        after
            .into_iter()
            .map(|(name, t)| {
                let b = before.get(&name).copied().unwrap_or_default();
                (name, KernelTime { dispatches: t.dispatches - b.dispatches, seconds: t.seconds - b.seconds })
            })
            .collect(),
    )
}

/// One timed run: its set-up and its cost per cell-step over the timed steps.
struct Measured {
    adapter: String,
    order: Order,
    cells: usize,
    slots: usize,
    padding: f64,
    rho: f64,
    k: usize,
    dispatches: usize,
    layers: f64,
    resident_per_cell: f64,
    ns: f64,
    bytes: Vec<(&'static str, f64)>,
    kernels: Option<BTreeMap<String, KernelTime>>,
}

impl Measured {
    fn bytes_per_cell_step(&self) -> f64 {
        self.bytes.iter().map(|(_, b)| b).sum()
    }

    /// GB/s realised by the step: bytes per cell-step over nanoseconds per cell-step.
    fn gbps(&self) -> f64 {
        self.bytes_per_cell_step() / self.ns
    }

    fn print(&self) {
        println!(
            "{}: {:?} order, {} cells, {} slots ({:.4} padding), ρ {:.4}, k {}, {} dispatches per step, {:.1} B resident per cell, \
             {:.1} ns per cell-step, {:.1} bytes per cell-step ({:.1} GB/s)",
            self.adapter,
            self.order,
            self.cells,
            self.slots,
            self.padding,
            self.rho,
            self.k,
            self.dispatches,
            self.resident_per_cell,
            self.ns,
            self.bytes_per_cell_step(),
            self.gbps()
        );
    }
}

/// Builds the zone, warms it up, and times `steps` steps (one readback at the end). None when there is no device.
fn measure(case: &Case, order: Order, steps: u64, options: Options) -> Option<(Measured, GpuZone)> {
    let mut zone = open(case, order, options)?;
    zone.advance(WARM_UP).expect("warm-up");
    let before = zone.device().kernel_times();
    let start = Instant::now();
    zone.advance(steps).expect("timed steps");
    let seconds = start.elapsed().as_secs_f64();
    let kernels = delta(before, zone.device().kernel_times());
    let cells = case.mesh.cells();
    let layout = zone.layout();
    let layers = layout.slots() as f64 / (LANES * layout.chunks().len()) as f64;
    let (entries, faces) = entries_and_faces_per_cell(&case.mesh);
    let k = zone.iterations();
    let measured = Measured {
        adapter: zone.device().adapter_name().to_string(),
        order,
        cells,
        slots: layout.slots(),
        padding: layout.padding(),
        rho: zone.rho(),
        k,
        dispatches: zone.dispatches_per_step(),
        layers,
        resident_per_cell: zone.device().resident_bytes() as f64 / cells as f64,
        ns: seconds * 1e9 / (steps as f64 * cells as f64),
        bytes: bytes_per_cell_step(entries, faces, layers, k),
        kernels,
    };
    Some((measured, zone))
}

/// The full step on a million-cell wall shell costs under the owner's bar on a real GPU.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn the_step_costs_under_a_microsecond_per_cell() {
    let Some(adapter) = hardware("a software adapter (the 1 µs bar is for a real GPU)") else { return };
    let (measured, _zone) = measure(&shell_case(), Order::Hilbert, SHELL_STEPS, Options::default()).expect("a hardware device opens a zone");
    measured.print();
    let name = adapter.get_info().name;
    println!("{name}: {:.1} ns per cell-step (bar {BAR_NS}, design target {TARGET_NS} on the GB10)", measured.ns);
    assert!(measured.ns < BAR_NS, "{:.1} ns per cell-step is over the bar of {BAR_NS}", measured.ns);
}

/// Cells per second of the three cases in the Hilbert order (no assertion: the numbers are the report).
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn cell_steps_per_second() {
    if hardware("a software adapter (the cell-step rates are for a real GPU)").is_none() {
        return;
    }
    let cases = [(box_case(48), 256), (box_case(104), 64), (shell_case(), 64)];
    for (case, steps) in &cases {
        if let Some((measured, _zone)) = measure(case, Order::Hilbert, *steps, Options::default()) {
            measured.print();
        }
    }
}

/// Per kernel of the shell and the 104³ box, in the three orders: where the step's time goes. No thresholds.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn where_the_time_goes() {
    let Some(adapter) = hardware("a software adapter (the profile is for a real GPU)") else { return };
    if !adapter.features().contains(wgpu::Features::TIMESTAMP_QUERY) {
        println!("skipped: the adapter has no timestamp queries");
        return;
    }
    let options = Options { profile: true };
    let shell = shell_case();
    let zone = open(&shell, Order::Hilbert, options).expect("a profiling device");
    let copies = vec![Dispatch { kernel: "copy", bind: 0, over: Over::Slots }; COPIES];
    let before = zone.device().kernel_times();
    zone.device().run(&copies).expect("copy");
    let copy_seconds = delta(before, zone.device().kernel_times()).and_then(|t| t.get("copy").map(|t| t.seconds)).expect("copy timed");
    let slots = zone.layout().slots();
    let w0 = 32.0 * slots as f64 * COPIES as f64 / copy_seconds / 1e9;
    println!("streaming reference W₀ (copy, 32 B per slot): {w0:.1} GB/s over {slots} slots");
    drop(zone);
    println!("profiled run: each dispatch is its own timed pass, so a total is not a throughput");
    for (name, case) in [("shell 1024×32×32", shell), ("box 104³", box_case(104))] {
        let mut runs = Vec::new();
        for order in [Order::Hilbert, Order::Mesh, Order::Shuffled] {
            if let Some((measured, _zone)) = measure(&case, order, PROFILE_STEPS, options) {
                runs.push(measured);
            }
        }
        let (Some(hilbert), Some(shuffled)) = (runs.first(), runs.get(2)) else { return };
        println!("{name}: {} cells, k {}", hilbert.cells, hilbert.k);
        for (kernel, bytes) in &hilbert.bytes {
            let time = |m: &Measured| m.kernels.as_ref().and_then(|t| t.get(*kernel)).map_or(0.0, |t| t.seconds);
            let ns_per_cell = |m: &Measured| time(m) * 1e9 / (PROFILE_STEPS as f64 * m.cells as f64);
            let gbps = bytes * hilbert.cells as f64 * PROFILE_STEPS as f64 / time(hilbert) / 1e9;
            let shuffled_ratio = time(shuffled) / time(hilbert);
            let dispatches = hilbert.kernels.as_ref().and_then(|t| t.get(*kernel)).map_or(0, |t| t.dispatches) / PROFILE_STEPS;
            let order_ns: Vec<String> = runs.iter().map(|m| format!("{:.2}", ns_per_cell(m))).collect();
            println!(
                "  {kernel:<15} {dispatches:>3} per step, ns per cell Hilbert/Mesh/Shuffled {}, {bytes:>6.0} B per cell, {gbps:>6.1} GB/s, shuffled/Hilbert {shuffled_ratio:.2}",
                order_ns.join(" / ")
            );
        }
    }
}

/// The zone's report on a small periodic box: the byte count by hand, the dispatch count and the cost's finiteness.
#[test]
fn a_small_zone_reports_its_cost() {
    let case = box_case(8);
    let Some((m, _zone)) = measure(&case, Order::Hilbert, 4, Options::default()) else { return };
    assert!(m.ns.is_finite() && m.ns > 0.0, "{}", m.ns);
    // A periodic box has single-cell lines: layers 1. Hexes have 6 entries and 3 faces per cell. The stencils sum to
    // 4276 bytes per cell-step (gradients 432, forces 532, flux_moments 2 × 356, flux_rhs 2 × 352, pass_gradients 376, pass_predict 456,
    // pass_convect 320, final_flux 400, final_state 344); each sweep is 96 + 4·68/64 = 100.25 bytes, 2k times per step.
    assert_eq!(m.layers, 1.0);
    let expected = 4276.0 + 2.0 * m.k as f64 * 100.25;
    assert!((m.bytes_per_cell_step() - expected).abs() < 1e-9, "{} against {expected}", m.bytes_per_cell_step());
    // gradients, forces, flux_moments, flux_rhs, k sweeps, pass_gradients, pass_predict, pass_convect, flux_moments, flux_rhs, k sweeps,
    // final_flux, final_state.
    assert_eq!(m.dispatches, 11 + 2 * m.k);
    assert_eq!(m.bytes.len(), 10);
}
