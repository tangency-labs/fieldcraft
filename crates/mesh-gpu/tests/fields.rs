//! The shell's fields on the GPU against the CPU's, their reference (#1463): the same input with
//! `FieldBackend::Cpu` and `FieldBackend::Device`, every level on the device. Skipped without a
//! GPU adapter unless `FIELDCRAFT_REQUIRE_GPU=1`; `FIELDCRAFT_GPU` picks the adapter.
//!
//! The stated tolerances (the crate docs cite them):
//! - the crosses: the turn between the CPU's and the GPU's at each vertex, [`TURN_RMS`] root mean
//!   square and [`TURN_MAX`] at most, on shells whose curves pin the field;
//! - the singularities: the same quarter turns in all (Poincaré–Hopf and Gauss–Bonnet fix the
//!   sum), and the same singular triangles but for [`SINGULAR_SLACK`] of them, which a turn below
//!   the tolerance can move to a neighbour where the field turns slowly;
//! - the lattice points (in lattice steps, whole steps left out): no further from the CPU's, at the
//!   99th percentile and at most, than the CPU's own are when the shell's points are rounded to
//!   single precision. The position field is ill-conditioned where its rounding to the nearest
//!   lattice point is near a tie and where a shell's symmetry leaves it free to slide, so a fixed
//!   gap would ask more of the GPU than the CPU field gives itself; rounding the input to `f32` is
//!   the least the GPU's single precision changes. That bound can be too loose to test anything:
//!   with whole steps left out no two lattice points are more than √½ ≈ 0.71 steps apart, and on
//!   the cylinder and the sphere cap the CPU's own gap on f32 points is already about 0.49 / 0.50
//!   and 0.65 / 0.70 steps (99th percentile / largest; the table in #1467), so on those two
//!   shells the lattice check cannot fail and holds nothing; on the plate (0.061 / 0.074) it does;
//! - the meshes: the same counts of quadrilaterals and triangles within [`COUNT_SHARE`], and the
//!   worst corners within [`CORNER_DEGREES`].
//!
//! The closed sphere, which no curve pins, is held to its invariants only: its field turns freely
//! about the sphere's axis, so single precision lets it settle elsewhere.

use std::f64::consts::{FRAC_PI_3, TAU};
use std::time::Instant;

use fieldcraft_gpu::select::gpu_required;
use fieldcraft_mesh::shell::field::position::{Fields, fields};
use fieldcraft_mesh::shell::field::{CrossField, FieldBackend, FieldInput, FieldOptions, cross_field};
use fieldcraft_mesh::shell::{QuadMethod, ShellInput, ShellKind, ShellMesh, ShellOptions, shell_mesh};

type P = [f64; 3];

/// The root mean square and largest turn (radians) between the two fields' crosses.
const TURN_RMS: f64 = 1e-3;
const TURN_MAX: f64 = 2e-2;
/// Singular triangles that may differ, as a share of the singular triangles (at least one).
const SINGULAR_SLACK: f64 = 0.1;
/// The element counts' relative difference and the worst corners' (degrees).
const COUNT_SHARE: f64 = 0.02;
const CORNER_DEGREES: f64 = 5.0;

fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: P, b: P) -> P {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn unit(a: P) -> P {
    let l = dot(a, a).sqrt();
    [a[0] / l, a[1] / l, a[2] / l]
}

/// A mesh with its curve edges.
struct Shell {
    name: &'static str,
    points: Vec<P>,
    tris: Vec<[u32; 3]>,
    curves: Vec<(u32, u32, u32)>,
    /// A lattice spacing for the position field.
    size: f64,
    /// Whether curves pin the field (else only its invariants are compared).
    pinned: bool,
}

impl Shell {
    fn input(&self) -> FieldInput<'_> {
        FieldInput { points: &self.points, triangles: &self.tris, curve_edges: &self.curves, corners: &[], nodes: &[] }
    }

    /// The same shell with its points rounded to single precision.
    fn rounded(&self) -> Shell {
        let points = self.points.iter().map(|p| p.map(|c| f64::from(c as f32))).collect();
        Shell { name: self.name, points, tris: self.tris.clone(), curves: self.curves.clone(), size: self.size, pinned: self.pinned }
    }
}

/// The 99th percentile and the largest of `gaps`.
fn p99_and_largest(gaps: &[f64]) -> (f64, f64) {
    let mut sorted = gaps.to_vec();
    sorted.sort_by(f64::total_cmp);
    (sorted.get(sorted.len() * 99 / 100).copied().unwrap_or(0.0), sorted.last().copied().unwrap_or(0.0))
}

/// `n` × `m` cells of two triangles over `at`, vertex `(i, j)` numbered `j·cols + i`; `wrap` joins
/// column `n` to column 0.
fn grid(n: usize, m: usize, wrap: bool, at: impl Fn(usize, usize) -> P) -> (Vec<P>, Vec<[u32; 3]>) {
    let cols = if wrap { n } else { n + 1 };
    let points = (0..=m).flat_map(|j| (0..cols).map(move |i| (i, j))).map(|(i, j)| at(i, j)).collect();
    let id = |i: usize, j: usize| (j * cols + i % cols) as u32;
    let mut tris = Vec::new();
    for j in 0..m {
        for i in 0..n {
            tris.push([id(i, j), id(i + 1, j), id(i + 1, j + 1)]);
            tris.push([id(i, j), id(i + 1, j + 1), id(i, j + 1)]);
        }
    }
    (points, tris)
}

/// A flat plate, 2 × 1 in `n` × `n/2` cells, slightly sheared so the field is not the grid's, its
/// four sides curves 0 to 3.
fn plate(n: usize) -> Shell {
    let m = n / 2;
    let (points, tris) = grid(n, m, false, |i, j| {
        let (s, t) = (2.0 * i as f64 / n as f64, j as f64 / m as f64);
        [s + 0.15 * t * (1.0 - t), t, 0.0]
    });
    let id = |i: usize, j: usize| (j * (n + 1) + i) as u32;
    let mut curves = Vec::new();
    for k in 0..n {
        curves.push((id(k, 0), id(k + 1, 0), 0));
        curves.push((id(k, m), id(k + 1, m), 2));
    }
    for k in 0..m {
        curves.push((id(n, k), id(n, k + 1), 1));
        curves.push((id(0, k), id(0, k + 1), 3));
    }
    Shell { name: "plate", points, tris, curves, size: 0.1, pinned: true }
}

/// An open cylinder of radius 1 about z from 0 to 2, its end circles curves 0 and 1.
fn cylinder(n: usize, m: usize) -> Shell {
    let (points, tris) = grid(n, m, true, |i, j| {
        let a = TAU * i as f64 / n as f64;
        [a.cos(), a.sin(), 2.0 * j as f64 / m as f64]
    });
    let id = |i: usize, j: usize| (j * n + i % n) as u32;
    let curves = (0..n).flat_map(|k| [(id(k, 0), id(k + 1, 0), 0), (id(k, m), id(k + 1, m), 1)]).collect();
    Shell { name: "cylinder", points, tris, curves, size: 0.4, pinned: true }
}

/// A surface of revolution about z from its pole out, `rings` rings of `around` vertices, ring `r`
/// at the radius and height `at(r)` (ring 0 the pole), and its vertex `i` of ring `r ≥ 1`.
fn revolved(around: usize, rings: usize, at: impl Fn(usize) -> (f64, f64)) -> (Vec<P>, Vec<[u32; 3]>, impl Fn(usize, usize) -> u32) {
    let mut points = vec![[0.0, 0.0, at(0).1]];
    for r in 1..=rings {
        let (radius, z) = at(r);
        points.extend((0..around).map(|i| {
            let a = TAU * i as f64 / around as f64;
            [radius * a.cos(), radius * a.sin(), z]
        }));
    }
    let id = move |r: usize, i: usize| (1 + (r - 1) * around + i % around) as u32;
    let mut tris: Vec<[u32; 3]> = (0..around).map(|i| [0, id(1, i), id(1, i + 1)]).collect();
    for r in 1..rings {
        for i in 0..around {
            tris.push([id(r, i), id(r + 1, i), id(r + 1, i + 1)]);
            tris.push([id(r, i), id(r + 1, i + 1), id(r, i + 1)]);
        }
    }
    (points, tris, id)
}

/// The unit sphere's cap within 60° of its pole, its rim curve 0.
fn cap(around: usize, rings: usize) -> Shell {
    let (points, tris, id) = revolved(around, rings, |r| {
        let t = FRAC_PI_3 * r as f64 / rings as f64;
        (t.sin(), t.cos())
    });
    let curves = (0..around).map(|i| (id(rings, i), id(rings, i + 1), 0)).collect();
    Shell { name: "sphere cap", points, tris, curves, size: 0.1, pinned: true }
}

/// A cup: a flat floor of radius 1 in `floor` rings and a wall of height 1 in `wall`, meeting at a
/// right angle along curve 0, its rim curve 1.
fn cup(around: usize, floor: usize, wall: usize) -> Shell {
    let rings = floor + wall;
    let at = |r: usize| if r <= floor { (r as f64 / floor as f64, 0.0) } else { (1.0, (r - floor) as f64 / wall as f64) };
    let (points, tris, id) = revolved(around, rings, at);
    let curves = (0..around).flat_map(|i| [(id(floor, i), id(floor, i + 1), 0), (id(rings, i), id(rings, i + 1), 1)]).collect();
    Shell { name: "cup", points, tris, curves, size: 0.1, pinned: true }
}

/// The unit sphere, an icosahedron split `levels` times; no curves.
fn sphere(levels: usize) -> Shell {
    let g = (1.0 + 5f64.sqrt()) / 2.0;
    let mut points: Vec<P> = [
        [-1.0, g, 0.0],
        [1.0, g, 0.0],
        [-1.0, -g, 0.0],
        [1.0, -g, 0.0],
        [0.0, -1.0, g],
        [0.0, 1.0, g],
        [0.0, -1.0, -g],
        [0.0, 1.0, -g],
        [g, 0.0, -1.0],
        [g, 0.0, 1.0],
        [-g, 0.0, -1.0],
        [-g, 0.0, 1.0],
    ]
    .map(unit)
    .to_vec();
    let mut tris: Vec<[u32; 3]> = vec![
        [0, 11, 5],
        [0, 5, 1],
        [0, 1, 7],
        [0, 7, 10],
        [0, 10, 11],
        [1, 5, 9],
        [5, 11, 4],
        [11, 10, 2],
        [10, 7, 6],
        [7, 1, 8],
        [3, 9, 4],
        [3, 4, 2],
        [3, 2, 6],
        [3, 6, 8],
        [3, 8, 9],
        [4, 9, 5],
        [2, 4, 11],
        [6, 2, 10],
        [8, 6, 7],
        [9, 8, 1],
    ];
    for _ in 0..levels {
        let mut mids = std::collections::BTreeMap::new();
        let mut next = Vec::new();
        for [a, b, c] in tris {
            let mut mid = |x: u32, y: u32| -> u32 {
                *mids.entry((x.min(y), x.max(y))).or_insert_with(|| {
                    let (p, q) = (points[x as usize], points[y as usize]);
                    points.push(unit([p[0] + q[0], p[1] + q[1], p[2] + q[2]]));
                    points.len() as u32 - 1
                })
            };
            let (ab, bc, ca) = (mid(a, b), mid(b, c), mid(c, a));
            next.extend([[a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca]]);
        }
        tris = next;
    }
    Shell { name: "sphere", points, tris, curves: Vec::new(), size: 0.2, pinned: false }
}

/// Every level on the device.
fn on_device() -> FieldOptions {
    FieldOptions { backend: FieldBackend::Device, device_min_vertices: 0, ..FieldOptions::default() }
}

/// `run` with the device registered, or `None` to skip (a failure when a GPU is required).
fn gpu<T>(what: &str, run: impl FnOnce() -> fieldcraft_mesh::Result<T>) -> Option<T> {
    fieldcraft_mesh_gpu::register();
    match run() {
        Ok(t) => Some(t),
        Err(e) if gpu_required() => panic!("{what}: a GPU is required: {e}"),
        // Only a missing device skips: a shader that does not compile is a failure anywhere.
        Err(e) if e.to_string().contains("no GPU device") => {
            println!("skipping: {e}");
            None
        }
        Err(e) => panic!("{what}: {e}"),
    }
}

/// The turn (radians) between two crosses at one vertex, `n` their normal.
fn turn_between(a: P, b: P, n: P) -> f64 {
    let a1 = cross(n, a);
    dot(a, b).abs().max(dot(a1, b).abs()).min(1.0).acos()
}

/// Root mean square and largest turn between two fields.
fn turns(cpu: &CrossField, gpu: &CrossField) -> (f64, f64) {
    let t: Vec<f64> = cpu.directions.iter().zip(&gpu.directions).zip(&cpu.normals).map(|((a, b), n)| turn_between(*a, *b, *n)).collect();
    let rms = (t.iter().map(|x| x * x).sum::<f64>() / t.len().max(1) as f64).sqrt();
    (rms, t.iter().copied().fold(0.0, f64::max))
}

/// The gap (lattice steps, whole steps left out) between the two fields' lattice points at each
/// vertex, along the CPU's axes.
fn lattice_gaps(cpu: &Fields, gpu: &Fields) -> Vec<f64> {
    let h = cpu.position.size;
    (0..cpu.position.positions.len())
        .map(|v| {
            let (o, n) = (cpu.cross.directions[v], cpu.cross.normals[v]);
            let d = sub(gpu.position.positions[v], cpu.position.positions[v]);
            let (x, y) = (dot(d, o) / h, dot(d, cross(n, o)) / h);
            ((x - x.round()).powi(2) + (y - y.round()).powi(2) + (dot(d, n) / h).powi(2)).sqrt()
        })
        .collect()
}

/// The singular triangles of a field and its quarter turns in all.
fn singular(f: &CrossField, tris: &[[u32; 3]]) -> (Vec<u32>, i64) {
    let s = f.singularities(tris);
    (s.iter().map(|x| x.triangle).collect(), s.iter().map(|x| i64::from(x.quarter_turns)).sum())
}

#[test]
fn gpu_fields_agree_with_the_cpu_fields() {
    // Every shell is measured and printed before any tolerance fails.
    let mut failed = Vec::new();
    for shell in [plate(80), cylinder(96, 36), cap(96, 24), cup(96, 16, 16), sphere(4)] {
        let name = shell.name;
        let input = shell.input();
        let cpu = fields(&input, &FieldOptions::default(), shell.size).unwrap();
        let Some(dev) = gpu(name, || fields(&input, &on_device(), shell.size)) else { return };
        let again = fields(&input, &on_device(), shell.size).unwrap();
        assert_eq!(dev, again, "{name}: the GPU's fields changed between runs");
        let r = &dev.cross.report;
        assert!(r.device.is_some() && r.device_levels > 0 && dev.position.report.device_levels > 0, "{name}: {r:?}");

        // Curves fix their directions, and pin their lattice lines, exactly on either backend.
        for (v, fixed) in cpu.cross.constrained.iter().enumerate() {
            if *fixed {
                assert_eq!(dev.cross.directions[v], cpu.cross.directions[v], "{name}: vertex {v}");
            }
        }

        let (rms, max) = turns(&cpu.cross, &dev.cross);
        let (cs, cq) = singular(&cpu.cross, &shell.tris);
        let (gs, gq) = singular(&dev.cross, &shell.tris);
        let differ = cs.iter().filter(|t| gs.binary_search(t).is_err()).count() + gs.iter().filter(|t| cs.binary_search(t).is_err()).count();
        let (p99, largest) = p99_and_largest(&lattice_gaps(&cpu, &dev));
        let rounded = shell.rounded();
        let own = fields(&rounded.input(), &FieldOptions::default(), shell.size).unwrap();
        let (own_p99, own_largest) = p99_and_largest(&lattice_gaps(&cpu, &own));
        println!(
            "{name}: {} vertices, {} levels ({} on the GPU, {}), turn rms {rms:.2e} max {max:.2e} rad, singular cpu {} gpu {} ({differ} differ), quarter turns cpu {cq} gpu {gq}, lattice steps p99 {p99:.2e} largest {largest:.2e} (cpu on f32 points p99 {own_p99:.2e} largest {own_largest:.2e}), sweeps cpu {}+{} gpu {}+{}, stopped levels cpu {}+{} gpu {}+{}",
            shell.points.len(),
            r.levels,
            r.device_levels,
            r.device.as_deref().unwrap_or(""),
            cs.len(),
            gs.len(),
            cpu.cross.report.sweeps,
            cpu.position.report.sweeps,
            r.sweeps,
            dev.position.report.sweeps,
            cpu.cross.report.stopped,
            cpu.position.report.stopped,
            r.stopped,
            dev.position.report.stopped,
        );
        if cq != gq {
            failed.push(format!("{name}: quarter turns cpu {cq} gpu {gq}"));
        }
        if shell.pinned {
            if !(rms <= TURN_RMS && max <= TURN_MAX) {
                failed.push(format!("{name}: turn rms {rms:e}, max {max:e}"));
            }
            if differ as f64 > (SINGULAR_SLACK * cs.len() as f64).max(1.0) {
                failed.push(format!("{name}: {differ} singular triangles differ of {}", cs.len()));
            }
            if p99 > own_p99 || largest > own_largest {
                failed.push(format!("{name}: lattice gaps p99 {p99:e} largest {largest:e}, the CPU's own on f32 points {own_p99:e} {own_largest:e}"));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The cross field alone (`cross_field`) runs on the device too, and refuses nothing the CPU
/// takes: a mesh of loose triangles, and no sweeps at all.
#[test]
fn the_cross_field_alone_and_edge_cases_run_on_the_gpu() {
    let shell = cylinder(48, 16);
    let cpu = cross_field(&shell.input(), &FieldOptions::default()).unwrap();
    let Some(dev) = gpu("cylinder", || cross_field(&shell.input(), &on_device())) else { return };
    let (rms, max) = turns(&cpu, &dev);
    assert!(rms <= TURN_RMS && max <= TURN_MAX, "turn rms {rms:e}, max {max:e}");
    // No sweeps: the start carried down, the same on both.
    let none = FieldOptions { max_sweeps: 0, ..on_device() };
    assert_eq!(
        cross_field(&shell.input(), &none).unwrap().directions,
        cross_field(&shell.input(), &FieldOptions { max_sweeps: 0, ..FieldOptions::default() }).unwrap().directions
    );
    // Two triangles apart, each its own piece.
    let points = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [5.0, 0.0, 0.0], [6.0, 0.0, 0.0], [5.0, 1.0, 0.0]];
    let input = FieldInput { points: &points, triangles: &[[0, 1, 2], [3, 4, 5]], curve_edges: &[], corners: &[], nodes: &[] };
    let f = cross_field(&input, &on_device()).unwrap();
    assert!(f.directions.iter().all(|d| d.iter().all(|c| c.is_finite())));
}

/// A soup of one face: the plate `[0, 2] × [0, 1]`.
struct Soup {
    positions: Vec<P>,
    triangles: Vec<[u32; 3]>,
    tri_face: Vec<u32>,
}

fn plate_soup() -> Soup {
    let (positions, triangles) = grid(2, 1, false, |i, j| [2.0 * i as f64 / 2.0, j as f64, 0.0]);
    let tri_face = vec![0; triangles.len()];
    Soup { positions, triangles, tri_face }
}

fn mesh(s: &Soup, size: f64, backend: FieldBackend) -> fieldcraft_mesh::Result<ShellMesh> {
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &[None],
        imprint_distance: 1e-6,
    };
    let options = ShellOptions { size, kind: ShellKind::QuadDominant, method: QuadMethod::Field, backend, ..ShellOptions::default() };
    shell_mesh(&input, &options)
}

/// `mesh.shell`'s field method on the GPU's fields: a plate big enough for its finest levels to go
/// to the device, the mesh made and checked on the CPU, the same on a second run, and its counts
/// and worst corners next to the CPU's.
#[test]
fn a_field_mesh_on_gpu_fields_is_next_to_the_cpu_one() {
    let s = plate_soup();
    // About 125 × 63 vertices: above the default threshold.
    let size = 0.016;
    let cpu = mesh(&s, size, FieldBackend::Cpu).unwrap();
    let Some(dev) = gpu("plate mesh", || mesh(&s, size, FieldBackend::Device)) else { return };
    assert_eq!(dev, mesh(&s, size, FieldBackend::Device).unwrap(), "the GPU's mesh changed between runs");
    let (a, b) = (cpu.report.lattice.clone().unwrap_or_default(), dev.report.lattice.clone().unwrap_or_default());
    assert!(b.device.is_some() && b.device_levels > 0, "{b:?}");
    println!(
        "plate: quads cpu {} gpu {}, triangles cpu {} gpu {}, corners cpu {:.2}°–{:.2}° gpu {:.2}°–{:.2}°, lattice points cpu {} gpu {}, fallback faces cpu {} gpu {}",
        cpu.quads.len(),
        dev.quads.len(),
        cpu.triangles.len(),
        dev.triangles.len(),
        cpu.report.min_angle,
        cpu.report.max_angle,
        dev.report.min_angle,
        dev.report.max_angle,
        a.lattice_points,
        b.lattice_points,
        a.fallback_faces,
        b.fallback_faces
    );
    let near = |x: usize, y: usize| (x as f64 - y as f64).abs() <= COUNT_SHARE * x.max(y).max(1) as f64;
    assert!(near(cpu.quads.len(), dev.quads.len()) && near(cpu.triangles.len() + 1, dev.triangles.len() + 1), "counts");
    assert!((cpu.report.min_angle - dev.report.min_angle).abs() <= CORNER_DEGREES, "smallest corner");
    assert!((cpu.report.max_angle - dev.report.max_angle).abs() <= CORNER_DEGREES, "largest corner");
    assert_eq!(a.fallback_faces, b.fallback_faces);

    // A mesh with every level below the threshold: the CPU sweeps them all, and the report names
    // no device.
    let small = mesh(&s, 0.1, FieldBackend::Device).unwrap();
    let l = small.report.lattice.clone().unwrap_or_default();
    assert_eq!((l.device, l.device_levels), (None, 0));
    assert_eq!(small, mesh(&s, 0.1, FieldBackend::Cpu).unwrap());
}

/// Time per sweep of the orientation field and of the position field, on CPU threads and on the
/// GPU, for about 10k, 100k and 1M vertices (a cylinder grid), and where the GPU starts to pay:
/// the same 100k field with the device taking levels from several sizes up. Per sweep is the
/// difference between runs of `FEW` and `MANY` sweeps per level (tolerance 0, so every level
/// runs them all), which leaves out the hierarchy, the uploads and opening the device, over the
/// sweeps of every level (about twice the finest's work). `FIELDCRAFT_BENCH_REPEATS` repeats each
/// run and keeps the fastest. Without a GPU (unless one is required) the CPU is still timed at
/// every size.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn throughput() {
    const FEW: usize = 5;
    const MANY: usize = 25;
    let repeats = std::env::var("FIELDCRAFT_BENCH_REPEATS").ok().and_then(|v| v.parse().ok()).unwrap_or(3usize).max(1);
    fieldcraft_mesh_gpu::register();
    let fastest = |run: &dyn Fn() -> fieldcraft_mesh::Result<()>| -> Option<f64> {
        let mut best = f64::INFINITY;
        for _ in 0..repeats {
            let t0 = Instant::now();
            match run() {
                Ok(()) => best = best.min(t0.elapsed().as_secs_f64()),
                Err(e) if !gpu_required() && e.to_string().contains("no GPU device") => {
                    println!("skipping the GPU: {e}");
                    return None;
                }
                Err(e) => panic!("{e}"),
            }
        }
        Some(best)
    };
    // Seconds per sweep (orientation, orientation and position) with `options`.
    let per_sweep = |shell: &Shell, options: &FieldOptions| -> Option<(f64, f64)> {
        let with = |sweeps: usize| FieldOptions { max_sweeps: sweeps, tolerance: 0.0, max_elements: 4_000_000, ..options.clone() };
        let cross = |k: usize| fastest(&|| cross_field(&shell.input(), &with(k)).map(|_| ()));
        let both = |k: usize| fastest(&|| fields(&shell.input(), &with(k), shell.size).map(|_| ()));
        let c = (cross(MANY)? - cross(FEW)?) / (MANY - FEW) as f64;
        let b = (both(MANY)? - both(FEW)?) / (MANY - FEW) as f64;
        Some((c, b - c))
    };
    let gpu_all = FieldOptions { backend: FieldBackend::Device, device_min_vertices: 0, ..FieldOptions::default() };
    println!("hardware threads: {}", std::thread::available_parallelism().map_or(1, |n| n.get()));
    println!("| vertices | backend | orientation sweep (ms) | position sweep (ms) |");
    let sizes = [(100usize, 100usize), (316, 316), (1000, 1000)];
    for (n, m) in sizes {
        let shell = Shell { size: 4.0 * 2.0 / m as f64, ..cylinder(n, m) };
        let vertices = shell.points.len();
        for (backend, options) in [("cpu", FieldOptions::default()), ("gpu", gpu_all.clone())] {
            let Some((o, p)) = per_sweep(&shell, &options) else { continue };
            println!("| {vertices} | {backend} | {:.3} | {:.3} |", 1e3 * o, 1e3 * p);
        }
    }
    let shell = Shell { size: 4.0 * 2.0 / 316.0, ..cylinder(316, 316) };
    println!("| device from (vertices) | orientation sweep (ms) | position sweep (ms) |");
    for from in [0usize, 1 << 10, 1 << 12, 1 << 14, 1 << 16] {
        let Some((o, p)) = per_sweep(&shell, &FieldOptions { device_min_vertices: from, ..gpu_all.clone() }) else { return };
        println!("| {from} | {:.3} | {:.3} |", 1e3 * o, 1e3 * p);
    }
}
