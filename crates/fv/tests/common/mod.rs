//! Meshes for the verification cases: structured boxes from the block mesher, optionally
//! periodic and with their interior points moved.
#![allow(dead_code)]

use fieldcraft_fv::Limits;
use fieldcraft_fv::mesh::{Mesh, Periodic};
use fieldcraft_fv::step::{Fluid, Solver};
use fieldcraft_mesh::block::{Block, block};
use fieldcraft_model::ElementKind;

/// Patches are the block faces: 0 z = 0, 1 z = max, 2 y = 0, 3 x = max, 4 y = max, 5 x = 0.
pub const Z0: u16 = 0;
pub const Z1: u16 = 1;
pub const Y0: u16 = 2;
pub const X1: u16 = 3;
pub const Y1: u16 = 4;
pub const X0: u16 = 5;

/// Which axes wrap around.
#[derive(Clone, Copy)]
pub struct Wrap {
    pub x: bool,
    pub y: bool,
    pub z: bool,
}

pub const ALL: Wrap = Wrap { x: true, y: true, z: true };

/// The box [0, size] meshed with `cells` divisions; `jitter` moves every point not on the box's
/// boundary by up to that fraction of a cell, from a fixed seed.
pub fn box_mesh(kind: ElementKind, size: [f64; 3], cells: [usize; 3], wrap: Wrap, jitter: f64) -> Mesh {
    let [sx, sy, sz] = size;
    let b = Block {
        kind,
        corners: [[0.0, 0.0, 0.0], [sx, 0.0, 0.0], [sx, sy, 0.0], [0.0, sy, 0.0], [0.0, 0.0, sz], [sx, 0.0, sz], [sx, sy, sz], [0.0, sy, sz]],
        divisions: cells,
        bias: [1.0; 3],
        curves: vec![],
    };
    let mut bm = block(&b).expect("block");
    if jitter > 0.0 {
        let h = [sx / cells[0] as f64, sy / cells[1] as f64, sz / cells[2] as f64];
        let mut s: u64 = 0x2545_f491_4f6c_dd1d;
        let mut next = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
        };
        let tol = 1e-9 * sx.min(sy).min(sz);
        for p in &mut bm.points {
            let inside = (0..3).all(|k| p[k] > tol && p[k] < size[k] - tol);
            for k in 0..3 {
                let r = next();
                if inside {
                    p[k] += jitter * h[k] * r;
                }
            }
        }
    }
    let mut periodic = Vec::new();
    if wrap.x {
        periodic.push(Periodic { a: X0, b: X1, shift: [sx, 0.0, 0.0] });
    }
    if wrap.y {
        periodic.push(Periodic { a: Y0, b: Y1, shift: [0.0, sy, 0.0] });
    }
    if wrap.z {
        periodic.push(Periodic { a: Z0, b: Z1, shift: [0.0, 0.0, sz] });
    }
    Mesh::from_block(&bm, kind, [0, 1, 2, 3, 4, 5], &periodic, &Limits::default()).expect("mesh")
}

/// Largest absolute value.
/// The largest |v|; NaN when any v is NaN (`f64::max` would drop it and hide a failed run).
pub fn max_abs(v: impl IntoIterator<Item = f64>) -> f64 {
    v.into_iter().fold(0.0, |a, x| if a.is_nan() || x.is_nan() { f64::NAN } else { a.max(x.abs()) })
}

/// Observed order from errors at spacings h and h/2.
pub fn order(coarse: f64, fine: f64) -> f64 {
    (coarse / fine).log2()
}

/// Unit reference density, no body force, and the lattice collision's bulk viscosity ν_b = 2ν/3.
pub fn fluid(sound_speed: f64, viscosity: f64) -> Fluid {
    Fluid { density: 1.0, sound_speed, viscosity, bulk_viscosity: 2.0 * viscosity / 3.0, body_force: [0.0; 3] }
}

/// The largest |ρ − 1| over each of `windows` consecutive windows of `steps` steps. Later windows are compared with
/// each other: the first holds the initial modes' transient, later ones only what the scheme keeps or grows.
pub fn window_peaks(s: &mut Solver, steps: usize, windows: usize) -> Vec<f64> {
    let amplitude = |s: &Solver| max_abs(s.state().density.iter().map(|r| r - 1.0));
    let mut peaks = vec![0.0f64; windows];
    for (w, peak) in peaks.iter_mut().enumerate() {
        for step in 0..steps {
            s.step().unwrap_or_else(|e| panic!("step {} failed: {e}", w * steps + step + 1));
            *peak = peak.max(amplitude(s));
        }
    }
    peaks
}

/// The Schäfer–Turek channel: the twelve-block O-grid mesh round the cylinder, one cell thick and periodic in z.
pub mod channel {
    use fieldcraft_fv::Limits;
    use fieldcraft_fv::mesh::{Mesh, Periodic};
    use fieldcraft_mesh::block::{Block, Curve, block};
    use fieldcraft_model::ElementKind;
    use libm::sqrt;

    pub const H: f64 = 0.41;
    pub const LENGTH: f64 = 2.2;
    pub const DIAMETER: f64 = 0.1;
    pub const RADIUS: f64 = 0.5 * DIAMETER;
    /// Centre of the cylinder (x, y); also the centre of the arcs.
    pub const C: f64 = 0.2;
    /// r / √2: the circle's points on the diagonals about the centre.
    pub const S: f64 = RADIUS * std::f64::consts::FRAC_1_SQRT_2;

    pub const Z_MIN: u16 = 0;
    pub const Z_MAX: u16 = 1;
    pub const CYL: u16 = 2;
    pub const WALL: u16 = 3;
    pub const INLET: u16 = 4;
    pub const OUTLET: u16 = 5;
    /// Tag of the faces shared between blocks; never read.
    pub const SHARED: u16 = 9;

    /// Corners 1–4 at z = 0 and 5–8 at z = `lz` from the four (x, y) corners.
    pub fn layered(xy: [[f64; 2]; 4], lz: f64) -> [[f64; 3]; 8] {
        std::array::from_fn(|i| {
            let [x, y] = xy[i % 4];
            [x, y, if i < 4 { 0.0 } else { lz }]
        })
    }

    /// The twelve blocks (four around the cylinder, eight in the square and the channel) and their
    /// patch tags, with the cell thickness `lz = 0.2 / n_c`.
    pub fn blocks(n_c: usize, n_r: usize) -> (Vec<Block>, Vec<[u16; 6]>, f64) {
        let lz = 0.2 / n_c as f64;
        // Circle points sw, se, ne, nw and square corners sw, se, ne, nw.
        let circle = [[C - S, C - S], [C + S, C - S], [C + S, C + S], [C - S, C + S]];
        let square = [[0.1, 0.1], [0.3, 0.1], [0.3, 0.3], [0.1, 0.3]];
        let mut out = Vec::new();
        let mut patch_of = Vec::new();
        for a in 0..4 {
            let b = (a + 1) % 4;
            out.push(Block {
                kind: ElementKind::Hex8,
                corners: layered([circle[a], square[a], square[b], circle[b]], lz),
                divisions: [n_r, n_c, 1],
                bias: [2.0, 1.0, 1.0],
                curves: vec![([0, 3], Curve::Arc { center: [C, C, 0.0] }), ([4, 7], Curve::Arc { center: [C, C, lz] })],
            });
            patch_of.push([Z_MIN, Z_MAX, SHARED, SHARED, SHARED, CYL]);
        }
        let xs = [0.0, 0.1, 0.3, LENGTH];
        let ys = [0.0, 0.1, 0.3, H];
        let nx = [n_c / 2, n_c, 4 * n_c];
        let ny = [n_c / 2, n_c, (0.55 * n_c as f64).round() as usize];
        for ix in 0..3 {
            for iy in 0..3 {
                if ix == 1 && iy == 1 {
                    continue;
                }
                let (x0, x1, y0, y1) = (xs[ix], xs[ix + 1], ys[iy], ys[iy + 1]);
                let corners = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
                out.push(Block {
                    kind: ElementKind::Hex8,
                    corners: layered(corners, lz),
                    divisions: [nx[ix], ny[iy], 1],
                    bias: [if ix == 2 { 8.0 } else { 1.0 }, 1.0, 1.0],
                    curves: Vec::new(),
                });
                patch_of.push([
                    Z_MIN,
                    Z_MAX,
                    if iy == 0 { WALL } else { SHARED },
                    if ix == 2 { OUTLET } else { SHARED },
                    if iy == 2 { WALL } else { SHARED },
                    if ix == 0 { INLET } else { SHARED },
                ]);
            }
        }
        (out, patch_of, lz)
    }

    /// The mesh of `blocks(n_c, n_r)`, with the cell thickness.
    pub fn build_mesh(n_c: usize, n_r: usize) -> (Mesh, f64) {
        let (blocks, patch_of, lz) = blocks(n_c, n_r);
        let meshes: Vec<_> = blocks.iter().map(|b| block(b).expect("block")).collect();
        let periodic = [Periodic { a: Z_MIN, b: Z_MAX, shift: [0.0, 0.0, lz] }];
        let mesh = Mesh::from_blocks(&meshes, ElementKind::Hex8, &patch_of, &periodic, &Limits::default()).expect("mesh");
        (mesh, lz)
    }

    /// The smallest cell's volume over its largest face area, the length the time step is set by.
    pub fn min_cell_size(mesh: &Mesh) -> f64 {
        (0..mesh.cells())
            .map(|c| {
                let largest = mesh.faces_of(c).iter().map(|&f| norm(mesh.faces()[f as usize].area)).fold(0.0, f64::max);
                mesh.volumes()[c] / largest
            })
            .fold(f64::INFINITY, f64::min)
    }

    pub fn norm(a: [f64; 3]) -> f64 {
        sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])
    }
}
