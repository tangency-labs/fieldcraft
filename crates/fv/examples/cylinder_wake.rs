//! Flow past a circular cylinder: pictures of the wake's vorticity, the fields as VTK, and the
//! force history with its mean drag, Strouhal number and recirculation length. A showcase of the
//! finite-volume solver, not a verification gate.
//!
//! Cases (`case=`):
//! - `open` (default): an unbounded cylinder, D = 1 and U = 1, in x ∈ [−20, 40] D and y ∈ [−20, 20] D
//!   (blockage D/40). Uniform inflow on the upstream and lateral sides, a pressure outflow downstream.
//!   An O-grid of four blocks round the cylinder inside a square, and fourteen blocks out to the far field.
//! - `channel`: Schäfer & Turek's 2D-2 channel (Re 100 on the mean inflow), the confined case of
//!   `tests/cylinder.rs`.
//!
//! The mesh is one cell thick and periodic in z, so the flow is two-dimensional.
//!
//! ```text
//! cargo run --release -p fieldcraft-fv --example cylinder_wake -- re=100 out=DIR [key=value ...]
//! ```
//! Keys: `case`, `re`, `out`, `nc` (cells per quarter circle), `wall` (first cell off the wall, in D),
//! `end` (D/U), `mach`, `stats_from` and `stats_to` (D/U), `frames_from` and `frames_every` (D/U; no frames without
//! `frames_from`), `window` (x0,x1,y0,y1 in D about the cylinder's centre), `wmax` (colour limit of
//! ωD/U). `forces=PATH` prints the shedding statistics of a written force history over [`stats_from`,
//! `stats_to`] without a run. Threads: `FIELDCRAFT_THREADS`.

use fieldcraft_fv::Limits;
use fieldcraft_fv::boundary::{Boundaries, Condition};
use fieldcraft_fv::gradient::LeastSquares;
use fieldcraft_fv::mesh::{Mesh, Periodic};
use fieldcraft_fv::step::{Fluid, Solver};
use fieldcraft_mesh::block::{Block, BlockMesh, Curve, block};
use fieldcraft_model::ElementKind;
use fieldcraft_render::caption::{self, Bar, Colors, Legend};
use fieldcraft_render::{Rgb, font};
use std::collections::BTreeMap;
use std::error::Error;
use std::f64::consts::PI;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

type Res<T> = Result<T, Box<dyn Error>>;

const Z_MIN: u16 = 0;
const Z_MAX: u16 = 1;
const CYL: u16 = 2;
/// The channel's walls, or the open case's lateral far field.
const SIDE: u16 = 3;
const INLET: u16 = 4;
const OUTLET: u16 = 5;
/// Tag of the faces shared between blocks; never read.
const SHARED: u16 = 9;

// The open domain, in D about the cylinder's centre.
const UPSTREAM: f64 = 20.0;
const DOWNSTREAM: f64 = 40.0;
const LATERAL: f64 = 20.0;
/// Half-width of the square the O-grid ends on.
const SQUARE: f64 = 1.5;
/// Half-width of the band behind the cylinder meshed as finely as the square's edge grows.
const BAND: f64 = 5.0;
/// End of the fine wake region downstream; past it the cells grow at the far-field rate.
const FINE_WAKE: f64 = 15.0;
/// Growth of neighbouring cells along x in the fine wake: a 1 % ratio keeps the street's cells near the
/// square's edge size over the pictured region.
const WAKE_GROWTH: f64 = 1.01;
/// Growth across the band beside the wake.
const BAND_GROWTH: f64 = 1.03;
/// Growth toward the far field, where the flow is nearly uniform.
const FAR_GROWTH: f64 = 1.1;

/// The inflow rises as ½(1 − cos(π t/T)) over T = this many periods of the domain's longest acoustic mode, the
/// quarter wave 4L/c_s between the inflow (velocity held) and the outflow (pressure held), which nothing damps.
/// The ramp leaves that mode an amplitude 1/(4n² − 1) of the change at n periods: 0.3 % of U at nine.
const RAMP_ACOUSTIC_PERIODS: f64 = 9.0;
/// Default Mach number of the open case: U/c_s = 0.01 puts the quarter-wave period at 2.4 D/U, so the ramp
/// lasts 22 D/U, and the compressibility error (order Ma²) is 1e-4.
const MACH: f64 = 0.01;
/// A transverse gust of this fraction of U, a half sine over the ramp, on the inflow and lateral sides: the
/// stream tilts by at most 3°, which breaks the mirror symmetry so the shedding does not wait for round-off.
const GUST: f64 = 0.05;
/// The largest speed in the flow, 2U: the potential flow's on the cylinder's shoulders.
const U_MAX: f64 = 2.0;
/// Convective number of the time step on the smallest cell, inside the pair's stability region (a ≤ ½,
/// `fieldcraft_fv::step::VISCOUS_NUMBER_LIMIT`).
const CONVECTIVE_NUMBER: f64 = 0.5;
/// Force samples per D/U.
const SAMPLES_PER_TIME: f64 = 50.0;

/// Schäfer & Turek's channel (2D-2): length, height, diameter, centre, mean and peak inflow, viscosity.
const ST_LENGTH: f64 = 2.2;
const ST_H: f64 = 0.41;
const ST_D: f64 = 0.1;
const ST_C: f64 = 0.2;
const ST_UM: f64 = 1.5;
const ST_NU: f64 = 1e-3;
/// As in `tests/cylinder.rs`: ramp time, sound speed and convective number on the peak inflow.
const ST_RAMP: f64 = 2.0;
const ST_CS: f64 = 100.0;
const ST_CONVECTIVE_NUMBER: f64 = 0.25;

/// ColorBrewer's RdBu diverging scheme (Cynthia Brewer, Apache-2.0), blue for negative (clockwise) vorticity.
const DIVERGING: [[u8; 3]; 11] = [
    [5, 48, 97],
    [33, 102, 172],
    [67, 147, 195],
    [146, 197, 222],
    [209, 229, 240],
    [247, 247, 247],
    [253, 219, 199],
    [244, 165, 130],
    [214, 96, 77],
    [178, 24, 43],
    [103, 0, 31],
];
/// Bands the legend shows.
const LEGEND_BANDS: usize = 21;
const SOLID: Rgb = Rgb(150, 150, 150);
const INK: Rgb = Rgb(30, 30, 30);
/// Output width of the plotting area in pixels.
const PLOT_WIDTH: usize = 1600;

/// Key=value arguments.
struct Args(BTreeMap<String, String>);

impl Args {
    fn parse() -> Res<Args> {
        let mut map = BTreeMap::new();
        for a in std::env::args().skip(1) {
            let (k, v) = a.split_once('=').ok_or_else(|| format!("argument {a} is not key=value"))?;
            map.insert(k.to_string(), v.to_string());
        }
        Ok(Args(map))
    }

    fn text(&self, key: &str) -> Option<&str> {
        self.0.get(key).map(String::as_str)
    }

    fn num(&self, key: &str, default: f64) -> Res<f64> {
        match self.0.get(key) {
            None => Ok(default),
            Some(v) => {
                let x: f64 = v.parse().map_err(|_| format!("{key}={v} is not a number"))?;
                if x.is_finite() { Ok(x) } else { Err(format!("{key}={v} is not finite").into()) }
            }
        }
    }
}

/// The geometry and flow scales of a case: the cylinder's diameter and centre, the reference speed.
struct Case {
    name: String,
    blocks: Vec<BlockMesh>,
    patch_of: Vec<[u16; 6]>,
    lz: f64,
    diameter: f64,
    centre: [f64; 2],
    u_ref: f64,
    viscosity: f64,
    sound_speed: f64,
    /// The image window in D about the centre.
    window: [f64; 4],
}

/// Corners 1–4 at z = 0 and 5–8 at z = `lz` from the four (x, y) corners.
fn layered(xy: [[f64; 2]; 4], lz: f64) -> [[f64; 3]; 8] {
    std::array::from_fn(|i| {
        let [x, y] = xy[i % 4];
        [x, y, if i < 4 { 0.0 } else { lz }]
    })
}

/// The ratio q of n cells, the first `first` long, that fill `length`: first·(qⁿ − 1)/(q − 1) = length, by bisection.
fn ratio(length: f64, first: f64, n: usize) -> f64 {
    let fill = |q: f64| if (q - 1.0).abs() < 1e-12 { first * n as f64 } else { first * (q.powi(n as i32) - 1.0) / (q - 1.0) };
    let (mut lo, mut hi) = (1e-3, 10.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if fill(mid) < length { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}

/// Cells and the block bias (last over first) of a graded edge of `length` starting at `first` and growing by
/// at most `growth`; `reversed` puts the fine end at the edge's far corner.
fn graded(length: f64, first: f64, growth: f64, reversed: bool) -> (usize, f64) {
    let n = ((1.0 + length * (growth - 1.0) / first).ln() / growth.ln()).ceil().max(1.0) as usize;
    let q = ratio(length, first, n);
    let bias = q.powi(n as i32 - 1);
    (n, if reversed { 1.0 / bias } else { bias })
}

/// The O-grid blocks round a cylinder of radius `r` at `c` inside the square of half-width `s`, with `n_c` cells per
/// quarter and `n_r` radial cells graded by `bias`.
fn o_grid(c: [f64; 2], r: f64, s: f64, n_c: usize, n_r: usize, bias: f64, lz: f64) -> Vec<Block> {
    let d = r * std::f64::consts::FRAC_1_SQRT_2;
    let circle = [[c[0] - d, c[1] - d], [c[0] + d, c[1] - d], [c[0] + d, c[1] + d], [c[0] - d, c[1] + d]];
    let square = [[c[0] - s, c[1] - s], [c[0] + s, c[1] - s], [c[0] + s, c[1] + s], [c[0] - s, c[1] + s]];
    (0..4)
        .map(|a| {
            let b = (a + 1) % 4;
            Block {
                kind: ElementKind::Hex8,
                corners: layered([circle[a], square[a], square[b], circle[b]], lz),
                divisions: [n_r, n_c, 1],
                bias: [bias, 1.0, 1.0],
                curves: vec![([0, 3], Curve::Arc { center: [c[0], c[1], 0.0] }), ([4, 7], Curve::Arc { center: [c[0], c[1], lz] })],
            }
        })
        .collect()
}

/// A Cartesian grid of blocks on the lines `xs` × `ys` (with divisions and biases per column and row), skipping the
/// cell `skip`; patch tags from the outer sides (`[y0, x1, y1, x0]`).
fn cartesian(
    xs: &[f64],
    ys: &[f64],
    cols: &[(usize, f64)],
    rows: &[(usize, f64)],
    skip: (usize, usize),
    sides: [u16; 4],
    lz: f64,
) -> (Vec<Block>, Vec<[u16; 6]>) {
    let (mut blocks, mut tags) = (Vec::new(), Vec::new());
    let (nx, ny) = (cols.len(), rows.len());
    for ix in 0..nx {
        for iy in 0..ny {
            if (ix, iy) == skip {
                continue;
            }
            let (x0, x1, y0, y1) = (xs[ix], xs[ix + 1], ys[iy], ys[iy + 1]);
            blocks.push(Block {
                kind: ElementKind::Hex8,
                corners: layered([[x0, y0], [x1, y0], [x1, y1], [x0, y1]], lz),
                divisions: [cols[ix].0, rows[iy].0, 1],
                bias: [cols[ix].1, rows[iy].1, 1.0],
                curves: Vec::new(),
            });
            tags.push([
                Z_MIN,
                Z_MAX,
                if iy == 0 { sides[0] } else { SHARED },
                if ix == nx - 1 { sides[1] } else { SHARED },
                if iy == ny - 1 { sides[2] } else { SHARED },
                if ix == 0 { sides[3] } else { SHARED },
            ]);
        }
    }
    (blocks, tags)
}

/// The radial cells of an O-grid from `wall` at the cylinder to the square's edge spacing `edge` over `length`.
fn radial(length: f64, wall: f64, edge: f64) -> (usize, f64) {
    // The geometric series whose first cell is `wall` and last is `edge`: q^(n−1) = edge/wall and
    // wall (qⁿ − 1)/(q − 1) = length give n from the ratio of the two.
    let span = edge / wall;
    let q = (length - wall) / (length - edge);
    let n = if span > 1.0 && q > 1.0 { (span.ln() / q.ln()).round() as usize + 1 } else { (length / wall).round() as usize };
    let n = n.max(2);
    (n, ratio(length, wall, n).powi(n as i32 - 1))
}

fn open_case(re: f64, n_c: usize, wall: f64, mach: f64) -> Res<Case> {
    let edge = 2.0 * SQUARE / n_c as f64;
    let lz = edge;
    let (n_r, bias_r) = radial(SQUARE - 0.5, wall, edge);
    let mut blocks = o_grid([0.0, 0.0], 0.5, SQUARE, n_c, n_r, bias_r, lz);
    let mut patch_of = vec![[Z_MIN, Z_MAX, SHARED, SHARED, SHARED, CYL]; 4];
    // Columns: upstream, the square, the fine wake, the far wake.
    let up = graded(UPSTREAM - SQUARE, edge, FAR_GROWTH, true);
    let fine = graded(FINE_WAKE - SQUARE, edge, WAKE_GROWTH, false);
    let last_fine = edge * ratio(FINE_WAKE - SQUARE, edge, fine.0).powi(fine.0 as i32 - 1);
    let far = graded(DOWNSTREAM - FINE_WAKE, last_fine, FAR_GROWTH, false);
    // Rows: far below, the band below, the square, the band above, far above.
    let band_up = graded(BAND - SQUARE, edge, BAND_GROWTH, false);
    let last_band = edge * ratio(BAND - SQUARE, edge, band_up.0).powi(band_up.0 as i32 - 1);
    let far_up = graded(LATERAL - BAND, last_band, FAR_GROWTH, false);
    let band_down = (band_up.0, 1.0 / band_up.1);
    let far_down = (far_up.0, 1.0 / far_up.1);
    let xs = [-UPSTREAM, -SQUARE, SQUARE, FINE_WAKE, DOWNSTREAM];
    let ys = [-LATERAL, -BAND, -SQUARE, SQUARE, BAND, LATERAL];
    let cols = [up, (n_c, 1.0), fine, far];
    let rows = [far_down, band_down, (n_c, 1.0), band_up, far_up];
    let (outer, tags) = cartesian(&xs, &ys, &cols, &rows, (1, 2), [SIDE, OUTLET, SIDE, INLET], lz);
    blocks.extend(outer);
    patch_of.extend(tags);
    let meshes = blocks.iter().map(block).collect::<Result<Vec<_>, _>>()?;
    Ok(Case {
        name: format!("open, Re {re}"),
        blocks: meshes,
        patch_of,
        lz,
        diameter: 1.0,
        centre: [0.0, 0.0],
        u_ref: 1.0,
        viscosity: 1.0 / re,
        sound_speed: 1.0 / mach,
        window: [-2.0, FINE_WAKE, -4.0, 4.0],
    })
}

/// The blocks of `tests/cylinder.rs`: four round the cylinder, eight in the square and the channel.
fn channel_case(n_c: usize, n_r: usize) -> Res<Case> {
    let lz = 0.2 / n_c as f64;
    let mut blocks = o_grid([ST_C, ST_C], 0.5 * ST_D, 0.1, n_c, n_r, 2.0, lz);
    let mut patch_of = vec![[Z_MIN, Z_MAX, SHARED, SHARED, SHARED, CYL]; 4];
    let xs = [0.0, 0.1, 0.3, ST_LENGTH];
    let ys = [0.0, 0.1, 0.3, ST_H];
    let cols = [(n_c / 2, 1.0), (n_c, 1.0), (4 * n_c, 8.0)];
    let rows = [(n_c / 2, 1.0), (n_c, 1.0), ((0.55 * n_c as f64).round() as usize, 1.0)];
    let (outer, tags) = cartesian(&xs, &ys, &cols, &rows, (1, 1), [SIDE, OUTLET, SIDE, INLET], lz);
    blocks.extend(outer);
    patch_of.extend(tags);
    let meshes = blocks.iter().map(block).collect::<Result<Vec<_>, _>>()?;
    let mean = 2.0 * ST_UM / 3.0;
    Ok(Case {
        name: "Schafer-Turek 2D-2 channel, Re 100".into(),
        blocks: meshes,
        patch_of,
        lz,
        diameter: ST_D,
        centre: [ST_C, ST_C],
        u_ref: mean,
        viscosity: ST_NU,
        sound_speed: ST_CS,
        window: [-2.0, (ST_LENGTH - ST_C) / ST_D, -ST_C / ST_D, (ST_H - ST_C) / ST_D],
    })
}

fn ramp(t: f64, period: f64) -> f64 {
    if t >= period { 1.0 } else { 0.5 * (1.0 - (PI * t / period).cos()) }
}

/// The open case's far-field velocity: U ramped in, with the transverse gust during the ramp.
fn free_stream(t: f64, period: f64) -> [f64; 3] {
    let gust = if t < period { GUST * (PI * t / period).sin() } else { 0.0 };
    [ramp(t, period), gust, 0.0]
}

/// The smallest cell's volume over its largest face area.
fn min_cell_size(mesh: &Mesh) -> f64 {
    (0..mesh.cells())
        .map(|c| {
            let largest = mesh.faces_of(c).iter().map(|&f| norm(mesh.faces()[f as usize].area)).fold(0.0, f64::max);
            mesh.volumes()[c] / largest
        })
        .fold(f64::INFINITY, f64::min)
}

fn norm(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

/// Cell fields for output: velocity, gauge pressure, vorticity ω_z and its gradient (for the pictures).
struct Fields {
    u: Vec<[f64; 3]>,
    p: Vec<f64>,
    w: Vec<f64>,
    grad_w: Vec<[f64; 3]>,
}

fn fields(solver: &Solver, mesh: &Mesh, bounds: &Boundaries, fluid: &Fluid) -> Res<Fields> {
    let state = solver.state();
    let u: Vec<[f64; 3]> = (0..mesh.cells()).map(|c| state.velocity(c)).collect();
    let p: Vec<f64> = state.density.iter().map(|&r| fluid.pressure(r)).collect();
    let t = state.time;
    let velocity_lsq = LeastSquares::new(mesh, &bounds.velocity_given())?;
    let wall = |f: usize| {
        let face = &mesh.faces()[f];
        bounds.at_face(mesh, f).and_then(|c| c.velocity(face.centre, t)).unwrap_or([f64::NAN; 3])
    };
    let grad_u = velocity_lsq.gradient(mesh, &u, &wall)?;
    // ω_z = ∂v/∂x − ∂u/∂y.
    let w: Vec<f64> = grad_u.iter().map(|g| g[1][0] - g[0][1]).collect();
    let plain = LeastSquares::new(mesh, &vec![false; mesh.patches()])?;
    let wv: Vec<[f64; 1]> = w.iter().map(|&x| [x]).collect();
    let grad_w = plain.gradient(mesh, &wv, &|_| [f64::NAN])?.into_iter().map(|g| g[0]).collect();
    Ok(Fields { u, p, w, grad_w })
}

/// The bottom quad (z = 0) of each cell, in cell order (the blocks' elements in turn, as `Mesh::from_blocks`).
fn quads(case: &Case) -> Vec<[[f64; 2]; 4]> {
    case.blocks
        .iter()
        .flat_map(|b| b.elements.iter().map(move |e| std::array::from_fn(|k| b.points.get(e[k] as usize).map_or([f64::NAN; 2], |p| [p[0], p[1]]))))
        .collect()
}

/// Whether `p` lies in the triangle (a, b, c), its edges included with a small tolerance so neighbouring
/// triangles leave no gap.
fn inside(p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> bool {
    let cross = |o: [f64; 2], s: [f64; 2], t: [f64; 2]| (s[0] - o[0]) * (t[1] - o[1]) - (s[1] - o[1]) * (t[0] - o[0]);
    let area = cross(a, b, c);
    if area == 0.0 {
        return false;
    }
    let tol = -1e-9 * area.abs();
    let (w0, w1, w2) = (cross(b, c, p) * area.signum(), cross(c, a, p) * area.signum(), cross(a, b, p) * area.signum());
    w0 >= tol && w1 >= tol && w2 >= tol
}

/// The cell containing `p`, by a scan of the quads.
fn locate(quads: &[[[f64; 2]; 4]], p: [f64; 2]) -> Option<usize> {
    quads.iter().position(|q| inside(p, q[0], q[1], q[2]) || inside(p, q[0], q[2], q[3]))
}

/// Linear reconstruction of a cell value at `p`.
fn at(value: f64, grad: [f64; 3], centre: [f64; 3], p: [f64; 2]) -> f64 {
    value + grad[0] * (p[0] - centre[0]) + grad[1] * (p[1] - centre[1])
}

fn colour(s: f64) -> Rgb {
    // s in [−1, 1] → the scheme's eleven stops, linear between them.
    let x = (s.clamp(-1.0, 1.0) + 1.0) * 0.5 * (DIVERGING.len() - 1) as f64;
    let i = (x.floor() as usize).min(DIVERGING.len() - 2);
    let f = x - i as f64;
    let mix = |k: usize| (DIVERGING[i][k] as f64 * (1.0 - f) + DIVERGING[i + 1][k] as f64 * f).round() as u8;
    Rgb(mix(0), mix(1), mix(2))
}

/// RGBA pixels drawn into.
struct Image {
    w: usize,
    h: usize,
    rgba: Vec<u8>,
}

impl Image {
    fn new(w: usize, h: usize, fill: Rgb) -> Image {
        let mut rgba = Vec::with_capacity(w * h * 4);
        for _ in 0..w * h {
            rgba.extend_from_slice(&[fill.0, fill.1, fill.2, 255]);
        }
        Image { w, h, rgba }
    }

    fn put(&mut self, x: usize, y: usize, c: Rgb) {
        if x < self.w && y < self.h {
            let i = (y * self.w + x) * 4;
            self.rgba[i..i + 4].copy_from_slice(&[c.0, c.1, c.2, 255]);
        }
    }

    fn rect(&mut self, x: usize, y: usize, w: usize, h: usize, c: Rgb) {
        for yy in y..y + h {
            for xx in x..x + w {
                self.put(xx, yy, c);
            }
        }
    }

    fn text_width(text: &str, px: usize) -> usize {
        text.chars().count() * font::ADVANCE * px
    }

    /// `text` with its top left at (x, y), font pixels `px` wide.
    fn text(&mut self, x: usize, y: usize, px: usize, text: &str, c: Rgb) {
        for (i, ch) in text.chars().enumerate() {
            for (fy, row) in font::cased(ch).iter().enumerate() {
                for fx in (0..font::W).filter(|fx| row & (0x10 >> fx) != 0) {
                    self.rect(x + (i * font::ADVANCE + fx) * px, y + fy * px, px, px, c);
                }
            }
        }
    }
}

/// Tick spacing for an axis `span` long: 1, 2 or 5 times a power of ten, about eight ticks.
fn tick_step(span: f64) -> f64 {
    let raw = span / 8.0;
    let p = 10f64.powf(raw.log10().floor());
    [1.0, 2.0, 5.0, 10.0].into_iter().map(|m| m * p).find(|s| *s >= raw).unwrap_or(10.0 * p)
}

/// A tick's value as text: rounded to a thousandth, without a negative zero.
fn tick_label(t: f64) -> String {
    format!("{}", (t * 1000.0).round() / 1000.0 + 0.0)
}

/// The vorticity picture of the window, with axes in D and a caption bar with the legend, as PNG bytes.
fn picture(case: &Case, mesh: &Mesh, quads: &[[[f64; 2]; 4]], f: &Fields, wmax: f64, caption_text: &str, detail: &str) -> Res<Vec<u8>> {
    let [x0, x1, y0, y1] = case.window;
    let (pw, ph) = (PLOT_WIDTH, (PLOT_WIDTH as f64 * (y1 - y0) / (x1 - x0)).round() as usize);
    let px = 2;
    let (left, right, top, bottom) = (8 * font::ADVANCE * px, 4 * font::ADVANCE * px, 2 * font::H * px, 4 * font::H * px);
    let (w, h) = (left + pw + right, top + ph + bottom);
    let mut img = Image::new(w, h, Rgb(255, 255, 255));
    img.rect(left, top, pw, ph, SOLID);
    let (d, [cx, cy]) = (case.diameter, case.centre);
    // Pixel centre → coordinates in D, and back.
    let to_d = |i: usize, j: usize| [x0 + (i as f64 + 0.5) / pw as f64 * (x1 - x0), y1 - (j as f64 + 0.5) / ph as f64 * (y1 - y0)];
    let scale = (case.u_ref / d) * wmax;
    for (c, q) in quads.iter().enumerate() {
        let qd: [[f64; 2]; 4] = std::array::from_fn(|k| [(q[k][0] - cx) / d, (q[k][1] - cy) / d]);
        let (lo_x, hi_x) = qd.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| (a.min(p[0]), b.max(p[0])));
        let (lo_y, hi_y) = qd.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| (a.min(p[1]), b.max(p[1])));
        if hi_x < x0 || lo_x > x1 || hi_y < y0 || lo_y > y1 {
            continue;
        }
        let i0 = (((lo_x - x0) / (x1 - x0) * pw as f64).floor().max(0.0)) as usize;
        let i1 = (((hi_x - x0) / (x1 - x0) * pw as f64).ceil() as usize).min(pw);
        let j0 = (((y1 - hi_y) / (y1 - y0) * ph as f64).floor().max(0.0)) as usize;
        let j1 = (((y1 - lo_y) / (y1 - y0) * ph as f64).ceil() as usize).min(ph);
        let centre = mesh.centres()[c];
        for j in j0..j1 {
            for i in i0..i1 {
                let p = to_d(i, j);
                if inside(p, qd[0], qd[1], qd[2]) || inside(p, qd[0], qd[2], qd[3]) {
                    let phys = [cx + p[0] * d, cy + p[1] * d];
                    let v = at(f.w[c], f.grad_w[c], centre, phys);
                    img.put(left + i, top + j, colour(v / scale));
                }
            }
        }
    }
    // Frame, ticks and labels in D.
    img.rect(left - 2, top - 2, pw + 4, 2, INK);
    img.rect(left - 2, top + ph, pw + 4, 2, INK);
    img.rect(left - 2, top, 2, ph, INK);
    img.rect(left + pw, top, 2, ph, INK);
    let tick_len = 3 * px;
    let step = tick_step((x1 - x0).max(y1 - y0));
    let mut t = (x0 / step).ceil() * step;
    while t <= x1 + 1e-9 {
        let i = left + ((t - x0) / (x1 - x0) * pw as f64).round() as usize;
        img.rect(i.saturating_sub(1), top + ph + 2, 2, tick_len, INK);
        let label = tick_label(t);
        img.text(i.saturating_sub(Image::text_width(&label, px) / 2), top + ph + 2 + tick_len + px * 2, px, &label, INK);
        t += step;
    }
    let mut t = (y0 / step).ceil() * step;
    while t <= y1 + 1e-9 {
        let j = top + ((y1 - t) / (y1 - y0) * ph as f64).round() as usize;
        img.rect(left - 2 - tick_len, j.saturating_sub(1), tick_len, 2, INK);
        let label = tick_label(t);
        let tw = Image::text_width(&label, px);
        img.text(left.saturating_sub(2 + tick_len + px * 2 + tw), j.saturating_sub(font::H * px / 2), px, &label, INK);
        t += step;
    }
    let axis = "x/D";
    img.text(left + pw - Image::text_width(axis, px), top + ph + 2 + tick_len + px * 4 + font::H * px, px, axis, INK);
    img.text(px * 2, top, px, "y/D", INK);
    let bands = (0..LEGEND_BANDS).map(|k| colour(-1.0 + 2.0 * (k as f64 + 0.5) / LEGEND_BANDS as f64)).collect();
    let bar = Bar {
        caption: Some(caption_text.to_string()),
        legend: Some(Legend { low: format!("wD/U -{wmax}"), high: format!("{wmax}"), bands }),
        detail: Some(detail.to_string()),
    };
    let colors = Colors { background: Rgb(245, 245, 245), text: INK, dim: Rgb(80, 80, 80) };
    let (rgba, total_h) = caption::under(img.rgba, w, h, &bar, &colors);
    fieldcraft_render::png(w, total_h, &rgba).ok_or_else(|| "PNG encoding failed".into())
}

/// The fields as a legacy VTK unstructured grid of hexahedra (each block's points as they are).
fn vtk(case: &Case, f: &Fields, time: f64) -> String {
    let mut s = String::new();
    let points: usize = case.blocks.iter().map(|b| b.points.len()).sum();
    let cells: usize = case.blocks.iter().map(|b| b.elements.len()).sum();
    let _ = writeln!(
        s,
        "# vtk DataFile Version 3.0\nFieldCraft finite-volume cylinder wake, {}, t = {time}\nASCII\nDATASET UNSTRUCTURED_GRID",
        case.name
    );
    let _ = writeln!(s, "POINTS {points} double");
    for b in &case.blocks {
        for p in &b.points {
            let _ = writeln!(s, "{} {} {}", p[0], p[1], p[2]);
        }
    }
    let _ = writeln!(s, "CELLS {cells} {}", cells * 9);
    let mut base = 0;
    for b in &case.blocks {
        for e in &b.elements {
            let _ = write!(s, "8");
            for &n in e {
                let _ = write!(s, " {}", base + n as usize);
            }
            s.push('\n');
        }
        base += b.points.len();
    }
    let _ = writeln!(s, "CELL_TYPES {cells}");
    for _ in 0..cells {
        s.push_str("12\n");
    }
    let _ = writeln!(s, "CELL_DATA {cells}\nSCALARS pressure double 1\nLOOKUP_TABLE default");
    for p in &f.p {
        let _ = writeln!(s, "{p}");
    }
    let _ = writeln!(s, "SCALARS vorticity double 1\nLOOKUP_TABLE default");
    for w in &f.w {
        let _ = writeln!(s, "{w}");
    }
    let _ = writeln!(s, "VECTORS velocity double");
    for u in &f.u {
        let _ = writeln!(s, "{} {} {}", u[0], u[1], u[2]);
    }
    s
}

/// Frequencies scanned per Fourier resolution 1/T of a force window T long.
const FREQUENCY_STEPS_PER_RESOLUTION: f64 = 20.0;
/// Highest Strouhal number scanned: a bluff body sheds well below fD/U = 1.
const MAX_STROUHAL: f64 = 1.0;

/// The shedding seen in a force window: the lift's strongest frequency (its Fourier peak, which grid-scale noise in
/// the lift does not move as it moves zero crossings), the amplitude of that component, and the mean drag over the
/// whole periods at the window's end.
struct Shedding {
    strouhal: f64,
    lift_amplitude: f64,
    mean_drag: f64,
    periods: usize,
    from: f64,
    to: f64,
}

fn shedding(window: &[[f64; 3]]) -> Option<Shedding> {
    let (first, last) = (window.first()?[0], window.last()?[0]);
    let span = last - first;
    if !(span > 0.0) || window.len() < 4 {
        return None;
    }
    let n = window.len() as f64;
    let mean_lift = window.iter().map(|s| s[2]).sum::<f64>() / n;
    let component = |f: f64| {
        let (mut re, mut im) = (0.0, 0.0);
        for s in window {
            let phase = 2.0 * PI * f * s[0];
            re += (s[2] - mean_lift) * phase.cos();
            im += (s[2] - mean_lift) * phase.sin();
        }
        2.0 * re.hypot(im) / n
    };
    let step = 1.0 / (span * FREQUENCY_STEPS_PER_RESOLUTION);
    let count = (MAX_STROUHAL / step).floor() as usize;
    // From the second resolution up: below it the window holds less than one period.
    let (amplitude, strouhal) = (FREQUENCY_STEPS_PER_RESOLUTION as usize..=count)
        .map(|k| k as f64 * step)
        .map(|f| (component(f), f))
        .fold((0.0, f64::NAN), |best, x| if x.0 > best.0 { x } else { best });
    let periods = (span * strouhal).floor() as usize;
    if periods == 0 {
        return None;
    }
    let from = last - periods as f64 / strouhal;
    let whole: Vec<f64> = window.iter().filter(|s| s[0] >= from).map(|s| s[1]).collect();
    let mean_drag = whole.iter().sum::<f64>() / whole.len() as f64;
    Some(Shedding { strouhal, lift_amplitude: amplitude, mean_drag, periods, from, to: last })
}

/// The shedding statistics of `samples` in [from, to] as summary lines.
fn shedding_lines(samples: &[[f64; 3]], from: f64, to: f64) -> String {
    let window: Vec<[f64; 3]> = samples.iter().copied().filter(|s| s[0] >= from && s[0] <= to).collect();
    let mut out = String::new();
    match shedding(&window) {
        Some(s) => {
            let _ = writeln!(out, "window t U/D: [{:.2}, {:.2}], {} whole periods from {:.2}", from, s.to, s.periods, s.from);
            let _ = writeln!(out, "St: {:.4}", s.strouhal);
            let _ = writeln!(out, "Cd_mean: {:.4}", s.mean_drag);
            let _ = writeln!(out, "Cl_amplitude: {:.4}", s.lift_amplitude);
        }
        None => {
            let _ = writeln!(out, "window t U/D: [{from:.2}, {to:.2}]: no whole shedding period");
            let _ = writeln!(out, "Cd_end: {:.4}", window.last().map_or(f64::NAN, |s| s[1]));
        }
    }
    out
}

/// Reads a force history written by this example (`t, c_d, c_l` per line after a header).
fn read_forces(path: &Path) -> Res<Vec<[f64; 3]>> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("reading {}: {e}", path.display()))?;
    let mut out = Vec::new();
    for line in text.lines().skip(1) {
        let v: Vec<f64> = line.split(',').map(str::parse).collect::<Result<_, _>>().map_err(|_| format!("{}: bad line {line}", path.display()))?;
        out.push(v.try_into().map_err(|_| format!("{}: a line needs three values: {line}", path.display()))?);
    }
    Ok(out)
}

/// Length of the recirculation behind the cylinder in D: from its rear point along the centreline to where u turns
/// positive. Zero without a bubble; None when the scan leaves the mesh first.
fn bubble(case: &Case, mesh: &Mesh, quads: &[[[f64; 2]; 4]], f: &Fields, grad_u: &[[[f64; 3]; 3]]) -> Option<f64> {
    let (d, [cx, cy]) = (case.diameter, case.centre);
    let step = d / 1000.0;
    let mut x = cx + 0.5 * d + step;
    let mut last: Option<f64> = None;
    for _ in 0..20_000 {
        let c = locate(quads, [x, cy])?;
        let u = at(f.u[c][0], grad_u[c][0], mesh.centres()[c], [x, cy]);
        if u >= 0.0 {
            return Some(match last {
                None => 0.0,
                Some(prev) => (x - step * u / (u - prev) - (cx + 0.5 * d)) / d,
            });
        }
        last = Some(u);
        x += step;
    }
    None
}

fn write(path: &Path, bytes: &[u8]) -> Res<()> {
    std::fs::write(path, bytes).map_err(|e| format!("writing {}: {e}", path.display()).into())
}

fn main() -> Res<()> {
    let args = Args::parse()?;
    if let Some(path) = args.text("forces") {
        // Statistics of a written force history over [stats_from, stats_to], without a run.
        let samples = read_forces(Path::new(path))?;
        let end = samples.last().map_or(0.0, |s| s[0]);
        let lines = shedding_lines(&samples, args.num("stats_from", 0.6 * end)?, args.num("stats_to", end)?);
        print!("{lines}");
        return Ok(());
    }
    let re = args.num("re", 100.0)?;
    let out = PathBuf::from(args.text("out").ok_or("out=DIR is required")?);
    std::fs::create_dir_all(&out)?;
    let channel = args.text("case") == Some("channel");
    let (default_nc, default_wall, default_end) = match re {
        r if r <= 50.0 => (24.0, 0.03, 80.0),
        r if r <= 150.0 => (32.0, 0.02, 150.0),
        r if r <= 500.0 => (40.0, 0.012, 150.0),
        _ => (64.0, 0.008, 60.0),
    };
    let n_c = args.num("nc", if channel { 16.0 } else { default_nc })? as usize;
    let mut case = if channel {
        channel_case(n_c, args.num("nr", (n_c / 2) as f64)? as usize)?
    } else {
        open_case(re, n_c, args.num("wall", default_wall)?, args.num("mach", MACH)?)?
    };
    if let Some(wv) = args.text("window") {
        let v: Vec<f64> = wv.split(',').map(str::parse).collect::<Result<_, _>>().map_err(|_| "window=x0,x1,y0,y1")?;
        case.window = v.try_into().map_err(|_| "window=x0,x1,y0,y1")?;
    }
    let end = args.num("end", if channel { 8.0 } else { default_end })?;
    let stats_from = args.num("stats_from", 0.6 * end)?;
    let wmax = args.num("wmax", 5.0)?;
    let tag = if channel { "channel-re100".to_string() } else { format!("re{re}") };

    let periodic = [Periodic { a: Z_MIN, b: Z_MAX, shift: [0.0, 0.0, case.lz] }];
    let mesh = Mesh::from_blocks(&case.blocks, ElementKind::Hex8, &case.patch_of, &periodic, &Limits::default())?;
    let (u_ref, d) = (case.u_ref, case.diameter);
    // The open case's ramp time (s); the inlet and the outlet are UPSTREAM + DOWNSTREAM apart.
    let ramp_time = RAMP_ACOUSTIC_PERIODS * 4.0 * (UPSTREAM + DOWNSTREAM) * case.diameter / case.sound_speed;
    let inflow: Box<dyn Fn([f64; 3], f64) -> [f64; 3] + Send + Sync> = if channel {
        Box::new(|x: [f64; 3], t: f64| [ramp(t, ST_RAMP) * 4.0 * ST_UM * x[1] * (ST_H - x[1]) / (ST_H * ST_H), 0.0, 0.0])
    } else {
        Box::new(move |_x: [f64; 3], t: f64| free_stream(t, ramp_time))
    };
    let side = if channel {
        Condition::wall([0.0; 3])
    } else {
        Condition::Inflow { velocity: Box::new(move |_x: [f64; 3], t: f64| free_stream(t, ramp_time)) }
    };
    let bounds = Boundaries::new(
        &mesh,
        vec![
            (CYL, Condition::wall([0.0; 3])),
            (SIDE, side),
            (INLET, Condition::Inflow { velocity: inflow }),
            (OUTLET, Condition::Outflow { pressure: 0.0 }),
        ],
    )?;
    let fluid = Fluid {
        density: 1.0,
        sound_speed: case.sound_speed,
        viscosity: case.viscosity,
        bulk_viscosity: 2.0 * case.viscosity / 3.0,
        body_force: [0.0; 3],
    };
    let h_min = min_cell_size(&mesh);
    let convective = if channel { ST_CONVECTIVE_NUMBER * h_min / ST_UM } else { CONVECTIVE_NUMBER * h_min / (U_MAX * u_ref) };
    let dt = Solver::viscous_time_step(&mesh, &bounds, &fluid)?.min(convective);
    let started = Instant::now();
    let mut solver = Solver::new(&mesh, &bounds, fluid, dt, &|_| (1.0, [0.0; 3]), &Limits::default())?;
    let setup = started.elapsed().as_secs_f64();
    // Time in D/U.
    let t_scale = d / u_ref;
    let steps = (end * t_scale / dt).ceil() as usize;
    let sample_every = ((t_scale / SAMPLES_PER_TIME / dt).round() as usize).max(1);
    let coefficient = 2.0 / (fluid.density * u_ref * u_ref * d * case.lz);
    eprintln!(
        "{}: {} cells, h_min = {:.3e} D, dt = {:.3e} D/U, {steps} steps to t = {end} D/U, factor {} entries, set-up {setup:.1} s",
        case.name,
        mesh.cells(),
        h_min / d,
        dt / t_scale,
        solver.factor_entries()
    );
    let quads = quads(&case);
    let frames_from = args.text("frames_from").map(|_| args.num("frames_from", 0.0)).transpose()?;
    let frames_every = args.num("frames_every", 0.5)?;
    let mut next_frame = frames_from;
    let mut frame = 0usize;
    let mut samples: Vec<[f64; 3]> = Vec::new();
    let mut csv = String::from("t_D_over_U,c_d,c_l\n");
    for k in 1..=steps {
        solver.step()?;
        let t = solver.state().time / t_scale;
        if k % sample_every == 0 {
            let [fx, fy, _] = solver.wall_force(&[CYL], [case.centre[0], case.centre[1], 0.0])?.total();
            let s = [t, coefficient * fx, coefficient * fy];
            if !(s[1].is_finite() && s[2].is_finite()) {
                return Err(format!("the forces are not finite at t = {t}").into());
            }
            let _ = writeln!(csv, "{},{},{}", s[0], s[1], s[2]);
            samples.push(s);
            if k % (sample_every * 50) == 0 {
                eprintln!("t = {t:.2}: c_d = {:.4}, c_l = {:+.4}, wall {:.0} s", s[1], s[2], started.elapsed().as_secs_f64());
            }
        }
        if let Some(tf) = next_frame
            && t >= tf
        {
            let f = fields(&solver, &mesh, &bounds, &fluid)?;
            let png = picture(&case, &mesh, &quads, &f, wmax, &format!("{}, 2D: vorticity", case.name), &format!("t = {t:.2} D/U"))?;
            write(&out.join(format!("frame-{tag}-{frame:04}.png")), &png)?;
            frame += 1;
            next_frame = Some(tf + frames_every);
        }
    }
    let wall = started.elapsed().as_secs_f64();
    write(&out.join(format!("forces-{tag}.csv")), csv.as_bytes())?;
    let t_end = solver.state().time / t_scale;
    let f = fields(&solver, &mesh, &bounds, &fluid)?;
    let label = if re >= 500.0 { format!("{}, 2D, irregular wake: vorticity", case.name) } else { format!("{}, 2D: vorticity", case.name) };
    let png = picture(&case, &mesh, &quads, &f, wmax, &label, &format!("t = {t_end:.2} D/U"))?;
    write(&out.join(format!("vorticity-{tag}.png")), &png)?;
    write(&out.join(format!("fields-{tag}.vtk")), vtk(&case, &f, t_end).as_bytes())?;

    let mut summary = String::new();
    let _ = writeln!(summary, "case: {}", case.name);
    let _ = writeln!(summary, "cells: {}", mesh.cells());
    let _ = writeln!(summary, "h_min/D: {:.4e}", h_min / d);
    let _ = writeln!(summary, "dt U/D: {:.4e}", dt / t_scale);
    let _ = writeln!(summary, "steps: {steps}");
    let _ = writeln!(summary, "mach: {:.4}", u_ref / case.sound_speed);
    if !channel {
        let _ = writeln!(summary, "ramp t U/D: {:.2}", ramp_time * u_ref / d);
    }
    let _ = writeln!(summary, "end t U/D: {t_end:.3}");
    let _ = writeln!(summary, "wall_s: {wall:.1}");
    let _ = writeln!(summary, "threads: {}", std::env::var("FIELDCRAFT_THREADS").unwrap_or_else(|_| "default".into()));
    summary.push_str(&shedding_lines(&samples, stats_from, args.num("stats_to", t_end)?));
    // The recirculation at the end time: the steady bubble's length, or one instant of a shedding wake.
    let velocity_lsq = LeastSquares::new(&mesh, &bounds.velocity_given())?;
    let t = solver.state().time;
    let given = |fc: usize| {
        let face = &mesh.faces()[fc];
        bounds.at_face(&mesh, fc).and_then(|c| c.velocity(face.centre, t)).unwrap_or([f64::NAN; 3])
    };
    let grad_u = velocity_lsq.gradient(&mesh, &f.u, &given)?;
    match bubble(&case, &mesh, &quads, &f, &grad_u) {
        Some(l) => {
            let _ = writeln!(summary, "L_over_D_at_end: {l:.4}");
        }
        None => {
            let _ = writeln!(summary, "L_over_D: not found");
        }
    }
    write(&out.join(format!("summary-{tag}.txt")), summary.as_bytes())?;
    eprint!("{summary}");
    Ok(())
}
