//! Steady flow of a compressible gas between two walls: nozzles, diffusers, ramps, expansion corners and
//! cones, in a plane or round an axis.
//!
//! The gas is perfect (p = ρRT, constant heat ratio γ) and has no viscosity (Euler's equations). Time is
//! only the way to the steady state.
//!
//! **Grid.** Straight lines across at stations along x, each cut into equal parts from the lower wall to
//! the upper one. Every corner of a wall is on a station.
//!
//! **Finite volumes.** Each cell keeps ρ, ρ**u** and E, and the flux through a side is that of the HLLC
//! approximate Riemann solver (E. F. Toro, M. Spruce, W. Speares, Shock Waves 4:25–34, 1994; E. F. Toro,
//! *Riemann Solvers and Numerical Methods for Fluid Dynamics*, 3rd ed., Springer 2009, ch. 10) with the
//! signal speeds of B. Einfeldt (SIAM J. Numer. Anal. 25:294–318, 1988) between states taken to the side by
//! limited slopes (B. van Leer, J. Comput. Phys. 32:101–136, 1979). The limiter is that of G. D. van Albada,
//! B. van Leer and W. W. Roberts (Astron. Astrophys. 108:76–84, 1982),
//!
//! ```text
//! s = (a (b² + ε²) + b (a² + ε²))/(a² + b² + 2ε²),   ε² = (K/n)³
//! ```
//!
//! for the differences a and b to the neighbours, as shares of the entering gas's values. The threshold ε is
//! of V. Venkatakrishnan (*On the accuracy of limiters and convergence to steady state solutions*, AIAA
//! Paper 93-0880, 1993), n the cells across the flow or along it: differences below it are not limited, or
//! the limiter would switch to and fro at a shock for ever and the flow never settle.
//!
//! **Round an axis** the sides' areas and the cells' volumes are those swept by a radian, and the radial
//! momentum gains p times the cell's plane area, which balances the pressure on the sides to round-off.
//!
//! **Walls** let nothing through. The pressure there is that of the Riemann problem between the gas at the
//! wall, its pressure continued from the two nearest cells, and its mirror image.
//!
//! **Ends.** A stream enters with a given state. From a reservoir the gas enters along x with the total
//! pressure and temperature of the reservoir and the Riemann invariant u − 2c/(γ − 1) of the flow inside.
//! Where it leaves slower than sound it takes the outlet's pressure, with the entropy and the invariant
//! u + 2c/(γ − 1) of the flow inside; faster than sound nothing comes back (C. Hirsch, *Numerical
//! Computation of Internal and External Flows*, vol. 2, Wiley 1990, ch. 19).
//!
//! **Time steps** are each cell's own, by Heun's method, until the root-mean-square relative change of the
//! density in a step has fallen by the tolerance.

use fieldcraft_parallel::map_grained;

use crate::{Error, Result};

/// Cells along the flow, and across it.
pub const ALONG: std::ops::RangeInclusive<usize> = 4..=4000;
pub const ACROSS: std::ops::RangeInclusive<usize> = 4..=1000;
/// Most cells.
pub const MAX_CELLS: usize = 400_000;
/// Most steps.
pub const MAX_STEPS: usize = 1_000_000;
/// Most cells times steps: more than a 32-bit `usize` holds.
pub const MAX_WORK: u64 = 20_000_000_000;
/// Most points of a wall.
pub const MAX_WALL: usize = 1000;
/// The highest Mach number of an entering stream.
pub const MAX_MACH: f64 = 30.0;
/// K of the limiter's threshold where none is given.
pub const THRESHOLD: f64 = 5.0;
/// The Courant number of the first try; one that breaks down is tried again with half of it.
const COURANT: f64 = 0.8;
const TRIES: u32 = 4;
/// A rate of change below this, in the time the gas crosses a cell along the flow, is round-off: a flow that starts as
/// it ends.
const STILL: f64 = 1e-13;
/// Cells that a thread takes at a time.
const GRAIN: usize = 512;

/// What enters.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum GasInlet {
    /// A uniform stream along x.
    Stream { mach: f64, pressure: f64, temperature: f64 },
    /// Gas at rest far upstream, Pa and K.
    Reservoir { pressure: f64, temperature: f64 },
}

#[derive(Debug, Clone, PartialEq)]
pub struct GasFlowInput {
    /// The walls from the inlet to the outlet, x rising, m. Round an axis y is the radius.
    pub lower: Vec<[f64; 2]>,
    pub upper: Vec<[f64; 2]>,
    /// Round the axis y = 0; else in a plane, `depth` (m) deep.
    pub axial: bool,
    pub depth: f64,
    /// γ.
    pub heat_ratio: f64,
    /// R, J/(kg K).
    pub gas_constant: f64,
    pub inlet: GasInlet,
    /// The pressure that gas leaving slower than sound takes, Pa.
    pub outlet_pressure: Option<f64>,
    /// Cells along and across.
    pub cells: [usize; 2],
    /// K.
    pub threshold: f64,
    pub max_steps: usize,
    /// The share of its largest value to which the change per step has to fall.
    pub tolerance: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GasCell {
    pub center: [f64; 2],
    pub density: f64,
    pub velocity: [f64; 2],
    pub pressure: f64,
    pub temperature: f64,
    pub mach: f64,
}

/// The gas along one wall, at the middle of each cell's side.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WallPoint {
    pub at: [f64; 2],
    pub pressure: f64,
    /// Of the cell at the wall.
    pub mach: f64,
}

/// The flow across one station: the averages over the area.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Station {
    pub x: f64,
    /// m².
    pub area: f64,
    pub pressure: f64,
    pub mach: f64,
    /// The average over the mass flow.
    pub total_pressure: f64,
}

/// What passes through an end.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct End {
    /// m².
    pub area: f64,
    /// kg/s.
    pub mass_flow: f64,
    /// ∫ (p + ρu²) dA, N.
    pub impulse: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct GasFlowResult {
    /// Cells along and across; may differ from those asked for along, as every wall corner is on a station.
    pub cells: [usize; 2],
    /// From the lower wall to the upper one, station by station.
    pub field: Vec<GasCell>,
    pub stations: Vec<Station>,
    pub lower: Vec<WallPoint>,
    pub upper: Vec<WallPoint>,
    /// The force of the gas on the lower and the upper wall, N; round an axis only x adds up to anything.
    pub forces: [[f64; 2]; 2],
    pub inlet: End,
    pub outlet: End,
    pub steps: usize,
    /// The last change per step as a share of the largest one.
    pub residual: f64,
    pub converged: bool,
    pub warnings: Vec<String>,
}

/// ρ, u, v, p.
type State = [f64; 4];
/// Of mass, momentum and energy.
type Flux = [f64; 4];

struct Grid {
    nx: usize,
    ny: usize,
    x: Vec<f64>,
    /// At the corners, (nx + 1) × (ny + 1), across fastest.
    y: Vec<f64>,
    /// The areas of the sides across x, (nx + 1) × ny.
    sides: Vec<f64>,
    /// The unit normal, upwards, and the area of the sides along the flow, nx × (ny + 1).
    along: Vec<[f64; 3]>,
    volumes: Vec<f64>,
    /// The areas in the plane, for the pressure round an axis; empty in a plane.
    plane: Vec<f64>,
}

/// The height of a wall at `x`.
fn height(wall: &[[f64; 2]], x: f64) -> f64 {
    let k = wall.partition_point(|p| p[0] < x).clamp(1, wall.len().saturating_sub(1).max(1));
    match (wall.get(k - 1), wall.get(k)) {
        (Some(a), Some(b)) => a[1] + (b[1] - a[1]) * ((x - a[0]) / (b[0] - a[0])).clamp(0.0, 1.0),
        (Some(a), None) => a[1],
        _ => 0.0,
    }
}

impl Grid {
    fn new(input: &GasFlowInput) -> Result<Grid> {
        let mut corners: Vec<f64> = input.lower.iter().chain(&input.upper).map(|p| p[0]).collect();
        corners.sort_by(f64::total_cmp);
        let (first, last) = (corners[0], corners[corners.len() - 1]);
        let length = last - first;
        if !(length > 0.0 && length.is_finite()) {
            return Err(Error::Invalid(format!("the passage from x = {first:.6e} m to {last:.6e} m has no usable length")));
        }
        // At every corner of either wall, before those within round-off of each other become one.
        if let Some(x) = corners.iter().find(|x| !(height(&input.upper, **x) - height(&input.lower, **x) > 0.0)) {
            return Err(Error::Invalid(format!("the upper wall is not above the lower one at x = {x:.6e} m")));
        }
        // Corners of the two walls at one place but for round-off are one.
        corners.dedup_by(|b, a| *b - *a <= 1e-9 * length); // unit-factors: a share, not a conversion
        let mut x = vec![first];
        for w in corners.windows(2) {
            let n = ((w[1] - w[0]) / length * input.cells[0] as f64).round().max(1.0) as usize;
            x.extend((1..=n).map(|k| w[0] + (w[1] - w[0]) * k as f64 / n as f64));
        }
        let (nx, ny) = (x.len() - 1, input.cells[1]);
        if nx > *ALONG.end() + 2 * MAX_WALL || nx * ny > MAX_CELLS {
            return Err(Error::Limit(format!("{nx} × {ny} cells; the limit is {MAX_CELLS}: take fewer")));
        }
        let mut y = Vec::with_capacity((nx + 1) * (ny + 1));
        for x in &x {
            let (low, high) = (height(&input.lower, *x), height(&input.upper, *x));
            y.extend((0..=ny).map(|j| low + (high - low) * j as f64 / ny as f64));
        }
        let at = |i: usize, j: usize| y[i * (ny + 1) + j];
        // A side's area: its length, times its radius round an axis.
        let swept = |length: f64, a: f64, b: f64| if input.axial { length * 0.5 * (a + b) } else { length };
        let mut sides = Vec::with_capacity((nx + 1) * ny);
        for i in 0..=nx {
            sides.extend((0..ny).map(|j| swept(at(i, j + 1) - at(i, j), at(i, j), at(i, j + 1))));
        }
        let mut grid = Grid { nx, ny, sides, along: Vec::new(), volumes: Vec::new(), plane: Vec::new(), x: Vec::new(), y: Vec::new() };
        for i in 0..nx {
            let dx = x[i + 1] - x[i];
            for j in 0..=ny {
                let (a, b) = (at(i, j), at(i + 1, j));
                let length = (dx * dx + (b - a) * (b - a)).sqrt();
                grid.along.push([(a - b) / length, dx / length, swept(length, a, b)]);
            }
            for j in 0..ny {
                let (a, b) = ([at(i, j), at(i + 1, j)], [at(i, j + 1), at(i + 1, j + 1)]);
                let plane = 0.5 * dx * (b[0] - a[0] + b[1] - a[1]);
                if input.axial {
                    let squares = |r: [f64; 2]| r[0] * r[0] + r[0] * r[1] + r[1] * r[1];
                    grid.volumes.push(dx * (squares(b) - squares(a)) / 6.0);
                    grid.plane.push(plane);
                } else {
                    grid.volumes.push(plane);
                }
            }
        }
        if grid.volumes.iter().any(|v| !(*v > 0.0 && v.is_finite())) {
            return Err(Error::Invalid("the walls are too close or too far apart for the cells' volumes".into()));
        }
        (grid.x, grid.y) = (x, y);
        Ok(grid)
    }

    fn middle(&self, i: usize, j: usize) -> [f64; 2] {
        let row = self.ny + 1;
        let y = self.y[i * row + j] + self.y[i * row + j + 1] + self.y[(i + 1) * row + j] + self.y[(i + 1) * row + j + 1];
        [0.5 * (self.x[i] + self.x[i + 1]), 0.25 * y]
    }
}

/// The limited slope between the differences `a` and `b`, with the threshold ε².
fn slope(a: f64, b: f64, threshold: f64) -> f64 {
    let sum = a * a + b * b + 2.0 * threshold;
    if sum > 0.0 { (a * (b * b + threshold) + b * (a * a + threshold)) / sum } else { 0.0 }
}

/// The HLLC flux from `l` to `r` through a side with the unit normal `n`.
fn hllc(l: &State, r: &State, n: [f64; 2], g: f64) -> Flux {
    let side = |w: &State| {
        let [rho, u, v, p] = *w;
        (u * n[0] + v * n[1], (g * p / rho).sqrt(), g / (g - 1.0) * p / rho + 0.5 * (u * u + v * v))
    };
    let ((ql, cl, hl), (qr, cr, hr)) = (side(l), side(r));
    // Roe's averages.
    let w = (r[0] / l[0]).sqrt();
    let mean = |a: f64, b: f64| (a + w * b) / (1.0 + w);
    let (u, v, h) = (mean(l[1], r[1]), mean(l[2], r[2]), mean(hl, hr));
    let q = u * n[0] + v * n[1];
    let c = ((g - 1.0) * (h - 0.5 * (u * u + v * v))).max(0.0).sqrt();
    let (sl, sr) = ((ql - cl).min(q - c), (qr + cr).max(q + c));
    let middle = (r[3] - l[3] + l[0] * ql * (sl - ql) - r[0] * qr * (sr - qr)) / (l[0] * (sl - ql) - r[0] * (sr - qr));
    let (w, q, h, s, inside) = if middle >= 0.0 { (l, ql, hl, sl, sl < 0.0) } else { (r, qr, hr, sr, sr > 0.0) };
    let [rho, u, v, p] = *w;
    let mut flux = [rho * q, rho * q * u + p * n[0], rho * q * v + p * n[1], rho * q * h];
    if inside {
        let energy = rho * h - p;
        let k = rho * (s - q) / (s - middle);
        let star = [
            k,
            k * (u + (middle - q) * n[0]),
            k * (v + (middle - q) * n[1]),
            ((s - q) * energy - p * q + (p + rho * (s - q) * (middle - q)) * middle) / (s - middle),
        ];
        for (f, (a, b)) in flux.iter_mut().zip(star.iter().zip([rho, rho * u, rho * v, energy])) {
            *f += s * (a - b);
        }
    }
    flux
}

/// The flux of the state `w` along x.
fn flux_x(w: &State, g: f64) -> Flux {
    let [rho, u, v, p] = *w;
    [rho * u, rho * u * u + p, rho * u * v, u * (g / (g - 1.0) * p + 0.5 * rho * (u * u + v * v))]
}

fn conserved(w: &State, g: f64) -> State {
    let [rho, u, v, p] = *w;
    [rho, rho * u, rho * v, p / (g - 1.0) + 0.5 * rho * (u * u + v * v)]
}

/// `None` for a state that no gas has.
fn primitive(q: &State, g: f64) -> Option<State> {
    let [rho, mu, mv, energy] = *q;
    let (u, v) = (mu / rho, mv / rho);
    let p = (g - 1.0) * (energy - 0.5 * rho * (u * u + v * v));
    (rho > 0.0 && p > 0.0 && rho.is_finite() && p.is_finite()).then_some([rho, u, v, p])
}

fn mach(w: &State, g: f64) -> f64 {
    ((w[1] * w[1] + w[2] * w[2]) / (g * w[3] / w[0])).sqrt()
}

/// The total pressure over the pressure at Mach number `m`.
fn total_ratio(m: f64, g: f64) -> f64 {
    libm::pow(1.0 + 0.5 * (g - 1.0) * m * m, g / (g - 1.0))
}

struct Flow<'a> {
    input: &'a GasFlowInput,
    grid: Grid,
    g: f64,
    /// The entering stream, or the gas at rest in the reservoir.
    entering: State,
    /// ρ, c, c and ρc² of the entering gas, that slopes are measured by.
    scale: State,
    /// ε² along and across.
    threshold: [f64; 2],
}

/// The fluxes of a state: through the sides across x, and through those along the flow.
struct Fluxes {
    across: Vec<Flux>,
    along: Vec<Flux>,
}

impl Flow<'_> {
    fn new(input: &GasFlowInput) -> Result<Flow<'_>> {
        let grid = Grid::new(input)?;
        let g = input.heat_ratio;
        let (p, t, mach) = match input.inlet {
            GasInlet::Stream { mach, pressure, temperature } => (pressure, temperature, mach),
            GasInlet::Reservoir { pressure, temperature } => (pressure, temperature, 0.0),
        };
        let rho = p / (input.gas_constant * t);
        let c = (g * input.gas_constant * t).sqrt();
        let scale = [rho, c, c, rho * c * c];
        if scale.iter().any(|v| !v.is_normal()) {
            return Err(Error::Invalid("the entering gas's density and speed of sound are out of range".into()));
        }
        let cube = |n: usize| (input.threshold / n as f64).powi(3);
        let threshold = [cube(grid.nx), cube(grid.ny)];
        Ok(Flow { input, g, entering: [rho, mach * c, 0.0, p], scale, threshold, grid })
    }

    /// The stream everywhere, or the reservoir's gas on its way, without loss, to the outlet's pressure (a tenth of
    /// the reservoir's when there is none).
    fn start(&self) -> Vec<State> {
        let (nx, ny, g) = (self.grid.nx, self.grid.ny, self.g);
        let [rho, _, _, p] = self.entering;
        let column = |i: usize| match self.input.inlet {
            GasInlet::Stream { .. } => self.entering,
            GasInlet::Reservoir { .. } => {
                let end = self.input.outlet_pressure.unwrap_or(0.1 * p);
                let share = ((p + (end - p) * (i as f64 + 0.5) / nx as f64) / p).min(0.98);
                let cooled = libm::pow(share, (g - 1.0) / g);
                [rho * share / cooled, self.scale[1] * (2.0 / (g - 1.0) * (1.0 - cooled)).sqrt(), 0.0, p * share]
            }
        };
        (0..nx).flat_map(|i| std::iter::repeat_n(column(i), ny)).collect()
    }

    /// Half the limited slope of cell (i, j) along the flow or across it; zero next to an end.
    fn half_slope(&self, w: &[State], i: usize, j: usize, across: bool) -> State {
        let ny = self.grid.ny;
        let at = i * ny + j;
        let (inside, step, threshold) =
            if across { (j > 0 && j + 1 < ny, 1, self.threshold[1]) } else { (i > 0 && i + 1 < self.grid.nx, ny, self.threshold[0]) };
        if !inside {
            return [0.0; 4];
        }
        std::array::from_fn(|k| {
            let s = self.scale[k];
            0.5 * s * slope((w[at][k] - w[at - step][k]) / s, (w[at + step][k] - w[at][k]) / s, threshold)
        })
    }

    /// The state of cell (i, j) at its side towards `sign`; its middle's where the slope would leave no gas there.
    fn at_side(&self, w: &[State], i: usize, j: usize, across: bool, sign: f64) -> State {
        let middle = w[i * self.grid.ny + j];
        let half = self.half_slope(w, i, j, across);
        let side: State = std::array::from_fn(|k| middle[k] + sign * half[k]);
        if side[0] > 0.0 && side[3] > 0.0 { side } else { middle }
    }

    fn inlet(&self, inside: &State) -> Flux {
        let g = self.g;
        if matches!(self.input.inlet, GasInlet::Stream { .. }) {
            return hllc(&self.entering, inside, [1.0, 0.0], g);
        }
        // c from c² + (γ − 1)/2 u² = c₀² with u = J + 2c/(γ − 1), between rest and the speed of sound.
        let c0 = self.scale[1];
        let invariant = inside[1] - 2.0 * (g * inside[3] / inside[0]).sqrt() / (g - 1.0);
        let k = 1.0 + 2.0 / (g - 1.0);
        let root = (invariant * invariant - k * (0.5 * (g - 1.0) * invariant * invariant - c0 * c0)).max(0.0).sqrt();
        let c = ((root - invariant) / k).clamp(c0 * (2.0 / (g + 1.0)).sqrt(), c0);
        let u = (2.0 / (g - 1.0) * (c0 * c0 - c * c)).max(0.0).sqrt();
        let p = self.entering[3] * libm::pow(c / c0, 2.0 * g / (g - 1.0));
        flux_x(&[g * p / (c * c), u, 0.0, p], g)
    }

    fn outlet(&self, inside: &State) -> Flux {
        let g = self.g;
        let [rho, u, v, p] = *inside;
        let c = (g * p / rho).sqrt();
        match self.input.outlet_pressure {
            Some(out) if u < c => {
                // The wave to the outside lowers the pressure at most until the gas leaves at its own speed of
                // sound: with u + 2c/(γ − 1) and the entropy kept, u = c gives that c. A lower pressure outside
                // is not felt, the outlet is choked.
                let sonic = (g - 1.0) / (g + 1.0) * (u + 2.0 / (g - 1.0) * c);
                let choked = if sonic > 0.0 { p * libm::pow(sonic / c, 2.0 * g / (g - 1.0)) } else { 0.0 };
                let out = out.max(choked);
                let rho = rho * libm::pow(out / p, 1.0 / g);
                flux_x(&[rho, u + 2.0 / (g - 1.0) * (c - (g * out / rho).sqrt()), v, out], g)
            }
            _ => flux_x(inside, g),
        }
    }

    /// The pressure on a wall from its cell `w`, the `next` one from the wall, and the unit normal towards it.
    fn wall_pressure(&self, w: &State, next: &State, normal: [f64; 2]) -> f64 {
        let p = (1.5 * w[3] - 0.5 * next[3]).max(0.2 * w[3]);
        let q = w[1] * normal[0] + w[2] * normal[1];
        let c2 = self.g * p / w[0];
        // The mirrored gas meets this one at rest: the speeds of Einfeldt with Roe's averages at the wall.
        let speed = (c2.sqrt() - q).max((c2 + 0.5 * (self.g - 1.0) * q * q).sqrt());
        (p + w[0] * q * (q + speed)).max(0.0)
    }

    fn fluxes(&self, w: &[State]) -> Fluxes {
        let (nx, ny) = (self.grid.nx, self.grid.ny);
        let grain = GRAIN.div_ceil(ny);
        let across = map_grained(nx + 1, grain, |i| {
            (0..ny)
                .map(|j| {
                    if i == 0 {
                        self.inlet(&w[j])
                    } else if i == nx {
                        self.outlet(&w[(nx - 1) * ny + j])
                    } else {
                        hllc(&self.at_side(w, i - 1, j, false, 1.0), &self.at_side(w, i, j, false, -1.0), [1.0, 0.0], self.g)
                    }
                })
                .collect::<Vec<Flux>>()
        });
        let along = map_grained(nx, grain, |i| {
            (0..=ny)
                .map(|j| {
                    let [a, b, _] = self.grid.along[i * (ny + 1) + j];
                    let row = i * ny;
                    if j == 0 {
                        let p = self.wall_pressure(&w[row], &w[row + 1], [-a, -b]);
                        [0.0, p * a, p * b, 0.0]
                    } else if j == ny {
                        let p = self.wall_pressure(&w[row + ny - 1], &w[row + ny - 2], [a, b]);
                        [0.0, p * a, p * b, 0.0]
                    } else {
                        hllc(&self.at_side(w, i, j - 1, true, 1.0), &self.at_side(w, i, j, true, -1.0), [a, b], self.g)
                    }
                })
                .collect::<Vec<Flux>>()
        });
        Fluxes { across: across.into_iter().flatten().collect(), along: along.into_iter().flatten().collect() }
    }

    /// What cell (i, j) gains per second and volume.
    fn gain(&self, w: &[State], f: &Fluxes, i: usize, j: usize) -> State {
        let grid = &self.grid;
        let ny = grid.ny;
        let (left, right) = (i * ny + j, (i + 1) * ny + j);
        let low = i * (ny + 1) + j;
        let mut out: State = std::array::from_fn(|k| {
            f.across[left][k] * grid.sides[left] - f.across[right][k] * grid.sides[right] + f.along[low][k] * grid.along[low][2]
                - f.along[low + 1][k] * grid.along[low + 1][2]
        });
        if let Some(plane) = grid.plane.get(left) {
            out[2] += w[left][3] * plane;
        }
        out.map(|v| v / grid.volumes[left])
    }

    /// The time in which a signal crosses cell (i, j).
    fn crossing(&self, w: &State, i: usize, j: usize) -> f64 {
        let grid = &self.grid;
        let (at, low) = (i * grid.ny + j, i * (grid.ny + 1) + j);
        let c = (self.g * w[3] / w[0]).sqrt();
        let (a, b) = (grid.along[low], grid.along[low + 1]);
        let q = 0.5 * ((a[0] + b[0]) * w[1] + (a[1] + b[1]) * w[2]);
        let rate = (w[1].abs() + c) * 0.5 * (grid.sides[at] + grid.sides[at + grid.ny]) + (q.abs() + c) * 0.5 * (a[2] + b[2]);
        grid.volumes[at] / rate
    }

    /// One step of Heun's method: the new state and the mean squares of the relative change of the density, in the step
    /// and at its rate in the time the gas crosses a cell along the flow, which a cell flat enough to make the steps
    /// short does not shorten; `None` when a cell is left without gas.
    fn step(&self, w: &[State], courant: f64) -> Option<(Vec<State>, f64, f64)> {
        let (ny, g) = (self.grid.ny, self.g);
        let steps = map_grained(w.len(), GRAIN, |at| courant * self.crossing(&w[at], at / ny, at % ny));
        let first = self.fluxes(w);
        let half = map_grained(w.len(), GRAIN, |at| {
            let (q, gain) = (conserved(&w[at], g), self.gain(w, &first, at / ny, at % ny));
            let next: State = std::array::from_fn(|k| q[k] + steps[at] * gain[k]);
            primitive(&next, g).map(|p| (p, next, steps[at] * gain[0] / w[at][0]))
        });
        let half: Vec<(State, State, f64)> = half.into_iter().collect::<Option<_>>()?;
        let count = half.len() as f64;
        let change = half.iter().map(|h| h.2 * h.2).sum::<f64>() / count;
        let rate = half.iter().enumerate().map(|(at, h)| {
            let i = at / ny;
            let across = (self.grid.x[i + 1] - self.grid.x[i]) / (w[at][1].abs() + (g * w[at][3] / w[at][0]).sqrt());
            (h.2 * (across / steps[at])).powi(2)
        });
        let rate = rate.sum::<f64>() / count;
        let mid: Vec<State> = half.iter().map(|h| h.0).collect();
        let second = self.fluxes(&mid);
        let next = map_grained(w.len(), GRAIN, |at| {
            let (q, gain) = (conserved(&w[at], g), self.gain(&mid, &second, at / ny, at % ny));
            primitive(&std::array::from_fn(|k| 0.5 * (q[k] + half[at].1[k] + steps[at] * gain[k])), g)
        });
        Some((next.into_iter().collect::<Option<_>>()?, change, rate))
    }

    /// March to the steady state: the state, the steps, the residual, and whether it is within the tolerance. `None`
    /// when it broke down, an error when the host asks it to stop.
    fn march(&self, courant: f64) -> Result<Option<(Vec<State>, usize, f64, bool)>> {
        let mut w = self.start();
        let (mut most, mut residual) = (0.0f64, 1.0);
        for n in 1..=self.input.max_steps {
            fieldcraft_model::progress::check()?;
            let Some((next, change, rate)) = self.step(&w, courant) else { return Ok(None) };
            w = next;
            let change = change.sqrt();
            if !change.is_finite() {
                return Ok(None);
            }
            most = most.max(change);
            residual = if most > 0.0 { change / most } else { 0.0 };
            if rate.sqrt() <= STILL || residual <= self.input.tolerance {
                return Ok(Some((w, n, residual, true)));
            }
        }
        Ok(Some((w, self.input.max_steps, residual, false)))
    }
}

fn check(input: &GasFlowInput) -> Result<()> {
    let positive = |what: &str, v: f64| {
        if v.is_finite() && v > 0.0 { Ok(()) } else { Err(Error::Invalid(format!("{what} must be positive, got {v}"))) }
    };
    for (what, wall) in [("lower", &input.lower), ("upper", &input.upper)] {
        if !(2..=MAX_WALL).contains(&wall.len()) {
            return Err(Error::Invalid(format!("the {what} wall takes 2 to {MAX_WALL} points, got {}", wall.len())));
        }
        if wall.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Invalid(format!("the {what} wall has a point that is not finite")));
        }
        if let Some(w) = wall.windows(2).find(|w| !(w[1][0] > w[0][0])) {
            return Err(Error::Invalid(format!("the {what} wall goes back at x = {:.6e} m: its points go from the inlet to the outlet", w[1][0])));
        }
    }
    let ends = |w: &[[f64; 2]]| (w[0][0], w[w.len() - 1][0]);
    let (low, high) = (ends(&input.lower), ends(&input.upper));
    let slack = 1e-9 * (low.1 - low.0); // unit-factors: a share, not a conversion
    if (low.0 - high.0).abs() > slack || (low.1 - high.1).abs() > slack {
        return Err(Error::Invalid("the two walls start at the same x and end at the same x".into()));
    }
    if input.axial && input.lower.iter().any(|p| p[1] < 0.0) {
        return Err(Error::Invalid("round an axis the lower wall is on it or above it (y = 0)".into()));
    }
    positive("the depth", input.depth)?;
    positive("the gas constant", input.gas_constant)?;
    if !(input.heat_ratio > 1.0 && input.heat_ratio <= 3.0) {
        return Err(Error::Invalid(format!("the heat ratio is above 1 and at most 3, got {}", input.heat_ratio)));
    }
    match input.inlet {
        GasInlet::Stream { mach, pressure, temperature } => {
            positive("the stream's pressure", pressure)?;
            positive("the stream's temperature", temperature)?;
            if !(mach > 0.0 && mach <= MAX_MACH) {
                return Err(Error::Invalid(format!("the stream's Mach number is above 0 and at most {MAX_MACH}, got {mach}")));
            }
        }
        GasInlet::Reservoir { pressure, temperature } => {
            positive("the reservoir's pressure", pressure)?;
            positive("the reservoir's temperature", temperature)?;
            if input.outlet_pressure.is_some_and(|p| p >= pressure) {
                return Err(Error::Invalid("the outlet's pressure is below the reservoir's, or nothing flows".into()));
            }
        }
    }
    if let Some(p) = input.outlet_pressure {
        positive("the outlet's pressure", p)?;
    }
    for (what, n, range) in [("cells along the flow", input.cells[0], ALONG), ("cells across it", input.cells[1], ACROSS)] {
        if !range.contains(&n) {
            return Err(Error::Invalid(format!("the {what} are from {} to {}, got {n}", range.start(), range.end())));
        }
    }
    if !(input.threshold >= 0.0 && input.threshold <= 100.0) {
        return Err(Error::Invalid(format!("the limiter's threshold is from 0 to 100, got {}", input.threshold)));
    }
    if !(1..=MAX_STEPS).contains(&input.max_steps) {
        return Err(Error::Invalid(format!("the steps are from 1 to {MAX_STEPS}, got {}", input.max_steps)));
    }
    if !(input.tolerance > 0.0 && input.tolerance < 1.0) {
        return Err(Error::Invalid(format!("the tolerance is between 0 and 1, got {}", input.tolerance)));
    }
    Ok(())
}

/// The steady flow between the walls.
pub fn solve_gas_flow(input: &GasFlowInput) -> Result<GasFlowResult> {
    check(input)?;
    let flow = Flow::new(input)?;
    let cells = flow.grid.volumes.len();
    if (cells as u64).saturating_mul(input.max_steps as u64) > MAX_WORK {
        return Err(Error::Limit(format!(
            "{cells} cells for up to {} steps; together the limit is {MAX_WORK}: take fewer of either",
            input.max_steps
        )));
    }
    let mut courant = COURANT;
    for _ in 0..TRIES {
        if let Some((w, steps, residual, converged)) = flow.march(courant)? {
            return Ok(flow.result(&w, steps, residual, converged));
        }
        courant *= 0.5;
    }
    Err(Error::NotConverged("the gas ran out of a cell on the way to a steady flow: take more cells, rounder corners or a lower Mach number".into()))
}

impl Flow<'_> {
    fn result(&self, w: &[State], steps: usize, residual: f64, converged: bool) -> GasFlowResult {
        let (grid, g) = (&self.grid, self.g);
        let (nx, ny) = (grid.nx, grid.ny);
        // From a radian to the turn, or from a metre to the depth.
        let whole = if self.input.axial { std::f64::consts::TAU } else { self.input.depth };
        let field: Vec<GasCell> = w
            .iter()
            .enumerate()
            .map(|(at, s)| GasCell {
                center: grid.middle(at / ny, at % ny),
                density: s[0],
                velocity: [s[1], s[2]],
                pressure: s[3],
                temperature: s[3] / (s[0] * self.input.gas_constant),
                mach: mach(s, g),
            })
            .collect();
        let stations = (0..nx)
            .map(|i| {
                let (mut area, mut pressure, mut speed, mut flow, mut total) = (0.0, 0.0, 0.0, 0.0, 0.0);
                for j in 0..ny {
                    let (at, s) = (i * ny + j, &w[i * ny + j]);
                    let (a, m) = (0.5 * (grid.sides[at] + grid.sides[at + ny]), mach(s, g));
                    area += a;
                    pressure += a * s[3];
                    speed += a * m;
                    let through = a * s[0] * s[1].abs();
                    flow += through;
                    total += through * s[3] * total_ratio(m, g);
                }
                Station {
                    x: 0.5 * (grid.x[i] + grid.x[i + 1]),
                    area: area * whole,
                    pressure: pressure / area,
                    mach: speed / area,
                    total_pressure: if flow > 0.0 { total / flow } else { pressure / area },
                }
            })
            .collect();
        let f = self.fluxes(w);
        let mut forces = [[0.0; 2]; 2];
        let mut walls = [Vec::with_capacity(nx), Vec::with_capacity(nx)];
        for i in 0..nx {
            for (k, (side, cell, sign)) in [(0, 0, -1.0), (ny, ny - 1, 1.0)].into_iter().enumerate() {
                let at = i * (ny + 1) + side;
                let ([a, b, area], flux) = (grid.along[at], f.along[at]);
                forces[k][0] += sign * flux[1] * area * whole;
                forces[k][1] += if self.input.axial { 0.0 } else { sign * flux[2] * area * whole };
                let y = 0.5 * (grid.y[at] + grid.y[at + ny + 1]);
                walls[k].push(WallPoint {
                    at: [0.5 * (grid.x[i] + grid.x[i + 1]), y],
                    // The normal is of unit length.
                    pressure: flux[1] * a + flux[2] * b,
                    mach: mach(&w[i * ny + cell], g),
                });
            }
        }
        let end = |i: usize| {
            (0..ny).fold(End::default(), |mut end, j| {
                let (area, flux) = (grid.sides[i * ny + j] * whole, f.across[i * ny + j]);
                end.area += area;
                end.mass_flow += flux[0] * area;
                end.impulse += flux[1] * area;
                end
            })
        };
        let (inlet, outlet) = (end(0), end(nx));
        let mut warnings = Vec::new();
        if !converged {
            warnings.push(format!(
                "the flow did not settle in {steps} steps: its change per step is still {residual:.1e} of the largest, above the tolerance {:.1e}",
                self.input.tolerance
            ));
        }
        let last = w.get((nx - 1) * ny..).unwrap_or_default();
        if self.input.outlet_pressure.is_none() && last.iter().any(|s| s[1] < (g * s[3] / s[0]).sqrt()) {
            warnings.push("the gas leaves slower than sound in places, where the pressure outside matters: give the outlet's pressure".into());
        }
        if last.iter().any(|s| s[1] < 0.0) {
            warnings.push("gas comes back in through the outlet: move it farther from the last corner".into());
        }
        let [lower, upper] = walls;
        GasFlowResult { cells: [nx, ny], field, stations, lower, upper, forces, inlet, outlet, steps, residual, converged, warnings }
    }
}
