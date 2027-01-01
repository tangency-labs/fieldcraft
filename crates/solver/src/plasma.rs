//! A plasma that conducts perfectly, moving in a plane: ideal magnetohydrodynamics in two dimensions, on a rectangle.
//!
//! The equations are those of [`crate::shock_tube`], with nothing changing along z; the velocity and the field still
//! have z parts. Without a field they are Euler's of gas dynamics.
//!
//! **Method.** Finite volumes on equal cells with the fluxes of [`crate::shock_tube`] through every side (van Leer's limited
//! slopes, the HLLD solver of T. Miyoshi, K. Kusano, J. Comput. Phys. 208:315–344, 2005) and Heun's steps in time. The
//! field in the plane is kept by constrained transport (C. R. Evans, J. F. Hawley, Astrophys. J. 332:659–677, 1988): its
//! part across each cell side is stored on that side, and changes by the electric field E = −**v** × **B** along the side's
//! two corners, so ∇·**B** of every cell stays what it was at the start: 0. The electric field at a corner comes from the
//! four fluxes round it, with the gradients towards it taken from the side the gas comes from (T. A. Gardiner,
//! J. M. Stone, *An unsplit Godunov method for ideal MHD via constrained transport*, J. Comput. Phys. 205:509–539, 2005),
//! which gives the one-dimensional method back for a flow along the grid.
//!
//! The field starts from a vector potential at the corners, so it has no divergence from the first step on.

use std::f64::consts::TAU;

use fieldcraft_model::{VACUUM_PERMEABILITY, progress};
use fieldcraft_parallel::{chunks_mut, map};

use crate::cavity::SPEED_OF_LIGHT;
use crate::shock_tube::{COURANT, Gas, Row, SLOW, slope};
pub use crate::shock_tube::{GasState, Reading};
use crate::{Error, Result};

/// Fewest and most cells each way, and most in all.
pub const CELLS: std::ops::RangeInclusive<usize> = 4..=4000;
pub const MAX_CELLS: usize = 4_000_000;
/// Most cells times steps.
pub const MAX_WORK: f64 = 1e10;
pub const MAX_REGIONS: usize = 50;
pub const MAX_WAVES: usize = 20;
/// Most periods of a wave along a side.
pub const MAX_PERIODS: i32 = 100;
/// Most gauges, and most readings of each.
pub const MAX_GAUGES: usize = 20;
pub const MAX_READINGS: usize = 10_000;

/// Cells past each side of the rectangle that a slope there needs.
const PAST: usize = 2;
/// The points each way at which a cell sees the regions and the waves at the start.
const SAMPLES: usize = 4;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Shape {
    /// From its corner of least x and y.
    Rectangle {
        corner: [f64; 2],
        size: [f64; 2],
    },
    Circle {
        centre: [f64; 2],
        radius: f64,
    },
}

impl Shape {
    fn holds(&self, x: f64, y: f64) -> bool {
        match *self {
            Shape::Rectangle { corner: [a, b], size: [w, h] } => x >= a && x <= a + w && y >= b && y <= b + h,
            Shape::Circle { centre: [a, b], radius } => (x - a) * (x - a) + (y - b) * (y - b) <= radius * radius,
        }
    }
}

/// Gas in another state than the rest at the start. The field is the same everywhere.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Region {
    pub shape: Shape,
    /// kg/m³.
    pub density: f64,
    /// Pa.
    pub pressure: f64,
    /// m/s.
    pub velocity: [f64; 3],
}

/// The sine of a phase that grows by `periods` turns along the sides of the rectangle, from `phase` (rad) at the corner.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Turns {
    pub periods: [i32; 2],
    pub phase: f64,
}

impl Turns {
    /// The phase at a point given as shares of the sides.
    fn at(&self, x: f64, y: f64) -> f64 {
        TAU * (f64::from(self.periods[0]) * x + f64::from(self.periods[1]) * y) + self.phase
    }
}

/// A velocity added to the gas at the start: `amplitude` (m/s) × the sine.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VelocityWave {
    pub amplitude: [f64; 3],
    pub turns: Turns,
}

/// A field added at the start: (in the plane, along z) (T) × the sine. The first part is across the way the phase
/// grows, a quarter turn to its left, as a field without divergence must be.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FieldWave {
    pub amplitude: [f64; 2],
    pub turns: Turns,
}

#[derive(Debug, Clone, PartialEq)]
pub struct PlasmaInput {
    /// The rectangle's sides, m, from the origin.
    pub size: [f64; 2],
    pub cells: [usize; 2],
    /// γ, the ratio of the specific heats.
    pub heat_ratio: f64,
    pub background: GasState,
    /// Later ones cover earlier ones.
    pub regions: Vec<Region>,
    pub velocity_waves: Vec<VelocityWave>,
    pub field_waves: Vec<FieldWave>,
    /// Whether what leaves by a side comes back by the opposite one, along x and along y; else the gas flows on through.
    pub periodic: [bool; 2],
    /// s.
    pub duration: f64,
    /// Points at which the state is read as time goes, m.
    pub gauges: Vec<[f64; 2]>,
    /// About how many readings, evenly spread.
    pub readings: usize,
}

/// The energies of all the plasma for a metre along z, J/m.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Energies {
    pub time: f64,
    pub kinetic: f64,
    pub internal: f64,
    pub magnetic: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct PlasmaResult {
    /// The cells' sides, m.
    pub cell: [f64; 2],
    /// The cells' states at the end, x fastest.
    pub state: Vec<GasState>,
    /// Per gauge.
    pub gauges: Vec<Vec<Reading>>,
    pub energies: Vec<Energies>,
    /// The mass for a metre along z at the start and at the end, kg/m.
    pub mass: [f64; 2],
    /// The largest net flux of the field out of a cell at the end, as a share of the largest flux through a side.
    pub divergence: f64,
    pub steps: usize,
}

/// ρ, ρ**v**, E, B_z of a cell; the field is in units of √μ₀.
type Cell = [f64; 6];
/// ρ, **v**, p, **B**.
type State = [f64; 8];

/// A state as the flux along x, or along y, sees it.
fn along_x(w: &State) -> Row {
    [w[0], w[1], w[2], w[3], w[4], w[6], w[7]]
}
fn along_y(w: &State) -> Row {
    [w[0], w[2], w[3], w[1], w[4], w[7], w[5]]
}

/// What changes in time.
#[derive(Clone)]
struct Fields {
    cells: Vec<Cell>,
    /// Bₓ on the sides across x, (nx + 1) × ny, and B_y on those across y, nx × (ny + 1), x fastest.
    bx: Vec<f64>,
    by: Vec<f64>,
}

struct Grid {
    n: [usize; 2],
    cell: [f64; 2],
    periodic: [bool; 2],
    gamma: f64,
}

/// The states with [`PAST`] cells past each side, and the fluxes between them.
struct Work {
    states: Vec<State>,
    /// Through the sides across x of the rows −1 to ny, and across y of the columns −1 to nx.
    fx: Vec<Row>,
    fy: Vec<Row>,
    /// E_z at the corners.
    electric: Vec<f64>,
}

impl Grid {
    /// The cell of the rectangle that number `k` − `past` along `axis` stands for.
    fn inside(&self, axis: usize, k: usize, past: usize) -> usize {
        let n = self.n[axis];
        if self.periodic[axis] { (k + n - past) % n } else { k.saturating_sub(past).min(n - 1) }
    }

    fn primitive(&self, f: &Fields, i: usize, j: usize) -> Option<State> {
        let nx = self.n[0];
        let [r, mx, my, mz, e, z] = f.cells[j * nx + i];
        let x = 0.5 * (f.bx[j * (nx + 1) + i] + f.bx[j * (nx + 1) + i + 1]);
        let y = 0.5 * (f.by[j * nx + i] + f.by[(j + 1) * nx + i]);
        let [r, u, v, w, p, ..] = Gas { gamma: self.gamma, along: x }.primitive(&[r, mx, my, mz, e, y, z])?;
        Some([r, u, v, w, p, x, y, z])
    }

    /// The states of `f`, which is at `time`.
    fn read(&self, f: &Fields, time: f64, work: &mut Work) -> Result<()> {
        chunks_mut(&mut work.states, self.n[0] + 2 * PAST, |r, row| {
            let j = self.inside(1, r, PAST);
            for (c, slot) in row.iter_mut().enumerate() {
                *slot = self.primitive(f, self.inside(0, c, PAST), j).unwrap_or([f64::NAN; 8]);
            }
        });
        if work.states.iter().any(|w| w[4].is_nan()) {
            return Err(Error::Invalid(format!(
                "the gas thins out to a vacuum, or its pressure is lost beside its motion or its field, at {time:.3e} s: give states that are nearer to each other, or more cells"
            )));
        }
        Ok(())
    }

    /// The largest share of a cell that a wave crosses in a unit of time, both ways together, and the fastest wave.
    fn swiftest(&self, work: &Work) -> (f64, f64) {
        let wide = self.n[0] + 2 * PAST;
        let rows = map(self.n[1], |j| {
            let row = &work.states[(j + PAST) * wide..(j + PAST + 1) * wide];
            row.iter().fold((0.0f64, 0.0f64), |(share, most), w| {
                let fx = Gas { gamma: self.gamma, along: w[5] }.fast(&along_x(w));
                let fy = Gas { gamma: self.gamma, along: w[6] }.fast(&along_y(w));
                let (x, y) = (w[1].abs() + fx, w[2].abs() + fy);
                // The full speed, Z's included, for the applicability limit; the share is the time step's, both ways.
                let full = (w[1] * w[1] + w[2] * w[2] + w[3] * w[3]).sqrt() + fx.max(fy);
                (share.max(x / self.cell[0] + y / self.cell[1]), most.max(full))
            })
        });
        rows.into_iter().fold((0.0, 0.0), |(a, b), (c, d)| (a.max(c), b.max(d)))
    }

    /// The flux between the second and the third of four states in a row, with the field `along` it.
    fn flux(&self, along: f64, four: [Row; 4]) -> Row {
        let [a, b, c, d] = four;
        let side = |a: &Row, b: &Row, c: &Row, half: f64| -> Row { std::array::from_fn(|k| b[k] + half * slope(b[k] - a[k], c[k] - b[k])) };
        Gas { gamma: self.gamma, along }.between(&side(&a, &b, &c, 0.5), &side(&b, &c, &d, -0.5))
    }

    /// The fluxes and the electric field of the states that were read from `f`.
    fn fluxes(&self, f: &Fields, work: &mut Work) {
        let nx = self.n[0];
        let wide = nx + 2 * PAST;
        let states = &work.states;
        // Side i of row r − 1, whose cells are i + 1 and i + 2 of row r + 1 of the states.
        chunks_mut(&mut work.fx, nx + 1, |r, row| {
            let j = self.inside(1, r, 1);
            for (i, slot) in row.iter_mut().enumerate() {
                let first = (r + 1) * wide + i;
                *slot = self.flux(f.bx[j * (nx + 1) + i], std::array::from_fn(|k| along_x(&states[first + k])));
            }
        });
        // Side j of column c − 1, whose cells are in the rows j + 1 and j + 2.
        chunks_mut(&mut work.fy, nx + 2, |j, row| {
            for (c, slot) in row.iter_mut().enumerate() {
                let first = j * wide + c + 1;
                *slot = self.flux(f.by[j * nx + self.inside(0, c, 1)], std::array::from_fn(|k| along_y(&states[first + k * wide])));
            }
        });
        // E_z is minus the flux of B_y along x, and the flux of Bₓ along y.
        let (fx, fy) = (&work.fx, &work.fy);
        let middle = |c: usize, r: usize| {
            let w = &states[(r + 1) * wide + c + 1];
            w[2] * w[5] - w[1] * w[6]
        };
        let from = |mass: f64, before: f64, after: f64| {
            if mass > 0.0 {
                before
            } else if mass < 0.0 {
                after
            } else {
                0.5 * (before + after)
            }
        };
        chunks_mut(&mut work.electric, nx + 1, |j, row| {
            for (i, slot) in row.iter_mut().enumerate() {
                // The sides below and above the corner, and before and after it.
                let (below, above) = (&fx[j * (nx + 1) + i], &fx[(j + 1) * (nx + 1) + i]);
                let (before, after) = (&fy[j * (nx + 2) + i], &fy[j * (nx + 2) + i + 1]);
                let (eb, ea) = (-below[5], -above[5]);
                let (el, er) = (before[6], after[6]);
                let [[bl, br], [al, ar]] = [[middle(i, j), middle(i + 1, j)], [middle(i, j + 1), middle(i + 1, j + 1)]];
                // Half the change of E from the sides to the corner, from each of the four, on the side the gas comes from.
                let up = from(below[0], el - bl, er - br);
                let down = from(above[0], el - al, er - ar);
                let right = from(before[0], eb - bl, ea - al);
                let left = from(after[0], eb - br, ea - ar);
                *slot = 0.25 * (eb + ea + el + er + up + down + right + left);
            }
        });
    }

    /// `f` a `step` of time further by the fluxes.
    fn advance(&self, f: &Fields, work: &Work, step: f64, to: &mut Fields) {
        let nx = self.n[0];
        let (kx, ky) = (step / self.cell[0], step / self.cell[1]);
        let (fx, fy, electric) = (&work.fx, &work.fy, &work.electric);
        chunks_mut(&mut to.cells, nx, |j, row| {
            for (i, slot) in row.iter_mut().enumerate() {
                let (l, r) = (&fx[(j + 1) * (nx + 1) + i], &fx[(j + 1) * (nx + 1) + i + 1]);
                let (b, t) = (&fy[j * (nx + 2) + i + 1], &fy[(j + 1) * (nx + 2) + i + 1]);
                let q = &f.cells[j * nx + i];
                // The parts of the two fluxes in the order of a cell's.
                const X: [usize; 6] = [0, 1, 2, 3, 4, 6];
                const Y: [usize; 6] = [0, 3, 1, 2, 4, 5];
                *slot = std::array::from_fn(|k| q[k] - kx * (r[X[k]] - l[X[k]]) - ky * (t[Y[k]] - b[Y[k]]));
            }
        });
        chunks_mut(&mut to.bx, nx + 1, |j, row| {
            for (i, slot) in row.iter_mut().enumerate() {
                *slot = f.bx[j * (nx + 1) + i] - ky * (electric[(j + 1) * (nx + 1) + i] - electric[j * (nx + 1) + i]);
            }
        });
        chunks_mut(&mut to.by, nx, |j, row| {
            for (i, slot) in row.iter_mut().enumerate() {
                *slot = f.by[j * nx + i] + kx * (electric[j * (nx + 1) + i + 1] - electric[j * (nx + 1) + i]);
            }
        });
    }

    /// The states of the rectangle's own cells.
    fn own<'a>(&self, work: &'a Work) -> impl Iterator<Item = &'a State> + use<'a> {
        let (nx, ny, wide) = (self.n[0], self.n[1], self.n[0] + 2 * PAST);
        (0..ny).flat_map(move |j| work.states[(j + PAST) * wide + PAST..][..nx].iter())
    }

    fn energies(&self, work: &Work, time: f64) -> Energies {
        let area = self.cell[0] * self.cell[1];
        self.own(work).fold(Energies { time, ..Energies::default() }, |e, w| Energies {
            time,
            kinetic: e.kinetic + 0.5 * w[0] * (w[1] * w[1] + w[2] * w[2] + w[3] * w[3]) * area,
            internal: e.internal + w[4] / (self.gamma - 1.0) * area,
            magnetic: e.magnetic + 0.5 * (w[5] * w[5] + w[6] * w[6] + w[7] * w[7]) * area,
        })
    }

    fn divergence(&self, f: &Fields) -> f64 {
        let [nx, ny] = self.n;
        let [dx, dy] = self.cell;
        let most = f.bx.iter().map(|b| b.abs() * dy).chain(f.by.iter().map(|b| b.abs() * dx)).fold(0.0, f64::max);
        let net = (0..ny).flat_map(|j| (0..nx).map(move |i| (i, j))).map(|(i, j)| {
            let x = f.bx[j * (nx + 1) + i + 1] - f.bx[j * (nx + 1) + i];
            let y = f.by[(j + 1) * nx + i] - f.by[j * nx + i];
            (x * dy + y * dx).abs()
        });
        let net = net.fold(0.0, f64::max);
        if most > 0.0 { net / most } else { 0.0 }
    }
}

/// The field and the gas at the start.
fn start(input: &PlasmaInput, grid: &Grid) -> Fields {
    let unit = VACUUM_PERMEABILITY.sqrt();
    let [nx, ny] = grid.n;
    let [dx, dy] = grid.cell;
    let background = &input.background;
    let share = |axis: usize, k: usize| {
        // The same number at both ends of a period.
        let k = if input.periodic[axis] { k % grid.n[axis] } else { k };
        k as f64 / grid.n[axis] as f64
    };
    // The waves' vector potential along z: that of A sin θ is (A/|∇θ|) cos θ.
    let potential = map(ny + 1, |j| {
        (0..=nx)
            .map(|i| {
                input
                    .field_waves
                    .iter()
                    .map(|w| {
                        let grow = [0, 1].map(|k| TAU * f64::from(w.turns.periods[k]) / input.size[k]);
                        w.amplitude[0] / unit / libm::hypot(grow[0], grow[1]) * libm::cos(w.turns.at(share(0, i), share(1, j)))
                    })
                    .sum::<f64>()
            })
            .collect::<Vec<f64>>()
    });
    let [x, y, z] = background.magnetic.map(|b| b / unit);
    let bx = (0..ny).flat_map(|j| (0..=nx).map(move |i| (i, j))).map(|(i, j)| x + (potential[j + 1][i] - potential[j][i]) / dy).collect();
    let by: Vec<f64> = (0..=ny).flat_map(|j| (0..nx).map(move |i| (i, j))).map(|(i, j)| y - (potential[j][i + 1] - potential[j][i]) / dx).collect();
    let mut f = Fields { cells: vec![[0.0; 6]; nx * ny], bx, by };
    let (bx, by) = (&f.bx, &f.by);
    let gas = Gas { gamma: input.heat_ratio, along: 0.0 };
    chunks_mut(&mut f.cells, nx, |j, row| {
        for (i, slot) in row.iter_mut().enumerate() {
            let mut sum = [0.0; 7];
            let mut field = 0.0;
            for sample in 0..SAMPLES * SAMPLES {
                let at = |k: usize, n: usize| k as f64 + (n as f64 + 0.5) / SAMPLES as f64;
                let (px, py) = (at(i, sample % SAMPLES), at(j, sample / SAMPLES));
                let (sx, sy) = (px / nx as f64, py / ny as f64);
                let here = input.regions.iter().rev().find(|r| r.shape.holds(px * dx, py * dy));
                let (density, pressure, mut v) =
                    here.map_or((background.density, background.pressure, background.velocity), |r| (r.density, r.pressure, r.velocity));
                for w in &input.velocity_waves {
                    let sine = libm::sin(w.turns.at(sx, sy));
                    v = std::array::from_fn(|k| v[k] + w.amplitude[k] * sine);
                }
                let q = gas.conserved(&[density, v[0], v[1], v[2], pressure, 0.0, 0.0]);
                sum = std::array::from_fn(|k| sum[k] + q[k]);
                field += z + input.field_waves.iter().map(|w| w.amplitude[1] / unit * libm::sin(w.turns.at(sx, sy))).sum::<f64>();
            }
            let part = 1.0 / (SAMPLES * SAMPLES) as f64;
            let [r, mx, my, mz, e, ..] = sum.map(|q| q * part);
            let field = field * part;
            let x = 0.5 * (bx[j * (nx + 1) + i] + bx[j * (nx + 1) + i + 1]);
            let y = 0.5 * (by[j * nx + i] + by[(j + 1) * nx + i]);
            *slot = [r, mx, my, mz, e + 0.5 * (x * x + y * y + field * field), field];
        }
    });
    f
}

fn check(input: &PlasmaInput) -> Result<()> {
    let bad = |m: String| Err(Error::Invalid(m));
    let positive = |v: f64| v > 0.0 && v.is_finite();
    let states = std::iter::once((input.background.density, input.background.pressure, input.background.velocity))
        .chain(input.regions.iter().map(|r| (r.density, r.pressure, r.velocity)));
    for (density, pressure, velocity) in states {
        if !(positive(density) && positive(pressure) && velocity.iter().all(|v| v.is_finite())) {
            return bad("every density and pressure must be positive, and every velocity finite".into());
        }
    }
    if input.background.magnetic.iter().any(|b| !b.is_finite()) {
        return bad("the magnetic field must be finite".into());
    }
    if !(input.heat_ratio > 1.0 && input.heat_ratio <= 10.0) {
        return bad(format!("the ratio of the specific heats is above 1, and at most 10, got {}", input.heat_ratio));
    }
    if !(positive(input.size[0]) && positive(input.size[1]) && positive(input.duration)) {
        return bad("the size and the duration must be positive".into());
    }
    let [nx, ny] = input.cells;
    if !(CELLS.contains(&nx) && CELLS.contains(&ny) && nx * ny <= MAX_CELLS) {
        return bad(format!("a plane has {} to {} cells each way and at most {MAX_CELLS} in all, got {nx} × {ny}", CELLS.start(), CELLS.end()));
    }
    if input.regions.len() > MAX_REGIONS || input.velocity_waves.len() > MAX_WAVES || input.field_waves.len() > MAX_WAVES {
        return Err(Error::Limit(format!("a plasma has at most {MAX_REGIONS} regions, and {MAX_WAVES} waves of the velocity and of the field")));
    }
    for r in &input.regions {
        let (at, size) = match r.shape {
            Shape::Rectangle { corner, size } => (corner, size),
            Shape::Circle { centre, radius } => (centre, [radius; 2]),
        };
        if !(at.iter().all(|x| x.is_finite()) && size.iter().all(|s| positive(*s))) {
            return bad("a region needs a finite place and a positive size".into());
        }
    }
    let turns = input.velocity_waves.iter().map(|w| (w.turns, w.amplitude.iter().all(|a| a.is_finite())));
    for (t, finite) in turns.chain(input.field_waves.iter().map(|w| (w.turns, w.amplitude.iter().all(|a| a.is_finite())))) {
        if !(finite && t.phase.is_finite()) {
            return bad("a wave's amplitude and phase must be finite".into());
        }
        if t.periods == [0, 0] || t.periods.iter().any(|m| !(-MAX_PERIODS..=MAX_PERIODS).contains(m)) {
            return bad(format!("a wave has up to {MAX_PERIODS} periods along each side, and one or more along one of them"));
        }
        // Nyquist's limit: a shorter wave shows on the cells as a longer one, or as no wave at all.
        if t.periods.iter().zip(input.cells).any(|(m, n)| 2 * m.unsigned_abs() as usize > n) {
            return bad(format!("a wave needs two cells or more for each period: {:?} periods on {nx} × {ny} cells", t.periods));
        }
    }
    if input.gauges.len() > MAX_GAUGES || !(2..=MAX_READINGS).contains(&input.readings) {
        return Err(Error::Limit(format!("a plasma has at most {MAX_GAUGES} gauges, with 2 to {MAX_READINGS} readings")));
    }
    if !positive(input.duration / (input.readings - 1) as f64) {
        return bad("the duration must be long enough to give distinct readings".into());
    }
    if input.gauges.iter().any(|p| (0..2).any(|k| !(0.0..=input.size[k]).contains(&p[k]))) {
        return bad("the gauges must be in the rectangle".into());
    }
    Ok(())
}

/// Follow the plasma from its start for the duration.
pub fn solve_plasma(input: &PlasmaInput) -> Result<PlasmaResult> {
    check(input)?;
    let unit = VACUUM_PERMEABILITY.sqrt();
    let [nx, ny] = input.cells;
    let cell = [input.size[0] / nx as f64, input.size[1] / ny as f64];
    let grid = Grid { n: input.cells, cell, periodic: input.periodic, gamma: input.heat_ratio };
    let state =
        |w: &State| GasState { density: w[0], pressure: w[4], velocity: [w[1], w[2], w[3]], magnetic: [w[5] * unit, w[6] * unit, w[7] * unit] };
    let mut now = start(input, &grid);
    let (mut first, mut second) = (now.clone(), now.clone());
    let wide = nx + 2 * PAST;
    let mut work = Work {
        states: vec![[0.0; 8]; wide * (ny + 2 * PAST)],
        fx: vec![[0.0; 7]; (nx + 1) * (ny + 2)],
        fy: vec![[0.0; 7]; (nx + 2) * (ny + 1)],
        electric: vec![0.0; (nx + 1) * (ny + 1)],
    };
    let mass = |f: &Fields| f.cells.iter().map(|q| q[0]).sum::<f64>() * cell[0] * cell[1];
    let before = mass(&now);
    let places: Vec<usize> = input
        .gauges
        .iter()
        .map(|p| {
            let [i, j] = [0, 1].map(|k| ((p[k] / cell[k]) as usize).min(input.cells[k] - 1));
            (j + PAST) * wide + i + PAST
        })
        .collect();
    let mut gauges: Vec<Vec<Reading>> = places.iter().map(|_| Vec::new()).collect();
    let mut energies = Vec::new();
    let mut read = |work: &Work, time: f64| {
        for (place, readings) in places.iter().zip(&mut gauges) {
            readings.push(Reading { time, state: state(&work.states[*place]) });
        }
        energies.push(grid.energies(work, time));
    };
    grid.read(&now, 0.0, &mut work)?;
    read(&work, 0.0);
    let apart = input.duration / (input.readings - 1) as f64;
    let (mut time, mut steps, mut due) = (0.0, 0usize, 1usize);
    while time < input.duration {
        progress::check()?;
        let (share, fastest) = grid.swiftest(&work);
        if !(fastest <= SLOW * SPEED_OF_LIGHT) {
            return Err(Error::NotSupported(format!(
                "waves faster than a tenth of the speed of light (here {fastest:.3e} m/s): the equations are not relativistic"
            )));
        }
        let left = input.duration - time;
        let whole = COURANT / share;
        let all = steps as f64 + left / whole;
        if all * (nx * ny) as f64 > MAX_WORK {
            return Err(Error::Limit(format!(
                "{all:.1e} steps of {nx} × {ny} cells: more than {MAX_WORK:.0e} cells times steps; shorten the duration or take fewer cells"
            )));
        }
        let last = left <= whole;
        let step = if last { left } else { whole };
        grid.fluxes(&now, &mut work);
        grid.advance(&now, &work, step, &mut first);
        grid.read(&first, time + step, &mut work)?;
        grid.fluxes(&first, &mut work);
        grid.advance(&first, &work, step, &mut second);
        for (q, s) in now.cells.iter_mut().zip(&second.cells) {
            *q = std::array::from_fn(|k| 0.5 * (q[k] + s[k]));
        }
        for (q, s) in now.bx.iter_mut().zip(&second.bx).chain(now.by.iter_mut().zip(&second.by)) {
            *q = 0.5 * (*q + s);
        }
        time = if last { input.duration } else { time + step };
        steps += 1;
        grid.read(&now, time, &mut work)?;
        // The last step may have carried the waves past the limit: the state it leaves is checked as before each step.
        let (_, fastest) = grid.swiftest(&work);
        if !(fastest <= SLOW * SPEED_OF_LIGHT) {
            return Err(Error::NotSupported(format!(
                "waves faster than a tenth of the speed of light (here {fastest:.3e} m/s): the equations are not relativistic"
            )));
        }
        if last || time >= due as f64 * apart {
            read(&work, time);
            due = (time / apart).min(input.readings as f64) as usize + 1;
        }
    }
    Ok(PlasmaResult {
        cell,
        state: grid.own(&work).map(state).collect(),
        gauges,
        energies,
        mass: [before, mass(&now)],
        divergence: grid.divergence(&now),
        steps,
    })
}
