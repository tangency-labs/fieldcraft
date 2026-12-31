//! Ultrasound in a cross-section: elastic and acoustic waves in two dimensions, on a regular grid whose cells are solid,
//! liquid or empty.
//!
//! The body is long across the section (plane strain) and linear, isotropic in each part and without damping:
//! ρ ∂**v**/∂t = ∇·**σ** + **f**, ∂**σ**/∂t = λ(∇·**v**)**I** + μ(∇**v** + ∇**v**ᵀ). A liquid has μ = 0, and a hole has neither
//! stiffness nor mass.
//!
//! **Method.** The velocities are on the cells' sides, the normal stresses in their middles and the shear stress at
//! their corners, a half step apart in time (J. Virieux, Geophysics 51:889–901, 1986). The material at each comes from
//! integrating the equations over the volume about it (the elastodynamic finite integration technique: P. Fellinger, R. Marklein,
//! K. J. Langenberg, S. Klaholz, Wave Motion 21:47–66, 1995): the mean of the density over the two cells of a side, and
//! the harmonic mean of μ over the four of a corner (P. Moczo, J. Kristek, V. Vavryčuk, R. J. Archuleta, L. Halada, Bull. Seismol.
//! Soc. Am. 92:3042–3066, 2002), which is 0 beside a liquid or a hole. So the faces between solids, liquids and holes need no
//! conditions of their own.
//!
//! **Stability.** With c the fastest wave's speed anywhere, the steps may be as long as 1/(c√(1/hₓ² + 1/h_y²)), whatever the
//! arrangement of the cells. Share each side's mass between its two cells and each corner's shear energy among its four (the
//! harmonic mean is the least that a sharing can give); then the energy of a cell alone is at most
//! 4c²(1/hₓ² + 1/h_y²)/2 times its mass's, by Cauchy and Schwarz's inequality with λ + 2μ = ρc², and so is that of the sum.
//! The steps keep the energy ½ρ**v**² + ½**σ**ₙ:C⁻¹:**σ**ₙ₊₁ exactly but for the source's work.
//!
//! **Open sides** end in a convolutional perfectly matched layer (J. A. Roden, S. D. Gedney, Microw. Opt. Technol. Lett.
//! 27:334–339, 2000; D. Komatitsch, R. Martin, Geophysics 72:SM155–SM167, 2007).

use std::f64::consts::PI;

use fieldcraft_model::progress;

use crate::{Error, Result};

/// Most cells of a grid, its absorbing layers included.
pub const MAX_CELLS: f64 = 4e6;
/// Most cells times steps.
pub const MAX_WORK: f64 = 4e10;
pub const MAX_REGIONS: usize = 1000;
pub const MAX_SENSORS: usize = 100;
/// Most readings of a sensor.
pub const MAX_READINGS: usize = 20_000;
/// Most points each way of the final picture.
pub const MAX_PICTURE: usize = 500;
/// Cells in the shortest wavelength.
pub const RESOLUTION: std::ops::RangeInclusive<usize> = 5..=200;
/// Most cycles of a burst.
pub const MAX_CYCLES: f64 = 1000.0; // unit-factors: a cap, not a conversion

/// The share of the longest stable step that is taken.
const COURANT: f64 = 0.9;
/// Cells of an absorbing layer, and the share of a wave straight at it that comes back: F. Collino and C. Tsogka's choice for
/// 20 cells (Geophysics 66:294–307, 2001).
const LAYER: usize = 20;
const REFLECTED: f64 = 1e-4;
/// Fewest cells each way.
const FEWEST: usize = 4;
/// Rows of the grid that one task takes.
const ROWS: usize = 8;

/// What fills a part of the section.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Medium {
    /// kg/m³.
    pub density: f64,
    /// The speeds of longitudinal and of shear waves, m/s; the latter is 0 in a liquid.
    pub longitudinal: f64,
    pub shear: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Shape {
    /// From its lower left corner.
    Rectangle { corner: [f64; 2], size: [f64; 2] },
    /// The first radius is at `angle`, radians, from x.
    Ellipse { centre: [f64; 2], radii: [f64; 2], angle: f64 },
}

impl Shape {
    fn holds(&self, x: f64, y: f64) -> bool {
        match self {
            Shape::Rectangle { corner, size } => (corner[0]..corner[0] + size[0]).contains(&x) && (corner[1]..corner[1] + size[1]).contains(&y),
            Shape::Ellipse { centre, radii, angle } => {
                let (dx, dy, s, c) = (x - centre[0], y - centre[1], libm::sin(*angle), libm::cos(*angle));
                let (u, v) = ((dx * c + dy * s) / radii[0], (dy * c - dx * s) / radii[1]);
                u * u + v * v < 1.0
            }
        }
    }

    fn is_good(&self) -> bool {
        let (place, extent, angle) = match self {
            Shape::Rectangle { corner, size } => (corner, size, 0.0),
            Shape::Ellipse { centre, radii, angle } => (centre, radii, *angle),
        };
        place.iter().all(|v| v.is_finite()) && extent.iter().all(|v| *v > 0.0 && v.is_finite()) && angle.is_finite()
    }
}

/// A part of the section with its own medium, or a hole where that is none.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Region {
    pub shape: Shape,
    pub medium: Option<Medium>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    Free,
    /// The section goes on without end.
    Absorbing,
    /// The section's mirror image is beyond it.
    Symmetry,
}

/// Indices of the sides in [`WaveInput::sides`].
pub const LEFT: usize = 0;
pub const RIGHT: usize = 1;
pub const BOTTOM: usize = 2;
pub const TOP: usize = 3;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Source {
    /// A pressure, Pa, on a free side between two distances along it from the lower left corner.
    Pressure { side: usize, from: f64, to: f64, amplitude: f64 },
    /// A force per length across the section, N/m, at a point.
    Force { at: [f64; 2], force: [f64; 2] },
}

#[derive(Debug, Clone, PartialEq)]
pub struct WaveInput {
    /// Of the section, whose lower left corner is at 0, m.
    pub size: [f64; 2],
    pub medium: Medium,
    /// Later ones cover earlier ones.
    pub regions: Vec<Region>,
    /// Left, right, bottom and top.
    pub sides: [Side; 4],
    pub source: Source,
    /// Of the source's tone burst in Hann's window, Hz, and its cycles.
    pub frequency: f64,
    pub cycles: f64,
    /// s.
    pub duration: f64,
    /// Where the waves are read, m.
    pub sensors: Vec<[f64; 2]>,
    /// Least number of cells in the shortest wavelength at the burst's frequency.
    pub resolution: usize,
    /// Most readings of each sensor.
    pub readings: usize,
    /// Most points each way of the final picture; none at 0.
    pub picture: usize,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Trace {
    /// At [`WaveResult::time`], m/s.
    pub velocity: Vec<[f64; 2]>,
    /// In a liquid, Pa.
    pub pressure: Option<Vec<f64>>,
    /// The largest speed of all steps, m/s, and its time, s.
    pub peak: [f64; 2],
}

/// The speeds at the end, a row for each `y`; 0 in a hole.
#[derive(Debug, Clone, PartialEq)]
pub struct WavePicture {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub speed: Vec<Vec<f64>>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct WaveResult {
    /// Without the absorbing layers, and the size of one, m.
    pub cells: [usize; 2],
    pub cell: [f64; 2],
    pub steps: usize,
    pub step: f64,
    /// Of the shortest wave at the burst's frequency, m.
    pub wavelength: f64,
    /// How much slower than it should be the grid makes that wave where it is slowest, along the longer side of a cell, as a share.
    pub slowing: f64,
    /// The source's work, and what is left of it in the section and its layers at the end, J/m.
    pub work: f64,
    pub energy: f64,
    pub time: Vec<f64>,
    pub sensors: Vec<Trace>,
    pub picture: Option<WavePicture>,
}

/// What a row of the grid is made of. Every row has an empty cell before its first and two after its last, and the grid has
/// such rows, so that column c is cell c − 1. Sides and corners go by the cell above and to the right of them.
#[derive(Clone, Default)]
struct Media {
    /// The mean densities at the vertical and the horizontal sides.
    mass: [Vec<f64>; 2],
    /// The step over that; 0 where nothing moves.
    ease: [Vec<f64>; 2],
    /// λ + 2μ, λ and the corners' μ, times the step.
    wave: Vec<f64>,
    lame: Vec<f64>,
    shear: Vec<f64>,
}

/// The absorbing layers' memories of a row: of two changes along x in its columns there, and of two along y if the row is there.
type Memory = [Vec<f64>; 4];

struct Motion {
    x: Vec<f64>,
    y: Vec<f64>,
    memory: Memory,
}

#[derive(Clone)]
struct Stress {
    xx: Vec<f64>,
    yy: Vec<f64>,
    xy: Vec<f64>,
    memory: Memory,
}

/// The memory's decay and gain in a step.
type Fade = [f64; 2];

/// The absorbing layers along one axis, by column or row.
struct Layers {
    /// At the cells' sides and at their middles.
    side: Vec<Fade>,
    middle: Vec<Fade>,
    /// Which are in a layer.
    held: Vec<usize>,
}

impl Layers {
    /// `n` cells of size `h`, with a layer before and after.
    fn new(n: usize, h: f64, ends: [bool; 2], fastest: f64, frequency: f64, step: f64) -> Layers {
        let thick = LAYER as f64;
        let most = -3.0 * fastest * libm::log(REFLECTED) / (2.0 * thick * h);
        let fade = |at: f64| -> Fade {
            let before = if ends[0] { (thick - at) / thick } else { 0.0 };
            let after = if ends[1] { (at - (n as f64 - thick)) / thick } else { 0.0 };
            let depth = before.max(after).min(1.0);
            if depth <= 0.0 {
                return [0.0; 2];
            }
            let (damping, shift) = (most * depth * depth, PI * frequency * (1.0 - depth));
            let decay = libm::exp(-(damping + shift) * step);
            [decay, damping / (damping + shift) * (decay - 1.0)]
        };
        // Column 0 is before the first cell.
        let of = |shift: f64| -> Vec<Fade> { (0..n + 3).map(|c| if c == 0 { [0.0; 2] } else { fade((c - 1) as f64 + shift) }).collect() };
        let (side, middle) = (of(0.0), of(0.5));
        let held = (1..=n + 1).filter(|c| [&side, &middle].iter().any(|f| f.get(*c).is_some_and(|f| f[0] > 0.0))).collect();
        Layers { side, middle, held }
    }
}

/// A place in the grid's arrays and its weight.
#[derive(Clone, Copy)]
struct Spot {
    row: usize,
    column: usize,
    weight: f64,
}

struct Grid {
    /// With the layers.
    cells: [usize; 2],
    cell: [f64; 2],
    /// Cells of the layers before the section.
    offset: [usize; 2],
    media: Vec<Media>,
    layers: [Layers; 2],
}

impl Grid {
    /// The spots that a value at `point` comes from, linearly, where `good` says they count: velocities along `axis`, or
    /// the cells' middles without one.
    fn spots(&self, point: [f64; 2], axis: Option<usize>, good: impl Fn(&Media, usize) -> bool) -> Vec<Spot> {
        let [(i, u), (j, v)] = [0, 1].map(|k| {
            let (shift, last) = if axis == Some(k) { (0.0, self.cells[k]) } else { (0.5, self.cells[k] - 1) };
            let at = (point[k] / self.cell[k] + self.offset[k] as f64 - shift).clamp(0.0, last as f64);
            let first = (at as usize).min(last - 1);
            (first, at - first as f64)
        });
        let mut spots: Vec<Spot> = [(0, 0, (1.0 - u) * (1.0 - v)), (1, 0, u * (1.0 - v)), (0, 1, (1.0 - u) * v), (1, 1, u * v)]
            .into_iter()
            .map(|(a, b, weight)| Spot { row: j + b + 1, column: i + a + 1, weight })
            .filter(|s| s.weight > 0.0 && self.media.get(s.row).is_some_and(|m| good(m, s.column)))
            .collect();
        let sum: f64 = spots.iter().map(|s| s.weight).sum();
        spots.iter_mut().for_each(|s| s.weight /= sum);
        spots
    }

    /// A step of the velocities of row `r`, but for the source.
    fn move_row(&self, r: usize, stress: &[Stress], to: &mut Motion) {
        let (m, s, above, below) = (&self.media[r], &stress[r], &stress[r + 1], &stress[r - 1]);
        let ([bx, by], [hx, hy]) = (&m.ease, self.cell.map(f64::recip));
        for c in 1..=self.cells[0] + 1 {
            to.x[c] += bx[c] * ((s.xx[c] - s.xx[c - 1]) * hx + (above.xy[c] - s.xy[c]) * hy);
            to.y[c] += by[c] * ((s.xy[c + 1] - s.xy[c]) * hx + (s.yy[c] - below.yy[c]) * hy);
        }
        let [along, up] = &self.layers;
        let [p, q, u, v] = &mut to.memory;
        for ((c, p), q) in along.held.iter().zip(p).zip(q) {
            let c = *c;
            *p = remember(along.side[c], *p, s.xx[c] - s.xx[c - 1]);
            *q = remember(along.middle[c], *q, s.xy[c + 1] - s.xy[c]);
            to.x[c] += bx[c] * *p * hx;
            to.y[c] += by[c] * *q * hx;
        }
        for (c, (u, v)) in u.iter_mut().zip(v).enumerate().skip(1).take(self.cells[0] + 1) {
            *u = remember(up.middle[r], *u, above.xy[c] - s.xy[c]);
            *v = remember(up.side[r], *v, s.yy[c] - below.yy[c]);
            to.x[c] += bx[c] * *u * hy;
            to.y[c] += by[c] * *v * hy;
        }
    }

    /// A step of the stresses of row `r`.
    fn strain_row(&self, r: usize, motion: &[Motion], to: &mut Stress) {
        let (m, v, above, below) = (&self.media[r], &motion[r], &motion[r + 1], &motion[r - 1]);
        let [hx, hy] = self.cell.map(f64::recip);
        for c in 1..=self.cells[0] + 1 {
            let (ex, ey) = ((v.x[c + 1] - v.x[c]) * hx, (above.y[c] - v.y[c]) * hy);
            to.xx[c] += m.wave[c] * ex + m.lame[c] * ey;
            to.yy[c] += m.lame[c] * ex + m.wave[c] * ey;
            to.xy[c] += m.shear[c] * ((v.x[c] - below.x[c]) * hy + (v.y[c] - v.y[c - 1]) * hx);
        }
        let [along, up] = &self.layers;
        let [p, q, s, t] = &mut to.memory;
        for ((c, p), q) in along.held.iter().zip(p).zip(q) {
            let c = *c;
            *p = remember(along.middle[c], *p, v.x[c + 1] - v.x[c]);
            *q = remember(along.side[c], *q, v.y[c] - v.y[c - 1]);
            to.xx[c] += m.wave[c] * *p * hx;
            to.yy[c] += m.lame[c] * *p * hx;
            to.xy[c] += m.shear[c] * *q * hx;
        }
        for (c, (s, t)) in s.iter_mut().zip(t).enumerate().skip(1).take(self.cells[0] + 1) {
            *s = remember(up.middle[r], *s, above.y[c] - v.y[c]);
            *t = remember(up.side[r], *t, v.x[c] - below.x[c]);
            to.xx[c] += m.lame[c] * *s * hy;
            to.yy[c] += m.wave[c] * *s * hy;
            to.xy[c] += m.shear[c] * *t * hy;
        }
    }

    /// The energy with the stresses a half step before and after the velocities, J/m.
    fn energy(&self, motion: &[Motion], before: &[Stress], after: &[Stress], step: f64) -> f64 {
        let over = |a: f64, b: f64| if b > 0.0 { a / b } else { 0.0 };
        let mut sum = 0.0;
        for (((m, v), s), t) in self.media.iter().zip(motion).zip(before).zip(after) {
            for c in 0..m.wave.len() {
                sum += m.mass[0][c] * v.x[c] * v.x[c] + m.mass[1][c] * v.y[c] * v.y[c];
                // By the mean and the half difference of the normal stresses.
                let half = |s: &Stress, sign: f64| 0.5 * (s.xx[c] + sign * s.yy[c]);
                let parts = over(2.0 * half(s, 1.0) * half(t, 1.0), m.wave[c] + m.lame[c])
                    + over(2.0 * half(s, -1.0) * half(t, -1.0), m.wave[c] - m.lame[c])
                    + over(s.xy[c] * t.xy[c], m.shear[c]);
                sum += step * parts;
            }
        }
        0.5 * sum * self.cell[0] * self.cell[1]
    }
}

/// The memory after a step with the change `d`.
fn remember([decay, gain]: Fade, memory: f64, d: f64) -> f64 {
    decay * memory + gain * d
}

/// A burst of `cycles` in Hann's window, between −1 and 1.
fn burst(frequency: f64, cycles: f64, time: f64) -> f64 {
    let phase = 2.0 * PI * frequency * time;
    if (0.0..cycles).contains(&(frequency * time)) { 0.5 * (1.0 - libm::cos(phase / cycles)) * libm::sin(phase) } else { 0.0 }
}

fn check(input: &WaveInput) -> Result<()> {
    let bad = |m: String| Err(Error::Invalid(m));
    if !input.size.iter().all(|v| *v > 0.0 && v.is_finite()) {
        return bad("the section's size must be positive".into());
    }
    if input.regions.len() > MAX_REGIONS || input.sensors.len() > MAX_SENSORS {
        return Err(Error::Limit(format!("at most {MAX_REGIONS} regions and {MAX_SENSORS} sensors")));
    }
    for m in std::iter::once(&input.medium).chain(input.regions.iter().filter_map(|r| r.medium.as_ref())) {
        if !(m.density > 0.0 && m.density.is_finite() && m.longitudinal > 0.0 && m.longitudinal.is_finite()) {
            return bad("every medium needs a positive density and a positive longitudinal wave speed".into());
        }
        // λ + μ, the stiffness to a change of area, is above 0.
        if !(m.shear >= 0.0 && m.shear < m.longitudinal) {
            return bad(format!("a shear wave ({} m/s) is slower than a longitudinal one ({} m/s)", m.shear, m.longitudinal));
        }
    }
    if input.regions.iter().any(|r| !r.shape.is_good()) {
        return bad("every region needs a place and positive sizes".into());
    }
    if !(input.frequency > 0.0 && input.frequency.is_finite() && input.duration > 0.0 && input.duration.is_finite()) {
        return bad("the frequency and the duration must be positive".into());
    }
    if !(input.cycles >= 1.0 && input.cycles <= MAX_CYCLES) {
        return bad(format!("a burst has 1 to {MAX_CYCLES} cycles, got {}", input.cycles));
    }
    if !RESOLUTION.contains(&input.resolution) {
        return bad(format!("a wavelength takes {} to {} cells, got {}", RESOLUTION.start(), RESOLUTION.end(), input.resolution));
    }
    if !(2..=MAX_READINGS).contains(&input.readings) || input.picture > MAX_PICTURE {
        return Err(Error::Limit(format!("2 to {MAX_READINGS} readings, and a picture of at most {MAX_PICTURE} points each way")));
    }
    let inside = |p: &[f64; 2]| p.iter().zip(&input.size).all(|(x, l)| (0.0..=*l).contains(x));
    if !input.sensors.iter().all(inside) {
        return bad("the sensors must be in the section".into());
    }
    match &input.source {
        Source::Pressure { side, from, to, amplitude } => {
            let Some(kind) = input.sides.get(*side) else { return bad("no such side".into()) };
            if *kind != Side::Free {
                return bad("the source's pressure needs a free side".into());
            }
            let long = input.size[if *side == LEFT || *side == RIGHT { 1 } else { 0 }];
            if !(*from >= 0.0 && from < to && *to <= long) {
                return bad("the source must be on its side, from a smaller to a larger distance".into());
            }
            if !amplitude.is_finite() || *amplitude == 0.0 {
                return bad("the source needs a pressure".into());
            }
        }
        Source::Force { at, force } => {
            if !inside(at) {
                return bad("the source must be in the section".into());
            }
            if !force.iter().all(|f| f.is_finite()) || *force == [0.0; 2] {
                return bad("the source needs a force".into());
            }
        }
    }
    Ok(())
}

/// The section's grid, and its time step and number of steps.
fn grid(input: &WaveInput, wavelength: f64) -> Result<(Grid, f64, usize)> {
    let wanted = wavelength / input.resolution as f64;
    let ends = |k: usize| [input.sides[2 * k], input.sides[2 * k + 1]].map(|s| s == Side::Absorbing);
    let around = [0, 1].map(|k| ends(k).map(|e| if e { LAYER } else { 0 }));
    let count = [0, 1].map(|k| (input.size[k] / wanted * (1.0 - 1e-10)).ceil().max(FEWEST as f64));
    let total = (count[0] + (around[0][0] + around[0][1]) as f64) * (count[1] + (around[1][0] + around[1][1]) as f64);
    if !(total <= MAX_CELLS) {
        return Err(Error::Limit(format!(
            "{total:.1e} cells of {wanted:.2e} m: more than {MAX_CELLS:.0e}; take a smaller section, a lower frequency or fewer cells in a wavelength"
        )));
    }
    let count = count.map(|n| n as usize);
    let cell = [input.size[0] / count[0] as f64, input.size[1] / count[1] as f64];
    let cells = [0, 1].map(|k| count[k] + around[k][0] + around[k][1]);
    let offset = [around[0][0], around[1][0]];
    // Where a layer goes on, so does what the section has at its side.
    let middle = |k: usize, c: usize| (c.saturating_sub(offset[k]).min(count[k] - 1) as f64 + 0.5) * cell[k];
    let at = |row: usize, column: usize| -> Option<Medium> {
        if row == 0 || column == 0 || row > cells[1] || column > cells[0] {
            return None;
        }
        let (x, y) = (middle(0, column - 1), middle(1, row - 1));
        input.regions.iter().rev().find(|r| r.shape.holds(x, y)).map_or(Some(input.medium), |r| r.medium)
    };
    let mut rows: Vec<Vec<Option<Medium>>> = Vec::new();
    for from in (0..cells[1] + 3).step_by(ROWS) {
        progress::check()?;
        let rest = (cells[1] + 3 - from).min(ROWS);
        rows.extend(fieldcraft_parallel::map(rest, |r| (0..cells[0] + 3).map(|c| at(from + r, c)).collect::<Vec<_>>()));
    }
    let fastest = rows.iter().flatten().flatten().map(|m| m.longitudinal).fold(0.0, f64::max);
    if fastest == 0.0 {
        return Err(Error::Invalid("the holes leave nothing of the section".into()));
    }
    let longest = COURANT / (fastest * libm::hypot(cell[0].recip(), cell[1].recip()));
    let steps = (input.duration / longest).ceil().max(1.0);
    let work = steps * total;
    if !(work <= MAX_WORK) {
        return Err(Error::Limit(format!(
            "{steps:.1e} steps of {total:.1e} cells: more than {MAX_WORK:.0e} cells times steps; shorten the duration or take fewer cells"
        )));
    }
    let step = input.duration / steps;
    let empty = vec![0.0; cells[0] + 3];
    let blank = || Media {
        mass: [empty.clone(), empty.clone()],
        ease: [empty.clone(), empty.clone()],
        wave: empty.clone(),
        lame: empty.clone(),
        shear: empty.clone(),
    };
    let still = |k: usize, c: usize| (c == 1 && input.sides[2 * k] != Side::Free) || (c == cells[k] + 1 && input.sides[2 * k + 1] != Side::Free);
    let mut media: Vec<Media> = (0..rows.len()).map(|_| blank()).collect();
    for (r, m) in media.iter_mut().enumerate().skip(1) {
        let (row, below) = (&rows[r], &rows[r - 1]);
        let density = |m: &Option<Medium>| m.map_or(0.0, |m| m.density);
        let stiff = |m: &Option<Medium>| m.map_or(0.0, |m| m.density * m.shear * m.shear);
        for c in 1..row.len() {
            for (k, other) in [&row[c - 1], &below[c]].into_iter().enumerate() {
                let mean = 0.5 * (density(&row[c]) + density(other));
                m.mass[k][c] = mean;
                m.ease[k][c] = if mean > 0.0 && !still(k, if k == 0 { c } else { r }) { step / mean } else { 0.0 };
            }
            if let Some(medium) = row[c] {
                let wave = medium.density * medium.longitudinal * medium.longitudinal;
                m.wave[c] = step * wave;
                m.lame[c] = step * (wave - 2.0 * stiff(&row[c]));
            }
            let four = [&row[c], &row[c - 1], &below[c], &below[c - 1]].map(stiff);
            m.shear[c] = if four.iter().all(|s| *s > 0.0) { step * 4.0 / four.iter().map(|s| s.recip()).sum::<f64>() } else { 0.0 };
        }
    }
    let layers = [0, 1].map(|k| Layers::new(cells[k], cell[k], ends(k), fastest, input.frequency, step));
    Ok((Grid { cells, cell, offset, media, layers }, step, steps as usize))
}

/// The medium at a point of the section, `None` in a hole; the last region that holds the point wins.
fn medium_at(input: &WaveInput, point: [f64; 2]) -> Option<Medium> {
    input.regions.iter().rev().find(|r| r.shape.holds(point[0], point[1])).map_or(Some(input.medium), |r| r.medium)
}

/// Where the source pushes, along which axis, and with what force per length at its peak.
fn push(input: &WaveInput, grid: &Grid) -> Result<Vec<(usize, Spot)>> {
    let mut spots = Vec::new();
    match &input.source {
        Source::Pressure { side, from, to, amplitude } => {
            // Across the side, and along it.
            let (k, along) = if *side == LEFT || *side == RIGHT { (0, 1) } else { (1, 0) };
            let first = *side == LEFT || *side == BOTTOM;
            let across = if first { 1 } else { grid.cells[k] + 1 };
            let force = if first { *amplitude } else { -*amplitude };
            for c in 1..=grid.cells[along] {
                let start = (c as f64 - 1.0 - grid.offset[along] as f64) * grid.cell[along];
                let covered = (*to).min(start + grid.cell[along]) - (*from).max(start);
                if covered > 0.0 {
                    let (row, column) = if k == 0 { (c, across) } else { (across, c) };
                    spots.push((k, Spot { row, column, weight: force * covered }));
                }
            }
        }
        Source::Force { at, force } => {
            if medium_at(input, *at).is_none() {
                return Err(Error::Invalid("the source is in a hole".into()));
            }
            for (k, force) in force.iter().enumerate().filter(|(_, f)| **f != 0.0) {
                let found = grid.spots(*at, Some(k), |m, c| m.ease[k][c] > 0.0);
                if found.is_empty() {
                    return Err(Error::Invalid("the source is in a hole, or pushes against a plane of symmetry".into()));
                }
                spots.extend(found.into_iter().map(|s| (k, Spot { weight: s.weight * force, ..s })));
            }
        }
    }
    spots.retain(|(k, s)| grid.media[s.row].ease[*k][s.column] > 0.0);
    if spots.is_empty() {
        return Err(Error::Invalid("the source is on a hole".into()));
    }
    Ok(spots)
}

/// Send a burst into the section and follow the waves.
pub fn solve_ultrasound(input: &WaveInput) -> Result<WaveResult> {
    check(input)?;
    let slowest = std::iter::once(&input.medium)
        .chain(input.regions.iter().filter_map(|r| r.medium.as_ref()))
        .map(|m| if m.shear > 0.0 { m.shear } else { m.longitudinal })
        .fold(f64::INFINITY, f64::min);
    let wavelength = slowest / input.frequency;
    let (grid, step, steps) = grid(input, wavelength)?;
    let source = push(input, &grid)?;
    let width = grid.cells[0] + 3;
    let memory = |r: usize| -> Memory {
        let (along, up) = (grid.layers[0].held.len(), if grid.layers[1].held.contains(&r) { width } else { 0 });
        [vec![0.0; along], vec![0.0; along], vec![0.0; up], vec![0.0; up]]
    };
    let rows = grid.media.len();
    let mut motion: Vec<Motion> = (0..rows).map(|r| Motion { x: vec![0.0; width], y: vec![0.0; width], memory: memory(r) }).collect();
    let mut stress: Vec<Stress> =
        (0..rows).map(|r| Stress { xx: vec![0.0; width], yy: vec![0.0; width], xy: vec![0.0; width], memory: memory(r) }).collect();
    let places = input
        .sensors
        .iter()
        .map(|at| {
            let velocity = [0, 1].map(|k| grid.spots(*at, Some(k), |m, c| m.mass[k][c] > 0.0));
            if medium_at(input, *at).is_none() || velocity.iter().any(Vec::is_empty) {
                return Err(Error::Invalid(format!("the sensor at ({}, {}) m is in a hole", at[0], at[1])));
            }
            // In a liquid the normal stresses are equal. The sensor's own medium decides, not its neighbours'.
            let liquid_here = medium_at(input, *at).is_some_and(|m| m.shear == 0.0);
            let liquid = if liquid_here { grid.spots(*at, None, |m, c| m.wave[c] > 0.0 && m.wave[c] == m.lame[c]) } else { Vec::new() };
            Ok((velocity, liquid))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut traces: Vec<Trace> =
        places.iter().map(|(_, liquid)| Trace { velocity: Vec::new(), pressure: (!liquid.is_empty()).then(Vec::new), peak: [0.0; 2] }).collect();
    let speed_along = |motion: &[Motion], k: usize, s: &Spot| {
        let row = &motion[s.row];
        if k == 0 { row.x[s.column] } else { row.y[s.column] }
    };
    let pressure = |stress: &[Stress], spots: &[Spot]| -> f64 {
        spots.iter().map(|s| -0.5 * s.weight * (stress[s.row].xx[s.column] + stress[s.row].yy[s.column])).sum()
    };
    let power = |motion: &[Motion]| -> f64 { source.iter().map(|(k, s)| s.weight * speed_along(motion, *k, s)).sum() };
    let area = grid.cell[0] * grid.cell[1];
    let every = steps.div_ceil(input.readings).max(1);
    let last_row = grid.cells[1] + 1;
    let (mut time, mut work, mut energy) = (Vec::new(), 0.0, 0.0);
    for n in 0..steps {
        progress::check()?;
        let strength = burst(input.frequency, input.cycles, n as f64 * step);
        let before = power(&motion);
        fieldcraft_parallel::chunks_mut(&mut motion, ROWS, |b, rows| {
            for (r, row) in rows.iter_mut().enumerate().map(|(i, row)| (b * ROWS + i, row)) {
                if (1..=last_row).contains(&r) {
                    grid.move_row(r, &stress, row);
                }
            }
        });
        for (k, s) in &source {
            let change = strength * s.weight * grid.media[s.row].ease[*k][s.column] / area;
            let row = &mut motion[s.row];
            let v = if *k == 0 { &mut row.x } else { &mut row.y };
            v[s.column] += change;
        }
        work += 0.5 * step * strength * (before + power(&motion));
        let is_read = n % every == 0;
        let pressures: Vec<f64> = if is_read { places.iter().map(|(_, liquid)| pressure(&stress, liquid)).collect() } else { Vec::new() };
        let kept = (n + 1 == steps).then(|| stress.clone());
        fieldcraft_parallel::chunks_mut(&mut stress, ROWS, |b, rows| {
            for (r, row) in rows.iter_mut().enumerate().map(|(i, row)| (b * ROWS + i, row)) {
                if (1..=last_row).contains(&r) {
                    grid.strain_row(r, &motion, row);
                }
            }
        });
        if let Some(kept) = kept {
            energy = grid.energy(&motion, &kept, &stress, step);
        }
        let now = (n as f64 + 0.5) * step;
        for ((velocity, _), trace) in places.iter().zip(&mut traces) {
            let v = [0, 1].map(|k| velocity[k].iter().map(|s| s.weight * speed_along(&motion, k, s)).sum::<f64>());
            let speed = libm::hypot(v[0], v[1]);
            if speed > trace.peak[0] {
                trace.peak = [speed, now];
            }
            if is_read {
                trace.velocity.push(v);
            }
        }
        if is_read {
            time.push(now);
            for (((_, liquid), trace), before) in places.iter().zip(&mut traces).zip(pressures) {
                if let Some(p) = &mut trace.pressure {
                    p.push(0.5 * (before + pressure(&stress, liquid)));
                }
            }
        }
    }
    // Along x or y a wave of the grid has sin(kh/2)/h = sin(ω step/2)/(c step).
    let slowing = grid.cell.iter().fold(0.0, |most: f64, h| {
        let sine = h / (slowest * step) * libm::sin(PI * input.frequency * step);
        most.max(1.0 - PI * input.frequency * h / (slowest * libm::asin(sine.min(1.0))))
    });
    let cells = [0, 1].map(|k| (input.size[k] / grid.cell[k]).round() as usize);
    let picture = (input.picture > 0).then(|| {
        // The cells in the middles of equal parts.
        let pick = |k: usize| -> Vec<usize> {
            let points = input.picture.min(cells[k]);
            (0..points).map(|i| (2 * i + 1) * cells[k] / (2 * points)).collect()
        };
        let (columns, lines) = (pick(0), pick(1));
        let speed = |j: usize, i: usize| {
            let (r, c) = (j + grid.offset[1] + 1, i + grid.offset[0] + 1);
            if grid.media[r].wave[c] > 0.0 {
                0.5 * libm::hypot(motion[r].x[c] + motion[r].x[c + 1], motion[r].y[c] + motion[r + 1].y[c])
            } else {
                0.0
            }
        };
        let middles = |k: usize, of: &[usize]| of.iter().map(|i| (*i as f64 + 0.5) * grid.cell[k]).collect();
        WavePicture {
            x: middles(0, &columns),
            y: middles(1, &lines),
            speed: lines.iter().map(|j| columns.iter().map(|i| speed(*j, *i)).collect()).collect(),
        }
    });
    // A force that is finite but huge can overflow in the arithmetic: such a run is an error, not a result of NaNs.
    let finite = |v: &[f64]| v.iter().all(|x| x.is_finite());
    let sound = finite(&[work, energy, slowing])
        && finite(&time)
        && traces.iter().all(|t| t.velocity.iter().all(|v| finite(v)) && t.pressure.iter().flatten().all(|p| p.is_finite()) && finite(&t.peak));
    if !sound {
        return Err(Error::Invalid("the wave overflows: the force is too large for these materials and sizes".into()));
    }
    Ok(WaveResult { cells, cell: grid.cell, steps, step, wavelength, slowing, work, energy, time, sensors: traces, picture })
}
