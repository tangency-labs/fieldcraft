//! Waves and instabilities of an electron plasma, by the Vlasov–Poisson equations in one dimension.
//!
//! The electrons are a density f(x, v, t) in space and velocity, without collisions, over ions that stand
//! still and balance their charge and their current:
//!
//! ∂f/∂t + v ∂f/∂x − (e/m) E ∂f/∂v = 0, ε₀ ∂E/∂x = e (n₀ − ∫ f dv).
//!
//! The plasma is periodic, one wavelength long. It starts as Maxwellian beams, their densities changed by
//! 1 + a cos kx.
//!
//! **Method.** Moving f along x and along v are each a shift of a row by one distance, so a step is half a
//! shift in x, the field, a whole shift in v and half a shift in x (C. Z. Cheng, G. Knorr, *The integration
//! of the Vlasov equation in configuration space*, J. Comput. Phys. 22:330–351, 1976). It is of second order
//! in time, and stable for any step. A shift reads the cubic spline through the row (E. Sonnendrücker, J. Roche,
//! P. Bertrand, A. Ghizzo, *The semi-Lagrangian method for the numerical resolution of the Vlasov equation*,
//! J. Comput. Phys. 149:201–220, 1999), whose coefficients come from two recursive filters (M. Unser,
//! A. Aldroubi, M. Eden, *B-spline signal processing: Part II*, IEEE Trans. Signal Process. 41:834–848, 1993).
//! Rows are taken as periodic in v as well, which keeps the number of electrons to rounding; so f must be 0 at
//! both ends of the velocities, which is checked ([`VlasovResult::edge`]). The field is the integral of the
//! charge's spline.
//!
//! **Units inside.** Time is in 1/ω_p, ω_p² = n₀e²/(ε₀m), length in 1/k, and density in n₀. The field is
//! then in units of mω_p²/(ek).
//!
//! **Recurrence.** On velocities Δv apart, free electrons that have mixed come back in phase after
//! 2π/(kΔv) (Cheng and Knorr): what the field does from then on is the grid's. A finer grid puts it off.

use std::f64::consts::PI;

use fieldcraft_model::{SPEED_OF_LIGHT, VACUUM_PERMITTIVITY, progress};
use fieldcraft_parallel as parallel;

use crate::beam::{ELECTRON_MASS, ELEMENTARY_CHARGE};
use crate::{Error, Result};

/// Fewest and most cells along x and along v.
pub const CELLS: std::ops::RangeInclusive<usize> = 32..=4096;
/// Most beams.
pub const MAX_BEAMS: usize = 20;
/// Fewest and most steps in a period of the plasma's oscillation, 2π/ω_p.
pub const STEPS_PER_PERIOD: std::ops::RangeInclusive<usize> = 10..=10_000;
/// Most cells times steps.
pub const MAX_WORK: f64 = 2e10;
/// Most steps.
pub const MAX_STEPS: usize = 1_000_000;
/// Most points each way of the final density that is kept.
pub const MAX_PICTURE: usize = 256;

/// Thermal speeds that the velocities reach, when they are not given, beyond twice the beams' spread.
const REACH: f64 = 6.0;
/// The most of its largest density that may be at the ends of the velocities.
const EDGE: f64 = 1e-3; // unit-factors: a share, not a conversion
/// The largest share of the speed of light that a beam's drift and thermal speed may add up to: electrons
/// are 0.5 % heavier there.
const SLOW: f64 = 0.1;
/// The pole of the cubic B-spline's filter, √3 − 2.
const POLE: f64 = -0.267_949_192_431_122_7;
/// Terms of a filter's start: the pole to that power is below rounding.
const TERMS: usize = 32;

/// Electrons of one drift and temperature.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Beam {
    /// 1/m³.
    pub density: f64,
    /// kT/e, V.
    pub temperature: f64,
    /// The mean velocity, m/s.
    pub velocity: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct VlasovInput {
    pub beams: Vec<Beam>,
    /// Of the disturbance, and the length that is solved, m.
    pub wavelength: f64,
    /// The disturbance's share of the density, above 0 and below 1.
    pub amplitude: f64,
    /// s.
    pub duration: f64,
    pub steps_per_period: usize,
    /// Cells along x and along v.
    pub cells: [usize; 2],
    /// The least and largest velocity, m/s.
    pub velocities: Option<[f64; 2]>,
    /// The times that the growth and the frequency are measured between, s; the whole run without.
    pub fit: Option<[f64; 2]>,
    /// Most points each way of the final density that is kept, 0 for none.
    pub picture: usize,
}

/// The wave at one time.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Moment {
    /// s.
    pub time: f64,
    /// The amplitude of the field's part of the disturbance's wavelength, V/m.
    pub amplitude: f64,
    /// The field's share of the energy that the field and the electrons have at the start.
    pub field_energy: f64,
}

/// The electrons' density in space and velocity at the end.
#[derive(Debug, Clone, PartialEq)]
pub struct Picture {
    /// m.
    pub x: Vec<f64>,
    /// m/s.
    pub v: Vec<f64>,
    /// A row for each velocity, as shares of the largest density at the start.
    pub density: Vec<Vec<f64>>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct VlasovResult {
    /// ω_p, rad/s.
    pub plasma_frequency: f64,
    /// (Σ n e/(ε₀ T))^−½ over the beams, m.
    pub debye_length: f64,
    /// Every step's, from the start.
    pub history: Vec<Moment>,
    /// Of the amplitude's logarithm, 1/s, below 0 where the wave is damped; none without a wave to measure.
    pub growth: Option<f64>,
    /// Of the field that swings, Hz; none for one that only grows or fades.
    pub frequency: Option<f64>,
    /// When the velocities' grid brings a mixed wave back, s.
    pub recurrence: f64,
    pub velocities: [f64; 2],
    /// The largest change of the electrons' number, as a share.
    pub number_error: f64,
    /// The largest change of the energy, as a share.
    pub energy_error: f64,
    /// The largest density that was at the ends of the velocities, as a share of the largest at the start.
    pub edge: f64,
    pub picture: Option<Picture>,
}

/// The coefficients of the periodic cubic B-spline through `f`, in `c`.
fn coefficients(f: &[f64], c: &mut Vec<f64>) {
    let n = f.len();
    c.clear();
    let mut start = 0.0;
    let mut power = 1.0;
    for x in std::iter::once(f.first()).chain((1..n.min(TERMS)).map(|k| f.get(n - k))).flatten() {
        start += power * x;
        power *= POLE;
    }
    c.push(start);
    let mut last = start;
    for x in f.iter().skip(1) {
        last = x + POLE * last;
        c.push(last);
    }
    // The last one of the way back, which goes round to the first.
    let mut power = 1.0;
    let mut end = 0.0;
    for x in c.last().into_iter().chain(c.iter().take(n.min(TERMS) - 1)) {
        end += power * x;
        power *= POLE;
    }
    let mut next = -POLE * end;
    for (i, x) in c.iter_mut().rev().enumerate() {
        if i > 0 {
            next = POLE * (next - *x);
        }
        *x = 6.0 * next;
    }
}

/// Room for a row's shift.
#[derive(Default)]
struct Room {
    c: Vec<f64>,
    turned: Vec<f64>,
}

/// Moves a periodic row by `by` cells.
fn shift(row: &mut [f64], by: f64, room: &mut Room) {
    let n = row.len();
    coefficients(row, &mut room.c);
    let from = (-by).rem_euclid(n as f64);
    let whole = from.floor();
    let a = from - whole;
    let b = 1.0 - a;
    let w = [b * b * b / 6.0, (4.0 - 6.0 * a * a + 3.0 * a * a * a) / 6.0, (4.0 - 6.0 * b * b + 3.0 * b * b * b) / 6.0, a * a * a / 6.0];
    // From the coefficient before the first point's cell.
    let first = (whole as usize + n - 1) % n;
    room.turned.clear();
    let (head, tail) = room.c.split_at(first.min(n));
    room.turned.extend(tail.iter().chain(head));
    room.turned.extend(tail.iter().chain(head).take(3));
    for (x, c) in row.iter_mut().zip(room.turned.windows(4)) {
        *x = c.iter().zip(w).map(|(c, w)| c * w).sum();
    }
}

/// Moves each of the rows of `f`, `n` long, by its number of cells.
fn shift_rows(f: &mut [f64], n: usize, by: impl Fn(usize) -> f64 + Sync) {
    let rows = f.len() / n;
    // Whole rows to a thread at a time, whose room is used again.
    let batch = rows.div_ceil(64);
    parallel::chunks_mut(f, batch * n, |i, rows| {
        let mut room = Room::default();
        for (j, row) in rows.chunks_mut(n).enumerate() {
            shift(row, by(i * batch + j), &mut room);
        }
    });
}

/// The rows of `f`, `n` long, as the columns of `out`.
fn transpose(f: &[f64], n: usize, out: &mut [f64]) {
    let rows = f.len() / n;
    parallel::chunks_mut(out, rows, |i, row| {
        for (x, from) in row.iter_mut().zip(f.chunks(n)) {
            *x = from.get(i).copied().unwrap_or(0.0);
        }
    });
}

/// The electrons on their grid, in the module's units.
struct Plasma {
    /// Rows of one velocity.
    f: Vec<f64>,
    turned: Vec<f64>,
    v: Vec<f64>,
    /// The cells' sizes.
    dx: f64,
    dv: f64,
    room: Room,
}

impl Plasma {
    fn columns(&self) -> usize {
        self.f.len() / self.v.len()
    }

    /// The number of electrons at each x.
    fn density(&self) -> Vec<f64> {
        let mut n = vec![0.0; self.columns()];
        for row in self.f.chunks(n.len()) {
            n.iter_mut().zip(row).for_each(|(n, f)| *n += f * self.dv);
        }
        n
    }

    /// The field, whose mean is 0.
    fn field(&mut self) -> Vec<f64> {
        let density = self.density();
        let n = density.len();
        let mean = density.iter().sum::<f64>() / n as f64;
        let charge: Vec<f64> = density.iter().map(|d| mean - d).collect();
        coefficients(&charge, &mut self.room.c);
        let c = &self.room.c;
        let at = |i: usize| c.get(i % n).copied().unwrap_or(0.0);
        // The integral of the spline over each cell.
        let mut e = Vec::with_capacity(n);
        let mut sum = 0.0;
        for i in 0..n {
            e.push(sum);
            sum += self.dx / 24.0 * (at(i + n - 1) + 11.0 * (at(i) + at(i + 1)) + at(i + 2));
        }
        let mean = e.iter().sum::<f64>() / n as f64;
        e.iter_mut().for_each(|e| *e -= mean);
        e
    }

    /// One step. Returns the largest density that the push carries across an end of the velocities in
    /// it: the shift is periodic, so that density would come back in at the other end unseen.
    fn step(&mut self, time: f64) -> f64 {
        let columns = self.columns();
        let rows = self.v.len();
        let half = 0.5 * time / self.dx;
        let v = &self.v;
        shift_rows(&mut self.f, columns, |i| half * v.get(i).copied().unwrap_or(0.0));
        let e = self.field();
        transpose(&self.f, columns, &mut self.turned);
        let push = -time / self.dv;
        let mut wrapped = 0.0f64;
        for (row, e) in self.turned.chunks(rows.max(1)).zip(&e) {
            // The cells a shift of this many cells carries past an end (rounded up, one more for the spline).
            let by = push * e;
            let k = (by.abs().ceil() as usize).min(rows).min(row.len());
            // The end it is carried to: what is at the other moves inwards.
            let end = if by > 0.0 { &row[row.len() - k..] } else { &row[..k] };
            // The largest density carried past it: a point value, not a sum that grows with the grid.
            wrapped = wrapped.max(end.iter().map(|f| f.abs()).fold(0.0, f64::max));
        }
        shift_rows(&mut self.turned, rows, |i| push * e.get(i).copied().unwrap_or(0.0));
        transpose(&self.turned, rows, &mut self.f);
        let v = &self.v;
        shift_rows(&mut self.f, columns, |i| half * v.get(i).copied().unwrap_or(0.0));
        wrapped
    }

    /// The electrons' number, the energy of their motion and the largest density at the ends of the
    /// velocities.
    fn sums(&self) -> (f64, f64, f64) {
        let (mut number, mut energy) = (0.0, 0.0);
        for (v, row) in self.v.iter().zip(self.f.chunks(self.columns())) {
            let own: f64 = row.iter().sum();
            number += own;
            energy += 0.5 * v * v * own;
        }
        let cell = self.dx * self.dv;
        let n = self.columns();
        let ends = self.f.iter().take(n).chain(self.f.iter().rev().take(n));
        (number * cell, energy * cell, ends.fold(0.0, |m, f| m.max(f.abs())))
    }
}

/// How much of its turning a travelling wave may turn back.
const BACK: f64 = 1e-6; // unit-factors: relative to the whole angle turned, for rounding

/// Turns per unit of time of a wave that travels, from its cosine and sine parts: the slope of their angle. None for one
/// that turns less than once, or that passes through nothing on the way or turns back, as a standing wave does.
fn turning(parts: &[(f64, [f64; 2])]) -> Option<f64> {
    let (mut angle, mut way) = (0.0, 0.0f64);
    let mut angles = Vec::with_capacity(parts.len());
    let mut last: Option<[f64; 2]> = None;
    for (t, [c, s]) in parts {
        if let Some([c0, s0]) = last {
            let by = libm::atan2(c0 * s - s0 * c, c0 * c + s0 * s);
            if !(by.abs() < 0.5 * PI) {
                return None;
            }
            angle += by;
            way += by.abs();
        }
        last = Some([*c, *s]);
        angles.push((*t, angle));
    }
    // Forth all the time, but for rounding.
    if !(way >= 2.0 * PI && angle.abs() > (1.0 - BACK) * way) {
        return None;
    }
    let n = angles.len() as f64;
    let (t, a) = angles.iter().fold((0.0, 0.0), |(t, a), p| (t + p.0 / n, a + p.1 / n));
    let (up, along) = angles.iter().fold((0.0, 0.0), |(u, l), p| (u + (p.0 - t) * (p.1 - a), l + (p.0 - t) * (p.0 - t)));
    Some((up / along).abs() / (2.0 * PI))
}

/// The growth of a wave's logarithm and its frequency, both per unit of time: from its peaks where it
/// swings, and else the slope of all of it.
fn measured(history: &[(f64, f64)]) -> (Option<f64>, Option<f64>) {
    let wave: Vec<(f64, f64)> = history.iter().filter(|(_, a)| *a > 0.0).map(|(t, a)| (*t, libm::log(*a))).collect();
    let mut peaks = Vec::new();
    for w in wave.windows(3) {
        if let [(t, a), (_, b), (end, c)] = w
            && b > a
            && b >= c
        {
            // The top of the parabola through the three.
            let off = 0.5 * (a - c) / (a - 2.0 * b + c);
            peaks.push((0.5 * (t + end) + 0.5 * off * (end - t), b - 0.25 * (a - c) * off));
        }
    }
    let swings = peaks.len() >= 3;
    let points = if swings { &peaks } else { &wave };
    if points.len() < 3 {
        return (None, None);
    }
    let n = points.len() as f64;
    let (t, a) = points.iter().fold((0.0, 0.0), |(t, a), p| (t + p.0 / n, a + p.1 / n));
    let (up, along) = points.iter().fold((0.0, 0.0), |(u, l), p| (u + (p.0 - t) * (p.1 - a), l + (p.0 - t) * (p.0 - t)));
    let frequency = match (peaks.first(), peaks.last()) {
        // The size of the field peaks twice a period.
        (Some(first), Some(last)) if swings => Some(0.5 * (peaks.len() - 1) as f64 / (last.0 - first.0)),
        _ => None,
    };
    (Some(up / along), frequency)
}

fn check(input: &VlasovInput) -> Result<()> {
    let wrong = |why: String| Err(Error::Invalid(why));
    let above = |x: f64| x > 0.0 && x.is_finite();
    if input.beams.is_empty() || input.beams.len() > MAX_BEAMS {
        return wrong(format!("a plasma has 1 to {MAX_BEAMS} beams of electrons, got {}", input.beams.len()));
    }
    for (i, b) in input.beams.iter().enumerate() {
        if !above(b.density) || !above(b.temperature) || !b.velocity.is_finite() {
            return wrong(format!("beam {} needs a positive density and temperature and a finite velocity", i + 1));
        }
        if b.velocity.abs() + thermal(b) > SLOW * SPEED_OF_LIGHT {
            return wrong(format!("beam {} is faster than {SLOW} of the speed of light, where the electrons' mass is no longer constant", i + 1));
        }
    }
    if !above(input.wavelength) || !above(input.duration) {
        return wrong("the wavelength and the duration must be positive".into());
    }
    if !(above(input.amplitude) && input.amplitude < 1.0) {
        return wrong(format!("the disturbance is a share of the density above 0 and below 1, got {}", input.amplitude));
    }
    if input.cells.iter().any(|n| !CELLS.contains(n)) {
        return Err(Error::Limit(format!("the grid has {} to {} cells each way, got {:?}", CELLS.start(), CELLS.end(), input.cells)));
    }
    if !STEPS_PER_PERIOD.contains(&input.steps_per_period) {
        let (least, most) = (STEPS_PER_PERIOD.start(), STEPS_PER_PERIOD.end());
        return Err(Error::Limit(format!("a period of the plasma has {least} to {most} steps, got {}", input.steps_per_period)));
    }
    if input.picture == 1 || input.picture > MAX_PICTURE {
        return Err(Error::Limit(format!("the final density has 2 to {MAX_PICTURE} points each way, or none, got {}", input.picture)));
    }
    if let Some([low, high]) = input.velocities
        && !(low.is_finite() && high.is_finite() && low < high)
    {
        return wrong("the velocities must rise".into());
    }
    if let Some([from, to]) = input.fit
        && !(from >= 0.0 && from < to && to.is_finite())
    {
        return wrong("the times to measure between must rise from 0 or later".into());
    }
    Ok(())
}

/// The thermal speed √(kT/m), m/s.
fn thermal(b: &Beam) -> f64 {
    (ELEMENTARY_CHARGE * b.temperature / ELECTRON_MASS).sqrt()
}

/// Every `len / most`th index, from the first, up to `most` of them.
fn some(len: usize, most: usize) -> impl Iterator<Item = usize> {
    (0..len).step_by(len.div_ceil(most.max(1)).max(1))
}

pub fn solve_vlasov(input: &VlasovInput) -> Result<VlasovResult> {
    check(input)?;
    let density: f64 = input.beams.iter().map(|b| b.density).sum();
    let rate = (density / VACUUM_PERMITTIVITY / ELECTRON_MASS).sqrt() * ELEMENTARY_CHARGE;
    let wave = 2.0 * PI / input.wavelength;
    // Metres a second to a unit of velocity.
    let speed = rate / wave;
    if ![rate, speed, 1.0 / rate, 1.0 / speed].iter().all(|x| x.is_finite() && *x > 0.0) {
        return Err(Error::Invalid("the density or the wavelength is out of range".into()));
    }

    let coldest = input.beams.iter().map(thermal).fold(f64::INFINITY, f64::min);
    let hottest = input.beams.iter().map(thermal).fold(0.0, f64::max);
    let [low, high] = input.velocities.unwrap_or_else(|| {
        let mean = input.beams.iter().map(|b| b.density / density * b.velocity).sum::<f64>();
        let spread = input.beams.iter().map(|b| (b.velocity - mean).abs()).fold(0.0, f64::max);
        let reach = 2.0 * spread + REACH * hottest;
        [mean - reach, mean + reach]
    });
    let [columns, rows] = input.cells;
    let step = (high - low) / rows as f64;
    if step > coldest {
        let need = ((high - low) / coldest).ceil();
        return Err(Error::Invalid(format!(
            "a cell is {step:.3e} m/s and the coldest beam's thermal speed {coldest:.3e} m/s: take {need} cells or more along the velocity, or fewer velocities"
        )));
    }
    let time = 2.0 * PI / input.steps_per_period as f64;
    let steps = (input.duration * rate / time).ceil().max(1.0);
    if steps > MAX_STEPS as f64 || steps * (columns * rows) as f64 > MAX_WORK {
        return Err(Error::Limit(format!("{steps:.0} steps of {columns} × {rows} cells are too many: take a shorter duration or fewer cells")));
    }
    let time = input.duration * rate / steps;
    let steps = steps as usize;

    // The Maxwellian of each beam beyond the velocities is electrons that the grid never holds: the
    // reference number would be the truncated one, so refuse it, as a Gaussian tail share (erfc).
    let sqrt2 = libm::sqrt(2.0);
    let outside: f64 = input
        .beams
        .iter()
        .map(|b| {
            let width = sqrt2 * thermal(b);
            let beyond = 0.5 * libm::erfc((high - b.velocity) / width) + 0.5 * libm::erfc((b.velocity - low) / width);
            b.density / density * beyond
        })
        .sum();
    if outside > EDGE {
        return Err(Error::Invalid(format!(
            "the velocities {low:.3e} to {high:.3e} m/s leave out {outside:.1e} of the electrons at the start: take a wider range"
        )));
    }
    let v: Vec<f64> = (0..rows).map(|i| (low + (i as f64 + 0.5) * step) / speed).collect();
    let angle = |i: usize| 2.0 * PI * i as f64 / columns as f64;
    let (cos, sin): (Vec<f64>, Vec<f64>) = (0..columns).map(|i| (libm::cos(angle(i)), libm::sin(angle(i)))).unzip();
    let mut f = Vec::with_capacity(rows * columns);
    for v in &v {
        let own: f64 = input
            .beams
            .iter()
            .map(|b| {
                let width = thermal(b) / speed;
                let off = (v - b.velocity / speed) / width;
                b.density / density * libm::exp(-0.5 * off * off) / ((2.0 * PI).sqrt() * width)
            })
            .sum();
        f.extend(cos.iter().map(|c| own * (1.0 + input.amplitude * c)));
    }
    let most = f.iter().copied().fold(0.0, f64::max);
    let mut plasma = Plasma { turned: vec![0.0; f.len()], f, v, dx: 2.0 * PI / columns as f64, dv: step / speed, room: Room::default() };

    let field_unit = ELECTRON_MASS * rate * speed / ELEMENTARY_CHARGE;
    if !field_unit.is_finite() {
        return Err(Error::Invalid("the field of so dense a plasma in so long a wave is out of range".into()));
    }
    let mut history = Vec::with_capacity(steps + 1);
    let mut parts = Vec::with_capacity(steps + 1);
    let (mut start, mut number_error, mut energy_error, mut edge) = ((0.0, 0.0), 0.0f64, 0.0f64, 0.0f64);
    for i in 0..=steps {
        progress::check()?;
        if i > 0 {
            let wrapped = plasma.step(time);
            if wrapped > EDGE * most {
                let at = i as f64 * time / rate;
                return Err(Error::Invalid(format!(
                    "the electrons cross the ends of the velocities, {low:.3e} to {high:.3e} m/s, at {at:.3e} s: take a wider range"
                )));
            }
        }
        let e = plasma.field();
        let part = |by: &[f64]| 2.0 / columns as f64 * e.iter().zip(by).map(|(e, b)| e * b).sum::<f64>();
        let held = 0.5 * plasma.dx * e.iter().map(|e| e * e).sum::<f64>();
        let (number, energy, ends) = plasma.sums();
        if i == 0 {
            start = (number, energy + held);
        }
        let changes = [number / start.0 - 1.0, (energy + held) / start.1 - 1.0, ends / most];
        if changes.iter().any(|c| !c.is_finite()) {
            return Err(Error::Invalid("the plasma's numbers are out of range: check its density and wavelength".into()));
        }
        number_error = number_error.max(changes[0].abs());
        energy_error = energy_error.max(changes[1].abs());
        edge = edge.max(changes[2]);
        if edge > EDGE {
            let at = i as f64 * time / rate;
            return Err(Error::Invalid(format!(
                "the electrons reach the ends of the velocities, {low:.3e} to {high:.3e} m/s, at {at:.3e} s: take a wider range"
            )));
        }
        let wave = [part(&cos), part(&sin)];
        parts.push(wave);
        history.push(Moment { time: i as f64 * time / rate, amplitude: field_unit * libm::hypot(wave[0], wave[1]), field_energy: held / start.1 });
    }

    let [from, to] = input.fit.unwrap_or([0.0, f64::INFINITY]);
    let chosen: Vec<(&Moment, [f64; 2])> = history.iter().zip(parts).filter(|(m, _)| m.time >= from && m.time <= to).collect();
    let (growth, swung) = measured(&chosen.iter().map(|(m, _)| (m.time * rate, m.amplitude)).collect::<Vec<_>>());
    let frequency = turning(&chosen.iter().map(|(m, wave)| (m.time * rate, *wave)).collect::<Vec<_>>()).or(swung);
    let picture = (input.picture > 0).then(|| {
        let across: Vec<usize> = some(columns, input.picture).collect();
        let up: Vec<usize> = some(rows, input.picture).collect();
        let at = |r: usize, c: usize| plasma.f.get(r * columns + c).copied().unwrap_or(0.0) / most;
        Picture {
            x: across.iter().map(|c| input.wavelength * *c as f64 / columns as f64).collect(),
            v: up.iter().map(|r| low + (*r as f64 + 0.5) * step).collect(),
            density: up.iter().map(|r| across.iter().map(|c| at(*r, *c)).collect()).collect(),
        }
    });
    Ok(VlasovResult {
        plasma_frequency: rate,
        debye_length: 1.0 / input.beams.iter().map(|b| b.density * ELEMENTARY_CHARGE / (VACUUM_PERMITTIVITY * b.temperature)).sum::<f64>().sqrt(),
        history,
        growth: growth.map(|g| g * rate),
        frequency: frequency.map(|f| f * rate),
        recurrence: input.wavelength / step,
        velocities: [low, high],
        number_error,
        energy_error,
        edge,
        picture,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_shift_moves_a_row() {
        let n = 40;
        let wave = |x: f64| 1.0 + (2.0 * PI * x / n as f64).sin() + 0.3 * (4.0 * PI * x / n as f64).cos();
        let row: Vec<f64> = (0..n).map(|i| wave(i as f64)).collect();
        for by in [0.0, 1.0, -1.0, 7.0, -40.0, 85.0, 0.3, -12.75, 1e-17, -1e-17] {
            let mut moved = row.clone();
            shift(&mut moved, by, &mut Room::default());
            let whole = by.fract() == 0.0 || by.abs() < 1e-9;
            for (i, x) in moved.iter().enumerate() {
                let want = wave(i as f64 - by);
                assert!((x - want).abs() < if whole { 1e-13 } else { 1e-5 }, "{by} at {i}: {x} vs {want}");
            }
            assert!((moved.iter().sum::<f64>() - n as f64).abs() < 1e-12, "{by}");
        }
    }

    #[test]
    fn a_wave_is_measured() {
        let at = |i: usize| 0.05 * i as f64;
        let swung: Vec<(f64, f64)> = (0..800).map(|i| (at(i), ((-0.1 * at(i)).exp() * (1.4 * at(i)).cos()).abs())).collect();
        let (growth, frequency) = measured(&swung);
        assert!((growth.unwrap() + 0.1).abs() < 1e-3 && (frequency.unwrap() * 2.0 * PI / 1.4 - 1.0).abs() < 2e-3, "{growth:?} {frequency:?}");
        let grown: Vec<(f64, f64)> = (0..800).map(|i| (at(i), (0.2 * at(i)).exp())).collect();
        let (growth, frequency) = measured(&grown);
        assert!((growth.unwrap() - 0.2).abs() < 1e-9 && frequency.is_none());
        // A wave that travels turns, alone or with a smaller one against it; a standing one, or one that only grows, does not.
        let turned = |with: f64, turns: f64| {
            let parts: Vec<(f64, [f64; 2])> = (0..800)
                .map(|i| {
                    let (up, by) = ((0.05 * at(i)).exp(), turns * at(i));
                    (at(i), [up * (1.0 + with) * by.cos(), up * (1.0 - with) * by.sin()])
                })
                .collect();
            turning(&parts)
        };
        for turns in [1.4, -1.4] {
            assert!((turned(0.0, turns).unwrap() * 2.0 * PI / 1.4 - 1.0).abs() < 1e-9);
        }
        assert!((turned(0.3, 1.4).unwrap() * 2.0 * PI / 1.4 - 1.0).abs() < 5e-3, "{:?}", turned(0.3, 1.4));
        assert_eq!([turned(1.0, 1.4), turned(0.0, 0.0), turned(0.0, 0.1), turning(&[])], [None; 4]);
        assert_eq!(measured(&[(0.0, 1.0), (1.0, 1.0)]), (None, None));
        assert_eq!(measured(&[(0.0, 0.0); 9]), (None, None));
    }
}
