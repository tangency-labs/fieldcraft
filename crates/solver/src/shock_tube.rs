//! Shock tubes: a gas, or a plasma in a magnetic field, in one dimension, that starts as two uniform states with
//! a diaphragm between them.
//!
//! The gas follows the equations of ideal magnetohydrodynamics along x, for a fluid without viscosity that
//! conducts perfectly (J. P. Goedbloed, S. Poedts, *Principles of Magnetohydrodynamics*, Cambridge 2004, ch. 4),
//! which without a field are Euler's of gas dynamics. With **B** in units of √μ₀, p_T = p + B²/2, and
//! E = p/(γ − 1) + ρv²/2 + B²/2:
//!
//! ∂ρ/∂t + ∂(ρu)/∂x = 0,
//! ∂(ρ**v**)/∂t + ∂(ρu**v** + p_T **e**ₓ − Bₓ**B**)/∂x = 0,
//! ∂E/∂t + ∂((E + p_T)u − Bₓ **v**·**B**)/∂x = 0,
//! ∂**B**/∂t + ∂(u**B** − Bₓ**v**)/∂x = 0.
//!
//! Bₓ is the same everywhere and always, as ∇·**B** = 0 needs in one dimension.
//!
//! **Method.** Finite volumes on equal cells: the primitive variables are taken as linear in each cell with van
//! Leer's limited slope (B. van Leer, J. Comput. Phys. 14:361–370, 1974), the flux between cells is the HLLD
//! solver's, which keeps a contact, a tangential and a rotational discontinuity (T. Miyoshi, K. Kusano, *A multi-state
//! HLL approximate Riemann solver for ideal magnetohydrodynamics*, J. Comput. Phys. 208:315–344, 2005) and without
//! a field is Toro's HLLC, and time goes by Heun's strong-stability-preserving Runge–Kutta steps (C.-W. Shu, S. Osher,
//! J. Comput. Phys. 77:439–471, 1988). It is of second order where the flow is smooth and of first at shocks, which are two or
//! three cells wide.
//!
//! **Cylinders and spheres.** A gas that moves only away from an axis (d = 2) or a centre (d = 3) and towards it, with
//! x its distance from there, follows the same equations with the divergences ∂(x^(d−1)F)/x^(d−1)∂x, but the pressure's
//! part of the momentum, which stays ∂p/∂x (E. F. Toro, *Riemann Solvers and Numerical Methods for Fluid Dynamics*, 3rd ed.,
//! Springer 2009, §1.6.3). The cells are shells between the radii x₋ and x₊ of volume V = (x₊^d − x₋^d)/d with sides A = x^(d−1), and
//! gain the momentum p(A₊ − A₋)/V, so that a gas at rest under one pressure stays at rest and mass and energy are kept.

use fieldcraft_model::{VACUUM_PERMEABILITY, progress};

use crate::cavity::SPEED_OF_LIGHT;
use crate::{Error, Result};

/// Fewest and most cells.
pub const CELLS: std::ops::RangeInclusive<usize> = 10..=100_000;
/// Most cells times steps.
pub const MAX_WORK: f64 = 2e9;
/// Most gauges, and most readings of each.
pub const MAX_GAUGES: usize = 20;
pub const MAX_READINGS: usize = 10_000;

/// The share of a cell that the fastest wave crosses in a step. Heun's steps with limited slopes keep a profile from
/// overshooting up to a half (S. Gottlieb, C.-W. Shu, E. Tadmor, SIAM Rev. 43:89–112, 2001).
pub(crate) const COURANT: f64 = 0.4;
/// The largest share of the speed of light that a wave may have: the equations are not relativistic.
pub(crate) const SLOW: f64 = 0.1;

/// Refuses a state whose fastest wave or gas is faster than `SLOW` times the speed of light (NaN too).
fn not_relativistic(largest: f64) -> Result<()> {
    if largest <= SLOW * SPEED_OF_LIGHT {
        return Ok(());
    }
    Err(Error::NotSupported(format!(
        "waves or gas faster than a tenth of the speed of light (here {largest:.3e} m/s): the equations are not relativistic"
    )))
}

/// The smallest share of the pressure that divides a transverse jump in HLLD: below it the wave is a switch-on one, across which
/// the transverse parts are kept (Miyoshi & Kusano 2005, §5.1).
const SWITCH_ON: f64 = 1e-8;
/// How closely the field along the tube agrees on the two sides, as a share of it.
const SAME: f64 = 1e-9; // unit-factors: a tolerance, not a conversion
/// The change of a pressure or a density at an open end, as a share of it, that says a wave got there.
const ARRIVED: f64 = 1e-3; // unit-factors: a share, not a conversion

/// A uniform state of the gas.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GasState {
    /// kg/m³.
    pub density: f64,
    /// Pa.
    pub pressure: f64,
    /// m/s, x along the tube.
    pub velocity: [f64; 3],
    /// T.
    pub magnetic: [f64; 3],
}

/// The shape the gas keeps as it moves.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Symmetry {
    /// Along a tube.
    #[default]
    Plane,
    /// Away from an axis.
    Cylinder,
    /// Away from a centre.
    Sphere,
}

impl Symmetry {
    /// `x` to the power d − 1: the size of the surface at `x`.
    fn side(self, x: f64) -> f64 {
        match self {
            Symmetry::Plane => 1.0,
            Symmetry::Cylinder => x,
            Symmetry::Sphere => x * x,
        }
    }

    /// The volume between `a` and `b`.
    fn volume(self, a: f64, b: f64) -> f64 {
        match self {
            Symmetry::Plane => b - a,
            Symmetry::Cylinder => (b - a) * (a + b) / 2.0,
            Symmetry::Sphere => (b - a) * (a * a + a * b + b * b) / 3.0,
        }
    }
}

/// With a [`Symmetry`] other than the plane one, positions are distances from the axis or the centre, and the left is inside.
#[derive(Debug, Clone, PartialEq)]
pub struct TubeInput {
    pub symmetry: Symmetry,
    pub left: GasState,
    pub right: GasState,
    /// γ, the ratio of the specific heats.
    pub heat_ratio: f64,
    /// m.
    pub length: f64,
    /// Where the two states meet at the start, m from the left end.
    pub diaphragm: f64,
    /// s.
    pub duration: f64,
    pub cells: usize,
    /// Whether the ends are walls; else the gas flows on through them. Nothing crosses an axis or a centre either way.
    pub closed: bool,
    /// Positions at which the state is read as time goes, m.
    pub gauges: Vec<f64>,
    /// About how many readings, evenly spread.
    pub readings: usize,
}

/// The speeds of the waves in a state, m/s.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WaveSpeeds {
    pub sound: f64,
    /// √(B²/μ₀ρ).
    pub alfven: f64,
    /// Of the fast wave along the tube.
    pub fast: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Reading {
    pub time: f64,
    pub state: GasState,
}

#[derive(Debug, Clone, PartialEq)]
pub struct TubeResult {
    /// The cells' middles and their states at the end.
    pub position: Vec<f64>,
    pub state: Vec<GasState>,
    /// In the left and right states at the start.
    pub speeds: [WaveSpeeds; 2],
    /// Per gauge.
    pub gauges: Vec<Vec<Reading>>,
    pub steps: usize,
    /// Whether a wave has got to the left and to the right end.
    pub arrived: [bool; 2],
}

/// ρ, **v**, p, B_y, B_z; or ρ, ρ**v**, E, B_y, B_z. The field is in units of √μ₀.
pub(crate) type Row = [f64; 7];

/// What is the same in all the tube, or on both sides of a cell's side in a plane.
#[derive(Clone, Copy)]
pub(crate) struct Gas {
    pub gamma: f64,
    /// Bₓ/√μ₀.
    pub along: f64,
}

impl Gas {
    fn magnetic(&self, w: &Row) -> f64 {
        0.5 * (self.along * self.along + w[5] * w[5] + w[6] * w[6])
    }

    pub fn conserved(&self, w: &Row) -> Row {
        let [r, u, v, z, p, b, c] = *w;
        [r, r * u, r * v, r * z, p / (self.gamma - 1.0) + 0.5 * r * (u * u + v * v + z * z) + self.magnetic(w), b, c]
    }

    /// None where a density or a pressure is not above 0.
    pub fn primitive(&self, q: &Row) -> Option<Row> {
        let [r, mu, mv, mz, e, b, c] = *q;
        let (u, v, z) = (mu / r, mv / r, mz / r);
        let p = (self.gamma - 1.0) * (e - 0.5 * r * (u * u + v * v + z * z) - self.magnetic(q));
        (r > 0.0 && p > 0.0 && p.is_finite()).then_some([r, u, v, z, p, b, c])
    }

    /// The fast wave's speed along the tube.
    pub fn fast(&self, w: &Row) -> f64 {
        let sound = self.gamma * w[4] / w[0];
        let both = sound + 2.0 * self.magnetic(w) / w[0];
        let apart = both * both - 4.0 * sound * self.along * self.along / w[0];
        (0.5 * (both + apart.max(0.0).sqrt())).sqrt()
    }

    fn flux(&self, w: &Row, q: &Row) -> Row {
        let [r, u, v, z, p, b, c] = *w;
        let (total, x) = (p + self.magnetic(w), self.along);
        let work = u * x + v * b + z * c;
        [r * u, r * u * u + total - x * x, r * u * v - x * b, r * u * z - x * c, (q[4] + total) * u - x * work, b * u - x * v, c * u - x * z]
    }

    /// The HLLD flux between two states.
    pub fn between(&self, l: &Row, r: &Row) -> Row {
        let x = self.along;
        let widest = self.fast(l).max(self.fast(r));
        let (first, last) = (l[1].min(r[1]) - widest, l[1].max(r[1]) + widest);
        let (ql, qr) = (self.conserved(l), self.conserved(r));
        let (fl, fr) = (self.flux(l, &ql), self.flux(r, &qr));
        if first >= 0.0 {
            return fl;
        }
        if last <= 0.0 {
            return fr;
        }
        let (pl, pr) = (l[4] + self.magnetic(l), r[4] + self.magnetic(r));
        let (ml, mr) = ((first - l[1]) * l[0], (last - r[1]) * r[0]);
        let middle = (mr * r[1] - ml * l[1] - pr + pl) / (mr - ml);
        let pressure = (mr * pl - ml * pr + ml * mr * (r[1] - l[1])) / (mr - ml);
        // Behind the outer waves.
        let behind = |w: &Row, q: &Row, speed: f64, total: f64| -> Row {
            let [density, u, v, z, _, b, c] = *w;
            let mass = density * (speed - u);
            let least = mass * (speed - middle) - x * x;
            let (turn, grow) =
                if least.abs() > SWITCH_ON * pressure { (x * (middle - u) / least, (mass * (speed - u) - x * x) / least) } else { (0.0, 1.0) };
            let (v2, z2, b2, c2) = (v - turn * b, z - turn * c, b * grow, c * grow);
            let work = u * x + v * b + z * c - middle * x - v2 * b2 - z2 * c2;
            let energy = ((speed - u) * q[4] - total * u + pressure * middle + x * work) / (speed - middle);
            let density = mass / (speed - middle);
            [density, density * middle, density * v2, density * z2, energy, b2, c2]
        };
        let step = |f: &Row, speed: f64, to: &Row, from: &Row| -> Row { std::array::from_fn(|k| f[k] + speed * (to[k] - from[k])) };
        let (sl, sr) = (behind(l, &ql, first, pl), behind(r, &qr, last, pr));
        let (rl, rr) = (sl[0].sqrt(), sr[0].sqrt());
        let (turn_l, turn_r) = (middle - x.abs() / rl, middle + x.abs() / rr);
        if turn_l >= 0.0 {
            return step(&fl, first, &sl, &ql);
        }
        if turn_r <= 0.0 {
            return step(&fr, last, &sr, &qr);
        }
        // Between the rotational waves.
        let sign = if x < 0.0 { -1.0 } else { 1.0 };
        let mix = |velocity: usize, field: usize| {
            let (vl, vr) = (sl[velocity] / sl[0], sr[velocity] / sr[0]);
            let v = (rl * vl + rr * vr + (sr[field] - sl[field]) * sign) / (rl + rr);
            let b = (rl * sr[field] + rr * sl[field] + rl * rr * (vr - vl) * sign) / (rl + rr);
            (v, b)
        };
        let ((v, b), (z, c)) = (mix(2, 5), mix(3, 6));
        let inner = |s: &Row, root: f64, side: f64| -> Row {
            let work = (s[2] * s[5] + s[3] * s[6]) / s[0] - v * b - z * c;
            [s[0], s[1], s[0] * v, s[0] * z, s[4] + side * root * work * sign, b, c]
        };
        if middle >= 0.0 {
            step(&step(&fl, first, &sl, &ql), turn_l, &inner(&sl, rl, -1.0), &sl)
        } else {
            step(&step(&fr, last, &sr, &qr), turn_r, &inner(&sr, rr, 1.0), &sr)
        }
    }
}

/// Van Leer's limited slope of two differences.
pub(crate) fn slope(a: f64, b: f64) -> f64 {
    if a * b > 0.0 { 2.0 * a * b / (a + b) } else { 0.0 }
}

/// The cells between the positions of their sides.
struct Shells {
    /// The sizes of the cells' sides, and their volumes.
    side: Vec<f64>,
    volume: Vec<f64>,
}

impl Shells {
    /// Of `n` cells of length `cell`.
    fn new(symmetry: Symmetry, n: usize, cell: f64) -> Shells {
        let at = |i: usize| i as f64 * cell;
        Shells { side: (0..=n).map(|i| symmetry.side(at(i))).collect(), volume: (0..n).map(|i| symmetry.volume(at(i), at(i + 1))).collect() }
    }

    /// Each cell's sides and volume.
    fn each(&self) -> impl Iterator<Item = (f64, f64, f64)> + '_ {
        self.side.windows(2).zip(&self.volume).filter_map(|(s, volume)| {
            let [before, after] = s else { return None };
            Some((*before, *after, *volume))
        })
    }
}

struct Tube {
    gas: Gas,
    /// Whether the left and the right ends send the gas back.
    closed: [bool; 2],
    shells: Shells,
    /// The primitive states, with two cells past each end.
    states: Vec<Row>,
    /// Between the cells, the ends included.
    flux: Vec<Row>,
}

impl Tube {
    /// The primitive states of the cells `q`, which are at `time`.
    fn read(&mut self, q: &[Row], time: f64) -> Result<()> {
        self.states.clear();
        self.states.extend([[0.0; 7]; 2]);
        for q in q {
            let w = self.gas.primitive(q).ok_or_else(|| {
                Error::Invalid(format!(
                    "the gas thins out to a vacuum, or its pressure is lost beside its motion or its field, at {time:.3e} s: give states that are nearer to each other"
                ))
            })?;
            self.states.push(w);
        }
        // A wall is the gas's own mirror image.
        let image = |w: Row| [w[0], -w[1], w[2], w[3], w[4], w[5], w[6]];
        let n = q.len();
        let at = |i: usize| self.states.get(i + 2).copied().unwrap_or_default();
        let [left, right] = self.closed;
        let (a, b) = if left { (image(at(1)), image(at(0))) } else { (at(0), at(0)) };
        let (c, d) = if right { (image(at(n - 1)), image(at(n - 2))) } else { (at(n - 1), at(n - 1)) };
        for (slot, w) in self.states.iter_mut().take(2).zip([a, b]) {
            *slot = w;
        }
        self.states.extend([c, d]);
        Ok(())
    }

    /// The fluxes of the states that were read.
    fn fluxes(&mut self) {
        let gas = self.gas;
        // The state at a side of the middle of three cells, half a slope from it.
        let side = |a: &Row, b: &Row, c: &Row, half: f64| -> Row { std::array::from_fn(|k| b[k] + half * slope(b[k] - a[k], c[k] - b[k])) };
        self.flux.clear();
        self.flux.extend(self.states.windows(4).filter_map(|w| {
            let [a, b, c, d] = w else { return None };
            Some(gas.between(&side(a, b, c, 0.5), &side(b, c, d, -0.5)))
        }));
    }

    /// The speed of a wave in a state.
    fn wave(&self, w: &Row) -> f64 {
        w[1].abs() + self.gas.fast(w)
    }

    /// The largest speed of the gas, transverse motion included, plus the fast wave: what the
    /// applicability check must bound, where the step is set by the axial one.
    fn largest(&self) -> f64 {
        self.states.iter().map(|w| (w[1] * w[1] + w[2] * w[2] + w[3] * w[3]).sqrt() + self.gas.fast(w)).fold(0.0, f64::max)
    }

    /// The most a wave crosses of a cell in a unit of time: of its volume, through its larger side.
    fn swiftest(&self) -> f64 {
        self.states.iter().skip(2).zip(self.shells.each()).map(|(w, (a, b, volume))| self.wave(w) * a.max(b) / volume).fold(0.0, f64::max)
    }

    /// `from`, whose states were read, a `step` of time further.
    fn advance(&self, from: &[Row], step: f64, to: &mut Vec<Row>) {
        to.clear();
        let states = self.states.iter().skip(2);
        to.extend(from.iter().zip(states).zip(self.flux.windows(2)).zip(self.shells.each()).filter_map(|(((q, w), f), (a, b, volume))| {
            let [before, after] = f else { return None };
            let ratio = step / volume;
            let mut next: Row = std::array::from_fn(|k| q[k] - ratio * (b * after[k] - a * before[k]));
            next[1] += ratio * w[4] * (b - a);
            Some(next)
        }));
    }
}

fn check(input: &TubeInput) -> Result<()> {
    let bad = |m: String| Err(Error::Invalid(m));
    for (side, s) in [("left", &input.left), ("right", &input.right)] {
        for (what, value) in [("density", s.density), ("pressure", s.pressure)] {
            if !(value > 0.0 && value.is_finite()) {
                return bad(format!("the {side} {what} must be positive"));
            }
        }
        if s.velocity.iter().chain(&s.magnetic).any(|v| !v.is_finite()) {
            return bad(format!("the {side} velocity and magnetic field must be finite"));
        }
    }
    let (a, b) = (input.left.magnetic[0], input.right.magnetic[0]);
    if (a - b).abs() > SAME * a.abs().max(b.abs()) {
        return bad("the magnetic field along the tube must be the same on both sides: field lines do not end".into());
    }
    if !(input.heat_ratio > 1.0 && input.heat_ratio <= 10.0) {
        return bad(format!("the ratio of the specific heats is above 1, and at most 10, got {}", input.heat_ratio));
    }
    if !(input.length > 0.0 && input.length.is_finite() && input.duration > 0.0 && input.duration.is_finite()) {
        return bad("the length and the duration must be positive".into());
    }
    if !(input.diaphragm > 0.0 && input.diaphragm < input.length) {
        return bad("the diaphragm must be inside the tube".into());
    }
    if !CELLS.contains(&input.cells) {
        return bad(format!("a tube has {} to {} cells, got {}", CELLS.start(), CELLS.end(), input.cells));
    }
    if input.symmetry != Symmetry::Plane
        && [&input.left, &input.right].iter().any(|s| s.magnetic != [0.0; 3] || s.velocity[1] != 0.0 || s.velocity[2] != 0.0)
    {
        return Err(Error::NotSupported(
            "a magnetic field, or a velocity across the radius, in a cylinder or a sphere: give the plane symmetry".into(),
        ));
    }
    if input.closed && a != 0.0 {
        return Err(Error::NotSupported("closed ends with a magnetic field along the tube: the field lines hold the plasma beside a wall".into()));
    }
    if input.gauges.len() > MAX_GAUGES || !(2..=MAX_READINGS).contains(&input.readings) {
        return Err(Error::Limit(format!("a tube has at most {MAX_GAUGES} gauges, with 2 to {MAX_READINGS} readings")));
    }
    if !(input.duration / (input.readings - 1) as f64 > 0.0) {
        return bad("the duration is too short to give distinct readings".into());
    }
    if input.gauges.iter().any(|x| !(0.0..=input.length).contains(x)) {
        return bad("the gauges must be in the tube".into());
    }
    Ok(())
}

/// Follow the gas from its start for the duration.
pub fn solve_shock_tube(input: &TubeInput) -> Result<TubeResult> {
    check(input)?;
    let unit = VACUUM_PERMEABILITY.sqrt();
    let gas = Gas { gamma: input.heat_ratio, along: input.left.magnetic[0] / unit };
    let row = |s: &GasState| -> Row {
        let ([u, v, z], [_, b, c]) = (s.velocity, s.magnetic);
        [s.density, u, v, z, s.pressure, b / unit, c / unit]
    };
    let state = |w: &Row| GasState {
        density: w[0],
        pressure: w[4],
        velocity: [w[1], w[2], w[3]],
        magnetic: [input.left.magnetic[0], w[5] * unit, w[6] * unit],
    };
    let starts = [row(&input.left), row(&input.right)];
    let speeds =
        starts.map(|w| WaveSpeeds { sound: (gas.gamma * w[4] / w[0]).sqrt(), alfven: (2.0 * gas.magnetic(&w) / w[0]).sqrt(), fast: gas.fast(&w) });
    // As given: a cell that holds some of both states is slower than the faster of them.
    for (w, s) in starts.iter().zip(&speeds) {
        not_relativistic((w[1] * w[1] + w[2] * w[2] + w[3] * w[3]).sqrt() + s.fast)?;
    }
    let n = input.cells;
    let cell = input.length / n as f64;
    let position: Vec<f64> = (0..n).map(|i| (i as f64 + 0.5) * cell).collect();
    // The cell with the diaphragm in it holds some of both.
    let share = |i: usize| {
        let (a, b) = (i as f64 * cell, (i + 1) as f64 * cell);
        (input.symmetry.volume(a, input.diaphragm.clamp(a, b)) / input.symmetry.volume(a, b)).clamp(0.0, 1.0)
    };
    let [left, right] = starts.map(|w| gas.conserved(&w));
    // Weighted this way the pure cells keep their exact values, however far apart the two states are.
    let mut now: Vec<Row> = (0..n).map(|i| std::array::from_fn(|k| share(i) * left[k] + (1.0 - share(i)) * right[k])).collect();
    let (mut first, mut second) = (Vec::with_capacity(n), Vec::with_capacity(n));
    let closed = [input.closed || input.symmetry != Symmetry::Plane, input.closed];
    let shells = Shells::new(input.symmetry, n, cell);
    let mut tube = Tube { gas, closed, shells, states: Vec::with_capacity(n + 4), flux: Vec::with_capacity(n + 1) };
    let cell_of = |x: &f64| ((x / cell) as usize).min(n - 1);
    let mut gauges: Vec<Vec<Reading>> = input.gauges.iter().map(|_| Vec::new()).collect();
    let mut read = |tube: &Tube, time: f64| {
        for (x, readings) in input.gauges.iter().zip(&mut gauges) {
            readings.extend(tube.states.get(cell_of(x) + 2).map(|w| Reading { time, state: state(w) }));
        }
    };
    tube.read(&now, 0.0)?;
    read(&tube, 0.0);
    let apart = input.duration / (input.readings - 1) as f64;
    let (mut time, mut steps, mut due) = (0.0, 0usize, 1usize);
    // The end cells as they start: one that the diaphragm cuts holds some of both states.
    let ends = [2, n + 1].map(|i| tube.states.get(i).copied());
    // Whether each end has seen the wave: a wave that comes and goes leaves the final state unchanged.
    let mut seen = [false, false];
    let differs = |w: &Row, start: &Row, sound: f64| {
        (0..7).any(|k| {
            // Velocities and fields start at zero in many tubes: they are compared with the sound speed. A field
            // is in √Pa, so its scale is the sound speed times √ρ, which is √(γp).
            let scale = match k {
                1..=3 => start[k].abs().max(sound),
                5 | 6 => start[k].abs().max(sound * start[0].abs().sqrt()),
                _ => start[k].abs(),
            };
            // Not `>`: a NaN state is not a state the wave has left, so it does not pass for one.
            !((w[k] - start[k]).abs() <= ARRIVED * scale)
        })
    };
    let sounds = speeds.each_ref().map(|s| s.sound);
    while time < input.duration {
        progress::check()?;
        not_relativistic(tube.largest())?;
        let left = input.duration - time;
        let whole = COURANT / tube.swiftest();
        if (steps as f64 + left / whole) * n as f64 > MAX_WORK {
            return Err(Error::Limit(format!(
                "{:.1e} steps of {n} cells: more than {MAX_WORK:.0e} cells times steps; shorten the duration or take fewer cells",
                steps as f64 + left / whole
            )));
        }
        let last = left <= whole;
        let step = if last { left } else { whole };
        tube.fluxes();
        tube.advance(&now, step, &mut first);
        tube.read(&first, time + step)?;
        tube.fluxes();
        tube.advance(&first, step, &mut second);
        for (q, s) in now.iter_mut().zip(&second) {
            *q = std::array::from_fn(|k| 0.5 * (q[k] + s[k]));
        }
        time = if last { input.duration } else { time + step };
        steps += 1;
        tube.read(&now, time)?;
        // The loop checks the state before each step; the state the last step reaches is checked here.
        not_relativistic(tube.largest())?;
        for (j, end) in [tube.states.get(2), tube.states.get(n + 1)].into_iter().enumerate() {
            if let (Some(w), Some(start)) = (end, &ends[j]) {
                seen[j] |= differs(w, start, sounds[j]);
            }
        }
        if last || time >= due as f64 * apart {
            read(&tube, time);
            // Capped at the last reading, so an interval too short to step through cannot overflow.
            due = (time / apart).min(input.readings as f64) as usize + 1;
        }
    }
    let states: Vec<Row> = tube.states.iter().skip(2).take(n).copied().collect();
    let arrived = seen;
    Ok(TubeResult { position, state: states.iter().map(state).collect(), speeds, gauges, steps, arrived })
}
