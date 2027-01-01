//! A beam of sound strong enough to steepen: the ultrasound of a round transducer, focused or not,
//! through water, tissue and other fluids in layers.
//!
//! The pressure p(t′, r, z) in the time t′ = t − z/c that moves along with the wave follows the KZK
//! equation (E. A. Zabolotskaya, R. V. Khokhlov, *Quasi-plane waves in the nonlinear acoustics of confined
//! beams*, Sov. Phys. Acoust. 15:35–40, 1969; V. P. Kuznetsov, *Equations of nonlinear acoustics*, Sov.
//! Phys. Acoust. 16:467–470, 1971),
//!
//! ∂²p/∂z∂t′ = (c/2)∇⊥²p + (β/(2ρc³)) ∂²p²/∂t′² + absorption,   β = 1 + B/(2A).
//!
//! With p = Re Σₙ pₙ(r, z) e^{inωt′} each harmonic has (S. I. Aanonsen, T. Barkve, J. Naze Tjøtta,
//! S. Tjøtta, *Distortion and harmonic generation in the nearfield of a finite amplitude sound beam*,
//! J. Acoust. Soc. Am. 75:749–768, 1984)
//!
//! ∂pₙ/∂z = −(i/(2nk)) ∇⊥²pₙ − αₙ pₙ + (iβωn/(2ρc³)) (½Σ_{m<n} p_m p_{n−m} + Σ_{m>n} p_m p*_{m−n}),
//!
//! k = ω/c, and the absorption αₙ = α₁nʸ of the medium. A step along z takes half of the steepening, the
//! spreading and the absorption, and the other half (G. Strang, SIAM J. Numer. Anal. 5:506–517, 1968):
//! the steepening by the classical Runge–Kutta method, the absorption exactly, and the spreading on finite
//! volumes in r by the two-stage diagonally implicit method that damps what the grid cannot follow
//! (R. Alexander, *Diagonally implicit Runge–Kutta methods for stiff O.D.E.'s*, SIAM J. Numer. Anal.
//! 14:1006–1021, 1977). All are of second order or better.
//!
//! **The source** is a disc of radius a at z = 0, its pressure the same all over it or e^{−(r/a)²}, and a
//! focus F is the phase e^{ikr²/(2F)} on it. **An interface** between two layers is flat and met head on:
//! 2Z₂/(Z₁ + Z₂) of the pressure passes, Z = ρc, and what is sent back is left out. What is listed at its depth is
//! what has passed.
//!
//! **The rim of the grid** is a layer that absorbs (M. Israeli, S. A. Orszag, *Approximation of radiation boundary
//! conditions*, J. Comput. Phys. 41:115–135, 1981) over its outer quarter: N/L (x/w)² nepers per length at the depth x
//! of its width w, over a beam of length L. It starts from nothing and with no slope, so that it sends little back itself. What runs
//! along the rim loses up to N = 10 nepers over the beam, e^{−10} = 5 × 10⁻⁵ of it being left. What crosses the layer
//! steeply loses less: the grid's width, which grows with the beam (past a focus as the distance from it, |1 − z/F| of the
//! source's radius), is what keeps that weak. The power that the rim takes is counted, and much of it is warned of.
//!
//! **Where it holds.** The equation is that of directional beams: for ka well above 1, beyond about
//! (a/2)(ka)^{1/3} from the source (J. Naze Tjøtta, S. Tjøtta, *An analytical model for the nearfield of a
//! baffled piston transducer*, J. Acoust. Soc. Am. 68:334–339, 1980), and for half-aperture angles to
//! about 16° (J. Naze Tjøtta, S. Tjøtta, E. H. Vefring, *Effects of focusing on the nonlinear interaction
//! between two collinear finite amplitude sound beams*, J. Acoust. Soc. Am. 89:1017–1027, 1991).

use std::f64::consts::PI;

use fieldcraft_model::progress;
use fieldcraft_parallel as parallel;
use num_complex::Complex64;

use crate::{Error, Result};

/// Most harmonics.
pub const MAX_HARMONICS: usize = 256;
/// Most layers.
pub const MAX_LAYERS: usize = 50;
/// Most depths a result lists.
pub const MAX_STATIONS: usize = 2000;
/// Most radii across the grid, and steps along it.
pub const MAX_POINTS: usize = 200_000;
/// Most work, in complex products: some hours on a few cores.
const MAX_WORK: f64 = 2e13;

/// The error of the phase at the focus that the automatic grid allows, in radians.
const PHASE_ERROR: f64 = 0.00125;
/// The width of the grid in radii of the source, or of what it grows to past its focus, and how much more for every
/// Rayleigh distance to go.
const WIDTH: [f64; 2] = [4.0, 4.0];
/// The share of the width, at its outer end, that fades what comes there, and by how many nepers over the
/// length of the beam (the module docs say why these).
const FADED: f64 = 0.25;
const FADING: f64 = 10.0;
/// The share of the source's power at which what the outer rings have faded is worth a warning.
const LOST: f64 = 0.05;
/// Steps near the source are this share of the depth, for the field there changes with 1/z.
const GROWTH: f64 = 0.03;
/// The least share of a full step.
const FIRST_STEP: f64 = 0.02;
/// How far the steepening may turn the fastest harmonic in one Runge–Kutta step: under the 2√2 to which
/// that method is stable for a turning (E. Hairer, G. Wanner, *Solving Ordinary Differential Equations II*,
/// 2nd ed., Springer 1996, §IV.2).
const TURN: f64 = 1.0;
/// Most of those steps in a step of the beam: a wave that needs more has long since broken.
const MAX_SUBSTEPS: f64 = 1e4;
/// The share of the first harmonic at which the last one says that more are needed.
const LAST_HARMONIC: f64 = 0.01;
/// The half-aperture angle to which the equation holds (the module docs), in degrees.
const WIDEST_ANGLE: f64 = 16.0;
/// The least ka of a directional beam.
const LEAST_KA: f64 = 10.0;
/// Lengths this share apart are one.
const ROUND_OFF: f64 = 1e-9; // unit-factors: a ratio of lengths
/// Runge–Kutta steps of one place between two looks at whether the run is cancelled.
const LOOK: usize = 64;
/// Radii that a task of the steepening takes.
const GRAIN: usize = 64;
/// Rows of the profile across the beam, to this many of its half widths.
const PROFILE_ROWS: usize = 60;
const PROFILE_WIDTHS: f64 = 5.0;

/// The transducer.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BeamSource {
    /// Hz.
    pub frequency: f64,
    /// The amplitude of the pressure at it, Pa.
    pub pressure: f64,
    /// a, m.
    pub radius: f64,
    /// F, m; flat without one.
    pub focal_length: Option<f64>,
    /// Whether the pressure is e^{−(r/a)²} rather than the same over the disc.
    pub gaussian: bool,
}

/// A fluid the beam goes through.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BeamLayer {
    /// Along the beam, m; the last may go on for ever.
    pub thickness: Option<f64>,
    /// kg/m³.
    pub density: f64,
    /// m/s.
    pub sound_speed: f64,
    /// The parameter of nonlinearity B/A.
    pub b_over_a: f64,
    /// α₁, Np/m of the pressure at the source's frequency.
    pub absorption: f64,
    /// y: the absorption grows as the frequency to this power.
    pub absorption_power: f64,
}

/// What to solve.
#[derive(Debug, Clone, PartialEq)]
pub struct BeamInput {
    pub source: BeamSource,
    pub layers: Vec<BeamLayer>,
    /// How far to follow the beam, m.
    pub depth: f64,
    pub harmonics: usize,
    /// Depths to list, evenly spaced, the last at `depth`.
    pub stations: usize,
    /// The grid's radius, m, and its radii across the source; `None` for ones that follow the beam.
    pub width: Option<f64>,
    pub radial_points: Option<usize>,
    /// Full steps along the depth.
    pub steps: Option<usize>,
}

/// The wave at a place.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Wave {
    /// Its highest and its lowest pressure, Pa.
    pub compression: f64,
    pub rarefaction: f64,
    /// The mean over time of the power it carries per area, W/m².
    pub intensity: f64,
    /// The heat it leaves per volume, W/m³.
    pub heating: f64,
}

/// The beam on its axis at a depth.
#[derive(Debug, Clone, PartialEq)]
pub struct Station {
    pub depth: f64,
    pub wave: Wave,
    /// The amplitude of each harmonic, Pa.
    pub harmonics: Vec<f64>,
    /// What the whole beam carries through there, W.
    pub power: f64,
}

/// A beam.
#[derive(Debug, Clone, PartialEq)]
pub struct BeamResult {
    pub stations: Vec<Station>,
    /// The depth and size of the highest pressure on the axis, the lowest one, and the most heat.
    pub compression: [f64; 2],
    pub rarefaction: [f64; 2],
    pub heating: [f64; 2],
    /// Where the highest pressure is: the length on the axis and the width across it over which the wave's
    /// highest pressure is at least half of that (−6 dB), each `None` where the grid ends first.
    pub focus_length: Option<f64>,
    pub focus_width: Option<f64>,
    /// The wave across the beam at that depth, by the radius.
    pub across: Vec<(f64, Wave)>,
    /// The pressure over one period on the axis there, at even times.
    pub waveform: Vec<f64>,
    /// W.
    pub source_power: f64,
    /// ka and the focusing gain ka²/(2F), 0 without a focus.
    pub ka: f64,
    pub gain: f64,
    pub radii: usize,
    pub steps: usize,
    pub warnings: Vec<String>,
}

/// A layer's numbers in the equation.
struct Medium {
    /// Where it ends.
    end: f64,
    wavenumber: f64,
    impedance: f64,
    /// βω/(2ρc³).
    steepening: f64,
    /// αₙ.
    absorption: Vec<f64>,
}

impl Medium {
    fn wave(&self, harmonics: &[Complex64], phases: &[Vec<Complex64>]) -> Wave {
        let (mut compression, mut rarefaction) = (0.0f64, 0.0f64);
        for turn in phases {
            let p: f64 = harmonics.iter().zip(turn).map(|(p, t)| p.re * t.re - p.im * t.im).sum();
            compression = compression.max(p);
            rarefaction = rarefaction.min(p);
        }
        let carried = |p: &Complex64| p.norm_sqr() / (2.0 * self.impedance);
        Wave {
            compression,
            rarefaction,
            intensity: harmonics.iter().map(carried).sum(),
            heating: harmonics.iter().zip(&self.absorption).map(|(p, a)| 2.0 * a * carried(p)).sum(),
        }
    }
}

/// The grid across the beam: volumes between rings a spacing apart.
struct Rings {
    spacing: f64,
    count: usize,
    /// The nepers per length that fade the outer ones.
    fading: Vec<f64>,
}

impl Rings {
    /// The middle of a ring.
    fn radius(&self, i: usize) -> f64 {
        (i as f64 + 0.5) * self.spacing
    }

    fn area(&self, i: usize) -> f64 {
        2.0 * PI * self.radius(i) * self.spacing
    }

    /// ∇⊥² between a ring and the one inside it, and the one outside it.
    fn links(&self, i: usize) -> [f64; 2] {
        let over = 1.0 / ((i as f64 + 0.5) * self.spacing * self.spacing);
        [i as f64 * over, (i as f64 + 1.0) * over]
    }

    /// Solve (1 − g(c∇⊥² − fading)) x = b in place, the pressure zero beyond the last ring. The matrix's
    /// Hermitian part is at least 1 for an imaginary c, so elimination down the diagonal holds.
    fn solve(&self, g: f64, c: Complex64, b: &mut [Complex64], ahead: &mut Vec<Complex64>) {
        ahead.clear();
        let mut last = (Complex64::ZERO, Complex64::ZERO);
        for ((i, x), fading) in b.iter_mut().enumerate().zip(&self.fading) {
            let [inner, outer] = self.links(i);
            let (low, up) = (-g * inner * c, -g * outer * c);
            let pivot = 1.0 + g * fading - low - up - low * last.0;
            let own = (*x - low * last.1) / pivot;
            last = (up / pivot, own);
            ahead.push(last.0);
            *x = own;
        }
        let mut next = Complex64::ZERO;
        for (x, up) in b.iter_mut().zip(ahead.iter()).rev() {
            *x -= up * next;
            next = *x;
        }
    }

    /// Spread a harmonic over a step h: ∂p/∂z = c∇⊥²p − fading p.
    fn spread(&self, p: &mut [Complex64], c: Complex64, h: f64) {
        let gamma = 1.0 - std::f64::consts::FRAC_1_SQRT_2;
        let mut ahead = Vec::with_capacity(p.len());
        let mut first = p.to_vec();
        self.solve(gamma * h, c, &mut first, &mut ahead);
        // p + (1 − γ)h k₁ with k₁ = (first − p)/(γh).
        let share = (1.0 - gamma) / gamma;
        p.iter_mut().zip(&first).for_each(|(p, f)| *p += share * (f - *p));
        self.solve(gamma * h, c, p, &mut ahead);
    }
}

/// |p|, by a square root alone, which is the same on every machine.
fn amplitude(p: &Complex64) -> f64 {
    p.norm_sqr().sqrt()
}

/// The steepening's rate of change of the harmonics `p` of one place.
fn steepened(p: &[Complex64], rate: f64, out: &mut [Complex64]) {
    for (i, out) in out.iter_mut().enumerate() {
        // Harmonic n = i + 1: the pairs that add up to it, and those that differ by it.
        let sums: Complex64 = p.iter().take(i).zip(p.iter().take(i).rev()).map(|(a, b)| a * b).sum();
        let differences: Complex64 = p.iter().skip(i + 1).zip(p).map(|(a, b)| a * b.conj()).sum();
        *out = Complex64::new(0.0, rate * (i as f64 + 1.0)) * (0.5 * sums + differences);
    }
}

/// The Runge–Kutta steps in which the harmonics `p` of one place steepen over a length h; `None` for more than are taken.
fn substeps(p: &[Complex64], rate: f64, h: f64) -> Option<usize> {
    let size: f64 = p.iter().map(amplitude).sum();
    // Each harmonic answers to every other by at most `rate`·n·2·size.
    let steps = (2.0 * rate * p.len() as f64 * size * h / TURN).ceil();
    (steps <= MAX_SUBSTEPS).then(|| (steps as usize).max(1))
}

/// Steepen the harmonics `p` of one place over a length h in `steps`.
fn steepen(p: &mut [Complex64], rate: f64, h: f64, steps: usize, room: &mut [Vec<Complex64>; 3], run: Option<&progress::Progress>) -> Result<()> {
    if p.iter().all(|p| *p == Complex64::ZERO) {
        return Ok(());
    }
    let h = h / steps as f64;
    let [at, k, sum] = room;
    for step in 0..steps {
        if let Some(run) = run.filter(|_| step % LOOK == 0) {
            run.check()?;
        }
        at.copy_from_slice(p);
        sum.fill(Complex64::ZERO);
        for (weight, next) in [(1.0, 0.5), (2.0, 0.5), (2.0, 1.0), (1.0, 0.0)] {
            steepened(at, rate, k);
            for (((at, k), sum), p) in at.iter_mut().zip(k.iter()).zip(sum.iter_mut()).zip(p.iter()) {
                *sum += weight * k;
                *at = p + next * h * k;
            }
        }
        p.iter_mut().zip(sum.iter()).for_each(|(p, s)| *p += h / 6.0 * s);
    }
    Ok(())
}

/// [`steepen`] everywhere; whether the wave could be followed. The Runge–Kutta steps of a place past its first are
/// taken off the products `left` before any is done. One harmonic alone has nothing to steepen into.
fn steepen_all(p: &mut [Complex64], harmonics: usize, rate: f64, h: f64, left: &mut f64) -> Result<bool> {
    if rate == 0.0 || harmonics < 2 {
        return Ok(true);
    }
    let Some(steps) = p.chunks_exact(harmonics).map(|at| substeps(at, rate, h)).collect::<Option<Vec<usize>>>() else {
        return Ok(false);
    };
    // Four stages, each of every pair of harmonics.
    *left -= steps.iter().map(|s| s - 1).sum::<usize>() as f64 * 4.0 * (harmonics * harmonics) as f64;
    if *left < 0.0 {
        return Err(Error::Limit(format!(
            "the beam steepens so much that it needs more than the {MAX_WORK:e} products that are done: fewer harmonics, a lower pressure, or a coarser grid by `radial_points` and `steps`"
        )));
    }
    let run = progress::current();
    let mut parts: Vec<(&mut [Complex64], Result<()>)> = p.chunks_mut(harmonics * GRAIN).map(|c| (c, Ok(()))).collect();
    parallel::for_each_mut(&mut parts, |i, (part, done)| {
        let mut room = [0; 3].map(|_| vec![Complex64::ZERO; harmonics]);
        let steps = steps.iter().skip(i * GRAIN);
        *done = part.chunks_exact_mut(harmonics).zip(steps).try_for_each(|(at, steps)| steepen(at, rate, h, *steps, &mut room, run.as_deref()));
    });
    parts.into_iter().try_for_each(|(_, done)| done)?;
    Ok(true)
}

/// The wave at the depth `z`, where its heat is a number.
fn heated(wave: Wave, z: f64) -> Result<Wave> {
    if wave.heating.is_finite() {
        Ok(wave)
    } else {
        Err(Error::Invalid(format!("the heat of the beam at {z:.4e} m is too large for a number: give the layer there a smaller absorption")))
    }
}

fn check(input: &BeamInput) -> Result<()> {
    let s = &input.source;
    let above = |what: &str, v: f64| -> Result<()> {
        if v.is_finite() && v > 0.0 { Ok(()) } else { Err(Error::Invalid(format!("{what} must be positive, got {v}"))) }
    };
    above("the frequency", s.frequency)?;
    above("the source's pressure", s.pressure)?;
    above("the source's radius", s.radius)?;
    if let Some(f) = s.focal_length {
        above("the focal length", f)?;
    }
    above("the depth", input.depth)?;
    if let Some(w) = input.width {
        above("the width", w)?;
        if w < 1.5 * s.radius {
            return Err(Error::Invalid("the width must be at least 1.5 of the source's radius".into()));
        }
    }
    if input.harmonics == 0 || input.harmonics > MAX_HARMONICS {
        return Err(Error::Invalid(format!("the harmonics are from 1 to {MAX_HARMONICS}, got {}", input.harmonics)));
    }
    if input.stations == 0 || input.stations > MAX_STATIONS {
        return Err(Error::Invalid(format!("the depths to list are from 1 to {MAX_STATIONS}, got {}", input.stations)));
    }
    if input.layers.is_empty() || input.layers.len() > MAX_LAYERS {
        return Err(Error::Invalid(format!("the beam goes through 1 to {MAX_LAYERS} layers, got {}", input.layers.len())));
    }
    let mut end = 0.0;
    for (i, l) in input.layers.iter().enumerate() {
        above("a layer's density", l.density)?;
        above("a layer's speed of sound", l.sound_speed)?;
        for (what, v, most) in [("B/A", l.b_over_a, 1e4), ("absorption", l.absorption, f64::MAX), ("absorption power", l.absorption_power, 4.0)] {
            if !(0.0..=most).contains(&v) {
                return Err(Error::Invalid(format!("a layer's {what} must be from 0 to {most:e}, got {v}")));
            }
        }
        match l.thickness {
            Some(t) => {
                above("a layer's thickness", t)?;
                end += t;
            }
            None if i + 1 == input.layers.len() => end = f64::INFINITY,
            None => return Err(Error::Invalid("only the last layer may have no thickness, and go on".into())),
        }
    }
    // Thicknesses that add up to the depth may miss it by round-off.
    if end < input.depth * (1.0 - ROUND_OFF) {
        return Err(Error::Invalid(format!(
            "the layers end at {end} m, before the depth of {} m: leave out the last one's thickness for it to go on",
            input.depth
        )));
    }
    Ok(())
}

/// Where the values of `at` cross `level` going from `from` along `steps`, between their places.
fn crossing(at: &[(f64, f64)], from: usize, level: f64, forward: bool) -> Option<f64> {
    let mut last = *at.get(from)?;
    let mut i = from;
    loop {
        i = if forward { i.checked_add(1)? } else { i.checked_sub(1)? };
        let here = *at.get(i)?;
        if here.1 < level {
            return Some(last.0 + (here.0 - last.0) * (last.1 - level) / (last.1 - here.1));
        }
        last = here;
    }
}

/// The step from depth `z` on the way to `goal`, where the full ones are `full`: they grow from the source by a share of the
/// depth, the last one to a place takes what is left, and one before it no sliver.
fn stride(z: f64, goal: f64, full: f64) -> f64 {
    let h = full.min((GROWTH * z).max(FIRST_STEP * full));
    let left = goal - z;
    if left <= h * (1.0 + ROUND_OFF) {
        left
    } else if left < 2.0 * h {
        0.5 * left
    } else {
        h
    }
}

/// How many steps reach the last of `stations` evenly over `depth`, through layers that end at `ends`; no more than `most`
/// are counted.
fn steps_taken(depth: f64, stations: usize, ends: &[f64], full: f64, most: usize) -> usize {
    let every = depth / stations as f64;
    let (mut z, mut taken, mut station, mut layer) = (0.0, 0usize, 0usize, 0usize);
    while station < stations && taken < most {
        let next = every * (station as f64 + 1.0);
        let end = ends.get(layer).copied().unwrap_or(f64::INFINITY);
        let goal = next.min(end);
        let h = stride(z, goal, full);
        taken += 1;
        z = if h == goal - z { goal } else { z + h };
        if z >= next {
            station += 1;
        }
        if z >= end {
            layer += 1;
        }
    }
    taken
}

/// The beam of a transducer (the module docs).
pub fn solve_sound_beam(input: &BeamInput) -> Result<BeamResult> {
    progress::check()?;
    check(input)?;
    let (s, count) = (&input.source, input.harmonics);
    let omega = 2.0 * PI * s.frequency;
    let mut end = 0.0;
    let media: Vec<Medium> = input
        .layers
        .iter()
        .enumerate()
        .map(|(i, l)| {
            // The last goes on past the depth.
            end += l.thickness.filter(|_| i + 1 < input.layers.len()).unwrap_or(f64::INFINITY);
            let beta = 1.0 + 0.5 * l.b_over_a;
            Medium {
                end,
                wavenumber: omega / l.sound_speed,
                impedance: l.density * l.sound_speed,
                steepening: beta * omega / (2.0 * l.density * l.sound_speed * l.sound_speed * l.sound_speed),
                absorption: (1..=count).map(|n| l.absorption * libm::pow(n as f64, l.absorption_power)).collect(),
            }
        })
        .collect();
    let Some(first) = media.first() else { return Err(Error::Internal("no layer".into())) };

    // The grid. At a focus the first harmonic's phase turns by the gain G, and across it by 2G/a: spacings
    // d and steps h leave errors of G(2Gd/a)²/12 and G(Gh/F)²/12 in it.
    let length = s.focal_length.map_or(input.depth, |f| f.min(input.depth));
    let shortest = media.iter().map(|m| m.wavenumber).fold(0.0, f64::max);
    let gain = shortest * s.radius * s.radius / (2.0 * length);
    let fine = gain.max(1.0);
    let radial = input.radial_points.unwrap_or_else(|| (2.0 * fine * (fine / (12.0 * PHASE_ERROR)).sqrt()).ceil().max(80.0) as usize);
    let steps = input.steps.map_or_else(|| (fine * (fine / (12.0 * PHASE_ERROR)).sqrt() * input.depth / length).ceil().max(200.0), |n| n as f64);
    let rayleigh = first.wavenumber * s.radius * s.radius / 2.0;
    // Past the focus the beam opens as it closed.
    let opened = s.focal_length.map_or(1.0, |f| (input.depth / f - 1.0).max(1.0));
    let width = input.width.unwrap_or(s.radius * (WIDTH[0] * opened + WIDTH[1] * input.depth / rayleigh));
    let spacing = s.radius / radial.max(1) as f64;
    let rings = (width / spacing).ceil();
    if !(radial >= 4 && steps >= 1.0) {
        return Err(Error::Invalid("the grid needs at least 4 radii across the source and one step".into()));
    }
    if !(rings <= MAX_POINTS as f64 && steps <= MAX_POINTS as f64) {
        return Err(Error::Limit(format!(
            "the beam needs {rings:.0} radii and {steps:.0} steps, and at most {MAX_POINTS} of each are taken: a shorter depth, or `width`, `radial_points` and `steps` of your own"
        )));
    }
    let full = input.depth / steps;
    // Steps grow from the source by a share of the depth: a bounded number more than the full ones.
    let most = 4 * MAX_POINTS + input.stations + input.layers.len();
    // Each station and layer ends a step, so many of them take more than `steps`.
    let ends: Vec<f64> = media.iter().map(|m| m.end).collect();
    let needed = steps_taken(input.depth, input.stations, &ends, full, most);
    let work = rings * needed as f64 * count as f64 * (8.0 * count as f64 + 20.0);
    if work > MAX_WORK {
        return Err(Error::Limit(format!(
            "the beam needs some {work:.1e} products, and at most {MAX_WORK:e} are done: fewer harmonics or stations, or a coarser grid by `radial_points` and `steps`"
        )));
    }
    let mut left = MAX_WORK - work;
    let rings = rings as usize;
    let still = (1.0 - FADED) * width;
    let grid = Rings {
        spacing,
        count: rings,
        fading: (0..rings)
            .map(|i| {
                let past = ((i as f64 + 0.5) * spacing - still).max(0.0) / (FADED * width);
                FADING / length * past * past
            })
            .collect(),
    };

    // Ring by ring, its harmonics.
    let mut p = vec![Complex64::ZERO; rings * count];
    for (i, at) in p.chunks_exact_mut(count).enumerate() {
        let x = grid.radius(i) / s.radius;
        let size = if s.gaussian { libm::exp(-x * x) } else { f64::from(u8::from(x < 1.0)) };
        let phase = s.focal_length.map_or(0.0, |f| first.wavenumber * grid.radius(i) * grid.radius(i) / (2.0 * f));
        if let Some(p) = at.first_mut() {
            *p = s.pressure * size * Complex64::new(libm::cos(phase), libm::sin(phase));
        }
    }

    let samples = (8 * count).max(64);
    let turns: Vec<Vec<Complex64>> = (0..samples)
        .map(|k| {
            (1..=count)
                .map(|n| {
                    // Whole turns are taken off first, so that high harmonics keep their digits.
                    let angle = 2.0 * PI * ((n * k) % samples) as f64 / samples as f64;
                    Complex64::new(libm::cos(angle), libm::sin(angle))
                })
                .collect()
        })
        .collect();
    // On the axis, from the first two rings by a parabola.
    let axis = |p: &[Complex64]| -> Vec<Complex64> {
        let (a, rest) = p.split_at(count.min(p.len()));
        a.iter().zip(rest).map(|(a, b)| (9.0 * a - b) / 8.0).collect()
    };
    let power = |p: &[Complex64], m: &Medium| -> f64 {
        // Ring by ring its intensity first: squares over a wide beam can pass the largest number where the power does not.
        p.chunks_exact(count).enumerate().map(|(i, at)| grid.area(i) * (at.iter().map(|p| p.norm_sqr()).sum::<f64>() / (2.0 * m.impedance))).sum()
    };
    let numbered = |power: f64, z: f64| -> Result<f64> {
        if power.is_finite() {
            Ok(power)
        } else {
            Err(Error::Invalid(format!("the power of the beam at {z:.4e} m is too large for a number: give a lower pressure or a smaller source")))
        }
    };
    let source_power = numbered(power(&p, first), 0.0)?;
    // What the outer rings fade: twice the nepers of the pressure, as it goes with the square.
    let faint = grid.fading.iter().take_while(|f| **f == 0.0).count();
    let fades = |p: &[Complex64], m: &Medium, h: f64| -> f64 {
        let rings = p.chunks_exact(count).enumerate().zip(&grid.fading).skip(faint);
        rings.map(|((i, at), f)| 2.0 * f * h * grid.area(i) * (at.iter().map(|p| p.norm_sqr()).sum::<f64>() / (2.0 * m.impedance))).sum()
    };
    let mut lost = 0.0;

    let every = input.depth / input.stations as f64;
    let (mut z, mut taken, mut layer) = (0.0, 0usize, 0usize);
    let mut along: Vec<(f64, Wave)> = vec![(0.0, heated(first.wave(&axis(&p), &turns), 0.0)?)];
    let mut stations = Vec::with_capacity(input.stations);
    let mut best = (0usize, along.first().map_or(0.0, |a| a.1.compression), p.clone(), 0usize);
    // The most of the first harmonic on the axis, and of the last.
    let mut ends = [0.0f64; 2];
    progress::stage("Beam", Some(input.stations as f64), "");
    while stations.len() < input.stations {
        if taken >= most {
            return Err(Error::Internal("the beam's steps do not reach its depth".into()));
        }
        progress::check()?;
        let Some(m) = media.get(layer) else { return Err(Error::Internal("no layer at the depth".into())) };
        let next = every * (stations.len() as f64 + 1.0);
        let goal = next.min(m.end);
        let h = stride(z, goal, full);
        let broken = |z: f64| {
            Error::NotConverged(format!(
                "the wave has long since broken at {z:.4e} m: its shocks need more absorption than the layer has, or a lower pressure"
            ))
        };
        if !steepen_all(&mut p, count, m.steepening, 0.5 * h, &mut left)? {
            return Err(broken(z));
        }
        lost += fades(&p, m, h);
        let spread: Vec<Vec<Complex64>> = parallel::map(count, |n| {
            let mut one: Vec<Complex64> = p.iter().skip(n).step_by(count).copied().collect();
            grid.spread(&mut one, Complex64::new(0.0, -1.0 / (2.0 * (n as f64 + 1.0) * m.wavenumber)), h);
            let kept = m.absorption.get(n).map_or(1.0, |a| libm::exp(-a * h));
            one.iter_mut().for_each(|p| *p *= kept);
            one
        });
        for (n, one) in spread.iter().enumerate() {
            p.iter_mut().skip(n).step_by(count).zip(one).for_each(|(p, o)| *p = *o);
        }
        if !steepen_all(&mut p, count, m.steepening, 0.5 * h, &mut left)? {
            return Err(broken(z));
        }
        taken += 1;
        z = if h == goal - z { goal } else { z + h };
        let here = axis(&p);
        let wave = m.wave(&here, &turns);
        if !(wave.compression.is_finite() && wave.intensity.is_finite()) {
            return Err(broken(z));
        }
        let wave = heated(wave, z)?;
        along.push((z, wave));
        if let (true, Some(a), Some(b)) = (count > 1, here.first(), here.last()) {
            ends = [ends[0].max(amplitude(a)), ends[1].max(amplitude(b))];
        }
        if wave.compression > best.1 {
            best = (along.len() - 1, wave.compression, p.clone(), layer);
        }
        // A depth on an interface, to round-off, is the next layer's.
        if m.end - z <= ROUND_OFF * z
            && let Some(beyond) = media.get(layer + 1)
        {
            let through = 2.0 * beyond.impedance / (m.impedance + beyond.impedance);
            p.iter_mut().for_each(|p| *p *= through);
            layer += 1;
            // What passes is the strongest the next layer has of it, so its heating can be largest right here.
            let wave = heated(beyond.wave(&axis(&p), &turns), z)?;
            along.push((z, wave));
            if wave.compression > best.1 {
                best = (along.len() - 1, wave.compression, p.clone(), layer);
            }
        }
        if let (true, Some(m), Some((_, wave))) = (z >= next, media.get(layer), along.last()) {
            stations.push(Station { depth: z, wave: *wave, harmonics: axis(&p).iter().map(amplitude).collect(), power: numbered(power(&p, m), z)? });
            progress::count(stations.len() as f64);
        }
    }

    let (at, highest, field, layer) = best;
    let Some(m) = media.get(layer) else { return Err(Error::Internal("no layer at the focus".into())) };
    let depths: Vec<(f64, f64)> = along.iter().map(|(z, w)| (*z, w.compression)).collect();
    let focus_length = crossing(&depths, at, 0.5 * highest, true).zip(crossing(&depths, at, 0.5 * highest, false)).map(|(far, near)| far - near);
    // Of the rings, the axis first.
    let ring = |i: usize| field.get(i * count..(i + 1) * count).map(|at| (grid.radius(i), m.wave(at, &turns)));
    let mut half = None;
    let mut last = (0.0, highest);
    for i in 0..grid.count {
        let Some((r, w)) = ring(i) else { break };
        if w.compression < 0.5 * highest {
            half = Some(last.0 + (r - last.0) * (last.1 - 0.5 * highest) / (last.1 - w.compression));
            break;
        }
        last = (r, w.compression);
    }
    let shown = half.map_or(grid.count, |h: f64| ((PROFILE_WIDTHS * h / spacing).ceil() as usize).min(grid.count));
    let on_axis = axis(&field);
    let across = std::iter::once((0.0, m.wave(&on_axis, &turns)))
        .chain((0..shown).step_by(shown.div_ceil(PROFILE_ROWS).max(1)).skip(1).filter_map(ring))
        .map(|(r, wave)| Ok((r, heated(wave, depths.get(at).map_or(0.0, |d| d.0))?)))
        .collect::<Result<Vec<_>>>()?;
    let waveform = turns.iter().map(|turn| on_axis.iter().zip(turn).map(|(p, t)| p.re * t.re - p.im * t.im).sum()).collect();
    // The first of the largest.
    let extreme = |of: &dyn Fn(&Wave) -> f64| along.iter().fold([0.0, 0.0], |best, (z, w)| if of(w) > best[1] { [*z, of(w)] } else { best });
    let [compression, heating] = [extreme(&|w| w.compression), extreme(&|w| w.heating)];
    let [deepest, lowest] = extreme(&|w| -w.rarefaction);

    let mut warnings = Vec::new();
    let ka = first.wavenumber * s.radius;
    if ka < LEAST_KA {
        warnings.push(format!("ka is {ka:.3}: the source is too small beside the wavelength for a beam, and the equation solved is that of one"));
    }
    if let Some(f) = s.focal_length {
        let angle = libm::asin((s.radius / f).min(1.0)).to_degrees();
        if angle > WIDEST_ANGLE {
            warnings.push(format!(
                "the half-aperture angle is {angle:.1}°: beyond about {WIDEST_ANGLE}° the beam's equation, which spreads sound along small angles only, puts the focus off its place and its pressure"
            ));
        }
    }
    let nearest = 0.5 * s.radius * libm::cbrt(ka);
    if compression[0] < nearest {
        warnings.push(format!(
            "the highest pressure is {:.4e} m from the source, nearer than the {nearest:.4e} m from which the equation holds",
            compression[0]
        ));
    }
    if ends[1] > LAST_HARMONIC * ends[0] {
        warnings.push(format!(
            "the last of the {count} harmonics comes to {:.1} % of the first: the wave steepens more than they can follow; ask for more",
            100.0 * ends[1] / ends[0]
        ));
    }
    if lost > LOST * source_power {
        warnings.push(format!(
            "the rim of the grid took {:.1} % of the source's power: the beam is wider than the grid; give a larger `width` than {width:.4e} m",
            100.0 * lost / source_power
        ));
    }
    Ok(BeamResult {
        stations,
        compression,
        rarefaction: [deepest, -lowest],
        heating,
        focus_length,
        focus_width: half.map(|h| 2.0 * h),
        across,
        waveform,
        source_power,
        ka,
        gain: s.focal_length.map_or(0.0, |f| rayleigh / f),
        radii: grid.count,
        steps: taken,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every station and every layer's end takes a step of its own, and the full steps come on top of the short first ones.
    #[test]
    fn stations_and_layers_take_steps() {
        assert_eq!(steps_taken(1.0, 2000, &[f64::INFINITY], 1.0, usize::MAX), 2000);
        let few = steps_taken(1.0, 1, &[f64::INFINITY], 1e-3, usize::MAX);
        assert!((1000..1400).contains(&few), "{few}");
        let thin: Vec<f64> = (1..50).map(|i| 3e-4 * f64::from(i)).collect();
        assert!(steps_taken(1.0, 1, &thin, 1.0, usize::MAX) > steps_taken(1.0, 1, &[], 1.0, usize::MAX) + 40);
        assert_eq!(steps_taken(1.0, 1, &[], 1e-3, 10), 10);
    }

    /// A plane wave p₀ sin that steepens has the harmonics 2Jₙ(nσ)/(nσ), σ = βωp₀z/(ρc³) < 1 (E. Fubini,
    /// *Anomalie nella propagazione di onde acustiche di grande ampiezza*, Alta Frequenza 4:530–581, 1935).
    #[test]
    fn a_plane_wave_steepens_as_fubini_says() {
        let bessel = |n: usize, x: f64| {
            // The integral of cos(nθ − x sin θ)/π over half a turn, by the trapezoidal rule.
            let m = 400;
            (0..m)
                .map(|k| {
                    let t = PI * (k as f64 + 0.5) / m as f64;
                    (n as f64 * t - x * t.sin()).cos() / m as f64
                })
                .sum::<f64>()
        };
        let count = 24;
        let sigma = 0.7;
        let mut p = vec![Complex64::ZERO; 3 * count];
        p[0] = Complex64::new(0.0, 2.0);
        p[count] = Complex64::new(1.0, 0.0);
        // With p₀ = 2 and twice the rate β ω/(2ρc³), σ = 2·rate·p₀·z.
        let mut left = 1e9;
        assert!(steepen_all(&mut p, count, 0.25, sigma, &mut left).unwrap());
        assert!(left < 1e9);
        for n in 1..=8usize {
            let x = n as f64 * sigma;
            assert!((p[n - 1].norm() / 2.0 - 2.0 * bessel(n, x) / x).abs() < 1e-6, "{n}: {}", p[n - 1].norm());
            // Half the pressure steepens half as fast, and none not at all.
            assert!((p[count + n - 1].norm() - 2.0 * bessel(n, 0.5 * x) / (0.5 * x)).abs() < 1e-6, "{n}");
            assert_eq!(p[2 * count + n - 1], Complex64::ZERO);
        }
        // A wave that has broken many times over is not followed for ever.
        assert!(!steepen_all(&mut p, count, 1e6, 1.0, &mut left).unwrap());
        assert!(!steepen_all(&mut [Complex64::new(f64::NAN, 0.0); 2], 2, 1.0, 1.0, &mut left).unwrap());
        // One harmonic has nothing to steepen into, however strong it is.
        assert!(steepen_all(&mut [Complex64::new(1e15, 0.0)], 1, 1e6, 1.0, &mut left).unwrap());
        // Nor is one whose steps are more work than is left.
        let before = p.clone();
        assert!(matches!(steepen_all(&mut p, count, 0.25, sigma, &mut 100.0), Err(Error::Limit(_))));
        assert_eq!(p, before);
    }

    #[test]
    fn a_level_is_crossed_between_two_places() {
        let at = [(0.0, 0.0), (1.0, 1.0), (2.0, 4.0), (3.0, 1.0)];
        assert_eq!(crossing(&at, 2, 2.5, true), Some(2.5));
        assert_eq!(crossing(&at, 2, 2.5, false), Some(1.5));
        assert_eq!(crossing(&at, 2, 0.5, true), None);
        assert_eq!(crossing(&at, 9, 0.5, true), None);
    }
}
