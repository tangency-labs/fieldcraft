//! Electrons and ions between two plates, by particle-in-cell in one dimension.
//!
//! Plates at x = 0 and x = d emit particles, take in what reaches them, and are held at potentials 0 and V;
//! or the right plate floats, holding the charge that lands on it. The particles move in the field of the
//! plates and of their own charge, without collisions:
//!
//! d(γv)/dt = qE/m, dx/dt = v, ε₀ dE/dx = ρ, E = −dφ/dx.
//!
//! **Method.** Macro-particles, each a sheet of charge, are moved by the leapfrog; their charge is shared
//! linearly between the two grid points beside them, and the field is read back with the same weights
//! (C. K. Birdsall, A. B. Langdon, *Plasma Physics via Computer Simulation*, McGraw-Hill, 1985, chapters 2
//! and 4). In one dimension Gauss's law gives the field without a system of equations: a sum of the charge
//! from one plate, and one unknown, the charge of a plate, from the voltage or the charge on the floating
//! plate (Birdsall and Langdon, chapter 16; J. P. Verboncoeur, M. V. Alves, V. Vahedi, C. K. Birdsall,
//! *Simultaneous potential and circuit solution for 1D bounded plasma particle simulation codes*, J. Comput.
//! Phys. 104:321–328, 1993).
//!
//! **Emission.** Particles leave a plate with the velocities of a Maxwellian's flux, evenly over the step.
//! Both are taken from Halton's low-discrepancy sequences (J. H. Halton, Numer. Math. 2:84–90, 1960), the
//! quiet start of Birdsall and Langdon, chapter 16, so there are no random numbers. A plate whose emission
//! is limited by space charge alone emits in each step the charge that brings the field at its surface to
//! 0, by Gauss's law (J. W. Watrous, J. W. Luginsland, G. E. Sasser, *An improved space-charge-limited
//! emission algorithm for use in particle-in-cell codes*, Phys. Plasmas 8:289–296, 2001).

use std::cmp::Ordering;
use std::f64::consts::PI;

use fieldcraft_model::{SPEED_OF_LIGHT, VACUUM_PERMITTIVITY, progress};

use crate::beam::{ELEMENTARY_CHARGE, Particle};
use crate::{Error, Result};

/// Most emitters.
pub const MAX_EMITTERS: usize = 8;
/// Fewest and most cells between the plates.
pub const CELLS: std::ops::RangeInclusive<usize> = 10..=10_000;
/// Fewest and most time steps.
pub const STEPS: std::ops::RangeInclusive<usize> = 10..=1_000_000;
/// Fewest and most macro-particles that an emitter sends in a step.
pub const PER_STEP: std::ops::RangeInclusive<usize> = 1..=1000;
/// Most macro-particles between the plates at once.
pub const MAX_PARTICLES: usize = 4_000_000;
/// Most moves of a macro-particle, or of a grid point, in a run.
pub const MAX_WORK: u64 = 50_000_000_000;

/// The largest thermal speed of what a plate emits, as a share of the speed of light: its velocities are
/// drawn from the classical Maxwellian.
const SLOW: f64 = 0.1;
/// ω_p Δt beyond which the leapfrog is unstable (Birdsall and Langdon, chapter 4).
const STABLE: f64 = 2.0;
/// The largest share of the gap that a particle may cross in a step.
const CROSSING: f64 = 0.1;
/// Steps between two looks at whether the job is cancelled.
const ROUND: usize = 64;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Plate {
    /// At x = 0, whose potential is 0.
    Left,
    Right,
}

/// Particles that a plate sends out.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Emitter {
    pub plate: Plate,
    pub particle: Particle,
    /// The size of the current that leaves the plate, A/m²; as much as space charge lets through without.
    pub current: Option<f64>,
    /// kT/e of the particles, V.
    pub temperature: f64,
    /// Macro-particles in a step.
    pub per_step: usize,
}

#[derive(Debug, Clone, PartialEq)]
pub struct GapInput {
    /// Between the plates, m.
    pub gap: f64,
    /// Of the right plate, V; it floats without, from no charge at the start.
    pub voltage: Option<f64>,
    pub emitters: Vec<Emitter>,
    /// s.
    pub duration: f64,
    pub steps: usize,
    pub cells: usize,
    /// The last share of the run, above 0 and at most 1, that the means are taken over.
    pub average: f64,
}

/// What became of an emitter's particles, as means over the last share of the run.
#[derive(Debug, Clone, PartialEq)]
pub struct Flow {
    /// The charge that leaves the plate, with its sign, A/m².
    pub emitted: f64,
    /// The charge that lands on the left and on the right plate, with its sign, A/m².
    pub landed: [f64; 2],
    /// The mean kinetic energy that a particle lands with on each plate, J; none where none land.
    pub energy: [Option<f64>; 2],
    /// Particles in a volume at each grid point, 1/m³.
    pub density: Vec<f64>,
    /// Macro-particles between the plates at the end.
    pub macro_particles: usize,
}

/// The gap at one time.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Moment {
    /// s.
    pub time: f64,
    /// Of the right plate, V.
    pub voltage: f64,
    /// The lowest and the highest potential between the plates, plates included, V.
    pub range: [f64; 2],
    /// The charge that the right plate has gained from particles since the start, C/m².
    pub charge: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct GapResult {
    /// One for each emitter.
    pub flows: Vec<Flow>,
    /// Of the grid points, m.
    pub position: Vec<f64>,
    /// The mean potential at each, V.
    pub potential: Vec<f64>,
    /// Every step's, from the start.
    pub history: Vec<Moment>,
    /// The plasma's angular frequency times the time step, at the mean density or, where it is larger, at that
    /// of what leaves a plate with a given current.
    pub plasma_step: f64,
    /// A cell in Debye lengths, at the mean density and the emitters' temperatures.
    pub debye_cell: f64,
    /// Most cells that a particle crossed in a step.
    pub cells_crossed: f64,
}

/// A sheet of charge.
#[derive(Debug, Clone, Copy)]
struct Body {
    x: f64,
    /// γv, half a step behind x.
    u: f64,
    /// C/m².
    charge: f64,
}

/// Number `i` of Halton's sequence in a base, above 0 for `i` above 0.
fn halton(mut i: u64, base: u64) -> f64 {
    let (mut r, mut f) = (0.0, 1.0);
    // A u64 has 64 digits at most.
    while i > 0 {
        f /= base as f64;
        r += f * (i % base) as f64;
        i /= base;
    }
    r
}

/// The velocity whose γv is `u`.
fn velocity(u: f64) -> f64 {
    let b = u / SPEED_OF_LIGHT;
    u / (1.0 + b * b).sqrt()
}

/// The distance a particle covers in time `s` from γv = `u0` under a constant acceleration `a` of γv, exactly:
/// x = ∫ u/√(1 + u²/c²) dt over u = u0 + a t, which is s (u0 + u1) / (√(1 + u0²/c²) + √(1 + u1²/c²)).
fn displacement(u0: f64, a: f64, s: f64) -> f64 {
    let u1 = u0 + a * s;
    let root = |u: f64| (1.0 + (u / SPEED_OF_LIGHT) * (u / SPEED_OF_LIGHT)).sqrt();
    s * (u0 + u1) / (root(u0) + root(u1))
}

/// The kinetic energy over the mass at γv = `u`: (γ − 1)c².
fn energy(u: f64) -> f64 {
    let b = u / SPEED_OF_LIGHT;
    u * u / (1.0 + (1.0 + b * b).sqrt())
}

/// An emitter and its particles.
struct Species {
    of: Emitter,
    bodies: Vec<Body>,
    /// Sent so far.
    sent: u64,
    /// kT/m to the half, m/s.
    thermal: f64,
    /// Sums over the steps that count: C/m², C/m² times (m/s)², and C/m² at each grid point.
    emitted: f64,
    landed: [f64; 2],
    energy: [f64; 2],
    density: Vec<f64>,
}

/// The grid point before `x` and how far past it `x` is, in cells.
fn place(x: f64, cell: f64, cells: usize) -> (usize, f64) {
    let g = x / cell;
    let i = (g as usize).min(cells - 1);
    (i, g - i as f64)
}

/// Shares the bodies' charge between the grid points beside them.
fn share(bodies: &[Body], cell: f64, cells: usize, onto: &mut [f64]) {
    for b in bodies {
        let (i, f) = place(b.x, cell, cells);
        if let Some([a, c]) = onto.get_mut(i..i + 2) {
            *a += b.charge * (1.0 - f);
            *c += b.charge * f;
        }
    }
}

/// The field at the grid points and the potential there, from the charge at each, C/m². `held` is the right
/// plate's potential, or else `charge` is what it holds.
fn field(rho: &[f64], cell: f64, held: Option<f64>, charge: f64, e: &mut Vec<f64>, phi: &mut Vec<f64>) {
    let cells = rho.len() - 1;
    let last = rho.last().copied().unwrap_or(0.0) / VACUUM_PERMITTIVITY;
    // In each cell, but for the field at the left plate.
    let sum = |sum: &mut f64, r: &f64| {
        *sum += r / VACUUM_PERMITTIVITY;
        Some(*sum)
    };
    let within = || rho.iter().take(cells).scan(0.0, sum);
    let left = match held {
        Some(v) => -v / (cell * cells as f64) - within().sum::<f64>() / cells as f64,
        None => -charge / VACUUM_PERMITTIVITY - last - within().last().unwrap_or(0.0),
    };
    e.clear();
    phi.clear();
    e.push(left);
    phi.push(0.0);
    let (mut before, mut p) = (None, 0.0);
    for w in within() {
        let here = left + w;
        if let Some(b) = before {
            e.push(0.5 * (b + here));
        }
        p -= here * cell;
        phi.push(p);
        before = Some(here);
    }
    e.push(before.unwrap_or(left) + last);
}

impl Species {
    /// Moves the bodies on by a step of `time`. Returns the charge that lands on the right plate, and the
    /// most cells that one crossed.
    fn fly(&mut self, e: &[f64], cell: f64, gap: f64, time: f64, counts: bool) -> (f64, f64) {
        let cells = e.len() - 1;
        let push = self.of.particle.charge / self.of.particle.mass * time;
        let (mut landed, mut energies, mut most) = ([0.0; 2], [0.0; 2], 0.0f64);
        self.bodies.retain_mut(|b| {
            let (i, f) = place(b.x, cell, cells);
            let here = match e.get(i..i + 2) {
                Some([a, c]) => a * (1.0 - f) + c * f,
                _ => 0.0,
            };
            let kick = push * here;
            b.u += kick;
            let v = velocity(b.u);
            let from = b.x;
            b.x += v * time;
            most = most.max(v.abs() * time / cell);
            let (side, wall) = match b.x {
                x if x < 0.0 => (0, 0.0),
                x if x > gap => (1, gap),
                _ => return true,
            };
            // Its velocity is that of the middle of the step: on to when it lands.
            let part = (wall - from) / (b.x - from);
            landed[side] += b.charge;
            energies[side] += b.charge * energy(b.u + (part - 0.5) * kick);
            false
        });
        if counts {
            self.landed.iter_mut().zip(landed).for_each(|(sum, l)| *sum += l);
            self.energy.iter_mut().zip(energies).for_each(|(sum, x)| *sum += x);
        }
        (landed[1], most)
    }

    /// Sends out a step's particles, from the field at the plates. Returns their charge, C/m².
    fn emit(&mut self, e: &[f64], gap: f64, time: f64, counts: bool) -> f64 {
        let q = self.of.particle.charge;
        let ends = (e.first().copied().unwrap_or(0.0), e.last().copied().unwrap_or(0.0));
        // Off the plate.
        let out = match self.of.plate {
            Plate::Left => ends.0,
            Plate::Right => -ends.1,
        };
        let size = match self.of.current {
            Some(j) => j * time,
            None => (VACUUM_PERMITTIVITY * out * q.signum()).max(0.0),
        };
        if size <= 0.0 {
            return 0.0;
        }
        let n = self.of.per_step;
        let charge = size * q.signum() / n as f64;
        let pull = q / self.of.particle.mass * out;
        for _ in 0..n {
            self.sent += 1;
            let v = self.thermal * (-2.0 * libm::log(halton(self.sent, 2))).sqrt();
            // Since it left.
            let since = time * halton(self.sent, 3);
            let x = displacement(v, pull, since);
            let u = v + pull * (since - 0.5 * time);
            self.bodies.push(match self.of.plate {
                Plate::Left => Body { x, u, charge },
                Plate::Right => Body { x: gap - x, u: -u, charge },
            });
        }
        // Those that the field has already pulled back land on the source plate.
        let (mut back, mut back_energy) = (0.0, 0.0);
        let start = self.bodies.len().saturating_sub(n);
        let mut kept = start;
        for i in start..self.bodies.len() {
            if let Some(b) = self.bodies.get(i).copied() {
                if (0.0..=gap).contains(&b.x) {
                    if let Some(to) = self.bodies.get_mut(kept) {
                        *to = b;
                    }
                    kept += 1;
                } else {
                    back += b.charge;
                    // Approximated by the energy at the end of the step, not at the crossing.
                    back_energy += b.charge * energy(b.u);
                }
            }
        }
        self.bodies.truncate(kept);
        let sent = size * q.signum() - back;
        if counts {
            // The gross charge leaves the plate; the returned part lands on it.
            self.emitted += size * q.signum();
            let side = match self.of.plate {
                Plate::Left => 0,
                Plate::Right => 1,
            };
            self.landed[side] += back;
            self.energy[side] += back_energy;
        }
        sent
    }
}

/// The steps that the means are taken over, one at least.
fn counted_steps(input: &GapInput) -> usize {
    ((input.steps as f64 * input.average).ceil() as usize).clamp(1, input.steps)
}

fn check(input: &GapInput) -> Result<()> {
    let wrong = |why: String| Err(Error::Invalid(why));
    let above = |x: f64| x > 0.0 && x.is_finite();
    if !above(input.gap) || !above(input.duration) {
        return wrong("the gap and the duration must be positive".into());
    }
    if input.voltage.is_some_and(|v| !v.is_finite()) {
        return wrong("the voltage must be finite".into());
    }
    if !(input.average > 0.0 && input.average <= 1.0) {
        return wrong(format!("the means are taken over a share of the run above 0 and up to 1, got {}", input.average));
    }
    if !CELLS.contains(&input.cells) {
        return Err(Error::Limit(format!("the gap has {} to {} cells, got {}", CELLS.start(), CELLS.end(), input.cells)));
    }
    if !STEPS.contains(&input.steps) {
        return Err(Error::Limit(format!("a run has {} to {} steps, got {}", STEPS.start(), STEPS.end(), input.steps)));
    }
    if input.emitters.is_empty() || input.emitters.len() > MAX_EMITTERS {
        return wrong(format!("the plates have 1 to {MAX_EMITTERS} emitters, got {}", input.emitters.len()));
    }
    for (i, m) in input.emitters.iter().enumerate() {
        let n = i + 1;
        let p = m.particle;
        if !(p.charge != 0.0 && p.charge.is_finite() && above(p.mass)) {
            return wrong(format!("emitter {n} needs particles with a charge and a mass"));
        }
        if !above(m.temperature) || m.current.is_some_and(|j| !above(j)) {
            return wrong(format!("emitter {n} needs a positive temperature and current"));
        }
        if thermal(m) > SLOW * SPEED_OF_LIGHT {
            return wrong(format!("emitter {n} is too hot: its particles leave at more than {SLOW} of the speed of light"));
        }
        if !PER_STEP.contains(&m.per_step) {
            return Err(Error::Limit(format!(
                "emitter {n} sends {} to {} macro-particles a step, got {}",
                PER_STEP.start(),
                PER_STEP.end(),
                m.per_step
            )));
        }
        if m.current.is_none() && input.emitters.iter().take(i).any(|o| o.current.is_none() && o.plate == m.plate) {
            return wrong(format!("emitter {n} is the second on its plate that only space charge limits: give one of them its current"));
        }
    }
    Ok(())
}

/// The thermal speed √(kT/m), m/s.
fn thermal(m: &Emitter) -> f64 {
    (ELEMENTARY_CHARGE * m.temperature / m.particle.mass).sqrt()
}

/// Refuses a step beyond the leapfrog's limit.
fn stable(plasma_step: f64, steps: usize) -> Result<()> {
    if plasma_step <= STABLE {
        return Ok(());
    }
    Err(Error::Invalid(format!(
        "a step is {plasma_step:.3e} of the plasma's 1/ω_p, and the particles' motion is unstable beyond {STABLE}: take {:.0} steps or more, or a shorter run",
        (steps as f64 * plasma_step / (0.1 * STABLE)).ceil()
    )))
}

/// Refuses steps that are too long for what the plates emit and for the voltage. Returns the largest ω_p Δt
/// of what leaves a plate with a given current.
fn resolved(input: &GapInput, time: f64) -> Result<f64> {
    let mut most = 0.0f64;
    for (i, m) in input.emitters.iter().enumerate() {
        let Particle { charge, mass } = m.particle;
        let fall = (2.0 * charge.abs() * input.voltage.unwrap_or(0.0).abs() / mass).sqrt();
        let share = (thermal(m) + fall).min(SPEED_OF_LIGHT) * time / input.gap;
        // Not a number, too.
        if !matches!(share.partial_cmp(&CROSSING), Some(Ordering::Less | Ordering::Equal)) {
            return Err(Error::Invalid(format!(
                "the particles of emitter {} cross {share:.3e} of the gap in a step, and may cross {CROSSING}: take {:.0} steps or more, or a shorter run",
                i + 1,
                (input.steps as f64 * share / CROSSING).ceil()
            )));
        }
        if let Some(j) = m.current {
            // The density that carries the current at the mean speed of a Maxwellian's flux, √(2kT/πm).
            let density = j / charge.abs() * (0.5 * PI).sqrt() / thermal(m);
            most = most.max((density / VACUUM_PERMITTIVITY / mass).sqrt() * charge.abs() * time);
        }
    }
    stable(most, input.steps)?;
    Ok(most)
}

pub fn solve_plasma_gap(input: &GapInput) -> Result<GapResult> {
    check(input)?;
    let (gap, cells, steps) = (input.gap, input.cells, input.steps);
    let cell = gap / cells as f64;
    let time = input.duration / steps as f64;
    // A duration too short for its steps underflows the time step; the averaging rate would not be finite either.
    if !(time > 0.0 && time.is_finite()) || !(1.0 / (counted_steps(input) as f64 * time)).is_finite() {
        return Err(Error::Invalid("the time step underflows: the duration is too short for its steps".into()));
    }
    let points = cells + 1;
    let start = resolved(input, time)?;
    let mut species: Vec<Species> = input
        .emitters
        .iter()
        .map(|m| Species {
            of: *m,
            bodies: Vec::new(),
            sent: 0,
            thermal: thermal(m),
            emitted: 0.0,
            landed: [0.0; 2],
            energy: [0.0; 2],
            density: vec![0.0; points],
        })
        .collect();
    let counted = counted_steps(input);
    let first = steps - counted;

    let (mut rho, mut own, mut e, mut phi) = (vec![0.0; points], vec![0.0; points], Vec::new(), Vec::new());
    let mut potential = vec![0.0; points];
    let mut history = Vec::with_capacity(steps + 1);
    let (mut charge, mut crossed, mut work) = (0.0, 0.0f64, 0u64);
    for step in 0..=steps {
        if step % ROUND == 0 {
            progress::check()?;
        }
        // The state at the end of each step that counts.
        let shown = step > first;
        rho.fill(0.0);
        for s in &mut species {
            own.fill(0.0);
            share(&s.bodies, cell, cells, &mut own);
            rho.iter_mut().zip(&own).for_each(|(r, o)| *r += o);
            if shown {
                s.density.iter_mut().zip(&own).for_each(|(d, o)| *d += o);
            }
        }
        field(&rho, cell, input.voltage, charge, &mut e, &mut phi);
        let range = phi.iter().fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], p| [a.min(*p), b.max(*p)]);
        if !range.iter().chain(&e).all(|x| x.is_finite()) {
            return Err(Error::Invalid("the field is out of range: check the gap, the voltage and the currents".into()));
        }
        if shown {
            potential.iter_mut().zip(&phi).for_each(|(a, p)| *a += p);
        }
        history.push(Moment { time: step as f64 * time, voltage: phi.last().copied().unwrap_or(0.0), range, charge });
        if step == steps {
            break;
        }
        let counts = step >= first;
        let mut bodies = 0;
        for s in &mut species {
            let (landed, most) = s.fly(&e, cell, gap, time, counts);
            // The measured crossing, not the thermal estimate of `resolved`: a Halton sample or the field can be faster.
            if most > CROSSING * cells as f64 {
                return Err(Error::Limit(format!(
                    "a particle crossed {:.3} of the gap in a step, and may cross {CROSSING}: take {:.0} steps or more, or a shorter run",
                    most / cells as f64,
                    (steps as f64 * most / (CROSSING * cells as f64)).ceil()
                )));
            }
            crossed = crossed.max(most);
            charge += landed;
            let sent = s.emit(&e, gap, time, counts);
            if s.of.plate == Plate::Right {
                charge -= sent;
            }
            bodies += s.bodies.len();
        }
        work = work.saturating_add((bodies + points) as u64);
        if bodies > MAX_PARTICLES || work > MAX_WORK {
            return Err(Error::Limit(format!(
                "{bodies} macro-particles after {} of {steps} steps are too many: send fewer in a step, or take longer steps or a shorter run",
                step + 1
            )));
        }
    }

    let over = 1.0 / counted as f64;
    potential.iter_mut().for_each(|p| *p *= over);
    let rate = 1.0 / (counted as f64 * time);
    let (mut frequency, mut debye) = (0.0, 0.0);
    let mut flows = Vec::with_capacity(species.len());
    for s in species {
        let Particle { charge: q, mass } = s.of.particle;
        let mut density = s.density;
        // The points at the plates have half a cell each.
        for (i, d) in density.iter_mut().enumerate().filter(|(_, d)| **d != 0.0) {
            *d *= over / (q * cell) * if i == 0 || i == cells { 2.0 } else { 1.0 };
        }
        let ends = density.first().copied().unwrap_or(0.0) + density.last().copied().unwrap_or(0.0);
        let mean = (density.iter().sum::<f64>() - 0.5 * ends) / cells as f64;
        frequency += mean * q * q / (VACUUM_PERMITTIVITY * mass);
        debye += mean * q * q / (VACUUM_PERMITTIVITY * ELEMENTARY_CHARGE * s.of.temperature);
        let energy = |side: usize| (s.landed[side] != 0.0).then(|| mass * s.energy[side] / s.landed[side]);
        flows.push(Flow {
            emitted: s.emitted * rate,
            landed: s.landed.map(|l| l * rate),
            energy: [energy(0), energy(1)],
            density,
            macro_particles: s.bodies.len(),
        });
    }
    if !(frequency.is_finite() && debye.is_finite() && flows.iter().flat_map(|f| &f.density).all(|d| d.is_finite())) {
        return Err(Error::Invalid("the density is out of range: check the gap and the currents".into()));
    }
    let plasma_step = (frequency.sqrt() * time).max(start);
    stable(plasma_step, steps)?;
    Ok(GapResult {
        flows,
        position: (0..points).map(|i| gap * i as f64 / cells as f64).collect(),
        potential,
        history,
        plasma_step,
        debye_cell: debye.sqrt() * cell,
        cells_crossed: crossed,
    })
}
