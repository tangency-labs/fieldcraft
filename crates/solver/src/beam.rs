//! Charged particles through the field between conductors and the magnetic field of coils: the beam of an
//! electron gun, a cathode-ray tube, a column of lenses.
//!
//! The electric field is the solved one ([`crate::electrostatic`]), −∇φ in the element a particle is in; the
//! magnetic one a uniform field and that of thin coils in vacuum ([`crate::coils`]). The beam's own magnetic
//! field and the particles' radiation are left out.
//!
//! **The motion.** d(γv)/dt = (q/m)(E + v × B), by the leapfrog of J. P. Boris (*Relativistic plasma
//! simulation: optimization of a hybrid code*, Proc. 4th Conf. Num. Sim. Plasmas, 1970, 3–67; C. K. Birdsall,
//! A. B. Langdon, *Plasma Physics via Computer Simulation*, 1991, §4-4 and §15-4): half a step along the
//! velocity, the fields there, half the electric push, the magnetic turn, the other half of the push, and half
//! a step along the new velocity. It is of second order, exact in a uniform electric field at low speed, and
//! the turn does no work. A step crosses at most a share of the element, by the speed or from rest by
//! the field, and turns by at most that share of a radian.
//!
//! **In a section** the particle moves in space all the same: through a plane section's field, uniform
//! along Z, or an axisymmetric one's, turned about the Y axis to where the particle is.
//!
//! **The end.** A flight ends on a conductor, a dielectric or the mesh's boundary; the last step is halved until
//! it stops there. A conductor is a side whose nodes are all on it, also one inside the mesh (a thin
//! electrode), or elements that are in its set.
//!
//! **Its error.** The kinetic energy a particle gains is q times the potential it falls through, whatever its path
//! and the magnetic field: the difference is each flight's `energy_error`.
//!
//! **Space charge.** A source with a current sends a steady beam, each particle standing for a ray of its
//! current I. A step of time Δt leaves the charge I Δt where the ray is in the middle of it, shared among the
//! element's nodes by their shape functions. The rays are flown and the field solved with their charge in
//! turn until the potential stands still (W. B. Herrmannsfeldt, *EGUN: an electron optics and gun design
//! program*, SLAC-331, 1988).
//!
//! A cathode with more electrons than the field takes away gives as many as bring that field to 0 at its
//! surface. Close to it, at a distance δ where the potential is U above its own, that is the current density
//! between plates (C. D. Child, Phys. Rev. (Ser. I) 32:492–511, 1911; I. Langmuir, Phys. Rev. 2:450–486, 1913)
//!
//! J = (4ε₀/9) √(2|q|/m) U^{3/2}/δ².
//!
//! δ is the depth of the element at the surface. U is itself less by the beam's charge, by an amount in
//! proportion to the current. So each ray's current is the root of that equation with U = U₀ − (J/J′) D,
//! U₀ without the beam and D what the charge of the last currents J′ takes: taking U as it is would swing
//! ever wider on a fine mesh.

use std::collections::BTreeMap;

use fieldcraft_fem::electrostatic::Electrostatic;
use fieldcraft_model::{Extent, Model, SPEED_OF_LIGHT, VACUUM_PERMITTIVITY};
use fieldcraft_parallel as parallel;

use crate::coils::Coil;
use crate::electrostatic::{ElectrostaticInput, ElectrostaticResult, Solved, solve_on_mesh};
use crate::{Error, Limits, Result};

/// Most particles, coils and steps of a flight.
pub const MAX_PARTICLES: usize = 10_000;
pub const MAX_COILS: usize = 1000;
pub const MAX_STEPS: usize = 1_000_000;
/// Most steps to cross an element.
const FINEST: f64 = 1000.0; // unit-factors: a count of steps, not a conversion
/// Most points of all the paths together.
pub const MAX_PATH_POINTS: usize = 200_000;

/// The elementary charge, C (exact, SI Brochure, 9th ed., 2019), and the masses of the electron, the proton
/// and the atomic mass unit, kg (CODATA 2018: E. Tiesinga et al., Rev. Mod. Phys. 93:025010, 2021).
pub const ELEMENTARY_CHARGE: f64 = 1.602_176_634e-19;
pub const ELECTRON_MASS: f64 = 9.109_383_701_5e-31;
pub const PROTON_MASS: f64 = 1.672_621_923_69e-27;
pub const ATOMIC_MASS: f64 = 1.660_539_066_60e-27;

/// How far outside an element, in natural coordinates, a point still counts as in it.
const IN: f64 = 1e-9; // unit-factors: a tolerance of natural coordinates, not a conversion

/// How close to an element's side, in natural coordinates, a flight that ends is on it: a few times how far
/// outside it may be.
const ON_SIDE: f64 = 10.0 * IN;

/// How far into its element a particle starts that leaves a surface, as a share of the way to its middle.
const OFF_SURFACE: f64 = 1e-6; // unit-factors: a share of an element, not a conversion

/// Halvings of a step that jumps over an element, and of the one that ends a flight.
const JUMPS: usize = 8;
const HALVINGS: usize = 40;

/// How little the potential changes, as a share of what the beam falls through, once charge and field agree.
const SETTLED: f64 = 1e-4;
/// Most turns of flying the rays and solving their field.
pub const MAX_PASSES: usize = 1000;

/// Flights between two looks at whether the job is cancelled.
const ROUND: usize = 64;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Particle {
    /// C, with its sign.
    pub charge: f64,
    /// At rest, kg.
    pub mass: f64,
}

/// Where particles start.
#[derive(Debug, Clone, PartialEq)]
pub enum Start {
    /// One at a point, m.
    Point([f64; 3]),
    /// From each face, or edge of a section, of a set: `rays` a direction, 1 to 4, at its Gauss points.
    Surface { set: String, rays: u8 },
}

/// The current of a source.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Emission {
    /// Single particles, without a charge that counts.
    Particles,
    /// A, over the whole source: evenly over a surface.
    Current(f64),
    /// As much as the space charge lets from a surface, at rest.
    Limited,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Source {
    pub start: Start,
    /// Of any length. Off a surface when `None`, which a point needs a rest to have.
    pub direction: Option<[f64; 3]>,
    /// The potential that would give the particle its speed from rest, V, not negative.
    pub voltage: f64,
    pub emission: Emission,
}

#[derive(Debug, Clone, PartialEq)]
pub struct BeamInput {
    pub field: ElectrostaticInput,
    pub particle: Particle,
    pub sources: Vec<Source>,
    /// A uniform magnetic field, T.
    pub magnetic: [f64; 3],
    pub coils: Vec<Coil>,
    /// Steps to cross an element, at least.
    pub steps_per_element: f64,
    /// Most steps of a flight.
    pub max_steps: usize,
    /// Most points of each path that are kept; none when 0.
    pub path_points: usize,
    /// Most turns of flying the rays and solving their field.
    pub max_passes: usize,
}

/// How a flight ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Fate {
    /// On the input's conductor of this index.
    Conductor(usize),
    /// On its dielectric of this index.
    Dielectric(usize),
    /// Out of the mesh where no conductor is.
    Boundary,
    /// At rest where nothing pushes it.
    Still,
    /// It took every step it had.
    Flying,
    /// The element it went on to was not found: the mesh is distorted there.
    Lost,
}

/// A particle's flight.
#[derive(Debug, Clone, PartialEq)]
pub struct Track {
    pub start: [f64; 3],
    pub end: [f64; 3],
    pub fate: Fate,
    /// s.
    pub time: f64,
    /// At the end, m/s.
    pub velocity: [f64; 3],
    /// The kinetic energy at the end over the charge's size, V.
    pub voltage: f64,
    /// What it gained but for the potential it fell through, over the larger of the end's voltage and the
    /// most the conductors differ by.
    pub energy_error: f64,
    pub steps: usize,
    /// The index of its source.
    pub source: usize,
    /// The current it stands for, A.
    pub current: f64,
    /// From the start to the end, at most the points asked for.
    pub path: Vec<[f64; 3]>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct BeamResult {
    pub field: ElectrostaticResult,
    /// The sources' in order, a surface's by the element and the side.
    pub tracks: Vec<Track>,
    /// Turns of flying the rays and solving their field; 1 without a current.
    pub passes: usize,
}

/// What a particle has at a time: u = γv.
#[derive(Debug, Clone, Copy)]
struct State {
    x: [f64; 3],
    u: [f64; 3],
    time: f64,
    cell: usize,
    xi: [f64; 3],
    /// Where it was in the middle of its last step.
    middle: (usize, [f64; 3]),
}

/// A ray and what is known of its current.
#[derive(Debug, Clone, Copy)]
struct Ray {
    start: State,
    source: usize,
    supply: Supply,
}

#[derive(Debug, Clone, Copy)]
enum Supply {
    /// A.
    Given(f64),
    /// By Child's law: I = `perveance` U^{3/2} with U the potential from the surface to a point off it.
    Limited { perveance: f64, on: [f64; 3], off: [f64; 3] },
}

/// What is at a point.
#[derive(Debug, Clone, Copy)]
enum Where {
    /// Vacuum in an element.
    Free(usize, [f64; 3]),
    /// The same, in an element that shares no side with the one before.
    Far(usize, [f64; 3]),
    Conductor(usize),
    Dielectric(usize),
    Outside,
}

struct Space<'a> {
    solved: &'a Solved,
    input: &'a BeamInput,
    extent: Option<Extent>,
    /// The elements at each node.
    around: &'a [Vec<usize>],
    /// The conductor each element is of.
    inside: &'a [Option<usize>],
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// a + s b.
fn plus(a: [f64; 3], s: f64, b: [f64; 3]) -> [f64; 3] {
    [0, 1, 2].map(|c| a[c] + s * b[c])
}

fn size(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// γ of u = γv.
fn gamma(u: [f64; 3]) -> f64 {
    let w = size(u) / SPEED_OF_LIGHT;
    libm::hypot(1.0, w)
}

impl Particle {
    /// The size of γv after a fall through a potential from rest.
    fn speed(&self, voltage: f64) -> f64 {
        let k = self.charge.abs() * voltage / (self.mass * SPEED_OF_LIGHT * SPEED_OF_LIGHT);
        SPEED_OF_LIGHT * (k * (k + 2.0)).sqrt()
    }

    /// The other way round.
    fn voltage(&self, u: [f64; 3]) -> f64 {
        // (γ − 1)c² = u²/(γ + 1), which keeps its digits at low speed.
        self.mass * dot(u, u) / (gamma(u) + 1.0) / self.charge.abs()
    }

    /// γv after `time` in the fields.
    fn push(&self, u: [f64; 3], electric: [f64; 3], magnetic: [f64; 3], time: f64) -> [f64; 3] {
        let half = 0.5 * self.charge * time / self.mass;
        let before = plus(u, half, electric);
        let turn = magnetic.map(|b| b * half / gamma(before));
        let middle = plus(before, 1.0, cross(before, turn));
        let after = plus(before, 2.0 / (1.0 + dot(turn, turn)), cross(middle, turn));
        plus(after, half, electric)
    }
}

impl Space<'_> {
    /// Where the solved field has a point of space.
    fn section(&self, x: [f64; 3]) -> [f64; 3] {
        match self.extent {
            None => x,
            Some(Extent::Thickness(_)) => [x[0], x[1], 0.0],
            Some(Extent::Revolved) => [libm::hypot(x[0], x[2]), x[1], 0.0],
        }
    }

    fn kernel(&self, cell: usize) -> Result<Electrostatic<'_>> {
        self.solved.mesh.cells.get(cell).ok_or_else(|| Error::Internal("a particle's element".into()))?.kernel(self.extent)
    }

    fn nodes(&self, cell: usize) -> &[usize] {
        self.solved.mesh.cells.get(cell).map(|c| c.nodes.as_slice()).unwrap_or_default()
    }

    fn sides(&self, cell: usize) -> &'static [&'static [usize]] {
        self.solved.mesh.cells.get(cell).map_or(&[], |c| if self.extent.is_some() { c.kind.edges() } else { c.kind.faces() })
    }

    /// The nodes of a side.
    fn side(&self, cell: usize, side: usize) -> Vec<usize> {
        let nodes = self.nodes(cell);
        self.sides(cell).get(side).into_iter().flat_map(|s| s.iter()).filter_map(|k| nodes.get(*k).copied()).collect()
    }

    /// The conductor all of some nodes are on.
    fn conductor(&self, nodes: &[usize]) -> Option<usize> {
        let of = |n: &usize| self.solved.on.get(*n).copied().flatten();
        let first = nodes.first().and_then(of)?;
        nodes.iter().all(|n| of(n) == Some(first)).then_some(first)
    }

    /// The elements that touch one, in order.
    fn neighbours(&self, cell: usize) -> Vec<usize> {
        let mut all: Vec<usize> = self.nodes(cell).iter().filter_map(|n| self.around.get(*n)).flatten().copied().filter(|c| *c != cell).collect();
        all.sort_unstable();
        all.dedup();
        all
    }

    /// What the element holds, where a point of it is.
    fn holds(&self, cell: usize, xi: [f64; 3]) -> Where {
        if let Some(i) = self.inside.get(cell).copied().flatten() {
            return Where::Conductor(i);
        }
        match self.solved.mesh.cells.get(cell).and_then(|c| c.medium) {
            Some(d) => Where::Dielectric(d),
            None => Where::Free(cell, xi),
        }
    }

    /// What is at a point near the one `from` is at.
    fn find(&self, x: [f64; 3], from: (usize, [f64; 3])) -> Result<Where> {
        let at = self.section(x);
        if at.iter().any(|x| !x.is_finite()) {
            return Err(Error::Invalid("a particle's path is not finite: its field, voltage or start is out of range".into()));
        }
        if let Some(xi) = self.kernel(from.0)?.locate(at, Some(from.1), IN) {
            return Ok(Where::Free(from.0, xi));
        }
        let mut far = None;
        for cell in self.neighbours(from.0) {
            let Some(xi) = self.kernel(cell)?.locate(at, None, IN) else { continue };
            let nodes = self.nodes(cell);
            let shared = (0..self.sides(from.0).len()).map(|s| self.side(from.0, s)).find(|s| s.iter().all(|n| nodes.contains(n)));
            match shared {
                // Through a thin electrode, or into the next element.
                Some(side) => return Ok(self.conductor(&side).map_or_else(|| self.holds(cell, xi), Where::Conductor)),
                None => far = far.or(Some((cell, xi))),
            }
        }
        Ok(match far {
            Some((cell, xi)) => match self.holds(cell, xi) {
                Where::Free(cell, xi) => Where::Far(cell, xi),
                other => other,
            },
            None => Where::Outside,
        })
    }

    /// The potential and the electric field in an element, the field in space at `x`.
    fn electric(&self, x: [f64; 3], cell: usize, xi: [f64; 3]) -> Result<(f64, [f64; 3])> {
        let own = self.solved.mesh.cells.get(cell).map(|c| c.of(&self.solved.result.potential)).unwrap_or_default();
        let label = self.solved.mesh.cells.get(cell).map_or(0, |c| c.label);
        let (potential, e) = self.kernel(cell)?.at(xi, &own).map_err(|e| Error::element(label, e))?;
        let e = if self.extent == Some(Extent::Revolved) {
            let r = libm::hypot(x[0], x[2]);
            // On the axis the field is along it.
            if r > 0.0 { [e[0] * x[0] / r, e[1], e[0] * x[2] / r] } else { [0.0, e[1], 0.0] }
        } else {
            e
        };
        Ok((potential, e))
    }

    fn magnetic(&self, x: [f64; 3]) -> [f64; 3] {
        self.input.coils.iter().fold(self.input.magnetic, |b, coil| plus(b, 1.0, coil.field(x)))
    }

    /// The time of a step from a state; infinite where nothing moves the particle.
    fn pace(&self, s: &State) -> Result<f64> {
        let Particle { charge, mass } = self.input.particle;
        let xyz = self.solved.mesh.cells.get(s.cell).map(|c| (c.xyz.as_slice(), c.kind.edges())).unwrap_or_default();
        let corner = |k: Option<&usize>| k.and_then(|k| xyz.0.get(*k)).copied().unwrap_or_default();
        let across = xyz.1.iter().map(|e| size(plus(corner(e.first()), -1.0, corner(e.get(1))))).fold(f64::INFINITY, f64::min);
        let (_, e) = self.electric(s.x, s.cell, s.xi)?;
        let rate = charge.abs() / mass;
        let g = gamma(s.u);
        // The magnetic force is u × B: a particle at rest feels none, but once the electric field has set it going.
        let moves = size(s.u) > 0.0 || size(e) > 0.0;
        let turn = if moves { rate * size(self.magnetic(s.x)) / g } else { 0.0 };
        let least = [across * g / size(s.u), (2.0 * across / (rate * size(e))).sqrt(), 1.0 / turn].into_iter().fold(f64::INFINITY, f64::min);
        Ok(least / self.input.steps_per_element)
    }

    /// What is at the end of the straight way from `a`, which is at `from`, to `b`. Round an axis the way is nearest to
    /// it at one point between, and a thin electrode there is met although both ends are beyond it.
    fn drift(&self, a: [f64; 3], b: [f64; 3], from: (usize, [f64; 3])) -> Result<Where> {
        let way = plus(b, -1.0, a);
        let share = -(a[0] * way[0] + a[2] * way[2]) / (way[0] * way[0] + way[2] * way[2]);
        if self.extent != Some(Extent::Revolved) || !(share > 0.0 && share < 1.0) {
            return self.find(b, from);
        }
        let (at, far) = match self.find(plus(a, share, way), from)? {
            Where::Free(cell, xi) => ((cell, xi), false),
            Where::Far(cell, xi) => ((cell, xi), true),
            other => return Ok(other),
        };
        Ok(match self.find(b, at)? {
            Where::Free(cell, xi) if far => Where::Far(cell, xi),
            other => other,
        })
    }

    /// A step of `time`: what is at its end, and the state there if it is in vacuum.
    fn step(&self, s: &State, time: f64) -> Result<(Where, State)> {
        let along = |u: [f64; 3]| 0.5 * time / gamma(u);
        let at = plus(s.x, along(s.u), s.u);
        let (cell, xi, far) = match self.drift(s.x, at, (s.cell, s.xi))? {
            Where::Free(cell, xi) => (cell, xi, false),
            Where::Far(cell, xi) => (cell, xi, true),
            other => return Ok((other, *s)),
        };
        let (_, e) = self.electric(at, cell, xi)?;
        let u = self.input.particle.push(s.u, e, self.magnetic(at), time);
        let x = plus(at, along(u), u);
        let middle = (cell, xi);
        let found = self.drift(at, x, (cell, xi))?;
        Ok(match found {
            Where::Free(cell, xi) => (if far { Where::Far(cell, xi) } else { found }, State { x, u, time: s.time + time, cell, xi, middle }),
            Where::Far(cell, xi) => (found, State { x, u, time: s.time + time, cell, xi, middle }),
            other => (other, *s),
        })
    }

    /// What a particle that leaves the mesh at `s` goes through. On a node or an edge of the mesh it is on
    /// sides of several elements at once, some of them between two elements: a conductor's side is what it
    /// meets, or else one that no other element has.
    fn exit(&self, s: &State) -> Result<Fate> {
        let at = self.section(s.x);
        let mut fate = Fate::Lost;
        for cell in std::iter::once(s.cell).chain(self.neighbours(s.cell)) {
            let kernel = self.kernel(cell)?;
            let Some(xi) = (if cell == s.cell { Some(s.xi) } else { kernel.locate(at, None, IN) }) else { continue };
            for side in kernel.sides_at(xi, ON_SIDE) {
                let nodes = self.side(cell, side);
                if let Some(i) = self.conductor(&nodes) {
                    return Ok(Fate::Conductor(i));
                }
                if !self.neighbours(cell).into_iter().any(|c| nodes.iter().all(|n| self.nodes(c).contains(n))) {
                    fate = Fate::Boundary;
                }
            }
        }
        Ok(fate)
    }

    /// The conductor a step meets that passes from an element into one it shares no side with, by the edge or corner they
    /// share. So short a step passes next to that, and a thin electrode there lies across the way, though no element
    /// between the two was seen. A particle that starts on the conductor leaves it.
    fn corner(&self, s: &State, cell: usize) -> Result<Option<usize>> {
        let beyond = self.nodes(cell);
        let shared: Vec<usize> = self.nodes(s.cell).iter().copied().filter(|n| beyond.contains(n)).collect();
        let Some(met) = self.conductor(&shared) else { return Ok(None) };
        Ok(if self.exit(s)? == Fate::Conductor(met) { None } else { Some(met) })
    }

    /// The flight of a ray, and the charge at each node of a beam of 1 A along it where it has a current.
    fn fly(&self, ray: &Ray, current: f64, fall: f64) -> Result<(Track, BTreeMap<usize, f64>)> {
        let start = ray.start;
        let mut charge = BTreeMap::new();
        let mut leave = |from: &State, to: &State| -> Result<()> {
            if current > 0.0 {
                let (cell, xi) = to.middle;
                let held = (to.time - from.time) * self.input.particle.charge.signum();
                for (n, share) in self.nodes(cell).iter().zip(self.kernel(cell)?.shares(xi)) {
                    *charge.entry(*n).or_insert(0.0) += held * share;
                }
            }
            Ok(())
        };
        let particle = self.input.particle;
        let (first, _) = self.electric(start.x, start.cell, start.xi)?;
        let mut path = Path::new(self.input.path_points, start.x);
        let mut s = start;
        let mut steps = 0;
        // The longest the next step may be.
        let mut longest = f64::INFINITY;
        let fate = loop {
            if steps == self.input.max_steps {
                break Fate::Flying;
            }
            fieldcraft_model::progress::check()?;
            steps += 1;
            // At rest in a field that does not push it: the magnetic term alone would keep the steps finite.
            if size(s.u) == 0.0 && size(self.electric(s.x, s.cell, s.xi)?.1) == 0.0 {
                break Fate::Still;
            }
            let mut time = self.pace(&s)?;
            if !time.is_finite() {
                break Fate::Still;
            }
            time = time.min(std::mem::replace(&mut longest, f64::INFINITY));
            let mut next = self.step(&s, time)?;
            // Over an element: shorter steps go through it, and meet a thin electrode on its side.
            for _ in 0..JUMPS {
                if !matches!(next.0, Where::Far(..)) {
                    break;
                }
                time *= 0.5;
                next = self.step(&s, time)?;
            }
            if let Where::Far(cell, _) = next.0
                && let Some(i) = self.corner(&s, cell)?
            {
                break Fate::Conductor(i);
            }
            if let (Where::Free(..) | Where::Far(..), to) = next {
                leave(&s, &to)?;
                s = to;
                path.add(s.x);
                continue;
            }
            // The longest step that does not end the flight.
            let (mut low, mut high, mut last) = (0.0, time, s);
            let mut end = next.0;
            for _ in 0..HALVINGS {
                let middle = 0.5 * (low + high);
                match self.step(&s, middle)? {
                    (Where::Free(..), to) => (low, last) = (middle, to),
                    // Over an element, which may have an electrode on its side: it is gone through first, as above.
                    (Where::Far(..), _) => {
                        longest = 0.5 * middle;
                        break;
                    }
                    (other, _) => (high, end) = (middle, other),
                }
            }
            if longest.is_finite() {
                continue;
            }
            leave(&s, &last)?;
            let moved = last.cell != s.cell;
            s = last;
            break match end {
                Where::Conductor(i) => Fate::Conductor(i),
                Where::Dielectric(i) => Fate::Dielectric(i),
                _ => match self.exit(&s)? {
                    // A step across small elements ends past the neighbours that are searched, which is not out of the
                    // mesh: the flight goes on from the last element found, by steps of its size.
                    Fate::Lost if moved => {
                        path.add(s.x);
                        continue;
                    }
                    fate => fate,
                },
            };
        };
        let (last, _) = self.electric(s.x, s.cell, s.xi)?;
        let voltage = particle.voltage(s.u);
        let gained = voltage - particle.voltage(start.u);
        let fallen = particle.charge.signum() * (first - last);
        let scale = voltage.max(fall);
        let g = gamma(s.u);
        if current > 0.0 && matches!(fate, Fate::Flying | Fate::Still | Fate::Lost) {
            return Err(Error::NotConverged(format!(
                "a ray of source {} does not leave the mesh, so its charge would grow for ever: give it more steps, or a field that carries it away",
                ray.source + 1
            )));
        }
        let track = Track {
            start: start.x,
            end: s.x,
            fate,
            time: s.time,
            velocity: s.u.map(|u| u / g),
            voltage,
            energy_error: if scale > 0.0 { (gained - fallen).abs() / scale } else { 0.0 },
            steps,
            source: ray.source,
            current,
            path: path.end(s.x),
        };
        Ok((track, charge))
    }

    /// The potential from a surface to a point off it that draws the particle.
    fn draw(&self, cell: usize, on: [f64; 3], off: [f64; 3], potential: &[f64]) -> f64 {
        let own = self.solved.mesh.cells.get(cell).map(|c| c.of(potential)).unwrap_or_default();
        let at = |xi| self.kernel(cell).map_or(0.0, |k| k.shares(xi).iter().zip(&own).map(|(n, v)| n * v).sum::<f64>());
        -self.input.particle.charge.signum() * (at(off) - at(on))
    }

    /// The rays that the sources give.
    fn rays(&self, model: &Model) -> Result<Vec<Ray>> {
        let Particle { charge, mass } = self.input.particle;
        let mut out: Vec<Ray> = Vec::new();
        for (source, given) in self.input.sources.iter().enumerate() {
            let speed = self.input.particle.speed(given.voltage);
            let state = |x, cell, xi, off: Option<[f64; 3]>| -> Result<State> {
                let u = match given.direction.or(off) {
                    Some(d) if size(d) > 0.0 && size(d).is_finite() => d.map(|x| speed * x / size(d)),
                    _ if speed == 0.0 => [0.0; 3],
                    _ => return Err(Error::Invalid(format!("source {} has a voltage and no direction", source + 1))),
                };
                if u.iter().any(|c| !c.is_finite()) {
                    return Err(Error::Invalid(format!("source {} gives a momentum that is out of range: lower its voltage", source + 1)));
                }
                Ok(State { x, u, time: 0.0, cell, xi, middle: (cell, xi) })
            };
            match &given.start {
                Start::Point(x) => {
                    // A section drops the third coordinate of a plane, so a NaN there would pass the lookup unseen.
                    if x.iter().any(|c| !c.is_finite()) {
                        return Err(Error::Invalid(format!("source {} starts at a point that is not finite", source + 1)));
                    }
                    let (cell, xi) =
                        self.holder(*x)?.ok_or_else(|| Error::Invalid(format!("source {} is not in the vacuum that is meshed", source + 1)))?;
                    let current = if let Emission::Current(i) = given.emission { i } else { 0.0 };
                    out.push(Ray { start: state(*x, cell, xi, None)?, source, supply: Supply::Given(current) });
                }
                Start::Surface { set, rays } => {
                    let mut own = Vec::new();
                    for (cell, side) in self.surface(model, set, given.direction)? {
                        let kernel = self.kernel(cell)?;
                        own.extend(kernel.side_points(side, *rays).into_iter().map(|p| (cell, p)));
                        if own.len() + out.len() > MAX_PARTICLES {
                            return Err(Error::Limit(format!("the sources give more than {MAX_PARTICLES} particles")));
                        }
                    }
                    let area: f64 = own.iter().map(|(_, p)| p.area).sum();
                    // A prescribed current is spread over the area: a source with none (an axis's edges) has no share to give.
                    if matches!(given.emission, Emission::Current(_)) && !(area > 0.0 && area.is_finite()) {
                        return Err(Error::Invalid(format!("source {} has a current but no area to spread it over", source + 1)));
                    }
                    for (cell, p) in own {
                        let kernel = self.kernel(cell)?;
                        let xi = kernel.deeper(p.xi, OFF_SURFACE);
                        let supply = match given.emission {
                            Emission::Particles => Supply::Given(0.0),
                            Emission::Current(i) => Supply::Given(i * p.area / area),
                            Emission::Limited => {
                                let depth = dot(plus(kernel.place(p.far), -1.0, kernel.place(p.xi)), p.normal);
                                let perveance = 4.0 * VACUUM_PERMITTIVITY / 9.0 * (2.0 * charge.abs() / mass).sqrt() * p.area / (depth * depth);
                                Supply::Limited { perveance, on: p.xi, off: p.far }
                            }
                        };
                        out.push(Ray { start: state(kernel.place(xi), cell, xi, Some(p.normal))?, source, supply });
                    }
                }
            }
            if out.len() > MAX_PARTICLES {
                return Err(Error::Limit(format!("the sources give more than {MAX_PARTICLES} particles")));
            }
        }
        Ok(out)
    }

    /// The first element in vacuum that has a point.
    fn holder(&self, x: [f64; 3]) -> Result<Option<(usize, [f64; 3])>> {
        let at = self.section(x);
        for cell in 0..self.solved.mesh.cells.len() {
            if let Some(xi) = self.kernel(cell)?.locate(at, None, IN)
                && matches!(self.holds(cell, xi), Where::Free(..))
            {
                return Ok(Some((cell, xi)));
            }
        }
        Ok(None)
    }

    /// The sides of a set, each of an element in vacuum that has it: of the two beside an electrode inside the field, the
    /// one `direction` points into, else the first.
    fn surface(&self, model: &Model, set: &str, direction: Option<[f64; 3]>) -> Result<Vec<(usize, usize)>> {
        let resolved = model.resolve_set(set)?;
        let listed: Vec<Vec<u32>> = if self.extent.is_some() {
            resolved.edges.iter().filter_map(|e| model.edge_nodes(*e)).collect()
        } else {
            resolved.faces.iter().filter_map(|f| model.face_nodes(*f)).collect()
        };
        let mut out = Vec::new();
        for labels in listed {
            let nodes: Vec<usize> = labels.iter().filter_map(|l| self.solved.mesh.labels.binary_search(l).ok()).collect();
            // A side of another part.
            if nodes.len() < labels.len() {
                continue;
            }
            let cells = nodes.first().and_then(|n| self.around.get(*n)).into_iter().flatten();
            let beside = cells.filter(|c| matches!(self.holds(**c, [0.0; 3]), Where::Free(..))).filter_map(|c| {
                let side = (0..self.sides(*c).len()).find(|s| {
                    let own = self.side(*c, *s);
                    own.len() == nodes.len() && own.iter().all(|n| nodes.contains(n))
                })?;
                Some((*c, side))
            });
            let beside: Vec<(usize, usize)> = beside.collect();
            let mut chosen = beside.first().copied();
            if let Some(d) = direction {
                for (cell, side) in beside {
                    if self.kernel(cell)?.side_points(side, 1).first().is_some_and(|p| dot(p.normal, d) > 0.0) {
                        chosen = Some((cell, side));
                        break;
                    }
                }
            }
            out.extend(chosen);
        }
        out.sort_unstable();
        out.dedup();
        if out.is_empty() {
            let what = if self.extent.is_some() { "edges" } else { "faces" };
            return Err(Error::Invalid(format!("the source `{set}` has no {what} at the vacuum that is meshed")));
        }
        Ok(out)
    }
}

/// The points of a flight, thinned as they grow too many.
struct Path {
    points: Vec<[f64; 3]>,
    most: usize,
    every: usize,
    skipped: usize,
}

impl Path {
    fn new(most: usize, start: [f64; 3]) -> Path {
        Path { points: if most > 0 { vec![start] } else { Vec::new() }, most, every: 1, skipped: 0 }
    }

    fn add(&mut self, x: [f64; 3]) {
        if self.most == 0 {
            return;
        }
        self.skipped += 1;
        if self.skipped < self.every {
            return;
        }
        self.skipped = 0;
        self.points.push(x);
        // Room for the end.
        if self.points.len() >= self.most {
            let mut keep = false;
            self.points.retain(|_| {
                keep = !keep;
                keep
            });
            self.every *= 2;
        }
    }

    fn end(mut self, x: [f64; 3]) -> Vec<[f64; 3]> {
        if self.most > 0 && self.points.last() != Some(&x) {
            self.points.push(x);
        }
        self.points
    }
}

fn check(input: &BeamInput) -> Result<()> {
    let Particle { charge, mass } = input.particle;
    if !(charge.is_finite() && charge != 0.0 && mass.is_finite() && mass > 0.0) {
        return Err(Error::Invalid("a particle needs a charge that is not 0 and a positive mass".into()));
    }
    if input.sources.is_empty() || input.sources.len() > MAX_PARTICLES {
        return Err(Error::Limit(format!("a beam has 1 to {MAX_PARTICLES} sources, got {}", input.sources.len())));
    }
    for (i, s) in input.sources.iter().enumerate() {
        if !(s.voltage.is_finite() && s.voltage >= 0.0) {
            return Err(Error::Invalid(format!("the voltage of source {} must not be negative, got {} V", i + 1, s.voltage)));
        }
        if s.direction.is_some_and(|d| !(size(d).is_finite() && size(d) > 0.0)) {
            return Err(Error::Invalid(format!("the direction of source {} must not be 0", i + 1)));
        }
    }
    for (i, s) in input.sources.iter().enumerate() {
        let wrong = match (s.emission, &s.start) {
            (Emission::Current(current), _) if !(current.is_finite() && current > 0.0) => "a current must be positive: the particle has the sign",
            (Emission::Limited, Start::Point(_)) => "only a surface emits what the space charge lets it",
            (Emission::Limited, _) if s.voltage != 0.0 => "what the space charge limits starts at rest: it has no voltage",
            (_, Start::Surface { rays, .. }) if !(1..=4).contains(rays) => "a face or edge has 1 to 4 rays a direction",
            _ => continue,
        };
        return Err(Error::Invalid(format!("source {}: {wrong}", i + 1)));
    }
    if !(1..=MAX_PASSES).contains(&input.max_passes) {
        return Err(Error::Limit(format!("a beam takes 1 to {MAX_PASSES} passes, got {}", input.max_passes)));
    }
    if input.coils.len() > MAX_COILS {
        return Err(Error::Limit(format!("a beam has at most {MAX_COILS} coils")));
    }
    if input.magnetic.iter().any(|b| !b.is_finite()) {
        return Err(Error::Invalid("the magnetic field must be finite".into()));
    }
    if !(1.0..=FINEST).contains(&input.steps_per_element) {
        return Err(Error::Invalid(format!("the steps to cross an element must be 1 to {FINEST}, got {}", input.steps_per_element)));
    }
    if !(1..=MAX_STEPS).contains(&input.max_steps) {
        return Err(Error::Limit(format!("a flight has 1 to {MAX_STEPS} steps, got {}", input.max_steps)));
    }
    if input.path_points == 1 {
        return Err(Error::Invalid("a path has at least 2 points, or none".into()));
    }
    Ok(())
}

/// The current of a ray by Child's law, from the potential `free` that draws it without the beam and the
/// `taken` one that the beam's charge takes at the current `last`.
fn limited(perveance: f64, free: f64, taken: f64, last: f64) -> f64 {
    let most = perveance * free.max(0.0) * free.max(0.0).sqrt();
    if last <= 0.0 || taken <= 0.0 {
        return most;
    }
    // The left side rises with the current and the right one falls: one root.
    let (mut low, mut high) = (0.0, most);
    for _ in 0..HALVINGS {
        let middle = 0.5 * (low + high);
        let left = (free - middle / last * taken).max(0.0);
        if middle > perveance * left * left.sqrt() { high = middle } else { low = middle }
    }
    0.5 * (low + high)
}

/// The charge at the nodes of rays of these currents.
fn total(nodes: usize, currents: &[f64], charges: &[BTreeMap<usize, f64>]) -> Vec<f64> {
    let mut out = vec![0.0; nodes];
    for (current, charge) in currents.iter().zip(charges) {
        for (n, q) in charge {
            if let Some(x) = out.get_mut(*n) {
                *x += current * q;
            }
        }
    }
    out
}

/// The field, and the particles' flights through it (the module docs).
pub fn solve_beam(model: &Model, input: &BeamInput, limits: &Limits) -> Result<BeamResult> {
    check(input)?;
    let mut solved = solve_on_mesh(model, &input.field, limits)?;
    let nodes = solved.mesh.labels.len();
    let mut around = vec![Vec::new(); nodes];
    for (i, cell) in solved.mesh.cells.iter().enumerate() {
        for n in &cell.nodes {
            if let Some(a) = around.get_mut(*n) {
                a.push(i);
            }
        }
    }
    let mut inside = vec![None; solved.mesh.cells.len()];
    for (i, conductor) in input.field.conductors.iter().enumerate() {
        for l in model.resolve_set(&conductor.set)?.elements {
            if let Some(x) = solved.mesh.cells.binary_search_by_key(&l, |c| c.label).ok().and_then(|c| inside.get_mut(c)) {
                *x = Some(i);
            }
        }
    }
    fn space<'a>(solved: &'a Solved, input: &'a BeamInput, around: &'a [Vec<usize>], inside: &'a [Option<usize>]) -> Space<'a> {
        Space { solved, input, extent: input.field.section, around, inside }
    }
    let rays = space(&solved, input, &around, &inside).rays(model)?;
    if rays.len().saturating_mul(input.path_points) > MAX_PATH_POINTS {
        return Err(Error::Limit(format!("{} paths of {} points are more than {MAX_PATH_POINTS}: keep fewer points", rays.len(), input.path_points)));
    }
    let potentials = || solved.result.conductors.iter().map(|c| c.potential);
    let fall = potentials().fold(f64::NEG_INFINITY, f64::max) - potentials().fold(f64::INFINITY, f64::min);
    // What draws each ray that the space charge limits.
    let draws = |solved: &Solved, potential: &[f64]| -> Vec<f64> {
        let space = space(solved, input, &around, &inside);
        let draw = |r: &Ray| if let Supply::Limited { on, off, .. } = r.supply { space.draw(r.start.cell, on, off, potential) } else { 0.0 };
        rays.iter().map(draw).collect()
    };
    let free = draws(&solved, &solved.result.potential);
    let supplied = |taken: &[f64], last: &[f64]| -> Vec<f64> {
        let known = |v: &[f64], i: usize| v.get(i).copied().unwrap_or(0.0);
        let supply = |(i, r): (usize, &Ray)| match r.supply {
            Supply::Given(current) => current,
            Supply::Limited { perveance, .. } => limited(perveance, known(&free, i), known(taken, i), known(last, i)),
        };
        rays.iter().enumerate().map(supply).collect()
    };
    let mut currents = supplied(&[], &[]);
    let some_limited = rays.iter().any(|r| matches!(r.supply, Supply::Limited { .. }));
    // A tracer (particles only, no current) deposits no charge, so its voltage does not set the tolerance.
    let scale = input.sources.iter().filter(|s| !matches!(s.emission, Emission::Particles)).map(|s| s.voltage).fold(fall, f64::max);
    // The workers report and are cancelled for this command, as its own thread is.
    let progress = fieldcraft_model::progress::current();
    for pass in 1..=input.max_passes {
        let mut tracks = Vec::with_capacity(rays.len());
        let mut charges = Vec::with_capacity(rays.len());
        let space = space(&solved, input, &around, &inside);
        for round in parallel::blocks(rays.len(), ROUND) {
            fieldcraft_model::progress::check()?;
            let batch: Vec<(&Ray, f64)> = rays.iter().zip(currents.iter().copied()).skip(round.start).take(round.len()).collect();
            let progress = progress.clone();
            let flown = parallel::map_grained(batch.len(), 1, |i| {
                let (ray, current) = batch.get(i).ok_or_else(|| Error::Internal("a particle's index".into()))?;
                fieldcraft_model::progress::scoped(progress.clone(), || space.fly(ray, *current, fall))
            });
            for flight in flown {
                let (track, charge) = flight?;
                tracks.push(track);
                charges.push(charge);
            }
        }
        if currents.iter().all(|c| *c == 0.0) {
            return Ok(BeamResult { field: solved.result, tracks, passes: pass });
        }
        let mut charge = total(nodes, &currents, &charges);
        let (mut conductors, mut potential) = solved.with_charge(&input.field, &charge)?;
        if some_limited {
            let left = draws(&solved, &potential);
            let taken: Vec<f64> = free.iter().zip(&left).map(|(f, l)| f - l).collect();
            currents = supplied(&taken, &currents);
            charge = total(nodes, &currents, &charges);
            (conductors, potential) = solved.with_charge(&input.field, &charge)?;
        }
        let moved = potential.iter().zip(&solved.result.potential).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        // With no free potential (a mesh between prescribed plates alone) a charge moves nothing, so no pass could ever
        // correct the current: refuse it rather than accept it unchecked. In another mesh one too small to move any is fine.
        if solved.result.stats.equations == 0 && moved == 0.0 && charge.iter().any(|q| *q != 0.0) {
            return Err(Error::Invalid(
                "the beam's charge moves no potential: the mesh has no free potential to carry it (mesh the vacuum between the plates)".into(),
            ));
        }
        if !potential.iter().all(|p| p.is_finite()) {
            return Err(Error::Invalid("the beam's potential is not finite: its current is out of range".into()));
        }
        solved.settle(&input.field, conductors, potential, &charge)?;
        if moved <= SETTLED * scale {
            for (track, current) in tracks.iter_mut().zip(&currents) {
                track.current = *current;
            }
            return Ok(BeamResult { field: solved.result, tracks, passes: pass });
        }
    }
    Err(Error::NotConverged(format!(
        "the beam's charge and field do not agree after {} passes: the current is likely more than the field carries away",
        input.max_passes
    )))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Child's law as it is without a beam's charge, and its root with it.
    #[test]
    fn a_limited_current_is_the_laws_root() {
        assert_eq!(limited(2.0, 4.0, 0.0, 0.0), 16.0);
        assert_eq!(limited(2.0, -4.0, 0.0, 0.0), 0.0);
        let i = limited(2.0, 4.0, 1.5, 3.0);
        assert!((i - 2.0 * (4.0 - i / 3.0 * 1.5f64).powf(1.5)).abs() < 1e-9 * i, "{i}");
    }
}
