//! Particles carried by a lattice flow: where each goes, how fast, and what ends it.
//!
//! A massless tracer moves with the fluid, `dx/dt = u(x, t)`, by Kutta's third-order rule. A small rigid
//! sphere of diameter `d` and density `ρp` in a fluid of density `ρf` and viscosity `μ` obeys the
//! equation of motion of Maxey & Riley (Phys. Fluids 26 (1983) 883), without its history term and
//! with the drag of finite Reynolds numbers:
//!
//! ```text
//! (ρp + ρf/2) dv/dt = 18 μ φ(Re) / d² (u − v) + (ρp − ρf) g + 3/2 ρf Du/Dt
//! ```
//!
//! drag, weight less buoyancy, and the fluid's own acceleration with the added mass of a sphere
//! (half the fluid it displaces). `Re = ρf |u − v| d / μ`, and `φ = 1 + 0.15 Re^0.687` up to
//! Re = 1000 (Schiller & Naumann, Z. VDI 77 (1933) 318), above it a constant drag coefficient of
//! 0.44 (Newton's regime; Clift, Grace & Weber, Bubbles, Drops, and Particles, 1978, ch. 5).
//! Particles do not act on the fluid or on each other, and lift, Brownian motion and turbulent
//! dispersion are left out.
//!
//! Drag makes the equation stiff for a small particle (its relaxation time may be far below the
//! time it takes to cross a cell), so a step integrates it exactly with the drag linear about the
//! slip it starts with (an exponential Rosenbrock step; Hochbruck & Ostermann, Acta Numerica 19
//! (2010) 209), the fluid's velocity linear in time through its value halfway, and the other forces
//! held at theirs halfway. As the relaxation time goes to zero the step becomes the tracer's. A step
//! crosses at most about half a cell, ends on each saved frame it reaches (the velocity between two
//! frames being linear in time), and is halved while the velocity varies too much over it: a tracer's
//! until it differs from the midpoint rule's by at most [`PATH_ERROR`] of the speed, a sphere's until
//! what the linear drag, and the fluid's velocity linear in time, leave out is at most [`DRAG_ERROR`]
//! of it. So one let go where the fluid hardly moves is followed as it gathers speed.

use fieldcraft_lbm::{FluidResult, Frame};
use fieldcraft_model::BoxFace;
use fieldcraft_render::Vec3;
use fieldcraft_render::flow::{CellGrid, MAX_STREAMLINE_POINTS, MAX_STREAMLINE_STEPS, MAX_STREAMLINES, velocity_at};
use serde::{Deserialize, Serialize};

use crate::{EngineError, Result};

/// A step crosses at most this part of a cell, as a streamline's does.
const STEP: f64 = 0.5;
/// Slower than this part of the flow's largest speed is still.
const STILL: f64 = 1e-6; // unit-factors: relative to the flow's largest speed
/// The most a tracer's velocity over a step may differ between the third-order rule and the midpoint rule, as a part of
/// the speed.
const PATH_ERROR: f64 = 0.01;
/// The most a sphere's velocity may miss by taking the drag, and the fluid's velocity over the step, as linear, as a part
/// of the speed.
const DRAG_ERROR: f64 = 0.003;
/// Most halvings of one step.
const MAX_HALVINGS: u32 = 40;

/// The Reynolds number where the drag coefficient becomes constant.
const NEWTON: f64 = 1000.0; // unit-factors: a Reynolds number
/// The constant drag coefficient above it.
const NEWTON_DRAG: f64 = 0.44;
/// The Reynolds number where a sphere's boundary layer turns turbulent and the drag law ends.
pub const DRAG_LAW_END: f64 = 2e5;

/// A rigid sphere and the fluid around it, in SI.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Sphere {
    pub diameter: f64,
    pub density: f64,
    pub fluid_density: f64,
    pub fluid_viscosity: f64,
    pub gravity: [f64; 3],
}

impl Sphere {
    /// The sphere's mass and its added mass, per volume.
    fn inertia(&self) -> f64 {
        self.density + 0.5 * self.fluid_density
    }

    /// The time the sphere takes to follow the fluid at a small Reynolds number.
    pub fn relaxation_time(&self) -> f64 {
        self.inertia() * self.diameter * self.diameter / (18.0 * self.fluid_viscosity)
    }

    fn reynolds(&self, slip: f64) -> f64 {
        self.fluid_density * slip * self.diameter / self.fluid_viscosity
    }
}

/// The drag over Stokes' at a Reynolds number.
fn drag_factor(re: f64) -> f64 {
    if re <= NEWTON { 1.0 + 0.15 * libm::pow(re.max(0.0), 0.687) } else { NEWTON_DRAG / 24.0 * re }
}

/// How fast the drag over Stokes' grows with the slip: `d(Re φ)/dRe`.
fn drag_slope(re: f64) -> f64 {
    if re <= NEWTON { 1.0 + 0.15 * 1.687 * libm::pow(re.max(0.0), 0.687) } else { NEWTON_DRAG / 12.0 * re }
}

/// Which particles a view shows: massless tracers, or `sphere`s.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ParticleView {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sphere: Option<Sphere>,
    /// A sphere's velocity at its release; the fluid's there when left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub velocity: Option<[f64; 3]>,
    /// Through the saved frames in time, instead of the shown frame held still.
    pub unsteady: bool,
    /// The release, on the frames' clock (unsteady only).
    pub start: f64,
    /// The longest a particle is followed.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub duration: Option<f64>,
    pub count: u32,
    pub max_steps: u32,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seeds: Option<Vec<[f64; 3]>>,
}

/// What ended a particle's path.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum End {
    /// It reached this face of the box.
    Face(BoxFace),
    /// It reached an obstacle.
    Obstacle,
    /// Neither it nor the fluid around it moves.
    Still,
    /// Its time, or the saved frames, ran out.
    Time,
    StepCap,
    /// The points of all the paths reached [`MAX_STREAMLINE_POINTS`].
    Budget,
    /// Its position is no longer a number.
    Lost,
}

/// A particle's path: its positions, their times since its release and its speed at them.
#[derive(Clone, Debug, PartialEq)]
pub struct Path {
    pub points: Vec<Vec3>,
    pub times: Vec<f64>,
    pub speed: Vec<f64>,
    pub end: End,
    /// The largest Reynolds number of the flow past it (0 for a tracer).
    pub reynolds: f64,
}

impl Path {
    /// How many of its points it has reached `time` after its release; `None` before the release.
    pub fn reached(&self, time: f64) -> Option<usize> {
        Some(self.times.partition_point(|t| *t <= time)).filter(|n| *n > 0)
    }

    /// Where it is `time` after its release and how fast, held at its last point after its end.
    pub fn at(&self, time: f64) -> Option<(Vec3, f64)> {
        let n = self.reached(time)?;
        let get = |k: usize| Some((*self.points.get(k)?, *self.speed.get(k)?, *self.times.get(k)?));
        let (p, s, t) = get(n - 1)?;
        let Some((q, r, end)) = get(n) else { return Some((p, s)) };
        let w = (time - t) / (end - t);
        Some((p + (q - p) * w, s + (r - s) * w))
    }
}

/// The flow that carries the particles: one frame held still, or all of them in time.
struct Carrier<'a> {
    grid: CellGrid,
    solid: &'a [bool],
    frames: &'a [Frame],
    /// The box of the cell centres: beyond it the velocity is the nearest centre's.
    inner: [(f64, f64); 3],
    still: f64,
}

impl<'a> Carrier<'a> {
    fn new(r: &'a FluidResult, frames: &'a [Frame]) -> Result<Carrier<'a>> {
        let grid = super::grid(r);
        let n = grid.cell_count().ok_or_else(|| EngineError::Params(format!("step `{}` has no cells", r.step)))?;
        if frames.is_empty() || r.solid.len() != n || frames.iter().any(|f| f.velocity.len() != n) {
            return Err(EngineError::Params(format!("step `{}` does not hold a velocity in every cell", r.step)));
        }
        let half = 0.5 * grid.spacing;
        let speed = |v: &[f32; 3]| crate::results::magnitude(v.map(f64::from));
        let fastest = frames.iter().flat_map(|f| &f.velocity).map(speed).filter(|s| s.is_finite()).fold(0.0, f64::max);
        let inner = [0, 1, 2].map(|a| (grid.start(a) + half, grid.end(a) - half));
        Ok(Carrier { grid, solid: &r.solid, frames, inner, still: STILL * fastest })
    }

    /// The point where the velocity at `p` is read.
    fn inside(&self, p: Vec3) -> Vec3 {
        let [x, y, z] = self.inner;
        let hold = |v: f64, (lo, hi): (f64, f64)| v.min(hi).max(lo);
        Vec3::new(hold(p.x, x), hold(p.y, y), hold(p.z, z))
    }

    /// The frames around `time`, and the later one's weight.
    fn around(&self, time: f64) -> (Option<&'a Frame>, Option<(&'a Frame, f64)>) {
        let after = self.frames.partition_point(|f| f.time <= time);
        let before = self.frames.get(after.saturating_sub(1));
        let later = before.zip(self.frames.get(after)).filter(|_| after > 0).map(|(a, b)| (b, ((time - a.time) / (b.time - a.time)).clamp(0.0, 1.0)));
        (before, later)
    }

    fn in_frame(&self, f: &Frame, p: Vec3) -> Vec3 {
        velocity_at(&self.grid, &f.velocity, self.solid, p).unwrap_or(Vec3::ZERO)
    }

    /// The fluid's velocity at `p`.
    fn velocity(&self, p: Vec3, time: f64) -> Vec3 {
        let p = self.inside(p);
        match self.around(time) {
            (Some(a), None) => self.in_frame(a, p),
            (Some(a), Some((b, w))) => self.in_frame(a, p) * (1.0 - w) + self.in_frame(b, p) * w,
            (None, _) => Vec3::ZERO,
        }
    }

    /// The acceleration of the fluid passing `p` at velocity `u`: its change in time there, and
    /// along its path the central difference over a cell.
    fn acceleration(&self, p: Vec3, time: f64, u: Vec3) -> Vec3 {
        let mut a = Vec3::ZERO;
        if let (Some(f), Some((g, _))) = self.around(time) {
            let q = self.inside(p);
            a = (self.in_frame(g, q) - self.in_frame(f, q)) * (1.0 / (g.time - f.time));
        }
        if u.len() > self.still {
            // (u·∇)U axis by axis: each central difference over the clamped separation along its own axis, so a stencil
            // clipped by a box face (both ends in one coordinate) still gives the derivative there.
            let half = 0.5 * self.grid.spacing;
            for (axis, ua) in [(Vec3::new(1.0, 0.0, 0.0), u.x), (Vec3::new(0.0, 1.0, 0.0), u.y), (Vec3::new(0.0, 0.0, 1.0), u.z)] {
                if ua == 0.0 {
                    continue;
                }
                let (from, to) = (self.inside(p - axis * half), self.inside(p + axis * half));
                let apart = (to - from).dot(axis);
                if apart != 0.0 {
                    a = a + (self.velocity(to, time) - self.velocity(from, time)) * (ua / apart);
                }
            }
        }
        a
    }

    /// The next frame after `time`.
    fn next(&self, time: f64) -> Option<&'a Frame> {
        self.around(time).1.map(|(f, _)| f)
    }
}

/// `(1 − e⁻ᶻ)/z` and `(z − 1 + e⁻ᶻ)/z²`, by its series where the second would cancel.
fn weights(z: f64) -> (f64, f64) {
    if z > 0.01 {
        let one = -libm::expm1(-z) / z;
        (one, (1.0 - one) / z)
    } else {
        (1.0 - z / 2.0 * (1.0 - z / 3.0 * (1.0 - z / 4.0)), 0.5 * (1.0 - z / 3.0 * (1.0 - z / 4.0 * (1.0 - z / 5.0))))
    }
}

/// A sphere's motion with the forces of one instant held and its drag linear about its slip then:
/// `dv/dt = push + rate · slip + J (u' − v' − slip)`, `slip = u − v` at the start.
#[derive(Clone, Copy)]
struct Pull {
    u: Vec3,
    slip: Vec3,
    /// The drag rate `φ/τ`: `J` across the slip.
    rate: f64,
    /// `d(φ |slip|)/d|slip| / τ`: `J` along the slip.
    steep: f64,
    push: Vec3,
}

impl Pull {
    /// The fluid's velocity at `p`, and a sphere's acceleration there by all but the drag.
    fn forces(c: &Carrier, s: &Sphere, p: Vec3, time: f64) -> (Vec3, Vec3) {
        let u = c.velocity(p, time);
        let weight = Vec3::from(s.gravity) * (s.density - s.fluid_density);
        (u, (weight + c.acceleration(p, time, u) * (1.5 * s.fluid_density)) * (1.0 / s.inertia()))
    }

    /// The pull on a sphere of velocity `v` at `p`, and its Reynolds number.
    fn at(c: &Carrier, s: &Sphere, p: Vec3, v: Vec3, time: f64) -> (Pull, f64) {
        let (u, push) = Pull::forces(c, s, p, time);
        let slip = u - v;
        let (re, tau) = (s.reynolds(slip.len()), s.relaxation_time());
        (Pull { u, slip, rate: drag_factor(re) / tau, steep: drag_slope(re) / tau, push }, re)
    }

    /// `a` with its parts across and along the slip scaled by `across` and `along`.
    fn scaled(&self, a: Vec3, across: f64, along: f64) -> Vec3 {
        a * across + self.slip.normalized().map_or(Vec3::ZERO, |e| e * (a.dot(e) * (along - across)))
    }

    /// Position and velocity `h` later, the fluid's velocity changing at the rate `change`.
    fn advance(&self, p: Vec3, v: Vec3, change: Vec3, h: f64) -> (Vec3, Vec3) {
        let a = self.slip * self.rate + self.push;
        let ((one, two), (one_along, two_along)) = (weights(self.rate * h), weights(self.steep * h));
        let moved = self.scaled(a, two, two_along) + self.scaled(change, 0.5 - two, 0.5 - two_along);
        let gained = self.scaled(a, one, one_along) + self.scaled(change, 1.0 - one, 1.0 - one_along);
        (p + v * h + moved * (h * h), v + gained * h)
    }

    /// One step from `p` at `v`, with the forces of its middle: the position and velocity after it,
    /// the Reynolds number then, and the part of the velocity that taking the drag as linear, or the
    /// fluid's velocity as linear over the step, leaves out.
    fn step(&self, c: &Carrier, s: &Sphere, (p, v): (Vec3, Vec3), time: f64, h: f64) -> (Vec3, Vec3, f64, f64) {
        let (halfway, _) = self.advance(p, v, Vec3::ZERO, 0.5 * h);
        let (u, push) = Pull::forces(c, s, halfway, time + 0.5 * h);
        let change = (u - self.u) * (2.0 / h);
        let (q, w) = Pull { push, ..*self }.advance(p, v, change, h);
        let slip = self.u + change * h - w;
        let re = s.reynolds(slip.len());
        let linear = self.slip * self.rate + self.scaled(slip - self.slip, self.rate, self.steep);
        let missed = slip * (drag_factor(re) / s.relaxation_time()) - linear;
        let by_drag = self.scaled(missed, weights(self.rate * h).0, weights(self.steep * h).0).len() * h;
        // A sixth of the second difference of the fluid's velocity: what Simpson's rule adds to the midpoint rule.
        let by_path = (c.velocity(q, time + h) - (self.u + change * h)).len() / 6.0;
        (q, w, re, by_drag.max(by_path))
    }

    /// The speed that sets the step: the fluid's, the sphere's own, and the one it is heading for,
    /// no more than it reaches falling freely over `reach`.
    fn pace(&self, v: Vec3, reach: f64) -> f64 {
        let heading = (self.u + self.push * (1.0 / self.rate)).len();
        let a = (self.u - v) * self.rate + self.push;
        self.u.len().max(v.len()).max(heading.min((a.len() * reach).sqrt()))
    }
}

/// One step of a tracer from `p`, where the fluid moves at `v`, by Kutta's third-order rule: the position after it, and
/// by what part of the largest of its velocities the midpoint rule's differs.
fn drift(c: &Carrier, p: Vec3, v: Vec3, time: f64, h: f64) -> (Vec3, f64) {
    let middle = c.velocity(p + v * (0.5 * h), time + 0.5 * h);
    let last = c.velocity(p + (middle * 2.0 - v) * h, time + h);
    let (missed, speed) = ((v - middle * 2.0 + last).len() / 6.0, v.len().max(middle.len()).max(last.len()));
    (p + (v + middle * 4.0 + last) * (h / 6.0), if speed > 0.0 { missed / speed } else { 0.0 })
}

/// Where the straight way from `p` to `q` first leaves the box `lo`–`hi` (`q` is outside), as a
/// part of it, and the face it leaves through (the nearest to `q` if round-off leaves it on none).
fn exit(lo: Vec3, hi: Vec3, p: Vec3, q: Vec3) -> (f64, BoxFace) {
    let mut first: Option<(f64, BoxFace)> = None;
    let mut near = (f64::INFINITY, BoxFace::XMin);
    for face in BoxFace::ALL {
        let pick = |v: Vec3| match face.axis() {
            0 => v.x,
            1 => v.y,
            _ => v.z,
        };
        let (from, to) = (pick(p), pick(q));
        let (wall, out) = if face.is_max() { (pick(hi), to >= pick(hi)) } else { (pick(lo), to < pick(lo)) };
        if (to - wall).abs() < near.0 {
            near = ((to - wall).abs(), face);
        }
        if out {
            let part = if to == from { 0.0 } else { ((wall - from) / (to - from)).clamp(0.0, 1.0) };
            if first.is_none_or(|(least, _)| part < least) {
                first = Some((part, face));
            }
        }
    }
    first.unwrap_or((1.0, near.1))
}

/// The part of the way from `p` to `q` where it enters the cell `cell` that holds `q`.
fn entry(grid: &CellGrid, cell: usize, p: Vec3, q: Vec3) -> f64 {
    let c = grid.centre(grid.coords(cell));
    let half = 0.5 * grid.spacing;
    let along = |c: f64, from: f64, to: f64| {
        let wall = if to > from { c - half } else { c + half };
        let outside = if to > from { from < wall } else { from > wall };
        if outside && to != from { ((wall - from) / (to - from)).clamp(0.0, 1.0) } else { 0.0 }
    };
    along(c.x, p.x, q.x).max(along(c.y, p.y, q.y)).max(along(c.z, p.z, q.z))
}

/// The paths of `view`'s particles from `seeds` through frame `shown` of `r` held still, or through
/// its frames in time (at most [`MAX_STREAMLINES`], [`MAX_STREAMLINE_STEPS`] steps each and
/// [`MAX_STREAMLINE_POINTS`] points together). A seed outside the fluid starts none.
pub fn follow(r: &FluidResult, shown: usize, view: &ParticleView, seeds: &[Vec3]) -> Result<Vec<Path>> {
    let frames = if view.unsteady { r.frames.get(..) } else { r.frames.get(shown..=shown) };
    let frames = frames.ok_or_else(|| EngineError::Params(format!("step `{}` has no frame {shown}", r.step)))?;
    let carrier = Carrier::new(r, frames)?;
    let last = frames.last().map_or(0.0, |f| f.time);
    let start = if view.unsteady { view.start } else { last };
    let mut end = view.duration.map_or(f64::INFINITY, |d| start + d);
    if view.unsteady {
        end = end.min(last);
    }
    let mut budget = MAX_STREAMLINE_POINTS;
    let mut out = Vec::new();
    for &seed in seeds.iter().take(MAX_STREAMLINES) {
        let fluid = carrier.grid.cell_at(seed).is_some_and(|c| !carrier.solid.get(c).copied().unwrap_or(false));
        if !fluid {
            continue;
        }
        if budget == 0 {
            // Out of points: the seed is still reported, as a path cut short by the budget where it starts.
            out.push(Path {
                points: vec![seed],
                times: vec![0.0],
                speed: vec![carrier.velocity(seed, start).len()],
                end: End::Budget,
                reynolds: 0.0,
            });
            continue;
        }
        let path = path(&carrier, view, seed, (start, end), &mut budget);
        // A tracer that stops where it starts is left out; a sphere at rest, or one that fails on its first step, is kept
        // as a one-point path, which is drawn or counted.
        if path.points.len() >= 2 || (view.sphere.is_some() && matches!(path.end, End::Still | End::Lost)) {
            out.push(path);
        }
    }
    Ok(out)
}

fn path(c: &Carrier, view: &ParticleView, seed: Vec3, (start, end): (f64, f64), budget: &mut usize) -> Path {
    let reach = STEP * c.grid.spacing;
    let (lo, hi) = {
        let b = c.grid.bounds();
        (b.min, b.max)
    };
    let (mut p, mut time) = (seed, start);
    let mut v = view.sphere.and(view.velocity).map_or_else(|| c.velocity(seed, start), Vec3::from);
    let mut path = Path { points: vec![p], times: vec![0.0], speed: vec![v.len()], end: End::StepCap, reynolds: 0.0 };
    *budget = budget.saturating_sub(1);
    for _ in 0..(view.max_steps as usize).min(MAX_STREAMLINE_STEPS) {
        if !(time < end) {
            path.end = End::Time;
            break;
        }
        if *budget == 0 {
            path.end = End::Budget;
            break;
        }
        let pull = view.sphere.map(|s| (s, Pull::at(c, &s, p, v, time)));
        let pace = pull.map_or(v.len(), |(_, (pull, _))| pull.pace(v, reach));
        // Still now, but the next frame may bring a flow: the step must not jump over cells then.
        let pace = c.next(time).map_or(pace, |f| pace.max(c.in_frame(f, c.inside(p)).len()));
        if !(pace > c.still || view.unsteady) {
            path.end = End::Still;
            break;
        }
        let mut h = reach / pace;
        // The step ends on the next frame, or on the last moment, when it reaches it.
        let stop = c.next(time).map_or(end, |f| f.time.min(end));
        let mut lands = !(h < stop - time);
        if lands {
            h = stop - time;
        }
        let (q, w) = match pull {
            None => {
                let (mut q, mut missed) = drift(c, p, v, time, h);
                for _ in 0..MAX_HALVINGS {
                    if missed <= PATH_ERROR {
                        break;
                    }
                    // The fluid's velocity varies much along the step: a tracer let go near still fluid, say.
                    h *= 0.5;
                    lands = false;
                    (q, missed) = drift(c, p, v, time, h);
                }
                (q, c.velocity(q, time + h))
            }
            Some((s, (first, re))) => {
                let mut halvings = 0;
                loop {
                    let (q, w, after, missed) = first.step(c, &s, (p, v), time, h);
                    let speed = first.u.len().max(v.len()).max(w.len());
                    if missed <= DRAG_ERROR * speed || halvings >= MAX_HALVINGS {
                        path.reynolds = path.reynolds.max(re).max(after);
                        break (q, w);
                    }
                    // The drag is far from linear over the step: a sphere let go, say.
                    h *= 0.5;
                    lands = false;
                    halvings += 1;
                }
            }
        };
        if !(q.is_finite() && w.is_finite()) {
            path.end = End::Lost;
            break;
        }
        let ended = match c.grid.cell_at(q) {
            None => {
                let (part, face) = exit(lo, hi, p, q);
                Some((part, End::Face(face)))
            }
            Some(cell) if c.solid.get(cell).copied().unwrap_or(false) => Some((entry(&c.grid, cell, p, q), End::Obstacle)),
            Some(_) => None,
        };
        let part = ended.map_or(1.0, |(part, _)| part);
        path.points.push(p + (q - p) * part);
        path.times.push(time - start + part * h);
        path.speed.push((v + (w - v) * part).len());
        *budget -= 1;
        if let Some((_, why)) = ended {
            path.end = why;
            break;
        }
        (p, v) = (q, w);
        time = if lands { stop } else { time + h };
        if !(time < end) {
            path.end = End::Time;
        }
    }
    path
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flow::tests::channel;

    fn view(sphere: Option<Sphere>) -> ParticleView {
        ParticleView { sphere, velocity: None, unsteady: false, start: 0.0, duration: Some(1.0), count: 1, max_steps: 10_000, seeds: None }
    }

    /// The last point, its time and its speed of the one path from `seed`.
    fn end_of(frame: usize, view: &ParticleView, seed: [f64; 3]) -> (Path, Vec3, f64, f64) {
        let paths = follow(&channel(), frame, view, &[Vec3::from(seed)]).unwrap();
        assert_eq!(paths.len(), 1);
        let p = paths[0].clone();
        let (at, time, speed) = (*p.points.last().unwrap(), *p.times.last().unwrap(), *p.speed.last().unwrap());
        (p, at, time, speed)
    }

    /// In the channel the speed is x + 1/2: a tracer goes as x + 1/2 = eᵗ, leaves by the far face,
    /// and stops on the block in its way.
    #[test]
    fn a_tracer_moves_with_the_fluid() {
        let (p, at, time, _) = end_of(1, &view(None), [0.5, 0.5, 0.5]);
        assert_eq!((p.end, time, p.reynolds), (End::Time, 1.0, 0.0));
        assert!((at.x - (1f64.exp() - 0.5)).abs() < 0.06 && at.y == 0.5 && at.z == 0.5, "{at:?}");
        let whole = ParticleView { duration: None, ..view(None) };
        let (p, at, time, _) = end_of(1, &whole, [0.5, 0.5, 0.5]);
        assert!(p.end == End::Face(BoxFace::XMax) && (at.x - 10.0).abs() < 1e-9, "{:?} {at:?}", p.end);
        // To x = 9.5 (speed 10) in ln 10, the last half cell at that speed.
        assert!((time - (10f64.ln() + 0.05)).abs() < 0.05, "{time}");
        let (p, at, ..) = end_of(1, &whole, [0.5, 1.5, 1.5]);
        assert!(p.end == End::Obstacle && (at.x - 5.0).abs() < 1e-9, "{:?} {at:?}", p.end);
        // In a frame at rest it starts nowhere, nor outside the fluid.
        for (frame, seed) in [(0, [0.5, 0.5, 0.5]), (1, [5.5, 1.5, 1.5]), (1, [-1.0, 0.5, 0.5]), (1, [f64::NAN, 0.5, 0.5])] {
            assert!(follow(&channel(), frame, &whole, &[Vec3::from(seed)]).unwrap().is_empty(), "{frame} {seed:?}");
        }
        assert!(follow(&channel(), 2, &whole, &[]).is_err(), "no frame 2");
    }

    /// Let go next to a plane where the fluid stands still, u = x − 3/2, a tracer and a sphere light enough to follow
    /// the fluid gather speed as x − 3/2 = 10⁻⁴ eᵗ, though their first speed would take a cell in 5000 s.
    #[test]
    fn a_particle_let_go_near_still_fluid_gathers_speed() {
        let mut r = channel();
        for frame in &mut r.frames {
            for (k, v) in frame.velocity.iter_mut().enumerate() {
                *v = [r.grid.coords(k)[0] as f32 - 1.0, 0.0, 0.0];
            }
        }
        let want = 1.5 + 1e-4 * 10f64.exp();
        let mote = Sphere { diameter: 1e-4, density: 1000.0, fluid_density: 1000.0, fluid_viscosity: 1e-3, gravity: [0.0; 3] };
        for (sphere, tolerance) in [(None, 0.02), (Some(mote), 0.15)] {
            let v = ParticleView { duration: Some(10.0), ..view(sphere) };
            let paths = follow(&r, 1, &v, &[Vec3::new(1.5001, 0.5, 0.5)]).unwrap();
            let (at, end) = (*paths[0].points.last().unwrap(), paths[0].end);
            assert!(end == End::Time && (at.x - want).abs() < tolerance, "{sphere:?}: {at:?} {end:?}");
        }
    }

    /// Through the frames the speed is t (x + 1/2), from rest: x + 1/2 = e^(t²/2). The paths end with
    /// the frames, and a later release follows the later flow.
    #[test]
    fn a_tracer_follows_the_frames_in_time() {
        let moving = ParticleView { unsteady: true, duration: None, ..view(None) };
        let (p, at, time, speed) = end_of(0, &moving, [0.5, 0.5, 0.5]);
        assert_eq!((p.end, time, p.speed[0]), (End::Time, 1.0, 0.0));
        assert!((at.x - (0.5f64.exp() - 0.5)).abs() < 0.05, "{at:?}");
        assert!((speed - (at.x + 0.5)).abs() < 1e-6, "the last frame's speed: {speed}");
        let (p, _, time, _) = end_of(0, &ParticleView { start: 0.75, ..moving }, [0.5, 0.5, 0.5]);
        assert!((time - 0.25).abs() < 1e-12 && (p.speed[0] - 0.75).abs() < 1e-6, "{time} {}", p.speed[0]);
        // Where it is between two points, before its release and after its end.
        assert!(p.at(-0.1).is_none() && p.reached(-0.1).is_none());
        assert_eq!(p.at(0.0).unwrap().0, p.points[0]);
        assert_eq!(p.at(9.0).unwrap().0, *p.points.last().unwrap());
        let half = p.at(0.5 * p.times[1]).unwrap().0;
        assert!((half.x - 0.5 * (p.points[0].x + p.points[1].x)).abs() < 1e-12);
    }

    /// Thrown into still fluid without weight, a small sphere slows as Stokes' drag says:
    /// x = v τ (1 − e^(−t/τ)).
    #[test]
    fn a_sphere_slows_in_still_fluid() {
        let s = Sphere { diameter: 1e-3, density: 1000.0, fluid_density: 1e-9, fluid_viscosity: 1e-3, gravity: [0.0; 3] };
        let tau = s.relaxation_time();
        assert!((tau - 1.0 / 18.0).abs() < 1e-9);
        let thrown = ParticleView { velocity: Some([1.0, 0.0, 0.0]), duration: Some(0.1), ..view(Some(s)) };
        let (_, at, time, speed) = end_of(0, &thrown, [0.5, 0.5, 0.5]);
        assert_eq!(time, 0.1);
        let left = (-0.1 / tau).exp();
        assert!((at.x - 0.5 - tau * (1.0 - left)).abs() < 1e-6 && (speed - left).abs() < 1e-6, "{at:?} {speed}");
    }

    /// Quartz dust settles in air at Stokes' speed, and a 1 mm steel ball in water at the speed
    /// where the drag at its Reynolds number (379) carries its weight; both far stiffer than a
    /// step resolves.
    #[test]
    fn spheres_settle_at_their_terminal_speed() {
        let g = fieldcraft_model::units::STANDARD_GRAVITY;
        let dust = Sphere { diameter: 1e-5, density: 2650.0, fluid_density: 1.2, fluid_viscosity: 1.8e-5, gravity: [0.0, 0.0, -g] };
        let (_, at, _, speed) = end_of(0, &ParticleView { duration: Some(20.0), ..view(Some(dust)) }, [2.5, 0.5, 3.5]);
        let stokes = (2650.0 - 1.2) * g * 1e-10 / (18.0 * 1.8e-5);
        assert!((speed / stokes - 1.0).abs() < 5e-3 && ((3.5 - at.z) / (20.0 * stokes) - 1.0).abs() < 5e-3, "{speed} {stokes} {at:?}");
        let ball = Sphere { diameter: 1e-3, density: 7850.0, fluid_density: 1000.0, fluid_viscosity: 1e-3, gravity: [0.0, 0.0, -g] };
        let (p, at, _, speed) = end_of(0, &view(Some(ball)), [2.5, 0.5, 3.5]);
        assert!((speed / 0.3786 - 1.0).abs() < 2e-3 && p.reynolds > 378.0 && p.reynolds < 380.0, "{speed} {}", p.reynolds);
        // The fall in its first second, from a fine Runge–Kutta solution of the same equation:
        // the start is resolved though a cell is a metre.
        assert!(((3.5 - at.z) / 0.36497 - 1.0).abs() < 2e-3, "{at:?}");
        // Followed long enough it lands on the floor.
        let (p, at, ..) = end_of(0, &ParticleView { duration: None, ..view(Some(ball)) }, [2.5, 0.5, 3.5]);
        assert!(p.end == End::Face(BoxFace::ZMin) && at.z.abs() < 1e-9, "{:?} {at:?}", p.end);
    }

    /// A light sphere in a heavy fluid must push half its volume of fluid along: it starts up at
    /// (ρf − ρp) g / (ρp + ρf/2), about 2 g, not at the thousands of g its own mass would take.
    #[test]
    fn a_bubble_starts_with_its_added_mass() {
        let s = Sphere { diameter: 1.0, density: 1.0, fluid_density: 1000.0, fluid_viscosity: 1e-6, gravity: [0.0, 0.0, -10.0] };
        let (_, _, _, speed) = end_of(0, &ParticleView { duration: Some(0.01), ..view(Some(s)) }, [2.5, 0.5, 0.5]);
        let start = 999.0 * 10.0 / 501.0 * 0.01;
        assert!((speed / start - 1.0).abs() < 1e-3, "{speed} {start}");
    }

    /// A sphere as dense as the fluid feels the forces the fluid it replaces would: it moves as a
    /// tracer, weight or not.
    #[test]
    fn a_neutral_sphere_moves_with_the_fluid() {
        let s = Sphere { diameter: 0.01, density: 1000.0, fluid_density: 1000.0, fluid_viscosity: 1e-3, gravity: [0.0, 0.0, -10.0] };
        let (_, at, _, _) = end_of(1, &view(Some(s)), [0.5, 0.5, 0.5]);
        assert!((at.x - (1f64.exp() - 0.5)).abs() < 0.06 && (at.z - 0.5).abs() < 1e-9, "{at:?}");
    }

    /// A heavy sphere released at rest in the moving channel lags a tracer.
    #[test]
    fn a_heavy_sphere_lags_the_fluid() {
        let s = Sphere { diameter: 1e-3, density: 1e4, fluid_density: 1.0, fluid_viscosity: 1e-3, gravity: [0.0; 3] };
        let (_, slow, ..) = end_of(1, &ParticleView { velocity: Some([0.0; 3]), ..view(Some(s)) }, [0.5, 0.5, 0.5]);
        let (_, tracer, ..) = end_of(1, &view(None), [0.5, 0.5, 0.5]);
        assert!(slow.x > 0.5 && slow.x < tracer.x - 0.2, "{slow:?} {tracer:?}");
    }

    /// Hostile numbers end a path; they do not hang or panic.
    #[test]
    fn hostile_spheres_end() {
        for (diameter, density, viscosity, gravity) in
            [(1e-150, 1.0, 1e150, 0.0), (1e150, 1e-300, 1e-150, 1e12), (1e-3, 1e300, 1e-300, 1e12), (1.0, 1.0, 1.0, f64::NAN)]
        {
            let s = Sphere { diameter, density, fluid_density: 1.0, fluid_viscosity: viscosity, gravity: [gravity; 3] };
            for unsteady in [false, true] {
                let v = ParticleView { unsteady, duration: None, max_steps: 50, ..view(Some(s)) };
                let paths = follow(&channel(), 1, &v, &[Vec3::new(0.5, 0.5, 0.5)]).unwrap();
                assert!(paths.iter().all(|p| p.points.len() <= 51 && p.points.iter().all(|q| q.is_finite())), "{s:?}");
            }
        }
        // The weight overflows on the first step: that failed path is kept, so it is counted.
        let s = Sphere { diameter: 1e-150, density: 1e300, fluid_density: 1.0, fluid_viscosity: 1.0, gravity: [1e12, 0.0, 0.0] };
        let paths =
            follow(&channel(), 1, &ParticleView { unsteady: false, duration: None, max_steps: 50, ..view(Some(s)) }, &[Vec3::new(0.5, 0.5, 0.5)])
                .unwrap();
        assert!(paths.len() == 1 && paths[0].points.len() == 1 && paths[0].end == End::Lost, "{paths:?}");
    }
}
