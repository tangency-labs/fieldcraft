//! Liquid that breaks, splashes and strikes walls, followed as particles: smoothed particle
//! hydrodynamics (SPH) in a vertical plane, per unit of depth.
//!
//! Each particle carries a mass m of liquid, and a smooth kernel W of radius 2h over its neighbours
//! stands for the integrals of the equations of motion (J. J. Monaghan, *Smoothed particle
//! hydrodynamics*, Rep. Prog. Phys. 68:1703–1759, 2005). There is no mesh, so the surface may fold,
//! part and join. W is Wendland's C² function (H. Wendland, Adv. Comput. Math. 4:389–396, 1995), under
//! which particles do not pair (W. Dehnen, H. Aly, MNRAS 425:1068–1082, 2012).
//!
//! **Weakly compressible.** The pressure follows the density, p = (ρ₀c²/7)((ρ/ρ₀)⁷ − 1) (J. J. Monaghan,
//! *Simulating free surface flows with SPH*, J. Comput. Phys. 110:399–406, 1994). With a sound speed c
//! ten times the liquid's highest speed its density changes by about 1 %, whatever the real c is.
//!
//! dρᵢ/dt = ρᵢ Σ (uᵢ − uⱼ)·∇W Vⱼ + δhc Σ 2(ρᵢ − ρⱼ − ρ₀ g·rᵢⱼ/c²) (W′/r) Vⱼ
//! mᵢ duᵢ/dt = −Σ (pᵢ + pⱼ) ∇W VᵢVⱼ + αhcρ₀ Σ (uᵢⱼ·rᵢⱼ/r²) ∇W VᵢVⱼ + 2μ Σ (W′/r) uᵢⱼ VᵢVⱼ + mᵢ g
//!
//! The δ term smooths the density (D. Molteni, A. Colagrossi, Comput. Phys. Commun. 180:861–872, 2009),
//! less the part a liquid at rest has (G. Fourtakas and others, Comput. Fluids 190:346–361, 2019), and the
//! α term damps sound; δ = 0.1 and α = 0.02 are those of S. Marrone and others, *δ-SPH model for simulating
//! violent impact flows*, Comput. Methods Appl. Mech. Engrg. 200:1526–1542, 2011. The α term acts as a
//! kinematic viscosity αhc/8 (Monaghan 2005, §8.1), which the result states. The last term is the
//! liquid's own viscosity μ (J. P. Morris, P. J. Fox, Y. Zhu, J. Comput. Phys. 136:214–226, 1997).
//!
//! **Walls** are layers of fixed particles that take the pressure of the liquid before them, carried on
//! by gravity, and, on a wall that holds the liquid, the velocity opposite to its (S. Adami, X. Y. Hu, N. A.
//! Adams, *A generalized wall boundary condition for smoothed particle hydrodynamics*, J. Comput. Phys.
//! 231:7057–7075, 2012). A wall never pulls: where the pressures add to less than nothing it lets go.
//!
//! **Time.** Kick, drift, kick, with steps of a quarter of h/(c + u) and √(h/a), and h²/(8ν) (Morris and
//! others 1997, eqs. 19–21). Each particle sums over its neighbours in one fixed order, so the result does
//! not depend on the number of threads.
//!
//! **Left out:** the air (trapped pockets collapse), surface tension, turbulence models and the third
//! dimension.

use fieldcraft_parallel as parallel;

use crate::{Error, Result};

/// Most particles of liquid.
pub const MAX_PARTICLES: usize = 400_000;
/// Most blocks of liquid, solid boxes, gauges, rows of the history and pictures.
pub const MAX_BLOCKS: usize = 20;
pub const MAX_BOXES: usize = 20;
pub const MAX_GAUGES: usize = 50;
pub const MAX_ROWS: usize = 5000;
pub const MAX_PICTURES: usize = 50;
/// Most particles that all the pictures list together.
pub const MAX_PICTURED: usize = 200_000;
/// Most work, in particles times steps: some hours on a few cores.
const MAX_WORK: f64 = 2e10;
/// Most particles of the walls, and most cells of the grid that finds neighbours.
const MAX_WALL: usize = 2_000_000;
const MAX_CELLS: usize = 8_000_000;

/// h over the spacing of the particles: about 50 neighbours.
const SMOOTHING: f64 = 2.0;
/// The kernel reaches this many spacings; walls are as thick.
const REACH: f64 = 2.0 * SMOOTHING;
/// The exponent of the pressure's law, for water (R. H. Cole, *Underwater Explosions*, Princeton 1948).
const STIFFENING: f64 = 7.0;
/// The sound speed over the highest speed expected (Monaghan 1994).
const SOUND: f64 = 10.0;
/// δ and α (Marrone and others 2011).
const DIFFUSION: f64 = 0.1;
const DAMPING: f64 = 0.02;
/// The least particles across a block of liquid.
const LEAST_ACROSS: f64 = 4.0;
/// Particles that a task takes.
const GRAIN: usize = 128;
/// Lengths that differ by this share of the spacing are one.
const ROUND_OFF: f64 = 1e-6; // unit-factors: a ratio of lengths

type V = [f64; 2];

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1]]
}

/// a + s b.
fn add(a: V, s: f64, b: V) -> V {
    [a[0] + s * b[0], a[1] + s * b[1]]
}

/// A body of liquid at the start: a rectangle, or the ellipse in it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LiquidBlock {
    /// Its lower left and upper right corners, m.
    pub low: V,
    pub high: V,
    pub round: bool,
    /// m/s.
    pub velocity: V,
    /// Added to the velocity: −s x and s y from the middle, 1/s (a stretch upwards that keeps the area;
    /// 0 but for checks against the drop that has a closed form).
    pub stretch: f64,
}

/// The tank's movement to and fro along x, x = A (1 − cos 2πft), from rest.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Shake {
    /// A, m.
    pub amplitude: f64,
    /// f, Hz.
    pub frequency: f64,
}

/// What to solve.
#[derive(Debug, Clone, PartialEq)]
pub struct SplashInput {
    /// The tank's inner width and height, m; its lower left corner is the origin.
    pub tank: V,
    /// Whether the tank has a lid at its height.
    pub lid: bool,
    pub liquid: Vec<LiquidBlock>,
    /// Solid boxes in the tank, by their lower left and upper right corners, m.
    pub boxes: Vec<[V; 2]>,
    /// ρ₀, kg/m³.
    pub density: f64,
    /// μ, Pa·s.
    pub viscosity: f64,
    /// Whether the walls hold the liquid that touches them.
    pub no_slip: bool,
    /// Downwards, m/s².
    pub gravity: f64,
    pub shake: Option<Shake>,
    /// c, m/s; ten times the highest speed expected without one.
    pub sound_speed: Option<f64>,
    /// Of the particles, m.
    pub spacing: f64,
    /// How long to follow it, s.
    pub time: f64,
    /// Where to read the pressure, m.
    pub gauges: Vec<V>,
    /// Rows of the history, and pictures of the particles, evenly spaced and the last at the end.
    pub rows: usize,
    pub pictures: usize,
}

/// The liquid at a time.
#[derive(Debug, Clone, PartialEq)]
pub struct SplashRow {
    pub time: f64,
    /// How far right and how high the liquid is, m.
    pub front: f64,
    pub top: f64,
    /// Its centre of mass, m.
    pub centre: V,
    /// Its root-mean-square speed, m/s.
    pub speed: f64,
    /// On each surface, N per m of depth: the left wall, the right one, the floor, the lid, the boxes.
    pub forces: Vec<V>,
    /// At the gauges, Pa.
    pub pressures: Vec<f64>,
}

/// The greatest of a quantity over every step, and when.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Peak {
    pub value: f64,
    pub time: f64,
}

/// A particle in a picture.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pictured {
    pub position: V,
    pub velocity: V,
    pub pressure: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct SplashResult {
    pub rows: Vec<SplashRow>,
    /// The greatest force on each surface, N per m of depth, and pressure at each gauge, Pa.
    pub peak_forces: Vec<Peak>,
    pub peak_pressures: Vec<Peak>,
    /// Of the liquid, m/s.
    pub peak_speed: Peak,
    /// The greatest change of the density, as a share of it.
    pub compression: f64,
    pub pictures: Vec<(f64, Vec<Pictured>)>,
    pub particles: usize,
    pub steps: usize,
    /// kg per m of depth, at the start; and what went over the walls.
    pub mass: f64,
    pub spilled: f64,
    pub sound_speed: f64,
    /// αhc/8, m²/s: the kinematic viscosity that the damping of sound adds.
    pub added_viscosity: f64,
    pub warnings: Vec<String>,
}

/// A particle of liquid.
#[derive(Debug, Clone, Copy, Default)]
struct Drop {
    x: V,
    u: V,
    rho: f64,
    m: f64,
    /// dρ/dt and du/dt.
    drho: f64,
    a: V,
    p: f64,
    /// dρ/dt at the start of the step.
    before: f64,
}

/// A particle of a wall: its place, area and surface, and what the liquid before it gives it.
#[derive(Debug, Clone, Copy)]
struct Fixed {
    x: V,
    area: f64,
    surface: usize,
    p: f64,
    /// The liquid's velocity there.
    u: V,
}

/// Cells as wide as the kernel's reach, over the tank and its walls; what is outside belongs to the
/// nearest cell, so that neighbours are still in neighbouring cells.
struct Cells {
    low: V,
    size: f64,
    count: [usize; 2],
}

impl Cells {
    fn at(&self, x: V) -> [usize; 2] {
        [0, 1].map(|k| (((x[k] - self.low[k]) / self.size).max(0.0) as usize).min(self.count[k].saturating_sub(1)))
    }

    /// `items` in the order of their cells, and where each cell starts.
    fn sort<T: Copy>(&self, items: &[T], x: impl Fn(&T) -> V) -> (Vec<T>, Vec<usize>) {
        let cell = |t: &T| {
            let [i, j] = self.at(x(t));
            j * self.count[0] + i
        };
        let mut order: Vec<(usize, usize)> = items.iter().enumerate().map(|(k, t)| (cell(t), k)).collect();
        order.sort_unstable();
        let mut starts = vec![0; self.count[0] * self.count[1] + 1];
        for (c, _) in &order {
            if let Some(s) = starts.get_mut(c + 1) {
                *s += 1;
            }
        }
        let mut total = 0;
        for s in &mut starts {
            total += *s;
            *s = total;
        }
        (order.iter().filter_map(|(_, k)| items.get(*k).copied()).collect(), starts)
    }

    /// Visit the items within the kernel's reach of `x`: the item, r = x − its place, and |r|².
    fn near<'a, T>(&self, items: &'a [T], starts: &[usize], x: V, place: impl Fn(&T) -> V, mut visit: impl FnMut(&'a T, V, f64)) {
        let [ci, cj] = self.at(x);
        let reach = self.size * self.size;
        let last = (ci + 1).min(self.count[0].saturating_sub(1));
        for j in cj.saturating_sub(1)..=(cj + 1).min(self.count[1].saturating_sub(1)) {
            // The cells of a row follow one another.
            let row = j * self.count[0];
            let (Some(from), Some(to)) = (starts.get(row + ci.saturating_sub(1)), starts.get(row + last + 1)) else { continue };
            for t in items.get(*from..*to).unwrap_or_default() {
                let r = sub(x, place(t));
                let rr = dot(r, r);
                if rr < reach {
                    visit(t, r, rr);
                }
            }
        }
    }
}

/// The kernel for one h: W, and W′/r.
#[derive(Clone, Copy)]
struct Kernel {
    h: f64,
    scale: f64,
}

impl Kernel {
    fn new(h: f64) -> Kernel {
        Kernel { h, scale: 7.0 / (4.0 * std::f64::consts::PI * h * h) }
    }

    fn value(&self, r: f64) -> f64 {
        let q = r / self.h;
        let s = (1.0 - 0.5 * q).max(0.0);
        self.scale * s.powi(4) * (2.0 * q + 1.0)
    }

    fn slope(&self, r: f64) -> f64 {
        let s = (1.0 - 0.5 * r / self.h).max(0.0);
        -5.0 * self.scale * s.powi(3) / (self.h * self.h)
    }
}

/// The liquid's constants.
struct Liquid {
    density: f64,
    c: f64,
    viscosity: f64,
    no_slip: bool,
}

impl Liquid {
    fn stiffness(&self) -> f64 {
        self.density * self.c * self.c / STIFFENING
    }

    fn pressure(&self, rho: f64) -> f64 {
        self.stiffness() * ((rho / self.density).powi(7) - 1.0)
    }

    fn at(&self, p: f64) -> f64 {
        self.density * libm::pow((1.0 + p / self.stiffness()).max(0.0), 1.0 / STIFFENING)
    }
}

/// The walls and what finds them.
struct Scene {
    cells: Cells,
    walls: Vec<Fixed>,
    starts: Vec<usize>,
    kernel: Kernel,
    liquid: Liquid,
    surfaces: usize,
}

impl Scene {
    /// Sort the drops, give them and the walls their pressures, and find the drops' rates under the body
    /// force `g`. Returns the force on every surface.
    fn rates(&mut self, drops: &mut Vec<Drop>, g: V) -> Vec<V> {
        let (kernel, liquid, cells) = (self.kernel, &self.liquid, &self.cells);
        for d in drops.iter_mut() {
            d.p = liquid.pressure(d.rho);
        }
        let (sorted, starts) = cells.sort(drops, |d| d.x);
        let place = |d: &Drop| d.x;
        self.walls = parallel::map_grained(self.walls.len(), GRAIN, |k| {
            let mut w = self.walls.get(k).copied()?;
            let (mut weight, mut p, mut u) = (0.0, 0.0, [0.0; 2]);
            cells.near(&sorted, &starts, w.x, place, |d, r, rr| {
                let share = kernel.value(rr.sqrt());
                weight += share;
                p += share * (d.p + d.rho * dot(g, r));
                u = add(u, share, d.u);
            });
            (w.p, w.u) = if weight > 0.0 { ((p / weight).max(0.0), u.map(|v| v / weight)) } else { (0.0, [0.0; 2]) };
            Some(w)
        })
        .into_iter()
        .flatten()
        .collect();
        let (walls, wall_starts) = (&self.walls, &self.starts);
        let hc = kernel.h * liquid.c;
        let rates = parallel::map_grained(sorted.len(), GRAIN, |k| {
            let Some(d) = sorted.get(k) else { return (0.0, [0.0; 2]) };
            let area = d.m / d.rho;
            let (mut drho, mut force) = (0.0, [0.0; 2]);
            cells.near(&sorted, &starts, d.x, place, |o, r, rr| {
                if !(rr > 0.0) {
                    return;
                }
                let slope = kernel.slope(rr.sqrt());
                let v = o.m / o.rho;
                let along = dot(sub(d.u, o.u), r);
                let rest = liquid.density * dot(g, r) / (liquid.c * liquid.c);
                drho += v * slope * (d.rho * along + 2.0 * DIFFUSION * hc * (d.rho - o.rho - rest));
                let push = -(d.p + o.p) + DAMPING * hc * liquid.density * along / rr;
                force = add(force, v * slope * push, r);
                force = add(force, v * slope * 2.0 * liquid.viscosity, sub(d.u, o.u));
            });
            cells.near(
                walls,
                wall_starts,
                d.x,
                |w| w.x,
                |w, r, rr| {
                    let slope = kernel.slope(rr.sqrt());
                    drho += w.area * slope * d.rho * dot(d.u, r);
                    force = add(force, -w.area * slope * (d.p + w.p).max(0.0), r);
                    if liquid.no_slip {
                        force = add(force, w.area * slope * 2.0 * liquid.viscosity, add(d.u, 1.0, w.u));
                    }
                },
            );
            (drho, add(g, area / d.m, force))
        });
        // The same pairs once more, for what the walls feel.
        let pushes = parallel::map_grained(walls.len(), GRAIN, |k| {
            let Some(w) = walls.get(k) else { return [0.0; 2] };
            let mut force = [0.0; 2];
            cells.near(&sorted, &starts, w.x, place, |d, r, rr| {
                let share = w.area * d.m / d.rho * kernel.slope(rr.sqrt());
                force = add(force, -share * (d.p + w.p).max(0.0), r);
                if liquid.no_slip {
                    force = add(force, -share * 2.0 * liquid.viscosity, add(d.u, 1.0, w.u));
                }
            });
            force
        });
        let mut forces = vec![[0.0; 2]; self.surfaces];
        for (w, f) in walls.iter().zip(pushes) {
            if let Some(s) = forces.get_mut(w.surface) {
                *s = add(*s, 1.0, f);
            }
        }
        *drops = sorted;
        for (d, (drho, a)) in drops.iter_mut().zip(rates) {
            (d.drho, d.a) = (drho, a);
        }
        forces
    }

    /// The pressure at `x` by the walls' own rule; 0 where there is no liquid.
    fn gauge(&self, drops: &[Drop], starts: &[usize], x: V, g: V) -> f64 {
        let (mut weight, mut p) = (0.0, 0.0);
        self.cells.near(
            drops,
            starts,
            x,
            |d| d.x,
            |d, r, rr| {
                let share = self.kernel.value(rr.sqrt());
                weight += share;
                p += share * (d.p + d.rho * dot(g, r));
            },
        );
        if weight > 0.0 { (p / weight).max(0.0) } else { 0.0 }
    }
}

/// Points in the middles of the cells that split the rectangle about every `spacing`, and a cell's area.
fn lattice(low: V, high: V, spacing: f64, most: usize) -> Result<(Vec<V>, f64)> {
    let count = [0, 1].map(|k| ((high[k] - low[k]) / spacing).round().max(1.0));
    if !(count[0] * count[1] <= most as f64) {
        return Err(Error::Limit(format!("a spacing of {spacing:.3e} m makes more than {most} particles; take a coarser one")));
    }
    let size = [0, 1].map(|k| (high[k] - low[k]) / count[k]);
    let (nx, ny) = (count[0] as usize, count[1] as usize);
    let points = (0..ny).flat_map(|j| (0..nx).map(move |i| [low[0] + (i as f64 + 0.5) * size[0], low[1] + (j as f64 + 0.5) * size[1]]));
    Ok((points.collect(), size[0] * size[1]))
}

fn overlap(a: &[V; 2], b: &[V; 2], slack: f64) -> bool {
    (0..2).all(|k| a[0][k] + slack < b[1][k] && b[0][k] + slack < a[1][k])
}

fn validate(input: &SplashInput) -> Result<()> {
    let positive = |what: &str, v: f64| {
        if v.is_finite() && v > 0.0 { Ok(()) } else { Err(Error::Invalid(format!("{what} must be positive, got {v}"))) }
    };
    let least = |what: &str, v: f64| {
        if v.is_finite() && v >= 0.0 { Ok(()) } else { Err(Error::Invalid(format!("{what} must be 0 or more, got {v}"))) }
    };
    positive("the tank's width", input.tank[0])?;
    positive("the tank's height", input.tank[1])?;
    positive("the density", input.density)?;
    positive("the spacing", input.spacing)?;
    positive("the time", input.time)?;
    least("the viscosity", input.viscosity)?;
    least("gravity", input.gravity)?;
    if let Some(c) = input.sound_speed {
        positive("the sound speed", c)?;
    }
    if let Some(s) = input.shake {
        positive("the shake's amplitude", s.amplitude)?;
        positive("the shake's frequency", s.frequency)?;
    }
    let count = |what: &str, n: usize, from: usize, to: usize| {
        if (from..=to).contains(&n) { Ok(()) } else { Err(Error::Invalid(format!("the {what} are from {from} to {to}, got {n}"))) }
    };
    count("bodies of liquid", input.liquid.len(), 1, MAX_BLOCKS)?;
    count("solid boxes", input.boxes.len(), 0, MAX_BOXES)?;
    count("gauges", input.gauges.len(), 0, MAX_GAUGES)?;
    count("rows of the history", input.rows, 1, MAX_ROWS)?;
    count("pictures", input.pictures, 0, MAX_PICTURES)?;
    let slack = ROUND_OFF * input.spacing;
    let inside = |what: &str, low: V, high: V, across: f64| {
        let finite = low.iter().chain(&high).all(|v| v.is_finite());
        if !finite || (0..2).any(|k| low[k] < -slack || high[k] > input.tank[k] + slack) {
            return Err(Error::Invalid(format!("{what} is not inside the tank")));
        }
        if (0..2).any(|k| high[k] - low[k] < across * input.spacing - slack) {
            return Err(Error::Invalid(format!("{what} is less than {across} spacings across: take a finer spacing")));
        }
        Ok(())
    };
    for (i, b) in input.liquid.iter().enumerate() {
        inside(&format!("liquid {}", i + 1), b.low, b.high, LEAST_ACROSS)?;
        if !(b.velocity.iter().all(|v| v.is_finite()) && b.stretch.is_finite()) {
            return Err(Error::Invalid(format!("liquid {} needs a finite velocity", i + 1)));
        }
    }
    for (i, [low, high]) in input.boxes.iter().enumerate() {
        // Thinner, the liquid on one side would feel that on the other.
        inside(&format!("box {}", i + 1), *low, *high, REACH)?;
    }
    if input.gauges.iter().any(|g| !g.iter().all(|v| v.is_finite())) {
        return Err(Error::Invalid("a gauge needs a finite place".into()));
    }
    let shapes: Vec<(String, [V; 2])> = input
        .liquid
        .iter()
        .enumerate()
        .map(|(i, b)| (format!("liquid {}", i + 1), [b.low, b.high]))
        .chain(input.boxes.iter().enumerate().map(|(i, b)| (format!("box {}", i + 1), *b)))
        .collect();
    for (i, (a, first)) in shapes.iter().enumerate() {
        for (b, second) in shapes.iter().skip(i + 1) {
            if overlap(first, second, slack) {
                return Err(Error::Invalid(format!("{a} and {b} overlap")));
            }
        }
    }
    Ok(())
}

/// The particles of the walls and the boxes.
fn walls(input: &SplashInput) -> Result<Vec<Fixed>> {
    let thick = REACH * input.spacing;
    let [width, height] = input.tank;
    let top = height + if input.lid { 0.0 } else { thick };
    let mut out = Vec::new();
    let mut fill = |surface: usize, low: V, high: V, hollow: bool| -> Result<()> {
        let (points, area) = lattice(low, high, input.spacing, MAX_WALL)?;
        // The inside of a box, out of the liquid's reach, needs no particles.
        let kept = |x: &V| !hollow || (0..2).any(|k| x[k] - low[k] < thick || high[k] - x[k] < thick);
        out.extend(points.into_iter().filter(kept).map(|x| Fixed { x, area, surface, p: 0.0, u: [0.0; 2] }));
        if out.len() > MAX_WALL {
            Err(Error::Limit(format!("the walls take more than {MAX_WALL} particles; take a coarser spacing")))
        } else {
            Ok(())
        }
    };
    fill(0, [-thick, 0.0], [0.0, top], false)?;
    fill(1, [width, 0.0], [width + thick, top], false)?;
    fill(2, [-thick, -thick], [width + thick, 0.0], false)?;
    if input.lid {
        fill(3, [-thick, height], [width + thick, height + thick], false)?;
    }
    for (i, [low, high]) in input.boxes.iter().enumerate() {
        fill(4 + i, *low, *high, true)?;
    }
    Ok(out)
}

/// The particles of the liquid. A body that stands still on the floor starts with the pressure of its
/// depth; any other one starts without.
fn drops(input: &SplashInput, liquid: &Liquid) -> Result<Vec<Drop>> {
    let mut out = Vec::new();
    for b in &input.liquid {
        let (points, area) = lattice(b.low, b.high, input.spacing, MAX_PARTICLES)?;
        let middle = [0, 1].map(|k| 0.5 * (b.low[k] + b.high[k]));
        let half = [0, 1].map(|k| 0.5 * (b.high[k] - b.low[k]));
        let rests = !b.round && b.low[1] <= ROUND_OFF * input.spacing && b.velocity == [0.0; 2];
        for x in points {
            let r = sub(x, middle);
            if b.round && (r[0] / half[0]).powi(2) + (r[1] / half[1]).powi(2) > 1.0 {
                continue;
            }
            let rho = if rests { liquid.at(input.density * input.gravity * (b.high[1] - x[1])) } else { input.density };
            let u = [b.velocity[0] - b.stretch * r[0], b.velocity[1] + b.stretch * r[1]];
            out.push(Drop { x, u, rho, m: rho * area, ..Drop::default() });
        }
    }
    if out.len() > MAX_PARTICLES {
        return Err(Error::Limit(format!("{} particles of liquid; the limit is {MAX_PARTICLES}: take a coarser spacing", out.len())));
    }
    Ok(out)
}

/// The highest speed to expect: of the bodies as they start, of a fall from the highest liquid, and of
/// the tank.
fn expected_speed(input: &SplashInput) -> f64 {
    let start = input.liquid.iter().fold(0.0_f64, |most, b| {
        let half = [0, 1].map(|k| 0.5 * (b.high[k] - b.low[k]) * b.stretch.abs());
        most.max(dot(b.velocity, b.velocity).sqrt() + dot(half, half).sqrt())
    });
    let top = input.liquid.iter().fold(0.0_f64, |most, b| most.max(b.high[1]));
    let tank = input.shake.map_or(0.0, |s| 2.0 * std::f64::consts::PI * s.frequency * s.amplitude);
    (start * start + 2.0 * input.gravity * top).sqrt() + tank
}

/// Follow the liquid.
pub fn solve_splash(input: &SplashInput) -> Result<SplashResult> {
    validate(input)?;
    let expected = expected_speed(input);
    let c = input.sound_speed.unwrap_or(SOUND * expected);
    if !(expected > 0.0) {
        return Err(Error::Invalid("nothing moves the liquid: it needs gravity, a velocity or a shaken tank".into()));
    }
    if !(c.is_finite() && (input.density * c * c).is_finite()) {
        return Err(Error::Invalid(format!("a sound speed of {c:e} m/s cannot be followed")));
    }
    let h = SMOOTHING * input.spacing;
    let nu = input.viscosity / input.density;
    let longest = (0.25 * h / c).min(if nu > 0.0 { 0.125 * h * h / nu } else { f64::INFINITY });
    let liquid = Liquid { density: input.density, c, viscosity: input.viscosity, no_slip: input.no_slip };
    let mut drops = drops(input, &liquid)?;
    let (particles, mass) = (drops.len(), drops.iter().map(|d| d.m).sum::<f64>());
    if input.pictures.saturating_mul(particles) > MAX_PICTURED {
        return Err(Error::Limit(format!("{} pictures of {particles} particles; together they may list {MAX_PICTURED}: take fewer", input.pictures)));
    }
    let work = input.time / longest * particles as f64;
    if !(work <= MAX_WORK) {
        return Err(Error::Limit(format!(
            "about {:.1e} steps of {particles} particles, more than the limit of {MAX_WORK:.0e} together: take a coarser spacing, a shorter time, a lower sound speed or less viscosity",
            input.time / longest
        )));
    }

    let reach = 2.0 * h;
    let edge = REACH * input.spacing;
    let count = [0, 1].map(|k| ((input.tank[k] + 2.0 * edge) / reach).ceil().max(1.0));
    if !(count[0] * count[1] <= MAX_CELLS as f64) {
        return Err(Error::Limit("the tank is too large for so fine a spacing: bring its walls nearer to the liquid".into()));
    }
    let cells = Cells { low: [-edge; 2], size: reach, count: count.map(|n| n as usize) };
    let (walls, starts) = cells.sort(&walls(input)?, |w| w.x);
    let mut scene = Scene { cells, walls, starts, kernel: Kernel::new(h), liquid, surfaces: 4 + input.boxes.len() };

    // The tank stands still in these axes: its movement is a body force.
    let body = |t: f64| {
        let pushed = input.shake.map_or(0.0, |s| {
            let omega = 2.0 * std::f64::consts::PI * s.frequency;
            s.amplitude * omega * omega * libm::cos(omega * t)
        });
        [-pushed, -input.gravity]
    };
    let mut out = SplashResult {
        rows: Vec::with_capacity(input.rows + 1),
        peak_forces: vec![Peak::default(); scene.surfaces],
        peak_pressures: vec![Peak::default(); input.gauges.len()],
        peak_speed: Peak::default(),
        compression: 0.0,
        pictures: Vec::new(),
        particles,
        steps: 0,
        mass,
        spilled: 0.0,
        sound_speed: c,
        added_viscosity: DAMPING * h * c / 8.0,
        warnings: Vec::new(),
    };
    fieldcraft_model::progress::stage("Liquid followed", Some(input.time), "s");
    let mut t = 0.0;
    let mut forces = scene.rates(&mut drops, body(t));
    let most_steps = (4.0 * MAX_WORK / particles as f64) as usize;
    loop {
        // What the liquid does now.
        let g = body(t);
        let (mut speed, mut acceleration) = (0.0_f64, 0.0_f64);
        for d in &drops {
            speed = speed.max(dot(d.u, d.u));
            acceleration = acceleration.max(dot(d.a, d.a));
            out.compression = out.compression.max((d.rho / input.density - 1.0).abs());
            if !(d.x[0].is_finite() && d.x[1].is_finite() && d.rho > 0.0 && d.rho.is_finite()) {
                return Err(Error::NotConverged(format!("the liquid's motion ran away at {t:.4e} s; take a finer spacing or a higher sound speed")));
            }
        }
        let (speed, acceleration) = (speed.sqrt(), acceleration.sqrt());
        let raise = |peak: &mut Peak, value: f64| {
            if value > peak.value {
                *peak = Peak { value, time: t };
            }
        };
        raise(&mut out.peak_speed, speed);
        for (peak, f) in out.peak_forces.iter_mut().zip(&forces) {
            raise(peak, dot(*f, *f).sqrt());
        }
        let mut pressures = Vec::new();
        if !input.gauges.is_empty() {
            let (sorted, starts) = scene.cells.sort(&drops, |d| d.x);
            pressures = input.gauges.iter().map(|x| scene.gauge(&sorted, &starts, *x, g)).collect();
            for (peak, p) in out.peak_pressures.iter_mut().zip(&pressures) {
                raise(peak, *p);
            }
        }
        // The next row or picture the clock has reached.
        let due = |done: usize, of: usize| of > 0 && t >= input.time * done as f64 / of as f64 * (1.0 - f64::EPSILON);
        let ended = t >= input.time;
        if due(out.rows.len(), input.rows) {
            out.rows.push(row(t, &drops, input.spacing, forces.clone(), pressures));
            fieldcraft_model::progress::count(t);
        }
        if input.pictures > 0 && due(out.pictures.len() + 1, input.pictures) {
            out.pictures.push((t, drops.iter().map(|d| Pictured { position: d.x, velocity: d.u, pressure: d.p }).collect()));
        }
        if ended || drops.is_empty() {
            break;
        }
        fieldcraft_model::progress::check()?;
        if out.steps >= most_steps {
            return Err(Error::Limit(format!(
                "the liquid moves so fast that the steps ran out at {t:.4e} s: raise the sound speed or take a coarser spacing"
            )));
        }

        // Stop at the next row and picture.
        let next = |done: usize, of: usize| if of > 0 { input.time * done as f64 / of as f64 } else { input.time };
        let goal = next(out.rows.len(), input.rows).min(next(out.pictures.len() + 1, input.pictures)).min(input.time);
        let mut dt = longest.min(0.25 * h / (c + speed));
        if acceleration > 0.0 {
            dt = dt.min(0.25 * (h / acceleration).sqrt());
        }
        let left = goal - t;
        let arrives = left <= dt * (1.0 + ROUND_OFF);
        if arrives {
            dt = left;
        } else if left < 2.0 * dt {
            dt = 0.5 * left;
        }
        // Kick, drift with the density foreseen, and kick again.
        for d in &mut drops {
            d.u = add(d.u, 0.5 * dt, d.a);
            d.x = add(d.x, dt, d.u);
            d.rho += dt * d.drho;
            d.before = d.drho;
        }
        t = if arrives { goal } else { t + dt };
        out.steps += 1;
        out.spilled += spill(input, &mut drops, t)?;
        forces = scene.rates(&mut drops, body(t));
        for d in &mut drops {
            // To the mean of the rates at the step's two ends.
            d.rho += 0.5 * dt * (d.drho - d.before);
            d.u = add(d.u, 0.5 * dt, d.a);
        }
    }

    if out.peak_speed.value > c / SOUND {
        out.warnings.push(format!(
            "the liquid reached {:.3} m/s, more than a tenth of the sound speed {c:.3} m/s, and its density changed by {:.1} %: raise the sound speed where the pressures matter",
            out.peak_speed.value,
            100.0 * out.compression
        ));
    }
    if nu > 0.0 && out.added_viscosity > nu {
        out.warnings.push(format!(
            "the damping of sound acts as a kinematic viscosity of {:.2e} m²/s, more than the liquid's own {nu:.2e} m²/s: a finer spacing lowers it",
            out.added_viscosity
        ));
    }
    if out.spilled > 0.0 {
        out.warnings.push(format!("{:.3} kg per m of the liquid went over the walls and was left out from there on", out.spilled));
    }
    Ok(out)
}

/// Take out what has gone over the walls of an open tank, and return its mass; liquid that is through a
/// wall is an error.
fn spill(input: &SplashInput, drops: &mut Vec<Drop>, t: f64) -> Result<f64> {
    let out = |d: &Drop| d.x[0] < 0.0 || d.x[0] > input.tank[0];
    let over = |d: &Drop| !input.lid && d.x[1] > input.tank[1];
    // Past the middle of the walls.
    let deep = 0.5 * REACH * input.spacing;
    let through = |d: &Drop| {
        (out(d) && !over(d) && (d.x[0] < -deep || d.x[0] > input.tank[0] + deep))
            || d.x[1] < -deep
            || (input.lid && d.x[1] > input.tank[1] + deep)
            || input.boxes.iter().any(|[low, high]| (0..2).all(|k| d.x[k] > low[k] + deep && d.x[k] < high[k] - deep))
    };
    if drops.iter().any(through) {
        return Err(Error::NotConverged(format!("liquid went through a wall at {t:.4e} s; take a finer spacing or a higher sound speed")));
    }
    let lost: f64 = drops.iter().filter(|d| out(d) && over(d)).map(|d| d.m).sum();
    if lost > 0.0 {
        drops.retain(|d| !(out(d) && over(d)));
    }
    Ok(lost)
}

fn row(time: f64, drops: &[Drop], spacing: f64, forces: Vec<V>, pressures: Vec<f64>) -> SplashRow {
    let mass: f64 = drops.iter().map(|d| d.m).sum();
    let moment = drops.iter().fold([0.0; 2], |s, d| add(s, d.m, d.x));
    let most = |k: usize| drops.iter().map(|d| d.x[k]).fold(f64::NEG_INFINITY, f64::max) + 0.5 * spacing;
    if !(mass > 0.0) {
        return SplashRow { time, front: 0.0, top: 0.0, centre: [0.0; 2], speed: 0.0, forces, pressures };
    }
    let square: f64 = drops.iter().map(|d| d.m * dot(d.u, d.u)).sum();
    SplashRow { time, front: most(0), top: most(1), centre: moment.map(|v| v / mass), speed: (square / mass).sqrt(), forces, pressures }
}
