//! Two flows side by side with one wall between them: a heat exchanger's hot and cold passages.
//!
//! Each flow keeps its own lattice, fluid, density scale and conditions, and lies in a box of its own; the boxes touch on
//! a plane ([`SharedWall`]). Nothing but heat crosses it. Both flows step together, with one time step and one spacing.
//!
//! **The exchange.** Behind a lattice face of the plane, each side has a temperature and a resistance to the wall's surface.
//! In watts and kelvin, `P` the power that crosses the face:
//!
//! - a fluid cell, whose D3Q7 population toward the wall leaves as `g` and comes back as `g'`: the halfway wall's temperature
//!   is `T_w = (g + g') / (2 w)` with the weight `w = 1/8` (L. Li, R. Mei, J. F. Klausner, *Boundary conditions for thermal
//!   lattice Boltzmann equation method*, J. Comput. Phys. 237:366–395, 2013, §3), and `g − g' = P / s` with `s = ρ c Δx³ / Δt`
//!   that side's own scale; so `T_w = 8 g − 4 P / s`: the temperature `8 g` behind the resistance `4 / s`;
//! - a conducting solid's cell at `T_s`: half a cell of its conductivity `k` (that lattice's units), the resistance
//!   `1 / (2 k s)`;
//! - the wall itself, of conductance `G` per area: `1 / (G Δx²)`.
//!
//! They are in series, so `P = (T_a − T_b) / (R_a + R_G + R_b)`. The same `P` leaves one side and enters the other, each in its
//! own lattice units, so the exchange conserves energy to round-off whatever the two fluids are. For two fluid cells it never
//! raises `s_a g_a² + s_b g_b²`, however large `G` is, so it sets no limit on the time step. A solid cell takes it with its own
//! temperature implicit, as the fluid's links into it ([`crate::conduction`]).
//!
//! A plate between the passages is either the wall (its conductance `k / t`: no heat along it, no heat capacity) or a conducting
//! obstacle of one of the two flows that fills its box up to the plane (both, and owned once).
//!
//! The cells of an inlet's or outlet's layer are set anew every step, so the wall beside them is insulated
//! ([`SharedWall::open_share`]).
//!
//! **Not supported yet:** a solid at the plane on both sides, turbulence models and wall laws, free surfaces, phase change,
//! refinement boxes, checkpoints and the GPU.

use fieldcraft_model::{BoxFace, FaceCondition, Model, Procedure, ThermalCondition};

use crate::backend::{Backend, Choice};
use crate::flow::{FaceSide, Flow, Made};
use crate::memory::Memory;
use crate::setup::{Obstacle, Setup};
use crate::solve::{FluidResult, Run};
use crate::steady::StopReason;
use crate::{Error, Limits, Result};

/// How far apart, in cells, two boxes may be and still touch.
const ALIGNED: f64 = 1.0e-6; // unit-factors: a share of a cell

/// How far apart, relative, the two steps' lengths may be and still be the same.
const SAME: f64 = 1.0e-9; // unit-factors: a relative difference

/// The wall between two flows' boxes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SharedWallSetup {
    /// The first flow's box face; the second's is the opposite one.
    pub face: BoxFace,
    /// The wall's conductance per area, W/(m² K).
    pub conductance: f64,
}

/// The state of a shared wall after a step.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct SharedWallState {
    /// The power from the first flow into the second (W).
    pub power: f64,
    /// The mean temperature of each side of the wall over the faces heat can cross (K).
    pub temperature: [f64; 2],
}

#[derive(Debug, Clone, Copy)]
struct Pair {
    cells: [usize; 2],
    sides: [FaceSide; 2],
    /// The resistances from each side's temperature to the wall's surface, and all three together (K/W).
    behind: [f64; 2],
    total: f64,
}

/// The shared wall of two flows, face by face.
#[derive(Debug, Clone)]
pub struct SharedWall {
    faces: [BoxFace; 2],
    /// What the flows it lies between were made from.
    made: [Made; 2],
    pairs: Vec<Pair>,
    /// Per flow: watts per lattice heat, and the kelvin its lattice's temperature 0 stands for.
    scale: [f64; 2],
    zero: [f64; 2],
    state: SharedWallState,
    faces_total: usize,
}

impl SharedWall {
    /// The wall between flows prepared from `setups`, which must share the plane, the spacing and the time step.
    pub fn new(setups: [&Setup; 2], flows: [&Flow; 2], wall: SharedWallSetup) -> Result<SharedWall> {
        let faces = [wall.face, wall.face.opposite()];
        if !(wall.conductance > 0.0 && wall.conductance.is_finite()) {
            return Err(Error::Invalid(format!("the shared wall's conductance {} is not a positive number", wall.conductance)));
        }
        let mut scale = [0.0; 2];
        let mut zero = [0.0; 2];
        for (i, (setup, face)) in setups.into_iter().zip(faces).enumerate() {
            let named = |what: String| Error::Invalid(format!("step `{}`: {what}", setup.step));
            let Some(t) = &setup.thermal else { return Err(named("a shared wall needs heat (`thermal`) on both sides".into())) };
            let condition = setup.domain.faces.get(face);
            if !matches!(condition, FaceCondition::Wall {} | FaceCondition::MovingWall { .. } | FaceCondition::Slip {}) {
                return Err(named(format!("box face {} is shared, so it must be a wall, not {}", face.name(), condition.name())));
            }
            if t.faces.get(face.index()) != Some(&ThermalCondition::Adiabatic {}) {
                return Err(named(format!("box face {} is shared, so it takes no other thermal condition", face.name())));
            }
            let unsupported = [
                (setup.level.is_some(), "refinement boxes"),
                (setup.surface.is_some(), "a free surface"),
                (t.phase.is_some(), "melting or freezing"),
                (
                    setup.smagorinsky > 0.0 || setup.vreman > 0.0 || setup.spalart_allmaras.is_some() || setup.wall_model.is_some(),
                    "a turbulence model or a wall law",
                ),
            ];
            if let Some((_, what)) = unsupported.iter().find(|(is, _)| *is) {
                return Err(named(format!("not supported yet: a shared wall with {what}")));
            }
            if let (Some(s), Some(z)) = (scale.get_mut(i), zero.get_mut(i)) {
                (*s, *z) = (t.heat_scale, t.zero);
            }
        }
        for (setup, flow) in setups.into_iter().zip(flows) {
            built_from(setup, flow)?;
        }
        let [a, b] = setups;
        aligned(a, b, wall.face)?;
        if a.time_step != b.time_step {
            return Err(Error::Invalid(format!("the flows' time steps differ: {} and {}", a.time_step, b.time_step)));
        }
        let h = a.grid.spacing;
        let sheet = 1.0 / (wall.conductance * h * h);
        let axis = wall.face.axis();
        let [t1, t2] = [(axis + 1) % 3, (axis + 2) % 3];
        let layer = |s: &Setup, f: BoxFace| if f.is_max() { s.grid.cells[axis].saturating_sub(1) } else { 0 };
        let layers = [layer(a, faces[0]), layer(b, faces[1])];
        let (n1, n2) = (a.grid.cells[t1], a.grid.cells[t2]);
        let mut pairs = Vec::new();
        pairs.try_reserve_exact(n1.saturating_mul(n2)).map_err(|_| Error::Limit("not enough memory for the shared wall".into()))?;
        for j in 0..n2 {
            for i in 0..n1 {
                let mut cells = [0; 2];
                for ((cell, setup), layer) in cells.iter_mut().zip(setups).zip(layers) {
                    let mut p = [0; 3];
                    (p[axis], p[t1], p[t2]) = (layer, i, j);
                    *cell = setup.grid.index(p);
                }
                let sides = [flows[0].face_side(cells[0]), flows[1].face_side(cells[1])];
                if sides.contains(&FaceSide::Insulated) {
                    continue;
                }
                if sides.iter().all(|s| matches!(s, FaceSide::Solid { .. })) {
                    return Err(Error::Invalid(
                        "not supported yet: a conducting solid on both sides of a shared wall; give the plate to one of the two domains".into(),
                    ));
                }
                let resistance = |i: usize| match sides[i] {
                    FaceSide::Solid { solid, .. } => {
                        let solids = setups[i].thermal.as_ref().map_or(&[][..], |t| &t.solids);
                        1.0 / (2.0 * solids.get(solid as usize).map_or(0.0, |s| s.conductivity[axis]) * scale[i])
                    }
                    _ => 4.0 / scale[i],
                };
                let behind = [resistance(0), resistance(1)];
                pairs.push(Pair { cells, sides, behind, total: behind[0] + sheet + behind[1] });
            }
        }
        if pairs.is_empty() {
            return Err(Error::Invalid("no heat can cross the shared wall: neither a fluid nor a conducting solid touches both its sides".into()));
        }
        Ok(SharedWall { faces, made: flows.map(|f| f.made.clone()), pairs, scale, zero, state: SharedWallState::default(), faces_total: n1 * n2 })
    }

    /// The wall after the last step.
    pub fn state(&self) -> SharedWallState {
        self.state
    }

    /// The share of the wall's faces that heat can cross: not those beside an inlet's or outlet's cells or an obstacle
    /// that does not conduct.
    pub fn open_share(&self) -> f64 {
        self.pairs.len() as f64 / self.faces_total.max(1) as f64
    }

    /// The temperature behind side `i` of a face, in kelvin; a solid's is the mean over its last step.
    fn behind(&self, flow: &Flow, pair: &Pair, i: usize) -> f64 {
        let (Some(cell), Some(side), Some(face), Some(zero)) = (pair.cells.get(i), pair.sides.get(i), self.faces.get(i), self.zero.get(i)) else {
            return f64::NAN;
        };
        zero + match side {
            FaceSide::Solid { index, .. } => flow.solid_mean(*index),
            _ => 8.0 * flow.toward(*face, *cell),
        }
    }

    /// One time step of both flows with the exchange between them.
    pub fn step(&mut self, a: &mut Flow, b: &mut Flow) -> Result<()> {
        // Neither streams when the other is unstable: both stay at the last whole step.
        a.collide_step()?;
        b.collide_step()?;
        a.stream_step();
        b.stream_step();
        // What a solid takes, `x − y T` with its temperature implicit, before it steps.
        for pair in &self.pairs {
            for (i, side) in pair.sides.iter().enumerate() {
                let FaceSide::Solid { index, .. } = *side else { continue };
                let other = if i == 0 { self.behind(b, pair, 1) } else { self.behind(a, pair, 0) };
                let (scale, zero) = (self.scale[i], self.zero[i]);
                let per_kelvin = 1.0 / (pair.total * scale);
                let flow: &mut Flow = if i == 0 { a } else { b };
                flow.solid_link(index, (other - zero) * per_kelvin, per_kelvin);
            }
        }
        a.stream_thermal();
        b.stream_thermal();
        let mut power = 0.0;
        let mut sum = [0.0; 2];
        for pair in &self.pairs {
            let behind = [self.behind(a, pair, 0), self.behind(b, pair, 1)];
            let p = (behind[0] - behind[1]) / pair.total;
            power += p;
            sum[0] += behind[0] - p * pair.behind[0];
            sum[1] += behind[1] + p * pair.behind[1];
            for (i, leaves) in [p, -p].into_iter().enumerate() {
                let flow: &mut Flow = if i == 0 { a } else { b };
                flow.leave_through(self.faces[i], pair.cells[i], leaves / self.scale[i], pair.sides[i] == FaceSide::Fluid);
            }
        }
        // Both flows end the step, whichever fails; a step that failed leaves the wall at the last whole one.
        let ended = [a.end_step(), b.end_step()];
        ended.into_iter().collect::<Result<()>>()?;
        self.state = SharedWallState { power, temperature: sum.map(|s| s / self.pairs.len() as f64) };
        Ok(())
    }

    fn advance(&mut self, a: &mut Flow, b: &mut Flow, steps: u64) -> Result<()> {
        for _ in 0..steps {
            self.step(a, b)?;
        }
        Ok(())
    }
}

/// Refuse a flow that was not made from `setup`: its wall cells, and the heat its lattice's numbers stand for, are others.
fn built_from(setup: &Setup, flow: &Flow) -> Result<()> {
    if !flow.is_from(setup) {
        return Err(Error::Invalid(format!("the flow given for step `{}` was not built from its setup", setup.step)));
    }
    Ok(())
}

/// What two flows and the wall between them hold together, in bytes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PairMemory {
    pub frame_bytes: u64,
    pub total: u64,
}

impl PairMemory {
    /// Of flows that each take `flows`, on two sides of a wall that covers `plane` cell faces.
    pub fn of([a, b]: [&Memory; 2], plane: u64) -> PairMemory {
        let pairs = plane.saturating_mul(std::mem::size_of::<Pair>() as u64);
        PairMemory { frame_bytes: a.frame_bytes.saturating_add(b.frame_bytes), total: a.total().saturating_add(b.total()).saturating_add(pairs) }
    }

    /// Refuse what is above `limits` together, though each flow alone may not be.
    pub fn check(&self, limits: &Limits) -> Result<()> {
        // A bound of 0 is an unknown one (a browser), not an allowance of nothing.
        if limits.max_memory > 0 && self.total > limits.max_memory {
            return Err(Error::Limit(format!("the two flows need {} bytes together, above the bound of {}", self.total, limits.max_memory)));
        }
        if self.frame_bytes > limits.max_frame_bytes {
            return Err(Error::Limit(format!(
                "the two flows' frames take {} bytes together, above the cap of {}: keep fewer",
                self.frame_bytes, limits.max_frame_bytes
            )));
        }
        Ok(())
    }
}

/// Refuse two flows that are together above the bounds, as is each alone.
fn check_memory([a, b]: [&Setup; 2], face: BoxFace, limits: &Limits) -> Result<()> {
    let (ma, mb) = (Memory::of(a, Choice::Cpu)?, Memory::of(b, Choice::Cpu)?);
    ma.check(limits)?;
    mb.check(limits)?;
    // At most one pair per cell face of the wall's plane.
    let axis = face.axis();
    let plane = a.grid.cells[(axis + 1) % 3].saturating_mul(a.grid.cells[(axis + 2) % 3]);
    PairMemory::of([&ma, &mb], plane as u64).check(limits)
}

/// Refuse a pair of which only one has a stop rule: the run ends when both are steady.
fn same_rules([a, b]: [&Setup; 2]) -> Result<()> {
    if a.steady.is_some() != b.steady.is_some() {
        return Err(Error::Invalid(format!("steps `{}` and `{}` run together: give both a `steady` stop rule, or neither", a.step, b.step)));
    }
    Ok(())
}

/// Whether the second box continues the first across `face`: the plane, the extents across it and the cells.
fn aligned(a: &Setup, b: &Setup, face: BoxFace) -> Result<()> {
    let h = a.grid.spacing;
    let near = |x: f64, y: f64| (x - y).abs() <= ALIGNED * h;
    let axis = face.axis();
    let end = |s: &Setup, f: BoxFace| {
        let cells = if f.is_max() { s.grid.cells[axis] as f64 } else { 0.0 };
        s.grid.origin[axis] + cells * s.grid.spacing
    };
    let problem = if (b.grid.spacing / h - 1.0).abs() > SAME {
        format!("their spacings differ ({h} m and {} m)", b.grid.spacing)
    } else if !near(end(a, face), end(b, face.opposite())) {
        format!("face {} of the first is not where face {} of the second is", face.name(), face.opposite().name())
    } else if let Some(t) =
        (0..3).filter(|t| *t != axis).find(|t| a.grid.cells[*t] != b.grid.cells[*t] || !near(a.grid.origin[*t], b.grid.origin[*t]))
    {
        format!("they do not cover the same range along {}", ["x", "y", "z"][t])
    } else {
        return Ok(());
    };
    Err(Error::Invalid(format!("the domains of steps `{}` and `{}` do not share a wall: {problem}", a.step, b.step)))
}

/// What a solve of two flows gives: each flow's own result, and the wall between them.
#[derive(Debug, Clone)]
pub struct SharedWallResult {
    pub flows: [FluidResult; 2],
    pub wall: SharedWallState,
    /// The share of the wall's faces that heat can cross ([`SharedWall::open_share`]).
    pub open_share: f64,
}

/// Prepare fluid steps `steps` (each on its own domain, with its own obstacles) for one run together: the shorter of their
/// time steps, for both. Their lengths in time must be the same.
pub fn prepare(model: &Model, steps: [&str; 2], obstacles: [&[Obstacle]; 2], limits: &Limits) -> Result<[Setup; 2]> {
    let [a, b] = steps;
    if a == b {
        return Err(Error::Invalid(format!("two flows with a shared wall are two steps; both are `{a}`")));
    }
    // Each step's own time step and length, before either is prepared: what one's own time step would refuse, the common
    // one may not.
    let own = |name: &str, obstacles: &[Obstacle]| -> Result<(f64, f64)> {
        let step = model.steps().iter().find(|s| s.name == name).ok_or_else(|| Error::NotFound(format!("step `{name}`")))?;
        let Procedure::Fluid { time_step, end_time, steps, .. } = &step.procedure else {
            return Err(Error::Invalid(format!("step `{name}` is not a fluid step")));
        };
        let dt = match time_step {
            Some(dt) => *dt,
            None => Setup::own_time_step(model, name, obstacles, limits)?,
        };
        let length = end_time.or(steps.map(|n| dt * n as f64));
        length.map(|l| (dt, l)).ok_or_else(|| Error::Invalid(format!("step `{name}` needs `end_time` or `steps`")))
    };
    let [(da, la), (db, lb)] = [own(a, obstacles[0])?, own(b, obstacles[1])?];
    if !((la / lb - 1.0).abs() <= SAME) {
        return Err(Error::Invalid(format!("steps `{a}` and `{b}` run together, so they need the same end time: {la} s and {lb} s")));
    }
    let dt = da.min(db);
    let mut common = model.clone();
    for name in steps {
        let Some(mut step) = common.steps().iter().find(|s| s.name == name).cloned() else {
            return Err(Error::NotFound(format!("step `{name}`")));
        };
        if let Procedure::Fluid { time_step, end_time, steps, .. } = &mut step.procedure {
            (*time_step, *end_time, *steps) = (Some(dt), Some(la), None);
        }
        common.replace_step(step)?;
    }
    let mut both = [Setup::new(&common, Some(a), obstacles[0], limits)?, Setup::new(&common, Some(b), obstacles[1], limits)?];
    same_rules([&both[0], &both[1]])?;
    for (setup, before) in both.iter_mut().zip([da, db]) {
        if before != dt {
            setup.warnings.push(format!("the time step is {dt:.3e} s, not {before:.3e} s: the flow across the shared wall needs the shorter one"));
        }
    }
    Ok(both)
}

/// Solve fluid steps `steps` of `model` together on the CPU, their domains sharing `wall` (the first step's face). With
/// stop rules the run ends when both flows are steady at the same time, or when one diverges.
pub fn solve_shared(
    model: &Model,
    steps: [&str; 2],
    obstacles: [&[Obstacle]; 2],
    wall: SharedWallSetup,
    limits: &Limits,
) -> Result<SharedWallResult> {
    let [sa, sb] = prepare(model, steps, obstacles, limits)?;
    check_memory([&sa, &sb], wall.face, limits)?;
    let updates = |s: &Setup| (s.grid.len() as u64).saturating_mul(s.steps);
    let work = updates(&sa).saturating_add(updates(&sb));
    if work > limits.max_cell_updates {
        return Err(Error::Limit(format!("the two flows take {work} cell updates together, above the cap of {}", limits.max_cell_updates)));
    }
    let mut a = Flow::new(&sa, obstacles[0])?;
    let mut b = Flow::new(&sb, obstacles[1])?;
    let mut shared = SharedWall::new([&sa, &sb], [&a, &b], wall)?;
    run_shared([&sa, &sb], [&mut a, &mut b], &mut shared, limits)
}

/// Run two prepared flows and the wall between them through their steps.
pub fn run_shared(setups: [&Setup; 2], flows: [&mut Flow; 2], shared: &mut SharedWall, limits: &Limits) -> Result<SharedWallResult> {
    let [sa, sb] = setups;
    let [a, b] = flows;
    if sa.steps != sb.steps {
        return Err(Error::Invalid(format!(
            "steps `{}` and `{}` run together, so they need the same number of steps: {} and {}",
            sa.step, sb.step, sa.steps, sb.steps
        )));
    }
    same_rules(setups)?;
    built_from(sa, a)?;
    built_from(sb, b)?;
    if shared.made != [a.made.clone(), b.made.clone()] {
        return Err(Error::Invalid(format!("the shared wall was not made for the flows of steps `{}` and `{}`", sa.step, sb.step)));
    }
    check_memory(setups, shared.faces[0], limits)?;
    let mut ra = Run::start(sa, a, limits)?;
    let mut rb = Run::start(sb, b, limits)?;
    ra.own_series();
    rb.own_series();
    // Each start counts its own: the pair advances them all at each step.
    let cells = (a.fluid_cells() as u64).saturating_add(b.fluid_cells() as u64);
    fieldcraft_model::progress::live_set(|l| l.cells = cells);
    // What each flow's stop rule last decided.
    let mut decided: [Option<StopReason>; 2] = [None, None];
    // The wall at the last step both runs recorded: where the results end if a later one fails.
    let mut recorded = shared.state();
    while !(ra.done() || rb.done()) {
        fieldcraft_model::progress::check()?;
        let k = ra.step();
        let events = [ra.next_event(), rb.next_event()];
        let next = events[0].min(events[1]);
        // As a flow alone: the wall forces of a sample are the mean of two consecutive steps.
        let sampled = ra.samples_forces(next) || rb.samples_forces(next);
        let mut before = [None, None];
        let mut advanced = Ok(());
        if sampled {
            advanced = shared.advance(a, b, (next - k).saturating_sub(1));
            if advanced.is_ok() && a.steps_done() > 0 {
                before = [Some(Backend::forces(a)?), Some(Backend::forces(b)?)];
            }
        }
        if advanced.is_ok() {
            advanced = shared.advance(a, b, if sampled { 1 } else { next - k });
        }
        if let Err(e) = advanced {
            // Both runs end: the one that is still sound has lost what it exchanges heat with.
            let second = match &e {
                Error::Unstable(m) => Error::Unstable(m.clone()),
                _ => Error::Invalid(e.to_string()),
            };
            ra.fail(e, a)?;
            rb.fail(second, b)?;
            break;
        }
        let [fa, fb] = before;
        let answers = [ra.record(a, next, fa, next == events[0])?, rb.record(b, next, fb, next == events[1])?];
        recorded = shared.state();
        for ((run, answer), last) in [&ra, &rb].into_iter().zip(answers).zip(&mut decided) {
            if run.decides_at(next) {
                *last = answer;
            }
        }
        let reason = if decided.contains(&Some(StopReason::Diverged)) {
            StopReason::Diverged
        } else if decided == [Some(StopReason::Steady), Some(StopReason::Steady)] {
            StopReason::Steady
        } else {
            continue;
        };
        ra.stop(a, &reason)?;
        rb.stop(b, &reason)?;
    }
    let reasons = decided;
    if reasons.contains(&Some(StopReason::Diverged)) {
        ra.partner_diverged();
        rb.partner_diverged();
    }
    // One flow's rule may have been met on the way without the other's: the pair is as steady as both. Said before
    // `finish`, which warns of it and reports it live.
    if reasons.contains(&None) || reasons[0] != reasons[1] {
        ra.not_steady();
        rb.not_steady();
    }
    let flows = [ra.finish(a, Vec::new())?, rb.finish(b, Vec::new())?];
    Ok(SharedWallResult { flows, wall: recorded, open_share: shared.open_share() })
}
