//! Creeping flow: the steady flow of a fluid so viscous that its inertia does not count, a polymer
//! melt in a nozzle or a die, honey, grease.
//!
//! ∇·(2μ(γ̇) D) − ∇p = 0,   ∇·u = 0,   D = ½(∇u + ∇uᵀ),   γ̇ = √(2 D:D)
//!
//! for a generalised Newtonian fluid (R. B. Bird, R. C. Armstrong, O. Hassager, *Dynamics of
//! Polymeric Liquids*, vol. 1, 2nd ed., Wiley 1987, ch. 4), one of the model's fluid behaviours at one
//! temperature or at the flow's own. The velocities are quadratic and the pressures linear on each
//! element, the Taylor–Hood pair ([`fieldcraft_fem::creeping`]).
//!
//! **Boundary.** Every face of the fluid's surface that no set names is a wall, u = 0. A moving wall
//! or an inlet has a given velocity; a symmetry plane, no velocity through it and no shear on it; an
//! opening, a pressure or a flow rate, and a velocity along its normal, as in a long channel that
//! goes on from it. In an axisymmetric section the axis is found by its place. Openings and
//! symmetry planes are flat, at any angle: a node's velocity is taken along the directions left free
//! to it, so no face needs to lie on a coordinate plane.
//!
//! **Pressure.** With B the coupling ∫ L div N dV, the increments of velocity and pressure solve
//!
//! ```text
//! | K   −B       | |δu|   | −(F(u) − B p + Σ P ∫ N n dS) |
//! | −Bᵀ −(ε/μ) M | |δp| = |  Bᵀ u                        |
//! ```
//!
//! M the pressures' mass matrix. The term in ε acts on the increment alone: it is a proximal step
//! (R. T. Rockafellar, *Augmented Lagrangians and applications of the proximal point algorithm in
//! convex programming*, Math. Oper. Res. 1(2):97–116, 1976), which makes the matrix symmetric
//! quasi-definite, with an LDLᵀ factor in any order (R. J. Vanderbei, *Symmetric quasidefinite
//! matrices*, SIAM J. Optim. 5(1):100–113, 1995), and leaves the converged flow without a trace of
//! ε, which sets only how fast the divergence goes: a factor of the order of ε an iteration.
//!
//! **Viscosity.** K first takes the viscosity at the last velocity (Picard's iteration, which gets
//! near the solution from anywhere), then its derivative too (Newton's) once the forces balance to
//! [`NEWTON_START`]. Where the viscosity rises with the rate the derivative counts from the start:
//! Picard's iteration multiplies the error of a power law by 1 − n, and runs away above n = 2, while the
//! stress is then convex in the rate and Newton's closes in on it from above. A Newton step that makes
//! the balance worse is dropped, and Picard's goes on to a tenth of that balance before the next. Below [`RATE_FLOOR`] of the flow's root mean square
//! shear rate the viscosity is held, so a power law stays finite where the fluid does not shear.
//!
//! **Flow rates.** An opening with a flow rate has an unknown pressure, found from its flow in each
//! iteration's linear problem.
//!
//! **Heat.** With temperatures given at the boundary, the flow carries, conducts and makes heat,
//!
//! ρc u·∇T = ∇·(k∇T) + μγ̇²,
//!
//! the temperatures linear on each element ([`fieldcraft_fem::creeping`]), and the viscosity follows
//! them. Every iteration solves the flow at the last temperatures, then the temperatures at that flow,
//! whose heating takes the viscosity's fall with the temperature along (Newton's step at a held
//! velocity), until both balance at once. A boundary without a temperature is insulated; the fluid
//! leaves through it with the temperature it has. Solids round the fluid, a nozzle or a die, conduct
//! the heat on (`creeping/heat.rs`); the fluid sticks to them.
//!
//! **A polymer** in a Newtonian fluid adds a stress that remembers the way the fluid came, by an
//! Oldroyd-B, a Giesekus or a Phan-Thien–Tanner mode or several ([`fieldcraft_model::polymer`]), at one
//! temperature. The flow and the stress are found in turn until neither changes (`creeping/elastic.rs`).

mod elastic;
mod heat;

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::creeping::{Balance, Flow, Tangent};
use fieldcraft_fem::dense::{Cholesky, Matrix};
use fieldcraft_fem::{DofKind, DofLayout, DofSet};
use fieldcraft_model::{ElementKind, Extent, Fluid, Model, TemperatureTable};
use fieldcraft_parallel as parallel;

use crate::analysis::{GRAIN, ROUND, Stats};
use crate::cavity::factor_error;
use crate::cholesky::{FactorError, Symbolic, UpperColumns};
use crate::ldlt::LdltFactor;
use crate::ordering::fill_reducing_order;
use crate::sparse::{Csr, ElementMatrix, NodeGraph, Scatter};
use crate::{Error, Limits, Result};

use elastic::Elastic;
pub use elastic::{CreepingPolymer, ELASTIC_TOLERANCE, MAX_ELASTIC_ITERATIONS};
use heat::{Assembled, Medium, SolidPart, Warmth};
pub use heat::{ConductingSolid, CreepingHeat, GivenTemperature, HEAT_TOLERANCE, SolidTemperature};

/// Most openings, and most sets with a velocity.
pub const MAX_BOUNDARIES: usize = 100;

/// Most iterations.
pub const MAX_ITERATIONS: usize = 200;

/// The forces left over, as a share of the largest viscous force of a node, and the divergence left
/// over, as a share of the largest shear, at which the flow is found.
pub const TOLERANCE: f64 = 1e-8;

/// The share of the openings' pressure forces at which viscous ones are their rounding.
const STILL: f64 = 1e-12; // unit-factors: a ratio of two forces

/// The balance of the forces at which Newton's iteration takes over from Picard's.
pub const NEWTON_START: f64 = 0.1;

/// The share of the root mean square shear rate below which the viscosity is held.
pub const RATE_FLOOR: f64 = 1e-6; // unit-factors: a ratio of shear rates

/// ε of the module docs.
const PROXIMAL: f64 = 1e-6; // unit-factors: a ratio of the pressures' block to the velocities'

const REFINEMENT_STEPS: usize = 3;

/// Planes whose normals are this far apart, in radians, are one, and an opening or a symmetry plane
/// whose faces are further apart is not flat.
const FLAT: f64 = 1e-3; // unit-factors: an angle's tolerance, not a conversion

/// The size of the rate the first solve takes the viscosity at, 1/s: any will do, for the next takes
/// it at the flow's own.
const FIRST_RATE: f64 = 1.0;

/// A wall that moves, or an inlet.
#[derive(Debug, Clone, PartialEq)]
pub struct GivenVelocity {
    /// A set of faces (edges of an axisymmetric section).
    pub set: String,
    /// m/s; in an axisymmetric section the radial and axial velocities and 0.
    pub velocity: [f64; 3],
}

/// What is known at an opening.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum OpeningCondition {
    /// The pressure outside it, Pa.
    Pressure(f64),
    /// The volume that flows in through it, m³/s; negative for out.
    FlowRate(f64),
}

/// An opening.
#[derive(Debug, Clone, PartialEq)]
pub struct Opening {
    /// A set of faces (edges of an axisymmetric section), in one plane.
    pub set: String,
    pub condition: OpeningCondition,
}

/// What to solve.
#[derive(Debug, Clone, PartialEq)]
pub struct CreepingInput {
    /// The material whose fluid behaviour the flow has.
    pub material: String,
    /// The absolute temperature, K, the same everywhere, for a viscosity that needs one.
    pub temperature: Option<f64>,
    /// The temperatures at the boundary; none for a flow without heat.
    pub temperatures: Vec<GivenTemperature>,
    /// The solids that conduct the flow's heat.
    pub solids: Vec<ConductingSolid>,
    /// The set whose elements are the fluid; every solid element (or every 2D one, in a model
    /// without any) but those of `solids` when `None`.
    pub region: Option<String>,
    pub velocities: Vec<GivenVelocity>,
    pub openings: Vec<Opening>,
    /// Sets of faces (edges) on symmetry planes.
    pub symmetry: Vec<String>,
}

/// The flow through an opening.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OpeningFlow {
    pub pressure: f64,
    /// Into the fluid, m³/s.
    pub flow_rate: f64,
}

/// A creeping flow.
#[derive(Debug, Clone, PartialEq)]
pub struct CreepingResult {
    /// The fluid's elements.
    pub elements: Vec<u32>,
    pub nodes: Vec<u32>,
    pub velocity: Vec<[f64; 3]>,
    /// The pressure at each node: a mid-side node's is halfway between its edge's corners.
    pub pressure: Vec<f64>,
    /// In the input's order.
    pub openings: Vec<OpeningFlow>,
    /// The force of the fluid on each set with a velocity, N, in the input's order: that at its nodes,
    /// those it shares with a wall too, and with an earlier set not. In an axisymmetric section the
    /// axial force alone, for the radial ones of a ring cancel.
    pub forces: Vec<[f64; 3]>,
    /// The heat the flow makes, W: with a polymer the power its stress takes too.
    pub dissipation: f64,
    /// The largest shear rate at an integration point, 1/s.
    pub largest_rate: f64,
    /// The least and largest viscosity at one, Pa·s; with a polymer that of the whole at rest. Zeros for a fluid
    /// at rest whose law has none there.
    pub viscosity: [f64; 2],
    /// The fluid's volume, m³.
    pub volume: f64,
    /// ρ U D/μ with U the largest velocity, D four times the volume over the walls' area, and μ the
    /// viscosity at the root mean square shear rate; `None` without a density or a wall.
    pub reynolds: Option<f64>,
    /// With temperatures given.
    pub heat: Option<CreepingHeat>,
    /// With a polymer in the fluid.
    pub polymer: Option<CreepingPolymer>,
    /// Rounds of the flow's linear solve and the heat's.
    pub iterations: usize,
    pub stats: Stats,
    pub warnings: Vec<String>,
}

fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `d` less its parts along the orthonormal `basis`, and its length.
fn remainder(basis: &[[f64; 3]], d: [f64; 3]) -> ([f64; 3], f64) {
    let mut out = d;
    for b in basis {
        let along = dot(&out, b);
        for (x, y) in out.iter_mut().zip(b) {
            *x -= along * y;
        }
    }
    (out, dot(&out, &out).sqrt())
}

/// Add the direction `d` (a unit vector) to the orthonormal `basis`, unless it is in it already.
fn include(basis: &mut Vec<[f64; 3]>, d: [f64; 3]) {
    let (rest, length) = remainder(basis, d);
    // Twice, so that a short remainder is at right angles to round-off too. A direction is distinct
    // when it is further than the flatness tolerance from the basis, as the planes are elsewhere.
    if length > FLAT {
        let (rest, length) = remainder(basis, rest.map(|x| x / length));
        basis.push(rest.map(|x| x / length));
    }
}

/// The axes that complete `basis` to `components` directions, the best placed first.
fn complete(basis: &[[f64; 3]], components: usize) -> Vec<[f64; 3]> {
    let mut all = basis.to_vec();
    while all.len() < components {
        let mut best = ([0.0; 3], 0.0);
        for axis in 0..components {
            let mut e = [0.0; 3];
            if let Some(x) = e.get_mut(axis) {
                *x = 1.0;
            }
            let (rest, length) = remainder(&all, e);
            if length > best.1 {
                best = (rest.map(|x| x / length), length);
            }
        }
        if best.1 == 0.0 {
            break;
        }
        let (rest, length) = remainder(&all, best.0);
        all.push(rest.map(|x| x / length));
    }
    all.split_off(basis.len().min(all.len()))
}

/// What holds a node's velocity.
#[derive(Debug, Clone, PartialEq)]
enum Hold {
    /// Held whole at this velocity.
    Whole([f64; 3]),
    /// Free but for these directions.
    Directions(Vec<[f64; 3]>),
}

/// A fluid element: label, kind, its nodes' places in the node list, their coordinates.
struct Cell {
    label: u32,
    kind: ElementKind,
    nodes: Vec<usize>,
    xyz: Vec<[f64; 3]>,
}

/// ∫ dS of a side at `xyz`: unlike [`Side::area`], the normals of a curved one do not cancel in it.
fn surface_area(xyz: &[[f64; 3]], solid: bool) -> Result<f64> {
    let mut area = 0.0;
    if solid {
        fieldcraft_model::nodal::integrate_face(xyz, |_, n| area += dot(&n, &n).sqrt())?;
        return Ok(area);
    }
    for q in fieldcraft_model::nodal::edge_points(xyz.len())? {
        let (mut at, mut along) = ([0.0; 3], [0.0; 3]);
        for ((x, n), d) in xyz.iter().zip(&q.n).zip(&q.dxi) {
            for ((a, t), x) in at.iter_mut().zip(&mut along).zip(x) {
                *a += n * x;
                *t += d * x;
            }
        }
        area += Extent::Revolved.at(at) * dot(&along, &along).sqrt() * q.weight;
    }
    Ok(area)
}

impl Cell {
    fn corners(&self) -> &[usize] {
        self.nodes.get(..self.kind.corner_count()).unwrap_or_default()
    }
}

/// A face of the fluid's surface (an edge of a section): its nodes, where they are, and ∫ N n dS of
/// each, n out of the fluid.
struct Side {
    nodes: Vec<usize>,
    xyz: Vec<[f64; 3]>,
    weights: Vec<[f64; 3]>,
}

impl Side {
    /// ∫ n dS.
    fn area(&self) -> [f64; 3] {
        let mut sum = [0.0; 3];
        for w in &self.weights {
            for (s, x) in sum.iter_mut().zip(w) {
                *s += x;
            }
        }
        sum
    }
}

/// The fluid's viscosity: its behaviour, or the table a Newtonian fluid's follows with the
/// temperature.
#[derive(Clone, Copy)]
struct Viscosity<'a> {
    fluid: &'a Fluid,
    table: Option<&'a TemperatureTable>,
}

impl Viscosity<'_> {
    fn at(&self, rate: f64, temperature: f64) -> f64 {
        self.table.map_or_else(|| self.fluid.viscosity(rate, temperature), |t| t.value(temperature))
    }

    /// Whether it is the same at every rate.
    fn newtonian(&self) -> bool {
        self.fluid.newtonian().is_some()
    }

    /// Whether it is the same at every rate and temperature.
    fn constant(&self) -> bool {
        self.newtonian() && self.table.is_none()
    }
}

/// The viscosity as the kernels ask for it.
struct Law<'a> {
    fluid: Viscosity<'a>,
    /// The temperature everywhere; that of the point without one.
    temperature: Option<f64>,
    /// Rates below are taken as this one.
    floor: f64,
    /// Whether the slope counts (Newton), or only one that thickens the fluid (Picard elsewhere).
    slope: bool,
}

impl Law<'_> {
    fn viscosity(&self, rate: f64, here: f64) -> f64 {
        self.fluid.at(rate.max(self.floor), self.temperature.unwrap_or(here))
    }

    /// The viscosity and d ln μ/d ln γ̇ at a rate and the temperature `here`, by central differences:
    /// only the convergence rests on it.
    fn at(&self, rate: f64, here: f64) -> (f64, f64) {
        let viscosity = self.viscosity(rate, here);
        if rate <= self.floor || self.fluid.newtonian() {
            return (viscosity, 0.0);
        }
        const H: f64 = 1e-5;
        let log = |h: f64| libm::log(self.viscosity(rate * libm::exp(h), here));
        let slope = (log(H) - log(-H)) / (2.0 * H);
        (viscosity, if slope.is_finite() && (self.slope || slope > 0.0) { slope } else { 0.0 })
    }

    /// The viscosity and dμ/dT, by central differences as [`Law::at`]'s.
    fn warming(&self, rate: f64, here: f64) -> (f64, f64) {
        let viscosity = self.viscosity(rate, here);
        if self.fluid.constant() {
            return (viscosity, 0.0);
        }
        let h = 1e-5 * here;
        let slope = (self.viscosity(rate, here + h) - self.viscosity(rate, here - h)) / (2.0 * h);
        (viscosity, if slope.is_finite() { slope } else { 0.0 })
    }
}

/// The unknowns: which of a node's velocities and pressures stand where in the matrix.
struct Unknowns {
    components: usize,
    /// The held velocity of each node, zero in its free directions.
    held: Vec<[f64; 3]>,
    /// The free directions of each node, and the first of their equations.
    free: Vec<(Vec<[f64; 3]>, usize)>,
    /// The equation of each corner's pressure.
    pressure: Vec<Option<usize>>,
    layout: DofLayout,
    graph: NodeGraph,
}

impl Unknowns {
    /// Each pressure goes right after the velocities of its own node, or, where those are held, of
    /// the last of its neighbours, so the fill-reducing order of the nodes serves both.
    fn new(cells: &[Cell], xyz: &[[f64; 3]], holds: Vec<Hold>, components: usize) -> Result<Unknowns> {
        let count = xyz.len();
        let nodes = NodeGraph::new(count, cells.iter().map(|c| &c.nodes));
        let mut position = vec![0; count];
        for (p, n) in fill_reducing_order(xyz, &nodes.adjacency).into_iter().enumerate() {
            if let Some(x) = position.get_mut(n) {
                *x = p;
            }
        }
        let mut held = vec![[0.0; 3]; count];
        let mut free: Vec<(Vec<[f64; 3]>, usize)> = Vec::with_capacity(count);
        for (h, hold) in held.iter_mut().zip(holds) {
            free.push(match hold {
                Hold::Whole(v) => {
                    *h = v;
                    (Vec::new(), 0)
                }
                Hold::Directions(d) => (complete(&d, components), 0),
            });
        }
        let corners: BTreeSet<usize> = cells.iter().flat_map(|c| c.nodes.iter().take(c.kind.corner_count())).copied().collect();
        let place = |n: usize| position.get(n).copied().unwrap_or(0);
        let moves = |n: usize| free.get(n).is_some_and(|f| !f.0.is_empty());
        // (position, whether a pressure, node), in the matrix's order.
        let mut slots: Vec<(usize, bool, usize)> = (0..count).filter(|n| moves(*n)).map(|n| (place(n), false, n)).collect();
        for &n in &corners {
            let after = if moves(n) {
                place(n)
            } else {
                nodes.adjacency.get(n).into_iter().flatten().filter(|m| moves(**m)).map(|m| place(*m)).max().unwrap_or_else(|| place(n))
            };
            slots.push((after, true, n));
        }
        slots.sort_unstable();
        let mut builder = DofLayout::builder();
        let translations = [DofKind::Ux, DofKind::Uy, DofKind::Uz];
        let (mut velocity_slot, mut pressure_slot) = (BTreeMap::new(), BTreeMap::new());
        for (slot, (_, pressure, n)) in slots.iter().enumerate() {
            let label = u32::try_from(slot).map_err(|_| Error::Limit("the flow has too many unknowns".into()))?;
            if *pressure {
                pressure_slot.insert(*n, slot);
                builder.node(label, DofSet::of(&[DofKind::P]));
            } else {
                velocity_slot.insert(*n, slot);
                let directions = free.get(*n).map_or(0, |f| f.0.len());
                builder.node(label, DofSet::of(translations.get(..directions).unwrap_or_default()));
            }
        }
        let layout = builder.build();
        let graph = NodeGraph::new(
            slots.len(),
            cells.iter().map(|c| {
                let velocities = c.nodes.iter().filter_map(|n| velocity_slot.get(n));
                velocities.chain(c.nodes.iter().take(c.kind.corner_count()).filter_map(|n| pressure_slot.get(n))).copied().collect::<Vec<usize>>()
            }),
        );
        for (n, slot) in &velocity_slot {
            if let Some(f) = free.get_mut(*n) {
                f.1 = layout.range(*slot).start;
            }
        }
        let mut pressure = vec![None; count];
        for (n, slot) in &pressure_slot {
            if let Some(p) = pressure.get_mut(*n) {
                *p = Some(layout.range(*slot).start);
            }
        }
        Ok(Unknowns { components, held, free, pressure, layout, graph })
    }

    /// The equations of a vector over the nodes, its parts along each node's free directions.
    fn project(&self, of: impl Fn(usize) -> [f64; 3]) -> Vec<f64> {
        let mut out = vec![0.0; self.layout.dofs()];
        for (n, (directions, first)) in self.free.iter().enumerate() {
            for (k, d) in directions.iter().enumerate() {
                if let Some(x) = out.get_mut(first + k) {
                    *x = dot(&of(n), d);
                }
            }
        }
        out
    }
}

/// A flow: the velocity, pressure and temperature at each node (the last two only at corners), and
/// each opening's pressure.
#[derive(Clone)]
struct State {
    velocity: Vec<[f64; 3]>,
    pressure: Vec<f64>,
    /// Empty for a flow at one temperature; the solids' nodes follow the fluid's.
    temperature: Vec<f64>,
    openings: Vec<f64>,
    /// The forces at each node that do not answer to the velocity, a polymer's; empty without one.
    pull: Vec<[f64; 3]>,
}

/// How well a state balances.
struct Residual {
    /// The forces left over at each node.
    force: Vec<[f64; 3]>,
    /// ∫ L div u dV at each corner.
    divergence: Vec<f64>,
    /// The largest force left over along a free direction, over the largest viscous force.
    unbalanced: f64,
    /// The largest divergence over the largest shear.
    leak: f64,
    /// At rest: what moves is the pressures' rounding.
    still: bool,
    dissipation: f64,
    largest_rate: f64,
    viscosity: [f64; 2],
    /// The root mean square shear rate.
    typical: f64,
}

struct Problem<'a> {
    cells: Vec<Cell>,
    unknowns: Unknowns,
    /// ∫ N n dS over each opening, by node.
    openings: Vec<BTreeMap<usize, [f64; 3]>>,
    fluid: Viscosity<'a>,
    /// The temperature everywhere; the state's without one.
    temperature: Option<f64>,
    volume: f64,
    /// The size of a velocity's entries over a pressure's, for a unit viscosity.
    scale: f64,
}

fn ratio(value: f64, size: f64) -> f64 {
    if value == 0.0 {
        0.0
    } else if size > 0.0 {
        value / size
    } else {
        f64::INFINITY
    }
}

/// Each cell's `f`, in the cells' order, a round at a time given to `then`.
fn each<T: Send>(cells: &[Cell], f: impl Fn(&Cell, &Flow) -> T + Sync, mut then: impl FnMut(&[Cell], Vec<T>) -> Result<()>) -> Result<()> {
    for round in parallel::blocks(cells.len(), ROUND) {
        fieldcraft_model::progress::check()?;
        let batch = cells.get(round).unwrap_or_default();
        let computed = parallel::map_grained(batch.len(), GRAIN, |i| -> Result<T> {
            let cell = batch.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
            let flow = Flow::new(cell.kind, &cell.xyz).map_err(|e| Error::element(cell.label, e))?;
            Ok(f(cell, &flow))
        });
        then(batch, computed.into_iter().collect::<Result<_>>()?)?;
    }
    Ok(())
}

impl Problem<'_> {
    fn local(&self, cell: &Cell, state: &State) -> (Vec<f64>, Vec<f64>) {
        let c = self.unknowns.components;
        let u = cell.nodes.iter().flat_map(|n| state.velocity.get(*n).copied().unwrap_or_default().into_iter().take(c)).collect();
        let p = cell.corners().iter().map(|n| state.pressure.get(*n).copied().unwrap_or(0.0)).collect();
        (u, p)
    }

    /// The corners' temperatures; none for a flow at one temperature.
    fn temperatures(&self, cell: &Cell, state: &State) -> Vec<f64> {
        cell.corners().iter().filter_map(|n| state.temperature.get(*n).copied()).collect()
    }

    /// The viscosity at a rate and the temperature of the flow, the mean of its corners'.
    fn typical(&self, rate: f64, state: &State) -> f64 {
        let corners: Vec<f64> = state.temperature.iter().zip(&self.unknowns.pressure).filter(|(_, p)| p.is_some()).map(|(t, _)| *t).collect();
        let mean = corners.iter().sum::<f64>() / corners.len().max(1) as f64;
        self.fluid.at(rate, self.temperature.unwrap_or(mean))
    }

    /// [`each`] of the fluid's cells.
    fn each<T: Send>(&self, f: impl Fn(&Cell, &Flow) -> T + Sync, then: impl FnMut(&[Cell], Vec<T>) -> Result<()>) -> Result<()> {
        each(&self.cells, f, then)
    }

    fn law(&self, typical: f64, slope: bool) -> Law<'_> {
        Law { fluid: self.fluid, temperature: self.temperature, floor: RATE_FLOOR * typical, slope }
    }

    fn residual(&self, state: &State) -> Result<Residual> {
        let mut square = 0.0;
        self.each(
            |cell, flow| flow.squared_rate(&self.local(cell, state).0)[1],
            |_, parts| {
                square += parts.iter().sum::<f64>();
                Ok(())
            },
        )?;
        let typical = (square / self.volume).sqrt();
        let law = self.law(typical, false);
        let count = state.velocity.len();
        let mut out = Residual {
            force: vec![[0.0; 3]; count],
            divergence: vec![0.0; count],
            unbalanced: 0.0,
            leak: 0.0,
            still: false,
            dissipation: 0.0,
            largest_rate: 0.0,
            viscosity: [f64::INFINITY, 0.0],
            typical,
        };
        let (mut size, mut shear) = (vec![[0.0; 3]; count], vec![0.0; count]);
        let c = self.unknowns.components;
        // Nothing shears: no viscous force, whatever the viscosity.
        // Its zero-shear viscosity is reported when the law has a finite one (a power law has none).
        let at = |rate: f64, here: f64| {
            if typical > 0.0 {
                law.at(rate, here)
            } else {
                let mu = law.viscosity(0.0, here);
                (if mu.is_finite() { mu } else { 0.0 }, 0.0)
            }
        };
        self.each(
            |cell, flow| {
                let (u, p) = self.local(cell, state);
                flow.balance(&u, &p, &self.temperatures(cell, state), at)
            },
            |cells, parts: Vec<Balance>| {
                for (cell, b) in cells.iter().zip(parts) {
                    for ((n, f), s) in cell.nodes.iter().zip(b.force.chunks_exact(c)).zip(b.size.chunks_exact(c)) {
                        if let (Some(force), Some(size)) = (out.force.get_mut(*n), size.get_mut(*n)) {
                            for ((x, y), (f, s)) in force.iter_mut().zip(size).zip(f.iter().zip(s)) {
                                *x += f;
                                *y += s;
                            }
                        }
                    }
                    for ((n, d), s) in cell.nodes.iter().zip(&b.divergence).zip(&b.shear) {
                        if let (Some(x), Some(y)) = (out.divergence.get_mut(*n), shear.get_mut(*n)) {
                            *x += d;
                            *y += s;
                        }
                    }
                    out.dissipation += b.dissipation;
                    out.largest_rate = out.largest_rate.max(b.largest_rate);
                    out.viscosity = [out.viscosity[0].min(b.viscosity[0]), out.viscosity[1].max(b.viscosity[1])];
                }
                Ok(())
            },
        )?;
        for (force, pull) in out.force.iter_mut().zip(&state.pull) {
            force.iter_mut().zip(pull).for_each(|(x, y)| *x += y);
        }
        for (opening, pressure) in self.openings.iter().zip(&state.openings) {
            for (n, w) in opening {
                if let Some(force) = out.force.get_mut(*n) {
                    for (x, y) in force.iter_mut().zip(w) {
                        *x += pressure * y;
                    }
                }
            }
        }
        // A NaN anywhere stays one.
        let largest = |v: &mut dyn Iterator<Item = f64>| v.fold(0.0f64, |m, x| if x.abs() > m || x.is_nan() { x.abs() } else { m });
        let left = self.unknowns.project(|n| out.force.get(n).copied().unwrap_or_default());
        let (left, size) = (largest(&mut left.into_iter()), largest(&mut size.into_iter().flatten()));
        let pushed = self.openings.iter().zip(&state.openings).flat_map(|(o, p)| o.values().flatten().map(move |w| p * w));
        let still = STILL * largest(&mut pushed.into_iter());
        // At rest under pressures that balance, both are only the pressures' rounding: not where a given velocity moves it.
        let driven = self.unknowns.held.iter().flatten().any(|u| *u != 0.0);
        out.still = !driven && left <= still && size <= still;
        if !out.still {
            out.unbalanced = ratio(left, size);
            out.leak = ratio(largest(&mut out.divergence.iter().copied()), largest(&mut shear.into_iter()));
        }
        Ok(out)
    }

    /// The matrix of the module docs at `state`, the pressures times `scale` to bring their entries
    /// to the size of the velocities', and the viscosity `typical` of the ε term.
    fn matrix(&self, state: &State, law: &(dyn Fn(f64, f64) -> (f64, f64) + Sync), typical: f64, scale: f64) -> Result<Csr> {
        let c = self.unknowns.components;
        let mut out = self.unknowns.graph.zero_matrix(&self.unknowns.layout);
        let mut scatter = Scatter::new(self.unknowns.layout.slots());
        let proximal = PROXIMAL / typical * scale * scale;
        self.each(
            |cell, flow| {
                let Tangent { stiffness, coupling, storage } = flow.tangent(&self.local(cell, state).0, &self.temperatures(cell, state), law);
                // The cell's equations: the free directions, as (equation, node, direction), then pressures.
                let mut velocities = Vec::new();
                for (a, n) in cell.nodes.iter().enumerate() {
                    if let Some((directions, first)) = self.unknowns.free.get(*n) {
                        velocities.extend(directions.iter().enumerate().map(|(k, d)| (first + k, a, *d)));
                    }
                }
                let pressures: Vec<usize> =
                    cell.nodes.iter().take(flow.corners).filter_map(|n| self.unknowns.pressure.get(*n).copied().flatten()).collect();
                let width = velocities.len() + pressures.len();
                let mut data = Matrix::zeros(width);
                for (i, (_, a, d)) in velocities.iter().enumerate() {
                    for (j, (_, b, e)) in velocities.iter().enumerate() {
                        let mut v = 0.0;
                        for (r, x) in d.iter().take(c).enumerate() {
                            for (s, y) in e.iter().take(c).enumerate() {
                                v += x * y * stiffness.get(c * a + r, c * b + s);
                            }
                        }
                        data.add(i, j, v);
                    }
                    for q in 0..pressures.len() {
                        let along =
                            d.iter().take(c).enumerate().map(|(r, x)| x * coupling.get((c * a + r) * flow.corners + q).copied().unwrap_or(0.0));
                        let v = -scale * along.sum::<f64>();
                        data.add(i, velocities.len() + q, v);
                        data.add(velocities.len() + q, i, v);
                    }
                }
                for q in 0..pressures.len() {
                    for r in 0..pressures.len() {
                        data.add(velocities.len() + q, velocities.len() + r, -proximal * storage.get(q, r));
                    }
                }
                let equations: Vec<usize> = velocities.iter().map(|v| v.0).chain(pressures).collect();
                (equations, data.data)
            },
            |_, parts| {
                let blocks: Vec<ElementMatrix<'_>> = parts.iter().map(|(dofs, data)| ElementMatrix::Dofs { dofs, data }).collect();
                scatter.add(&mut out, &self.unknowns.layout, &blocks)
            },
        )?;
        Ok(out)
    }

    /// ∫ u·n dS over an opening: the volume that flows out.
    fn outflow(&self, opening: usize, state: &State) -> f64 {
        let weights = self.openings.get(opening).into_iter().flatten();
        weights.map(|(n, w)| dot(w, &state.velocity.get(*n).copied().unwrap_or_default())).sum()
    }

    /// The state with the increments `x` of the unknowns added.
    fn moved(&self, state: &State, x: &[f64], scale: f64) -> State {
        let mut out = state.clone();
        for (((directions, first), u), (p, at)) in
            self.unknowns.free.iter().zip(&mut out.velocity).zip(out.pressure.iter_mut().zip(&self.unknowns.pressure))
        {
            for (k, d) in directions.iter().enumerate() {
                let step = x.get(first + k).copied().unwrap_or(0.0);
                for (u, d) in u.iter_mut().zip(d) {
                    *u += step * d;
                }
            }
            if let Some(at) = at {
                *p += scale * x.get(*at).copied().unwrap_or(0.0);
            }
        }
        out
    }
}

/// Refuse a fluid in parts that do not touch: nothing ties their flows, and one's forces, rates and pressures say
/// nothing of whether another's has been found.
fn in_one_part(cells: &[Cell], nodes: usize) -> Result<()> {
    let mut of: Vec<Vec<usize>> = vec![Vec::new(); nodes];
    for (i, cell) in cells.iter().enumerate() {
        for n in &cell.nodes {
            if let Some(list) = of.get_mut(*n) {
                list.push(i);
            }
        }
    }
    let mut reached = vec![false; cells.len()];
    let mut next = vec![0];
    while let Some(i) = next.pop() {
        let (Some(cell), Some(seen)) = (cells.get(i), reached.get_mut(i)) else { continue };
        if !std::mem::replace(seen, true) {
            // Each node's elements once.
            for n in &cell.nodes {
                if let Some(list) = of.get_mut(*n) {
                    next.append(list);
                }
            }
        }
    }
    match (cells.first(), cells.iter().zip(&reached).find(|(_, seen)| !**seen)) {
        (Some(first), Some((apart, _))) => Err(Error::Invalid(format!(
            "the fluid is in parts that do not touch: element {} is in another than element {}. Each flows on its own: solve them one at a time, each part's elements the `region`",
            apart.label, first.label
        ))),
        _ => Ok(()),
    }
}

/// The elements of each of the flow's solids.
fn solid_elements(model: &Model, solids: &[ConductingSolid]) -> Result<Vec<BTreeSet<u32>>> {
    let mut owner: BTreeMap<u32, &str> = BTreeMap::new();
    let mut out = Vec::with_capacity(solids.len());
    for s in solids {
        let own: BTreeSet<u32> = model.resolve_set(&s.set)?.elements.into_iter().collect();
        if own.is_empty() {
            return Err(Error::Invalid(format!("set `{}` has no elements to be a solid", s.set)));
        }
        for label in &own {
            if let Some(other) = owner.insert(*label, &s.set) {
                return Err(Error::Invalid(format!("element {label} is in the solids `{other}` and `{}`: each element has one material", s.set)));
            }
        }
        out.push(own);
    }
    Ok(out)
}

/// The labels of the fluid's elements, none of them `solids`': solid elements, or a 2D section.
fn elements(model: &Model, region: Option<&str>, solids: &[BTreeSet<u32>]) -> Result<Vec<u32>> {
    let is_solid = |l: &u32| solids.iter().any(|s| s.contains(l));
    let dimension = |l: &u32| model.element(*l).map_or(0, |e| e.kind.dimension());
    let labels: Vec<u32> = match region {
        Some(name) => {
            let set: BTreeSet<u32> = model.resolve_set(name)?.elements.into_iter().collect();
            if set.is_empty() {
                return Err(Error::Invalid(format!("set `{name}` has no elements to be the fluid")));
            }
            if let Some(label) = set.iter().find(|l| is_solid(l)) {
                return Err(Error::Invalid(format!("element {label} of the fluid `{name}` is in a solid too")));
            }
            set.into_iter().collect()
        }
        None => {
            let of = |d: u8| model.elements().keys().copied().filter(|l| dimension(l) == d && !is_solid(l)).collect::<Vec<u32>>();
            let solids = of(3);
            if solids.is_empty() { of(2) } else { solids }
        }
    };
    let Some(first) = labels.first() else {
        return Err(Error::Invalid("the model has no solid elements, and no 2D ones, to be the fluid".into()));
    };
    let d = dimension(first);
    if d < 2 || labels.iter().any(|l| dimension(l) != d) {
        return Err(Error::Invalid("the fluid is solid elements, or the 2D elements of an axisymmetric section, not both and no others".into()));
    }
    if solids.iter().flatten().any(|l| dimension(l) != d) {
        return Err(Error::Invalid(
            "the solids round the fluid have elements of its kind: solid ones, or those of the same axisymmetric section".into(),
        ));
    }
    Ok(labels)
}

/// The nodes of some elements.
fn nodes_of<'a>(model: &Model, labels: impl IntoIterator<Item = &'a u32>) -> BTreeSet<u32> {
    labels.into_iter().filter_map(|l| model.element(*l)).flat_map(|e| e.nodes.iter().copied()).collect()
}

/// The elements `labels`, their nodes numbered by `place`.
fn cells_of(model: &Model, labels: impl IntoIterator<Item = u32>, place: &BTreeMap<u32, usize>, xyz: &[[f64; 3]]) -> Result<Vec<Cell>> {
    let cell = |label: u32| -> Result<Cell> {
        let e = model.element(label).ok_or_else(|| Error::Internal(format!("element {label} is missing")))?;
        let nodes: Vec<usize> = e.nodes.iter().filter_map(|n| place.get(n).copied()).collect();
        let xyz = nodes.iter().filter_map(|i| xyz.get(*i).copied()).collect();
        Ok(Cell { label, kind: e.kind, nodes, xyz })
    };
    labels.into_iter().map(cell).collect()
}

/// The surface of some cells: the sides of one of them only, by their nodes.
fn surface<'a>(cells: impl Iterator<Item = &'a Cell>, solid: bool) -> Result<BTreeMap<BTreeSet<usize>, Side>> {
    let mut found: BTreeMap<BTreeSet<usize>, Option<(&Cell, &'static [usize])>> = BTreeMap::new();
    for cell in cells {
        let sides = if solid { cell.kind.faces() } else { cell.kind.edges() };
        for side in sides {
            let key: BTreeSet<usize> = side.iter().filter_map(|k| cell.nodes.get(*k).copied()).collect();
            found.entry(key).and_modify(|e| *e = None).or_insert(Some((cell, *side)));
        }
    }
    let mut out = BTreeMap::new();
    for (key, owner) in found {
        let Some((cell, local)) = owner else { continue };
        let at: Vec<[f64; 3]> = local.iter().filter_map(|k| cell.xyz.get(*k).copied()).collect();
        // A unit suction pulls each node by ∫ N n dS.
        let weights = if solid {
            fieldcraft_fem::face::pressure(&at, -1.0).map_err(|e| Error::element(cell.label, e))?
        } else {
            fieldcraft_model::nodal::edge_pressure(&at, Extent::Revolved, -1.0)?
        };
        out.insert(key, Side { nodes: local.iter().filter_map(|k| cell.nodes.get(*k).copied()).collect(), xyz: at, weights });
    }
    Ok(out)
}

/// The sides of a set that lie on the fluid's surface, by their nodes.
fn sides_of(model: &Model, name: &str, solid: bool, place: &BTreeMap<u32, usize>) -> Result<Vec<BTreeSet<usize>>> {
    let set = model.resolve_set(name)?;
    let labels: Vec<Vec<u32>> = if solid {
        set.faces.iter().filter_map(|f| model.face_nodes(*f)).collect()
    } else {
        set.edges.iter().filter_map(|e| model.edge_nodes(*e)).collect()
    };
    let sides: Vec<BTreeSet<usize>> = labels
        .iter()
        .map(|l| l.iter().filter_map(|n| place.get(n).copied()).collect::<BTreeSet<usize>>())
        .zip(&labels)
        .filter(|(s, l)| s.len() == l.len())
        .map(|(s, _)| s)
        .collect();
    if sides.is_empty() {
        let what = if solid { "face" } else { "edge" };
        return Err(Error::Invalid(format!("set `{name}` has no {what} of the fluid's elements; a boundary of the flow is a set of {what}s")));
    }
    Ok(sides)
}

/// The normal of flat sides.
fn normal(name: &str, sides: &[&Side]) -> Result<[f64; 3]> {
    let unit = |a: [f64; 3]| {
        let length = dot(&a, &a).sqrt();
        (length > 0.0).then(|| a.map(|x| x / length))
    };
    let mut sum = [0.0; 3];
    for s in sides {
        for (x, y) in sum.iter_mut().zip(s.area()) {
            *x += y;
        }
    }
    let bad = || Error::Invalid(format!("set `{name}` is not flat: an opening or a symmetry plane is in one plane, its faces looking one way"));
    let n = unit(sum).ok_or_else(bad)?;
    // Every node must lie in that plane: a curved face has one normal only where it is flat, and
    // the velocity constraints use one normal for all its nodes.
    let p0 = sides.first().and_then(|s| s.xyz.first()).copied().ok_or_else(bad)?;
    let offset = |p: [f64; 3]| [p[0] - p0[0], p[1] - p0[1], p[2] - p0[2]];
    let points: Vec<[f64; 3]> = sides.iter().flat_map(|s| s.xyz.iter().copied()).collect();
    let size = points.iter().map(|p| dot(&offset(*p), &offset(*p)).sqrt()).fold(0.0, f64::max);
    let off = points.iter().map(|p| dot(&offset(*p), &n).abs()).fold(0.0, f64::max);
    if off > FLAT * size {
        return Err(bad());
    }
    for s in sides {
        let own = unit(s.area()).ok_or_else(bad)?;
        // The length of own − n is the angle between them.
        let apart: f64 = own.iter().zip(&n).map(|(a, b)| (a - b) * (a - b)).sum();
        if apart.sqrt() > FLAT {
            return Err(bad());
        }
    }
    Ok(n)
}

fn check(input: &CreepingInput) -> Result<()> {
    if input.velocities.len().max(input.openings.len()).max(input.symmetry.len()) > MAX_BOUNDARIES {
        return Err(Error::Limit(format!(
            "a flow has at most {MAX_BOUNDARIES} openings, {MAX_BOUNDARIES} velocities and {MAX_BOUNDARIES} symmetry planes"
        )));
    }
    if let Some(v) = input.velocities.iter().find(|v| v.velocity.iter().any(|x| !x.is_finite())) {
        return Err(Error::Invalid(format!("the velocity of `{}` must be finite", v.set)));
    }
    for o in &input.openings {
        let (OpeningCondition::Pressure(v) | OpeningCondition::FlowRate(v)) = o.condition;
        if !v.is_finite() {
            return Err(Error::Invalid(format!("the pressure or flow rate of `{}` must be finite, got {v}", o.set)));
        }
    }
    heat::check(&input.temperatures)?;
    if input.solids.len() > MAX_BOUNDARIES {
        return Err(Error::Limit(format!("a flow has at most {MAX_BOUNDARIES} solids")));
    }
    if !input.solids.is_empty() && input.temperatures.is_empty() {
        return Err(Error::Invalid("the solids round a flow conduct its heat: give the temperatures at the boundary, or leave them out".into()));
    }
    if input.temperature.is_some() && !input.temperatures.is_empty() {
        return Err(Error::Invalid(
            "the flow has one temperature everywhere, or temperatures at its boundary and its own between them: give one of the two".into(),
        ));
    }
    if input.velocities.is_empty() && input.openings.is_empty() {
        return Err(Error::Invalid("nothing moves the fluid: name an opening with a pressure or a flow rate, or a set with a velocity".into()));
    }
    if !input.openings.is_empty() && !input.openings.iter().any(|o| matches!(o.condition, OpeningCondition::Pressure(_))) {
        return Err(Error::Invalid(
            "every opening has a flow rate: give one of them a pressure instead, for the others' pressures to be measured from (what flows in there follows from the rest)".into(),
        ));
    }
    Ok(())
}

/// Put the mid-side nodes' values halfway between their edges' corners'.
fn halfway(cells: &[Cell], values: &mut [f64]) {
    for cell in cells {
        for edge in cell.kind.edges() {
            let mut at = edge.iter().filter_map(|k| cell.nodes.get(*k).copied());
            if let (Some(a), Some(b), Some(middle)) = (at.next(), at.next(), at.next()) {
                let mean = 0.5 * (values.get(a).copied().unwrap_or(0.0) + values.get(b).copied().unwrap_or(0.0));
                if let Some(v) = values.get_mut(middle) {
                    *v = mean;
                }
            }
        }
    }
}

/// Refuse a flow with a corner whose temperature the fluid has no finite viscosity at: the viscosity
/// is read at the Gauss points, which may be warmer than a cold corner. At rest it is the viscosity
/// at [`FIRST_RATE`]: a fluid that nothing shears is as solid there.
fn corners_thawed(material: &str, problem: &Problem<'_>, state: &State, rate: f64) -> Result<()> {
    let corners = state.temperature.iter().zip(&problem.unknowns.pressure).filter(|(_, p)| p.is_some()).map(|(t, _)| *t);
    let rate = if rate > 0.0 { rate } else { FIRST_RATE };
    if corners.into_iter().any(|t| !problem.fluid.at(rate, t).is_finite()) {
        return Err(Error::Invalid(format!(
            "`{material}` freezes at a corner of the flow, where it has no finite viscosity: leave the frozen layer out of the fluid, or raise the temperature given"
        )));
    }
    Ok(())
}

/// Refuse a flow whose viscosity is not finite where it shears.
fn thawed(material: &str, residual: &Residual) -> Result<()> {
    if residual.typical > 0.0 && !residual.viscosity[1].is_finite() {
        return Err(Error::Invalid(format!(
            "`{material}` freezes where it is coldest, and has no finite viscosity there: leave the frozen layer out of the fluid, or raise the temperature given"
        )));
    }
    Ok(())
}

/// The steady creeping flow of a fluid (the module docs).
pub fn solve_creeping_flow(model: &Model, input: &CreepingInput, limits: &Limits) -> Result<CreepingResult> {
    fieldcraft_model::progress::check()?;
    check(input)?;
    let material = model.material(&input.material).ok_or_else(|| Error::Invalid(format!("there is no material `{}`", input.material)))?;
    let fluid =
        material.fluid.as_ref().ok_or_else(|| Error::Invalid(format!("material `{}` has no fluid behaviour (a viscosity)", input.material)))?;
    let warm = !input.temperatures.is_empty();
    let modes = material.polymer.as_deref();
    if modes.is_some() && (warm || input.temperature.is_some()) {
        return Err(Error::NotSupported(format!(
            "a temperature for the polymer of `{}`: its viscosities and relaxation times are those at the flow's, so leave the temperature out",
            input.material
        )));
    }
    let temperature = match input.temperature {
        Some(t) if t.is_finite() && t > 0.0 => Some(t),
        Some(t) => return Err(Error::Invalid(format!("the temperature must be above absolute zero, got {t} K"))),
        None if warm => None,
        None if fluid.needs_temperature() => {
            return Err(Error::Invalid(format!("the {} viscosity of `{}` needs a temperature", fluid.name(), input.material)));
        }
        None => Some(0.0),
    };
    let table = material.temperature_dependent.as_ref().and_then(|d| d.viscosity.as_ref()).filter(|_| warm || input.temperature.is_some());
    // With a polymer the matrix is that of the whole at rest (`creeping/elastic.rs`).
    let solvent = fluid.newtonian().unwrap_or(0.0);
    let whole = modes.map(|m| Fluid::Newtonian { viscosity: solvent + elastic::added(m) });
    let fluid = Viscosity { fluid: whole.as_ref().unwrap_or(fluid), table };

    // The mesh of the fluid.
    let solid_labels = solid_elements(model, &input.solids)?;
    let labels = elements(model, input.region.as_deref(), &solid_labels)?;
    let solid = labels.first().and_then(|l| model.element(*l)).is_some_and(|e| e.kind.dimension() == 3);
    let components = if solid { 3 } else { 2 };
    let mut nodes: Vec<u32> = nodes_of(model, &labels).into_iter().collect();
    let fluid_nodes = nodes.len();
    // The nodes that only the solids have follow the fluid's.
    let more: Vec<u32> = nodes_of(model, solid_labels.iter().flatten()).into_iter().filter(|n| nodes.binary_search(n).is_err()).collect();
    nodes.extend(more);
    let unknown = fluid_nodes.saturating_mul(components).saturating_add(nodes.len() - fluid_nodes);
    if unknown > limits.max_dofs {
        return Err(Error::Limit(format!("the flow has {unknown} velocities and temperatures of solids; the limit is {}", limits.max_dofs)));
    }
    let everywhere: BTreeMap<u32, usize> = nodes.iter().enumerate().map(|(i, n)| (*n, i)).collect();
    let place: BTreeMap<u32, usize> = nodes.iter().enumerate().take(fluid_nodes).map(|(i, n)| (*n, i)).collect();
    let all_xyz: Vec<[f64; 3]> =
        nodes.iter().map(|n| model.node(*n).map(|n| n.xyz).ok_or_else(|| Error::Invalid(format!("node {n} is missing")))).collect::<Result<_>>()?;
    let xyz = all_xyz.get(..fluid_nodes).unwrap_or_default();
    let cells = cells_of(model, labels, &place, xyz)?;
    in_one_part(&cells, fluid_nodes)?;
    let sides = surface(cells.iter(), solid)?;

    // The solids, and the surface of them and the fluid together.
    let mut parts = Vec::with_capacity(solid_labels.len());
    for (s, labels) in input.solids.iter().zip(solid_labels) {
        let material = model.material(&s.material).ok_or_else(|| Error::Invalid(format!("there is no material `{}`", s.material)))?;
        parts.push(SolidPart { medium: Medium::solid(&s.material, material)?, cells: cells_of(model, labels, &everywhere, &all_xyz)? });
    }
    let around = if parts.is_empty() { None } else { Some(surface(cells.iter().chain(parts.iter().flat_map(|p| &p.cells)), solid)?) };
    let outside = around.as_ref().unwrap_or(&sides);
    for (s, part) in input.solids.iter().zip(&parts) {
        if surface(part.cells.iter(), solid)?.keys().all(|k| outside.contains_key(k)) {
            return Err(Error::Invalid(format!(
                "the solid `{}` shares no side with the fluid or another solid: mesh them together, so that they have the same nodes where they touch",
                s.set
            )));
        }
    }

    // What each side does.
    let mut taken: BTreeMap<BTreeSet<usize>, &str> = BTreeMap::new();
    let claim = |name: &str| -> Result<Vec<BTreeSet<usize>>> {
        let own = sides_of(model, name, solid, &place)?;
        for key in &own {
            if !sides.contains_key(key) {
                return Err(Error::Invalid(format!("set `{name}` has a side inside the fluid; a boundary of the flow is on its surface")));
            }
            if !outside.contains_key(key) {
                return Err(Error::Invalid(format!("set `{name}` has a side against a solid, which is at rest and which the fluid sticks to")));
            }
        }
        Ok(own)
    };
    let mut names: Vec<(&str, Vec<BTreeSet<usize>>)> = Vec::new();
    for name in input
        .velocities
        .iter()
        .map(|v| v.set.as_str())
        .chain(input.openings.iter().map(|o| o.set.as_str()))
        .chain(input.symmetry.iter().map(String::as_str))
    {
        names.push((name, claim(name)?));
    }
    for (name, keys) in &names {
        for key in keys {
            if let Some(other) = taken.insert(key.clone(), name) {
                return Err(Error::Invalid(format!("sets `{other}` and `{name}` share a side: each side of the flow has one condition")));
            }
        }
    }
    let of = |i: usize| -> Vec<&Side> { names.get(i).into_iter().flat_map(|(_, keys)| keys).filter_map(|k| sides.get(k)).collect() };
    let mut warmed: Vec<Vec<&Side>> = Vec::with_capacity(input.temperatures.len());
    let mut with_temperature: BTreeMap<BTreeSet<usize>, &str> = BTreeMap::new();
    for given in &input.temperatures {
        let keys = sides_of(model, &given.set, solid, &everywhere)?;
        if keys.iter().any(|k| !outside.contains_key(k)) {
            return Err(Error::Invalid(format!(
                "set `{}` has a side inside the fluid or against a solid; a temperature is given on the outside of the two together",
                given.set
            )));
        }
        warmed.push(keys.iter().filter_map(|k| outside.get(k)).collect());
        for key in keys {
            if let Some(other) = with_temperature.insert(key, &given.set) {
                return Err(Error::Invalid(format!("sets `{other}` and `{}` share a side, and give it a temperature each", given.set)));
            }
        }
    }
    let radius = xyz.iter().map(|x| x[0]).fold(0.0, f64::max);
    let on_axis = |n: usize| !solid && xyz.get(n).is_some_and(|x| x[0].abs() <= 1e-8 * radius);

    let mut holds: Vec<Hold> = (0..fluid_nodes).map(|n| Hold::Directions(if on_axis(n) { vec![[1.0, 0.0, 0.0]] } else { Vec::new() })).collect();
    let mut wall_area = 0.0;
    let mut walls: BTreeSet<usize> = BTreeSet::new();
    for (_, side) in sides.iter().filter(|(k, _)| !taken.contains_key(*k)) {
        if side.nodes.iter().all(|n| on_axis(*n)) {
            continue;
        }
        wall_area += surface_area(&side.xyz, solid)?;
        walls.extend(&side.nodes);
    }
    let mut openings = Vec::new();
    for i in 0..names.len() {
        let own = of(i);
        let name = names.get(i).map_or("", |n| n.0);
        if let Some(given) = input.velocities.get(i) {
            if !solid && given.velocity[2] != 0.0 {
                return Err(Error::Invalid(format!(
                    "the velocity of `{name}` has a third component: an axisymmetric section has a radial and an axial one"
                )));
            }
            // A side that the fluid does not cross at any of its nodes is a wall, at rest or moving along itself.
            let speed = dot(&given.velocity, &given.velocity).sqrt();
            for side in own.iter().filter(|s| !s.nodes.iter().all(|n| on_axis(*n))) {
                let area = surface_area(&side.xyz, solid)?;
                if side.weights.iter().all(|w| dot(w, &given.velocity).abs() <= 1e-8 * speed * area) {
                    wall_area += area;
                }
            }
            for n in own.iter().flat_map(|s| &s.nodes) {
                // The axis holds the radial velocity at zero: a prescribed one there cannot hold.
                if on_axis(*n) && given.velocity[0] != 0.0 {
                    return Err(Error::Invalid(format!(
                        "the velocity of `{name}` has a radial component on the axis, where the radial velocity is zero"
                    )));
                }
                // The first set listed holds a node that two share.
                if let Some(h) = holds.get_mut(*n).filter(|h| matches!(h, Hold::Directions(_))) {
                    *h = Hold::Whole(given.velocity);
                }
            }
            continue;
        }
        let n = normal(name, &own)?;
        let opening = i < input.velocities.len() + input.openings.len();
        let across = if opening { complete(&[n], components) } else { vec![n] };
        for node in own.iter().flat_map(|s| &s.nodes) {
            // Nothing crosses a symmetry plane. At an opening's rim a moving wall keeps its velocity, as one at rest does,
            // and a wall at rest holds the nodes it shares with a moving one.
            if let Some(Hold::Whole(u)) = holds.get(*node)
                && !opening
                && !walls.contains(node)
                && dot(u, &n).abs() > FLAT * dot(u, u).sqrt()
            {
                return Err(Error::Invalid(format!(
                    "a set with a velocity meets the symmetry plane `{name}` and moves through it, which nothing crosses: its velocity there is along the plane"
                )));
            }
            if let Some(Hold::Directions(held)) = holds.get_mut(*node) {
                across.iter().for_each(|d| include(held, *d));
            }
        }
        if opening {
            let mut weights: BTreeMap<usize, [f64; 3]> = BTreeMap::new();
            for (node, w) in own.iter().flat_map(|s| s.nodes.iter().zip(&s.weights)) {
                for (x, y) in weights.entry(*node).or_default().iter_mut().zip(w) {
                    *x += y;
                }
            }
            openings.push(weights);
        }
    }
    for n in &walls {
        if let Some(h) = holds.get_mut(*n) {
            *h = Hold::Whole([0.0; 3]);
        }
    }

    let mut warmth = if warm {
        Some(Warmth::new(Medium::fluid(&input.material, material)?, parts, &input.temperatures, &warmed, &cells, &all_xyz, solid)?)
    } else {
        None
    };
    let store = limits.max_store_entries();
    if warmth.as_ref().is_some_and(|w| w.entries() > store) {
        return Err(Error::Limit(format!("the heat's matrix has more than {store} entries; refine less or raise max_factor_entries")));
    }
    let unknowns = Unknowns::new(&cells, xyz, holds, components)?;
    if unknowns.graph.entries(&unknowns.layout) > store {
        return Err(Error::Limit(format!("the flow's matrix has more than {store} entries; refine less or raise max_factor_entries")));
    }
    if unknowns.free.iter().all(|f| f.0.is_empty()) {
        return Err(Error::Invalid("every node of the fluid is on a wall or has a given velocity: refine the mesh".into()));
    }
    if openings.is_empty() {
        // What the given velocities carry in must go out.
        let (mut net, mut gross) = (0.0, 0.0);
        for (n, w) in sides.values().flat_map(|s| s.nodes.iter().zip(&s.weights)) {
            let u = unknowns.held.get(*n).copied().unwrap_or_default();
            net += dot(w, &u);
            gross += (dot(w, w) * dot(&u, &u)).sqrt();
        }
        if net.abs() > TOLERANCE * gross {
            return Err(Error::Invalid(format!(
                "the given velocities take {net:e} m³/s more out of the fluid than they bring in, and it does not compress: make one of the sets an opening"
            )));
        }
    }

    let mut problem = Problem { cells, unknowns, openings, fluid, temperature, volume: 0.0, scale: 0.0 };
    // The volume, and the largest entries for a unit viscosity.
    let (mut volume, mut stiff, mut coupled) = (0.0, 0.0f64, 0.0f64);
    problem.each(
        |cell, flow| {
            let still = vec![0.0; cell.nodes.len() * flow.components];
            let t = flow.tangent(&still, &[], |_, _| (1.0, 0.0));
            let diagonal = (0..t.stiffness.n).map(|i| t.stiffness.get(i, i)).fold(0.0, f64::max);
            (flow.squared_rate(&still)[0], diagonal, t.coupling.iter().fold(0.0f64, |m, v| m.max(v.abs())))
        },
        |_, parts| {
            for (v, k, b) in parts {
                volume += v;
                stiff = stiff.max(k);
                coupled = coupled.max(b);
            }
            Ok(())
        },
    )?;
    (problem.volume, problem.scale) = (volume, stiff / coupled);
    if !(problem.scale.is_finite() && problem.scale > 0.0 && volume > 0.0) {
        return Err(Error::Invalid("the fluid has no volume".into()));
    }

    // Only differences of pressure move the fluid: they are measured from the first one given, so that a high pressure
    // all round neither drowns a small difference nor passes for the size of the forces. It is added back at the end.
    let datum = input.openings.iter().find_map(|o| if let OpeningCondition::Pressure(p) = o.condition { Some(p) } else { None }).unwrap_or(0.0);
    let mut state = State {
        velocity: problem.unknowns.held.clone(),
        pressure: vec![0.0; fluid_nodes],
        temperature: warmth.as_ref().map_or_else(Vec::new, |w| w.start(nodes.len())),
        openings: input.openings.iter().map(|o| if let OpeningCondition::Pressure(p) = o.condition { p - datum } else { 0.0 }).collect(),
        pull: Vec::new(),
    };
    let across = input.velocities.len() + input.openings.len();
    let mut elastic = match modes {
        Some(modes) => {
            let through = (input.velocities.len()..across).flat_map(of).collect();
            Some(Elastic::new(modes, &problem, (0..across).flat_map(of).collect(), through, solid)?)
        }
        None => None,
    };
    let most = if elastic.is_some() { MAX_ELASTIC_ITERATIONS } else { MAX_ITERATIONS };
    let mut changing = 0.0;
    let rated: Vec<(usize, f64)> = input
        .openings
        .iter()
        .enumerate()
        .filter_map(|(i, o)| if let OpeningCondition::FlowRate(q) = o.condition { Some((i, q)) } else { None })
        .collect();
    let mut residual = problem.residual(&state)?;
    let mut newton_start = NEWTON_START;
    let mut symbolic: Option<Symbolic> = None;
    let mut kept: Option<(Csr, LdltFactor)> = None;
    let mut iterations = 0;
    let mut last_heat = None;
    fieldcraft_model::progress::stage("Iteration", None, "");
    loop {
        if iterations == most && elastic.is_some() {
            return Err(Error::NotConverged(format!(
                "the polymer's flow is not steady after {most} iterations: its conformation still changes by {changing:e} in a relaxation time, and its forces balance to {:e} of the viscous ones, where {ELASTIC_TOLERANCE:e} is asked for. Oldroyd-B modes may have no steady flow at a high Weissenberg number (give them a mobility or an elongation)",
                residual.unbalanced
            )));
        }
        if iterations == most {
            let heat = last_heat.map_or_else(String::new, |h: Assembled| {
                format!("; its heat balances to {:e}, where {HEAT_TOLERANCE:e} is asked for. A melt driven by a pressure may have no steady flow: the heat it makes thins it, it runs faster and makes more (give the flow rate)", h.left)
            });
            return Err(Error::NotConverged(format!(
                "the flow's forces balance to {:e} of the viscous ones and its divergence to {:e} of the shear after {most} iterations, where {TOLERANCE:e} is asked for{heat}",
                residual.unbalanced, residual.leak
            )));
        }
        fieldcraft_model::progress::check()?;
        let first = iterations == 0;
        let newton = !first && residual.unbalanced < newton_start && !fluid.newtonian();
        let rate = if first || residual.typical == 0.0 { FIRST_RATE } else { residual.typical };
        let typical = problem.typical(rate, &state);
        if !(typical.is_finite() && typical > 0.0) {
            return Err(Error::Invalid(format!("the viscosity of `{}` is {typical} Pa·s at the flow's shear rate, {rate:e} 1/s", input.material)));
        }
        let scale = problem.scale * typical;
        // A constant viscosity's matrix stays as it is.
        let (matrix, factor) = match kept.take() {
            Some(k) if fluid.constant() => k,
            _ => {
                let law = problem.law(rate, newton);
                let matrix = if first {
                    problem.matrix(&state, &|_, _| (typical, 0.0), typical, scale)?
                } else {
                    problem.matrix(&state, &|rate, here| law.at(rate, here), typical, scale)?
                };
                let upper = UpperColumns::from_symmetric(&matrix);
                let located = |e: FactorError| {
                    match e {
                    FactorError::Singular { .. } | FactorError::NotPositiveDefinite { .. } => {
                        Error::Singular("the flow's matrix is singular: part of the fluid is free to move as a whole (nothing but symmetry planes round it), or its viscosity varies too much".into())
                    }
                    e => factor_error(e),
                }
                };
                let plan = match symbolic.take() {
                    Some(s) => s,
                    None => Symbolic::new(&upper, limits.max_factor_entries).map_err(located)?,
                };
                let factor = LdltFactor::from_symbolic(&plan, &upper).map_err(located)?;
                symbolic = Some(plan);
                (matrix, factor)
            }
        };
        iterations += 1;
        let solve = |mut b: Vec<f64>| -> Result<Vec<f64>> {
            factor.solve_refined(&matrix, &mut b, REFINEMENT_STEPS)?;
            if b.iter().any(|x| !x.is_finite()) {
                return Err(Error::Singular("the flow is not finite: its viscosity varies too much".into()));
            }
            Ok(b)
        };
        let mut b = problem.unknowns.project(|n| residual.force.get(n).copied().unwrap_or_default().map(|x| -x));
        for (at, c) in problem.unknowns.pressure.iter().zip(&residual.divergence) {
            if let Some(x) = at.and_then(|at| b.get_mut(at)) {
                *x = scale * c;
            }
        }
        let mut x = solve(b)?;
        let mut pressures = state.openings.clone();
        if !rated.is_empty() {
            // x less Σ δP y, y the answer to an opening's unit pressure, has the flows asked for.
            let weights: Vec<Vec<f64>> = rated
                .iter()
                .map(|(i, _)| problem.unknowns.project(|n| problem.openings.get(*i).and_then(|o| o.get(&n)).copied().unwrap_or_default()))
                .collect();
            let answers: Vec<Vec<f64>> = weights.iter().map(|w| solve(w.clone())).collect::<Result<_>>()?;
            let along = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
            let mut a = Matrix::zeros(rated.len());
            for (i, w) in weights.iter().enumerate() {
                for (j, y) in answers.iter().enumerate() {
                    a.add(i, j, along(w, y));
                }
            }
            let mut steps: Vec<f64> = rated.iter().zip(&weights).map(|((i, q), w)| along(w, &x) + problem.outflow(*i, &state) + q).collect();
            Cholesky::new(&a)
                .map_err(|_| {
                    Error::Singular("an opening's flow does not answer to its pressure: it is closed off by walls, or two openings are one".into())
                })?
                .solve(&mut steps);
            for (((i, _), step), y) in rated.iter().zip(&steps).zip(&answers) {
                if let Some(p) = pressures.get_mut(*i) {
                    *p += step;
                }
                for (x, y) in x.iter_mut().zip(y) {
                    *x -= step * y;
                }
            }
        }
        let moved = State { openings: pressures, ..problem.moved(&state, &x, scale) };
        let next = problem.residual(&moved)?;
        fieldcraft_model::progress::count(iterations as f64);
        if newton && !(next.unbalanced <= residual.unbalanced.max(TOLERANCE)) {
            newton_start = 0.1 * residual.unbalanced;
            continue;
        }
        (state, residual) = (moved, next);
        kept = Some((matrix, factor));
        if let Some(elastic) = &mut elastic {
            changing = elastic.step(&problem, &mut state, &residual)?;
            residual = problem.residual(&state)?;
            if [changing, residual.unbalanced, residual.leak].iter().all(|x| *x <= ELASTIC_TOLERANCE) {
                break;
            }
            continue;
        }
        let flows = residual.unbalanced <= TOLERANCE && residual.leak <= TOLERANCE;
        let Some(warmth) = &mut warmth else {
            if flows {
                break;
            }
            continue;
        };
        thawed(&input.material, &residual)?;
        corners_thawed(&input.material, &problem, &state, residual.typical)?;
        let heat = warmth.assemble(&problem, &state, residual.typical)?;
        let warm = heat.left <= HEAT_TOLERANCE;
        if !(flows && warm) {
            state.temperature = warmth.step(&heat, &state.temperature, limits.max_factor_entries)?;
            residual = problem.residual(&state)?;
            thawed(&input.material, &residual)?;
            corners_thawed(&input.material, &problem, &state, residual.typical)?;
        }
        last_heat = Some(heat);
        if flows && warm {
            break;
        }
    }

    let mut warnings = Vec::new();
    if input.openings.is_empty() {
        // Only differences of pressure count: their mean over the corners is taken as zero.
        let corners = problem.unknowns.pressure.iter().filter(|p| p.is_some()).count().max(1);
        let mean = state.pressure.iter().sum::<f64>() / corners as f64;
        for (p, at) in state.pressure.iter_mut().zip(&problem.unknowns.pressure) {
            if at.is_some() {
                *p -= mean;
            }
        }
        warnings.push("the flow has no opening with a pressure: its pressures are measured from their mean".into());
    }
    state.openings.iter_mut().for_each(|p| *p += datum);
    for (p, _) in state.pressure.iter_mut().zip(&problem.unknowns.pressure).filter(|(_, at)| at.is_some()) {
        *p += datum;
    }
    halfway(&problem.cells, &mut state.pressure);
    halfway(&problem.cells, &mut state.temperature);
    warmth.iter().flat_map(|w| &w.solids).for_each(|s| halfway(&s.cells, &mut state.temperature));
    let heat = match (&warmth, &last_heat) {
        (Some(w), Some(h)) => {
            let velocities = input.velocities.len();
            let through: Vec<Vec<&Side>> = (velocities..velocities + input.openings.len()).map(of).collect();
            let crossed: Vec<(&str, &Side)> = names
                .iter()
                .enumerate()
                .take(velocities + input.openings.len())
                .flat_map(|(i, n)| of(i).into_iter().map(move |s| (n.0, s)))
                .collect();
            Some(w.result(&nodes, h, &state, &through, &crossed, solid)?)
        }
        _ => None,
    };
    if let Some(set) = heat.as_ref().and_then(|h: &CreepingHeat| h.open_inflow.as_ref()) {
        warnings.push(format!(
            "fluid comes in through `{set}`, which has no temperature: it is taken to come in as hot as what it meets there, as in a flow long since settled"
        ));
    }
    // The pressures have moved (their datum, the halfway values): the forces are those of the pressures returned.
    residual = problem.residual(&state)?;
    let mut held: BTreeSet<usize> = BTreeSet::new();
    let forces = (0..input.velocities.len())
        .map(|i| {
            let mut sum = [0.0; 3];
            for n in of(i).iter().flat_map(|s| &s.nodes) {
                if held.insert(*n) {
                    // What holds the node is what the fluid pushes back on.
                    let force = residual.force.get(*n).copied().unwrap_or_default();
                    sum.iter_mut().zip(force).for_each(|(x, y)| *x -= y);
                }
            }
            if solid { sum } else { [0.0, sum[1], 0.0] }
        })
        .collect();
    let polymer = elastic.as_ref().map(|e| e.result(&problem, residual.typical));
    let dissipation = match &elastic {
        Some(e) => residual.dissipation * solvent / problem.typical(residual.typical, &state) + e.power(&problem, &state)?,
        None => residual.dissipation,
    };
    let fastest = state.velocity.iter().map(|u| dot(u, u).sqrt()).fold(0.0, f64::max);
    let reynolds = material.density.filter(|_| wall_area > 0.0).map(|density| {
        if residual.typical <= 0.0 {
            return 0.0;
        }
        let across = 4.0 * volume / wall_area;
        density * fastest * across / problem.typical(residual.typical, &state)
    });
    if let Some(re) = reynolds.filter(|re| *re > 1.0) {
        warnings.push(format!(
            "the Reynolds number is about {re:.3}: the flow's inertia, which this solve leaves out, matters above 1 (use a fluid step)"
        ));
    }
    let openings = (0..problem.openings.len())
        .map(|i| OpeningFlow { pressure: state.openings.get(i).copied().unwrap_or(0.0), flow_rate: -problem.outflow(i, &state) })
        .collect();
    let factor_entries = kept.map_or(0, |(_, f)| f.entries());
    nodes.truncate(fluid_nodes);
    Ok(CreepingResult {
        elements: problem.cells.iter().map(|c| c.label).collect(),
        nodes,
        velocity: state.velocity,
        pressure: state.pressure,
        openings,
        forces,
        dissipation,
        largest_rate: residual.largest_rate,
        viscosity: residual.viscosity,
        volume,
        reynolds,
        heat,
        polymer,
        iterations,
        stats: Stats {
            dofs: problem.unknowns.free.len() * components,
            equations: problem.unknowns.layout.dofs(),
            factor_entries,
            lanczos_vectors: 0,
        },
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The directions left to a node are at right angles to those held and to each other, and one held
    /// twice is held once.
    #[test]
    fn directions_complete_a_basis() {
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let mut held = vec![[s, s, 0.0]];
        include(&mut held, [s, s, 0.0]);
        assert_eq!(held.len(), 1);
        let free = complete(&held, 3);
        assert_eq!(free.len(), 2);
        assert!(dot(&free[0], &held[0]).abs() < 1e-15 && dot(&free[0], &free[1]).abs() < 1e-15);
        assert_eq!(free[0], [0.0, 0.0, 1.0]);
        include(&mut held, [0.0, 1.0, 0.0]);
        assert_eq!(held.len(), 2);
        assert_eq!(complete(&held, 2), Vec::<[f64; 3]>::new());
        // Planes further apart than FLAT are two; closer they are one.
        for (angle, count) in [(5.0 * FLAT, 2), (0.5 * FLAT, 1)] {
            let mut held = vec![[1.0, 0.0, 0.0]];
            include(&mut held, [libm::cos(angle), libm::sin(angle), 0.0]);
            assert_eq!(held.len(), count, "{angle}");
        }
        assert_eq!(complete(&[], 2), [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]);
    }

    /// The slope of a power law is n − 1, and Picard's is none unless the fluid thickens.
    #[test]
    fn the_law_has_the_power_laws_slope() {
        let fluid = Fluid::PowerLaw { consistency: 5.0, index: 0.4, reference_shear_rate: None };
        let law = Law { fluid: Viscosity { fluid: &fluid, table: None }, temperature: Some(0.0), floor: 0.01, slope: true };
        let (viscosity, slope) = law.at(3.0, 0.0);
        assert!((slope + 0.6).abs() < 1e-9, "{slope}");
        assert_eq!(viscosity, fluid.viscosity(3.0, 0.0));
        assert_eq!(law.at(0.0, 0.0), (fluid.viscosity(0.01, 0.0), 0.0));
        assert_eq!(Law { slope: false, ..law }.at(3.0, 0.0), (viscosity, 0.0));
        let fluid = Fluid::PowerLaw { consistency: 5.0, index: 3.0, reference_shear_rate: None };
        let (_, slope) = Law { fluid: Viscosity { fluid: &fluid, table: None }, slope: false, ..law }.at(3.0, 0.0);
        assert!((slope - 2.0).abs() < 1e-9, "{slope}");
    }

    /// A viscosity table is followed at the point's temperature, and its slope is the table's.
    #[test]
    fn the_law_follows_a_table_with_the_temperature() {
        let (fluid, table) = (Fluid::Newtonian { viscosity: 9.0 }, TemperatureTable(vec![[300.0, 5.0], [400.0, 1.0]]));
        let law = Law { fluid: Viscosity { fluid: &fluid, table: Some(&table) }, temperature: None, floor: 0.0, slope: true };
        let (viscosity, slope) = law.warming(2.0, 350.0);
        assert!((viscosity - 3.0).abs() < 1e-12 && (slope + 0.04).abs() < 1e-8, "{viscosity} {slope}");
        assert_eq!(law.at(2.0, 400.0), (1.0, 0.0));
        let plain = Law { fluid: Viscosity { fluid: &fluid, table: None }, temperature: None, floor: 0.0, slope: true };
        assert_eq!(plain.warming(2.0, 350.0), (9.0, 0.0));
    }
}
