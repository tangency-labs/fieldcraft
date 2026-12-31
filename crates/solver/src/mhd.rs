//! Fully developed flow of an electrically conducting liquid along a duct through a magnetic field:
//! a liquid metal in a pump, a flow meter or a cooling channel.
//!
//! Far from the ends of a straight duct the velocity w is along it and the same at every section. The
//! field B across the duct drives currents in the section, whose force B × j brakes the core and
//! leaves thin layers at the walls: Hartmann layers, B⁻¹√(μ/σ) thick, where the field enters a wall
//! (J. Hartmann, *Hg-dynamics I*, Kgl. Danske Vidensk. Selsk. Mat.-Fys. Medd. 15(6), 1937), and side
//! layers along it (J. A. Shercliff, Proc. Camb. Phil. Soc. 49:136–144, 1953). The field the currents
//! make does not act back on them: only its part along the duct arises, which pushes on nothing along
//! it. The problem is linear, in w and the currents' stream function ([`fieldcraft_fem::mhd`]).
//!
//! **Walls.** The liquid sticks to them. An insulating wall lets no current through, h = 0. A thin wall
//! of thickness t and conductivity σ_w carries what enters it along itself, ∂h/∂n = −(σ/σ_w t) h
//! (J. A. Shercliff, *The flow of conducting fluids in circular pipes under transverse magnetic fields*,
//! J. Fluid Mech. 1:644–666, 1956), and a perfect conductor any current, ∂h/∂n = 0.
//!
//! **Symmetry.** Across a plane that the field crosses at right angles h is odd, so 0 on it; across one
//! that the field lies in it is even. A plane at any other angle is none.
//!
//! No net current runs between walls that a symmetry plane separates. In a section with a hole the
//! stream function has a constant of its own on the inner wall, which is not found here: refused.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::mhd::{Duct, DuctMatrices, DuctPoint, edge_mass};
use fieldcraft_fem::{DofKind, DofLayout, DofSet};
use fieldcraft_model::{ElementKind, Model};
use fieldcraft_parallel as parallel;

use crate::analysis::{GRAIN, ROUND, Stats};
use crate::cavity::factor_error;
use crate::cholesky::{FactorError, UpperColumns};
use crate::ldlt::LdltFactor;
use crate::ordering::fill_reducing_order;
use crate::sparse::{ElementMatrix, NodeGraph, Scatter};
use crate::{Error, Limits, Result};

/// Most walls and most symmetry planes.
pub const MAX_BOUNDARIES: usize = 100;

const REFINEMENT_STEPS: usize = 3;

/// How far, in radians, a symmetry plane may be from flat and the field from its normal or from the
/// plane itself; and how far off a plane, as a share of its size, the section's nodes may be.
const FLAT: f64 = 1e-3; // unit-factors: an angle's tolerance, not a conversion

/// The Reynolds number, on the Hartmann layer's thickness, that the layer stays laminar below
/// (P. Moresco, T. Alboussière, *Experimental study of the instability of the Hartmann layer*, J. Fluid
/// Mech. 504:167–181, 2004).
const LAMINAR_LAYER: f64 = 380.0;

/// The Reynolds number, on the diameter, above which turbulence lasts in a pipe without a field
/// (K. Avila et al., *The onset of turbulence in pipe flow*, Science 333:192–196, 2011).
const LAMINAR_PIPE: f64 = 2040.0;

/// What drives the flow.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Drive {
    /// The pressure's fall along the duct, Pa/m.
    PressureGradient(f64),
    /// The volume through the meshed section, m³/s.
    FlowRate(f64),
}

/// A wall that conducts; every other is an insulator.
#[derive(Debug, Clone, PartialEq)]
pub struct ConductingWall {
    /// A set of edges.
    pub set: String,
    /// Its conductivity times its thickness, S; infinite for a perfect conductor.
    pub conductance: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct DuctInput {
    /// The liquid: a Newtonian viscosity, and a density for the Reynolds number.
    pub material: String,
    /// S/m.
    pub conductivity: f64,
    /// The field across the duct, T.
    pub field: [f64; 2],
    pub drive: Drive,
    /// The set whose elements are the section; every 2D element when `None`.
    pub region: Option<String>,
    pub walls: Vec<ConductingWall>,
    /// Sets of edges on symmetry planes.
    pub symmetry: Vec<String>,
}

/// The flow in a duct.
#[derive(Debug, Clone, PartialEq)]
pub struct DuctResult {
    pub nodes: Vec<u32>,
    /// Along the duct, m/s.
    pub velocity: Vec<f64>,
    /// Pa/m.
    pub pressure_gradient: f64,
    /// Through the meshed section, m³/s.
    pub flow_rate: f64,
    /// m².
    pub area: f64,
    /// The largest current density at an integration point, A/m².
    pub largest_current: f64,
    /// The shares of the pumping power lost to viscosity, to the currents in the liquid and to those in
    /// the walls. They add up to 1.
    pub losses: [f64; 3],
    /// B a √(σ/μ), a half the section's extent along the field.
    pub hartmann: f64,
    /// ρ U D/μ, U the mean velocity and D four times the area over the walls' length; `None` without a
    /// density.
    pub reynolds: Option<f64>,
    pub stats: Stats,
    pub warnings: Vec<String>,
}

struct Cell {
    label: u32,
    kind: ElementKind,
    nodes: Vec<usize>,
    xyz: Vec<[f64; 3]>,
}

impl Cell {
    fn duct(&self) -> Result<Duct<'_>> {
        Duct::new(self.kind, &self.xyz).map_err(|e| Error::element(self.label, e))
    }
}

/// An edge of the section's boundary.
struct Side {
    nodes: Vec<usize>,
    xyz: Vec<[f64; 3]>,
    /// The element it belongs to.
    cell: usize,
}

impl Side {
    /// From its first corner to its second.
    fn along(&self) -> [f64; 2] {
        match self.xyz.get(..2) {
            Some([a, b]) => [b[0] - a[0], b[1] - a[1]],
            _ => [0.0; 2],
        }
    }

    fn length(&self) -> f64 {
        let [x, y] = self.along();
        libm::hypot(x, y)
    }

    /// The share of the field across it, 0 to 1.
    fn crossed(&self, field: [f64; 2]) -> f64 {
        let ([x, y], length, size) = (self.along(), self.length(), libm::hypot(field[0], field[1]));
        if length * size > 0.0 { (field[0] * y - field[1] * x).abs() / (length * size) } else { 0.0 }
    }
}

type Key = BTreeSet<usize>;

fn check(input: &DuctInput) -> Result<()> {
    if input.walls.len().max(input.symmetry.len()) > MAX_BOUNDARIES {
        return Err(Error::Limit(format!("a duct has at most {MAX_BOUNDARIES} conducting walls and {MAX_BOUNDARIES} symmetry planes")));
    }
    if !(input.conductivity.is_finite() && input.conductivity > 0.0) {
        return Err(Error::Invalid(format!("the liquid's electrical conductivity must be positive, got {} S/m", input.conductivity)));
    }
    if input.field.iter().any(|b| !b.is_finite()) {
        return Err(Error::Invalid("the magnetic field must be finite".into()));
    }
    let (Drive::PressureGradient(v) | Drive::FlowRate(v)) = input.drive;
    if !v.is_finite() || v == 0.0 {
        return Err(Error::Invalid(format!("the pressure gradient or the flow rate must be finite and not 0, got {v}")));
    }
    // Infinite is a perfect conductor.
    if let Some(w) = input.walls.iter().find(|w| w.conductance.is_nan() || w.conductance <= 0.0) {
        return Err(Error::Invalid(format!("the conductance of the wall `{}` must be positive, got {} S", w.set, w.conductance)));
    }
    Ok(())
}

/// The section's elements, in one plane of constant z, and their node labels.
fn section(model: &Model, region: Option<&str>, limits: &Limits) -> Result<(Vec<Cell>, Vec<u32>)> {
    let flat = |l: &u32| model.element(*l).is_some_and(|e| e.kind.dimension() == 2);
    let labels: BTreeSet<u32> = match region {
        Some(name) => {
            let set: BTreeSet<u32> = model.resolve_set(name)?.elements.into_iter().collect();
            if let Some(l) = set.iter().find(|l| !flat(l)) {
                return Err(Error::Invalid(format!("element {l} of `{name}` is not a triangle or a quadrilateral of a section")));
            }
            set
        }
        None => model.elements().keys().copied().filter(flat).collect(),
    };
    if labels.is_empty() {
        return Err(Error::Invalid("there are no 2D elements to be the duct's section: mesh it in the XY plane".into()));
    }
    let found: Vec<_> = labels.iter().filter_map(|l| model.element(*l).map(|e| (*l, e))).collect();
    let nodes: Vec<u32> = found.iter().flat_map(|(_, e)| e.nodes.iter().copied()).collect::<BTreeSet<u32>>().into_iter().collect();
    if nodes.len().saturating_mul(2) > limits.max_dofs {
        return Err(Error::Limit(format!("the section has {} unknowns; the limit is {}", nodes.len().saturating_mul(2), limits.max_dofs)));
    }
    let xyz: Vec<[f64; 3]> =
        nodes.iter().map(|n| model.node(*n).map(|n| n.xyz).ok_or_else(|| Error::Invalid(format!("node {n} is missing")))).collect::<Result<_>>()?;
    let range = |c: usize| xyz.iter().filter_map(|x| x.get(c)).fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], x| [a.min(*x), b.max(*x)]);
    let [width, height, depth] = [range(0), range(1), range(2)].map(|[a, b]| b - a);
    if depth > FLAT * width.max(height) {
        return Err(Error::Invalid("the duct's section is not in the XY plane, which the liquid flows across".into()));
    }
    let cells = found
        .into_iter()
        .map(|(label, e)| {
            let nodes: Vec<usize> = e.nodes.iter().filter_map(|n| nodes.binary_search(n).ok()).collect();
            let xyz = nodes.iter().filter_map(|i| xyz.get(*i).copied()).collect();
            Cell { label, kind: e.kind, nodes, xyz }
        })
        .collect();
    Ok((cells, nodes))
}

/// The edges of one element only.
fn boundary(cells: &[Cell]) -> BTreeMap<Key, Side> {
    let mut found: BTreeMap<Key, Option<Side>> = BTreeMap::new();
    for (i, cell) in cells.iter().enumerate() {
        for edge in cell.kind.edges() {
            let nodes: Vec<usize> = edge.iter().filter_map(|k| cell.nodes.get(*k).copied()).collect();
            let xyz = edge.iter().filter_map(|k| cell.xyz.get(*k).copied()).collect();
            found.entry(nodes.iter().copied().collect()).and_modify(|e| *e = None).or_insert(Some(Side { nodes, xyz, cell: i }));
        }
    }
    found.into_iter().filter_map(|(k, s)| Some((k, s?))).collect()
}

/// How many closed curves some sides make: the sets of them joined at corners.
fn curves(sides: &BTreeMap<Key, Side>) -> usize {
    let mut at: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let ends: Vec<Vec<usize>> = sides.values().map(|s| s.nodes.iter().take(2).copied().collect()).collect();
    for (i, e) in ends.iter().enumerate() {
        e.iter().for_each(|n| at.entry(*n).or_default().push(i));
    }
    let mut left: BTreeSet<usize> = (0..ends.len()).collect();
    let mut count = 0;
    while let Some(first) = left.pop_first() {
        count += 1;
        let mut next = vec![first];
        while let Some(i) = next.pop() {
            for j in ends.get(i).into_iter().flatten().filter_map(|n| at.get(n)).flatten() {
                if left.remove(j) {
                    next.push(*j);
                }
            }
        }
    }
    count
}

/// The sides of a set, all of them on the section's boundary.
fn sides_of(model: &Model, name: &str, labels: &[u32], sides: &BTreeMap<Key, Side>) -> Result<Vec<Key>> {
    let mut out = Vec::new();
    for edge in model.resolve_set(name)?.edges {
        let Some(nodes) = model.edge_nodes(edge) else { continue };
        let key: Key = nodes.iter().filter_map(|n| labels.binary_search(n).ok()).collect();
        // An edge of another part.
        if key.len() < nodes.len() {
            continue;
        }
        if !sides.contains_key(&key) {
            return Err(Error::Invalid(format!("set `{name}` has an edge inside the section; walls and symmetry planes are on its boundary")));
        }
        out.push(key);
    }
    if out.is_empty() {
        return Err(Error::Invalid(format!("set `{name}` has no edge of the section; walls and symmetry planes are sets of edges")));
    }
    Ok(out)
}

/// Whether the field crosses a symmetry plane, where h is 0, or lies in it.
fn crosses(name: &str, sides: &[&Side], field: [f64; 2]) -> Result<bool> {
    let unit = |s: &Side| s.along().map(|x| x / s.length());
    let first = sides.first().map(|s| unit(s)).unwrap_or_default();
    // The sine of the angle between two sides.
    if sides.iter().map(|s| unit(s)).any(|u| !((u[0] * first[1] - u[1] * first[0]).abs() <= FLAT)) {
        return Err(Error::Invalid(format!("the symmetry plane `{name}` is not straight")));
    }
    if field == [0.0; 2] {
        return Ok(false);
    }
    let across = sides.first().map_or(0.0, |s| s.crossed(field));
    if across <= FLAT {
        return Ok(false);
    }
    let size = libm::hypot(field[0], field[1]);
    let along = (field[0] * first[0] + field[1] * first[1]).abs() / size;
    if along > FLAT {
        return Err(Error::Invalid(format!(
            "`{name}` is no symmetry plane: the field crosses it at an angle, and has to be at right angles to it or in it"
        )));
    }
    Ok(true)
}

fn hold<'a>(of: &mut [bool], nodes: impl IntoIterator<Item = &'a usize>) {
    for n in nodes {
        if let Some(x) = of.get_mut(*n) {
            *x = true;
        }
    }
}

/// The fully developed flow along a duct (the module docs).
pub fn solve_duct(model: &Model, input: &DuctInput, limits: &Limits) -> Result<DuctResult> {
    fieldcraft_model::progress::check()?;
    check(input)?;
    let material = model.material(&input.material).ok_or_else(|| Error::Invalid(format!("there is no material `{}`", input.material)))?;
    let viscosity =
        material.fluid.as_ref().and_then(|f| f.newtonian()).filter(|v| *v > 0.0).ok_or_else(|| {
            Error::Invalid(format!("material `{}` has no Newtonian viscosity, which the flow of a liquid metal needs", input.material))
        })?;
    let (cells, labels) = section(model, input.region.as_deref(), limits)?;
    let sides = boundary(&cells);
    if curves(&sides) != 1 {
        return Err(Error::NotSupported("a duct whose section has a hole or is in several parts".into()));
    }

    // What each side is.
    let mut taken: BTreeMap<Key, &str> = BTreeMap::new();
    let mut films: Vec<(&Side, f64)> = Vec::new();
    let mut conducting: BTreeSet<Key> = BTreeSet::new();
    let mut planes: Vec<(bool, Vec<Key>)> = Vec::new();
    let named = input.walls.iter().map(|w| (w.set.as_str(), Some(w.conductance))).chain(input.symmetry.iter().map(|s| (s.as_str(), None)));
    for (name, conductance) in named {
        let own = sides_of(model, name, &labels, &sides)?;
        for key in &own {
            if let Some(other) = taken.insert(key.clone(), name) {
                return Err(Error::Invalid(format!("sets `{other}` and `{name}` share an edge: each is a wall or a symmetry plane")));
            }
        }
        match conductance {
            Some(c) => {
                if c.is_finite() {
                    films.extend(own.iter().filter_map(|k| sides.get(k)).map(|s| (s, input.conductivity / c)));
                }
                conducting.extend(own);
            }
            None => {
                let on: Vec<&Side> = own.iter().filter_map(|k| sides.get(k)).collect();
                planes.push((crosses(name, &on, input.field)?, own));
            }
        }
    }
    let on_plane: BTreeSet<&Key> = planes.iter().flat_map(|p| &p.1).collect();
    let walls: Vec<(&Key, &Side)> = sides.iter().filter(|(k, _)| !on_plane.contains(k)).collect();
    if walls.is_empty() {
        return Err(Error::Invalid("the duct has no wall: every edge of its section is a symmetry plane".into()));
    }
    let mut still = vec![false; labels.len()];
    let mut closed = vec![false; labels.len()];
    hold(&mut still, walls.iter().flat_map(|(k, _)| k.iter()));
    hold(&mut closed, walls.iter().filter(|(k, _)| !conducting.contains(*k)).flat_map(|(k, _)| k.iter()));
    hold(&mut closed, planes.iter().filter(|p| p.0).flat_map(|p| p.1.iter().flatten()));
    if films.is_empty() && closed.iter().all(|c| !c) {
        // Only its gradient counts, and nothing holds it: one node does.
        hold(&mut closed, [&0]);
    }

    // Both unknowns of a node together, the nodes in a fill-reducing order.
    let mut xyz = vec![[0.0; 3]; labels.len()];
    for cell in &cells {
        for (n, x) in cell.nodes.iter().zip(&cell.xyz) {
            if let Some(y) = xyz.get_mut(*n) {
                *y = *x;
            }
        }
    }
    let nodes = NodeGraph::new(labels.len(), cells.iter().map(|c| &c.nodes));
    let mut builder = DofLayout::builder();
    let mut slots: Vec<Option<usize>> = vec![None; labels.len()];
    let mut used = 0;
    for n in fill_reducing_order(&xyz, &nodes.adjacency) {
        let free = [&still, &closed].into_iter().filter(|h| h.get(n) == Some(&false)).count();
        let kinds: &[DofKind] = match free {
            0 => continue,
            1 => &[DofKind::Ux],
            _ => &[DofKind::Ux, DofKind::Uy],
        };
        builder.node(u32::try_from(used).map_err(|_| Error::Limit("the section has too many unknowns".into()))?, DofSet::of(kinds));
        if let Some(s) = slots.get_mut(n) {
            *s = Some(used);
        }
        used += 1;
    }
    if still.iter().all(|s| *s) {
        return Err(Error::Invalid("every node of the section is on a wall: refine the mesh".into()));
    }
    let layout = builder.build();
    let graph = NodeGraph::new(used, cells.iter().map(|c| c.nodes.iter().filter_map(|n| slots.get(*n).copied().flatten()).collect::<Vec<usize>>()));
    if graph.entries(&layout) > limits.max_store_entries() {
        return Err(Error::Limit("the section's matrix is too large: refine less or raise max_factor_entries".into()));
    }
    // The equation of ŵ (0) or ĥ (1) at a node.
    let equation = |n: usize, what: usize| -> Option<usize> {
        let held = |of: &[bool]| of.get(n).copied().unwrap_or(true);
        let first = layout.range(slots.get(n).copied().flatten()?).start;
        match what {
            0 => (!held(&still)).then_some(first),
            _ => (!held(&closed)).then_some(if held(&still) { first } else { first + 1 }),
        }
    };
    // A matrix over some nodes' unknowns, (node, which), without the held ones.
    let kept = |all: &[(usize, usize)], a: &fieldcraft_fem::dense::Matrix| {
        let free: Vec<(usize, usize)> = all.iter().enumerate().filter_map(|(i, (n, what))| equation(*n, *what).map(|e| (i, e))).collect();
        let data: Vec<f64> = free.iter().flat_map(|(i, _)| free.iter().map(|(j, _)| a.get(*i, *j))).collect();
        (free.into_iter().map(|f| f.1).collect::<Vec<usize>>(), data)
    };

    let beta = input.field.map(|b| b * (input.conductivity / viscosity).sqrt());
    let mut matrix = graph.zero_matrix(&layout);
    let mut scatter = Scatter::new(layout.slots());
    let mut b = vec![0.0; layout.dofs()];
    let mut source = vec![0.0; labels.len()];
    for round in parallel::blocks(cells.len(), ROUND) {
        fieldcraft_model::progress::check()?;
        let batch = cells.get(round).unwrap_or_default();
        let parts = parallel::map_grained(batch.len(), GRAIN, |i| -> Result<_> {
            let cell = batch.get(i).ok_or_else(|| Error::Internal("element index".into()))?;
            let DuctMatrices { matrix, source } = cell.duct()?.matrices(beta).map_err(|e| Error::element(cell.label, e))?;
            let all: Vec<(usize, usize)> = cell.nodes.iter().flat_map(|n| [(*n, 0), (*n, 1)]).collect();
            Ok((kept(&all, &matrix), source))
        })
        .into_iter()
        .collect::<Result<Vec<_>>>()?;
        for (cell, (_, own)) in batch.iter().zip(&parts) {
            for (n, f) in cell.nodes.iter().zip(own) {
                if let Some(x) = source.get_mut(*n) {
                    *x += f;
                }
            }
        }
        let blocks: Vec<ElementMatrix<'_>> =
            parts.iter().filter(|p| !p.0.0.is_empty()).map(|((dofs, data), _)| ElementMatrix::Dofs { dofs, data }).collect();
        scatter.add(&mut matrix, &layout, &blocks)?;
    }
    // (σ/σ_w t) ∮ ĥ² ds, with ĥ's sign.
    let mut leaks = Vec::with_capacity(films.len());
    for (side, k) in &films {
        let label = cells.get(side.cell).map_or(0, |c| c.label);
        let mut own = edge_mass(&side.xyz).map_err(|e| Error::element(label, e))?;
        own.data.iter_mut().for_each(|x| *x *= -k);
        leaks.push((side, own));
    }
    let blocks: Vec<(Vec<usize>, Vec<f64>)> =
        leaks.iter().map(|(side, m)| kept(&side.nodes.iter().map(|n| (*n, 1)).collect::<Vec<(usize, usize)>>(), m)).collect();
    scatter.add(
        &mut matrix,
        &layout,
        &blocks.iter().filter(|b| !b.0.is_empty()).map(|(dofs, data)| ElementMatrix::Dofs { dofs, data }).collect::<Vec<_>>(),
    )?;

    for (n, f) in source.iter().enumerate() {
        if let Some(x) = equation(n, 0).and_then(|e| b.get_mut(e)) {
            *x = *f;
        }
    }
    let factor = LdltFactor::new(&UpperColumns::from_symmetric(&matrix), limits.max_factor_entries).map_err(|e| match e {
        FactorError::Singular { .. } | FactorError::NotPositiveDefinite { .. } => {
            Error::Singular("the duct's matrix is singular: part of its section has no wall".into())
        }
        e => factor_error(e),
    })?;
    factor.solve_refined(&matrix, &mut b, REFINEMENT_STEPS)?;
    let read = |what: usize| -> Vec<f64> { (0..labels.len()).map(|n| equation(n, what).and_then(|e| b.get(e).copied()).unwrap_or(0.0)).collect() };
    let (velocity, stream) = (read(0), read(1));

    // For a unit G/μ: the flow and what it loses.
    let flow: f64 = velocity.iter().zip(&source).map(|(w, f)| w * f).sum();
    if !(flow.is_finite() && flow > 0.0) {
        return Err(Error::Singular("the flow is not finite: the section's elements are too distorted".into()));
    }
    let (mut viscous, mut joule, mut steepest, mut area) = (0.0, 0.0, 0.0f64, 0.0);
    for cell in &cells {
        let of = |v: &[f64]| cell.nodes.iter().map(|n| v.get(*n).copied().unwrap_or(0.0)).collect::<Vec<f64>>();
        for DuctPoint { velocity: w, stream: h, area: da } in
            cell.duct()?.gradients(&of(&velocity), &of(&stream)).map_err(|e| Error::element(cell.label, e))?
        {
            let square = h[0] * h[0] + h[1] * h[1];
            viscous += da * (w[0] * w[0] + w[1] * w[1]);
            joule += da * square;
            steepest = steepest.max(square.sqrt());
            area += da;
        }
    }
    let through: f64 = leaks
        .iter()
        .map(|(side, m)| {
            let h: Vec<f64> = side.nodes.iter().map(|n| stream.get(*n).copied().unwrap_or(0.0)).collect();
            -m.mul_vec(&h).iter().zip(&h).map(|(a, b)| a * b).sum::<f64>()
        })
        .fold(0.0, |sum, x| sum + x);
    let pressure_gradient = match input.drive {
        Drive::PressureGradient(g) => g,
        Drive::FlowRate(q) => q * viscosity / flow,
    };
    let scale = pressure_gradient / viscosity;
    let flow_rate = scale * flow;
    let largest_current = (scale * (viscosity * input.conductivity).sqrt() * steepest).abs();
    if ![scale, flow_rate, largest_current].iter().all(|x| x.is_finite()) {
        return Err(Error::Invalid("the pressure gradient and the viscosity give a flow past any number a matrix holds".into()));
    }

    // The numbers that say what kind of flow it is.
    let size = libm::hypot(input.field[0], input.field[1]);
    let reach = libm::hypot(beta[0], beta[1]);
    let extent = if size > 0.0 {
        let along = xyz.iter().map(|x| (x[0] * input.field[0] + x[1] * input.field[1]) / size);
        let [low, high] = along.fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], x| [a.min(x), b.max(x)]);
        // A symmetry plane across the field halves the duct.
        if planes.iter().any(|p| p.0) { high - low } else { 0.5 * (high - low) }
    } else {
        0.0
    };
    let hartmann = reach * extent;
    let wetted: f64 = walls.iter().map(|(_, s)| s.length()).sum();
    let mean = (flow_rate / area).abs();
    let reynolds = material.density.map(|density| density * mean * 4.0 * area / wetted / viscosity);
    let mut warnings = Vec::new();
    if let Some(re) = reynolds.filter(|re| *re > LAMINAR_PIPE) {
        let layer = material.density.filter(|_| reach > 0.0).map(|density| density * mean / (viscosity * reach));
        if layer.is_none_or(|r| r > LAMINAR_LAYER) {
            warnings.push(format!(
                "the flow is likely turbulent, which this solve leaves out: its Reynolds number is about {re:.0} and the field is too weak to calm it (about {})",
                layer.map_or("no field".into(), |r| format!("{r:.0} on the Hartmann layer's thickness, laminar below {LAMINAR_LAYER:.0}"))
            ));
        }
    }
    // Elements across the Hartmann layer: their depth from the wall, against its thickness.
    let thick = walls
        .iter()
        .filter_map(|(_, s)| {
            let cell = cells.get(s.cell)?;
            let area: f64 = cell.duct().ok()?.matrices([0.0; 2]).ok()?.source.iter().sum();
            let depth = if cell.kind.corner_count() == 3 { 2.0 * area } else { area } / s.length();
            Some(depth * reach * s.crossed(input.field))
        })
        .fold(0.0, f64::max);
    if thick > 1.0 {
        warnings.push(format!(
            "the elements at the walls are up to {thick:.1} times as deep as the Hartmann layer: refine there, or the flow rate and the losses are off"
        ));
    }
    Ok(DuctResult {
        nodes: labels,
        velocity: velocity.iter().map(|w| scale * w).collect(),
        pressure_gradient,
        flow_rate,
        area,
        largest_current,
        losses: [viscous / flow, joule / flow, through / flow],
        hartmann,
        reynolds,
        stats: Stats { dofs: 2 * xyz.len(), equations: layout.dofs(), factor_entries: factor.entries(), lanczos_vectors: 0 },
        warnings,
    })
}
