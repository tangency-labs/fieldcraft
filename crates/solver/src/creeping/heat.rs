//! The heat of a creeping flow: carried along, conducted and made by its shear
//! ([`fieldcraft_fem::creeping::Flow::heat`]), with temperatures given at its boundary, and conducted
//! on through the solids round it.
//!
//! **Solids.** A solid's elements share the nodes of the fluid's where the two touch, so both have one
//! temperature there, and what leaves the one enters the other: its equations are the fluid's at no
//! velocity, without the heat made.
//!
//! **The unsymmetric matrix.** What a flow carries goes one way, so the temperatures' matrix A is not
//! symmetric. A x = b is solved as
//!
//! ```text
//! | 0   A | |y|   |b|
//! | Aᵀ  0 | |x| = |0|
//! ```
//!
//! which is symmetric, and has y = 0. The two unknowns of a corner stand together, so each pair is a
//! 2 × 2 pivot of the LDLᵀ factor ([`crate::ldlt`]) with its two zeros on the diagonal: Gaussian
//! elimination of A down its diagonal, which holds because conduction and the upwinding give A a
//! positive definite symmetric part (G. H. Golub, C. F. Van Loan, *Matrix Computations*, 4th ed.,
//! Johns Hopkins 2013, §4.1). There is one temperature to a corner, where the flow has some three
//! velocities to every node, so the factor is small beside the flow's.

use super::*;
use fieldcraft_fem::creeping::Heat;
use fieldcraft_model::nodal::{edge_points, integrate_face};
use fieldcraft_model::{Directional, Material, TableRange, TemperatureDependent};

/// The heat left over at a corner, as a share of the largest carried, conducted or made at one (at
/// absolute temperatures), at which the temperatures are found.
pub const HEAT_TOLERANCE: f64 = 1e-10;

/// The share of the flow below which none is said to pass.
const NO_FLOW: f64 = 1e-6; // unit-factors: a ratio of flows

/// A part of the boundary with a temperature.
#[derive(Debug, Clone, PartialEq)]
pub struct GivenTemperature {
    /// A set of faces (edges of an axisymmetric section): walls, openings or inlets, or the outside of
    /// a solid.
    pub set: String,
    /// K: the temperature there, or, with a `film`, that of what lies behind it.
    pub temperature: f64,
    /// The heat that passes per area and kelvin, W/(m²·K); held at the temperature without one.
    pub film: Option<f64>,
}

/// A solid at rest that conducts the flow's heat: a nozzle, a die, a heater block.
#[derive(Debug, Clone, PartialEq)]
pub struct ConductingSolid {
    /// A set of elements, which share the fluid's nodes where they touch it.
    pub set: String,
    /// The material whose conductivity it has.
    pub material: String,
}

/// The temperatures of a solid.
#[derive(Debug, Clone, PartialEq)]
pub struct SolidTemperature {
    pub elements: Vec<u32>,
    /// Its nodes, in ascending order.
    pub nodes: Vec<u32>,
    /// K, at each.
    pub temperature: Vec<f64>,
}

/// The heat of a creeping flow.
#[derive(Debug, Clone, PartialEq)]
pub struct CreepingHeat {
    /// The temperature at each node of the fluid, K: a mid-side node's is halfway between its edge's
    /// corners.
    pub temperature: Vec<f64>,
    /// In the input's order.
    pub solids: Vec<SolidTemperature>,
    /// The mean temperature of what flows through each opening, by volume; `None` where nothing does.
    pub openings: Vec<Option<f64>>,
    /// The heat that comes into the fluid and its solids by conduction through each part with a
    /// temperature, W, in the input's order.
    pub taken: Vec<f64>,
    /// The materials' temperature tables the flow and its solids leave.
    pub table_ranges: Vec<TableRange>,
    /// The set of the side without a temperature that the most fluid comes in by, if any does.
    pub open_inflow: Option<String>,
}

/// The quadrature points of a side: the values of its nodes' functions, and n dS out of the fluid.
pub(super) fn side_points(side: &Side, solid: bool) -> Result<Vec<(Vec<f64>, [f64; 3])>> {
    let mut out = Vec::new();
    if solid {
        integrate_face(&side.xyz, |n, normal| out.push((n.to_vec(), normal)))?;
        return Ok(out);
    }
    for p in edge_points(side.xyz.len())? {
        let (mut x, mut t) = ([0.0; 3], [0.0; 3]);
        for ((at, n), d) in side.xyz.iter().zip(&p.n).zip(&p.dxi) {
            for ((x, t), v) in x.iter_mut().zip(&mut t).zip(at) {
                *x += n * v;
                *t += d * v * p.weight;
            }
        }
        // To the right of the edge, as the pressures' weights are.
        let round = Extent::Revolved.at(x);
        out.push((p.n, [t[1] * round, -t[0] * round, 0.0]));
    }
    Ok(out)
}

/// The corners' linear functions on a side from its nodes' quadratic ones: each its corner's and half
/// those of the mid-side nodes next to it, which follow the corners in the edges' order.
pub(super) fn corner_values(n: &[f64]) -> Vec<f64> {
    // An edge has two corners and a face half its nodes.
    let corners = if n.len() == 3 { 2 } else { n.len() / 2 };
    let (own, middle) = n.split_at(corners.min(n.len()));
    let mut out = own.to_vec();
    for (k, m) in middle.iter().enumerate() {
        for corner in [k, (k + 1) % corners.max(1)] {
            if let Some(x) = out.get_mut(corner) {
                *x += 0.5 * m;
            }
        }
    }
    out
}

/// What flows out through a side, that times its temperature, what would if all the speed there were
/// across it, and what comes in where the fluid does, whatever goes out beside it.
fn outflow(side: &Side, solid: bool, state: &State) -> Result<[f64; 4]> {
    let mut out = [0.0; 4];
    for (n, normal) in side_points(side, solid)? {
        let mut u = [0.0; 3];
        for (n, v) in n.iter().zip(side.nodes.iter().filter_map(|node| state.velocity.get(*node))) {
            u.iter_mut().zip(v).for_each(|(x, y)| *x += n * y);
        }
        let flux = dot(&u, &normal);
        let at: f64 = corner_values(&n).iter().zip(&side.nodes).map(|(l, node)| l * state.temperature.get(*node).copied().unwrap_or(0.0)).sum();
        out[0] += flux;
        out[1] += flux * at;
        out[2] += (dot(&u, &u) * dot(&normal, &normal)).sqrt();
        out[3] += (-flux).max(0.0);
    }
    Ok(out)
}

/// A side that heat passes through a film.
struct Film {
    row: usize,
    sink: f64,
    /// Its corners.
    nodes: Vec<usize>,
    /// h ∫ L_a L_b dS.
    matrix: Matrix,
}

impl Film {
    fn new(row: usize, side: &Side, solid: bool, sink: f64, film: f64) -> Result<Film> {
        let points = side_points(side, solid)?;
        let corners = points.first().map_or(0, |p| corner_values(&p.0).len());
        let mut matrix = Matrix::zeros(corners);
        for (n, normal) in points {
            let share = film * dot(&normal, &normal).sqrt();
            let l = corner_values(&n);
            for (a, la) in l.iter().enumerate() {
                for (b, lb) in l.iter().enumerate() {
                    matrix.add(a, b, share * la * lb);
                }
            }
        }
        Ok(Film { row, sink, nodes: side.nodes.iter().take(corners).copied().collect(), matrix })
    }
}

/// The heat's linear problem at a velocity and a temperature.
pub(super) struct Assembled {
    matrix: Csr,
    /// What each node's equation leaves over; at a node with a given temperature, the heat that holds
    /// it there.
    rest: Vec<f64>,
    /// The largest left over at a free corner, over the largest of its parts.
    pub(super) left: f64,
    /// The heat that comes in through the films of each row.
    films: Vec<f64>,
}

/// What a material carries and conducts heat with.
pub(super) struct Medium<'a> {
    name: &'a str,
    /// ρ, c and k; no ρ and no c for a solid, which carries nothing.
    constants: [f64; 3],
    /// The tables c and k follow.
    tables: Option<&'a TemperatureDependent>,
    moves: bool,
}

impl<'a> Medium<'a> {
    pub(super) fn fluid(name: &'a str, material: &'a Material) -> Result<Medium<'a>> {
        if material.phase_change.is_some() {
            return Err(Error::NotSupported(format!("the latent heat of `{name}` in a creeping flow")));
        }
        let missing = |what: &str| Error::Invalid(format!("the heat of the flow needs {what} of material `{name}`"));
        let specific_heat = material.thermal.as_ref().and_then(|t| t.specific_heat).ok_or_else(|| missing("the specific heat"))?;
        let density = material.density.ok_or_else(|| missing("the density"))?;
        let still = Medium::solid(name, material)?;
        let [_, _, conductivity] = still.constants;
        Ok(Medium { constants: [density, specific_heat, conductivity], moves: true, ..still })
    }

    /// A solid at rest, whose steady temperatures ask for its conductivity alone.
    pub(super) fn solid(name: &'a str, material: &'a Material) -> Result<Medium<'a>> {
        match material.thermal.as_ref().and_then(|t| t.conductivity) {
            Some(Directional::Isotropic(k)) => {
                Ok(Medium { name, constants: [0.0, 0.0, k], tables: material.temperature_dependent.as_ref(), moves: false })
            }
            _ => Err(Error::Invalid(format!("the heat of the flow needs an isotropic conductivity of material `{name}`"))),
        }
    }

    /// ρc, k and dk/dT at a temperature.
    fn at(&self, t: f64) -> [f64; 3] {
        let [density, c, k] = self.constants;
        let c = self.tables.and_then(|d| d.specific_heat.as_ref()).map_or(c, |table| table.value(t));
        let (k, rise) = self.tables.and_then(|d| d.conductivity.as_ref()).map_or((k, 0.0), |table| (table.value(t), table.slope(t)));
        [density * c, k, rise]
    }

    /// The tables that `temperatures` leave.
    fn range(&self, temperatures: impl Iterator<Item = f64>) -> Option<TableRange> {
        let tables = self.tables?;
        let used = if self.moves {
            // The density is the constant one: the flow keeps its volume.
            TemperatureDependent { density: None, ..tables.clone() }
        } else {
            TemperatureDependent { conductivity: tables.conductivity.clone(), ..TemperatureDependent::default() }
        };
        let [low, high] = temperatures.fold([f64::INFINITY, 0.0], |[low, high]: [f64; 2], t| [low.min(t), high.max(t)]);
        used.range(self.name, low, high)
    }
}

/// A solid's elements and what they conduct with.
pub(super) struct SolidPart<'a> {
    pub(super) medium: Medium<'a>,
    pub(super) cells: Vec<Cell>,
}

/// The equations of the temperatures.
pub(super) struct Warmth<'a> {
    rows: &'a [GivenTemperature],
    fluid: Medium<'a>,
    pub(super) solids: Vec<SolidPart<'a>>,
    /// The row whose temperature a node has.
    held: BTreeMap<usize, usize>,
    films: Vec<Film>,
    /// The slot of each free corner.
    slots: BTreeMap<usize, usize>,
    layout: DofLayout,
    graph: NodeGraph,
    symbolic: Option<Symbolic>,
}

pub(super) fn check(rows: &[GivenTemperature]) -> Result<()> {
    if rows.len() > MAX_BOUNDARIES {
        return Err(Error::Limit(format!("a flow has at most {MAX_BOUNDARIES} temperatures at its boundary")));
    }
    for r in rows {
        if !(r.temperature.is_finite() && r.temperature > 0.0) {
            return Err(Error::Invalid(format!("the temperature of `{}` must be above absolute zero, got {} K", r.set, r.temperature)));
        }
        if let Some(h) = r.film.filter(|h| !(h.is_finite() && *h > 0.0)) {
            return Err(Error::Invalid(format!("the film coefficient of `{}` must be positive, got {h}", r.set)));
        }
    }
    Ok(())
}

/// The first node of the part of the mesh that `node` is in, by `parts`, which names another node of it
/// for each. The way there is halved for the next to ask (R. E. Tarjan, J. van Leeuwen, *Worst-case
/// analysis of set union algorithms*, J. ACM 31:245–281, 1984).
fn part_of(parts: &mut [usize], mut node: usize) -> usize {
    while let Some(up) = parts.get(node).copied().filter(|up| *up != node) {
        let next = parts.get(up).copied().unwrap_or(up);
        if let Some(p) = parts.get_mut(node) {
            *p = next;
        }
        node = next;
    }
    node
}

impl<'a> Warmth<'a> {
    /// `sides` are those of each row, `cells` the fluid's elements and `xyz` where every node is, the
    /// solids' too.
    pub(super) fn new(
        fluid: Medium<'a>,
        solids: Vec<SolidPart<'a>>,
        rows: &'a [GivenTemperature],
        sides: &[Vec<&Side>],
        cells: &[Cell],
        xyz: &[[f64; 3]],
        solid: bool,
    ) -> Result<Warmth<'a>> {
        let mut held = BTreeMap::new();
        let mut films = Vec::new();
        for (i, (row, sides)) in rows.iter().zip(sides).enumerate() {
            for side in sides {
                match row.film {
                    Some(h) => films.push(Film::new(i, side, solid, row.temperature, h)?),
                    // The first row listed holds a node that two share.
                    None => side.nodes.iter().for_each(|n| {
                        held.entry(*n).or_insert(i);
                    }),
                }
            }
        }

        let corners = |c: &Cell| c.nodes.iter().take(c.kind.corner_count()).copied().filter(|n| !held.contains_key(n)).collect::<Vec<usize>>();
        let all = || cells.iter().chain(solids.iter().flat_map(|s| &s.cells));
        let free: Vec<usize> = all().flat_map(corners).collect::<BTreeSet<usize>>().into_iter().collect();
        // A part of the mesh where no temperature is given and no film passes heat has temperatures that
        // nothing determines.
        let mut parts: Vec<usize> = (0..xyz.len()).collect();
        for c in all() {
            let mut own = c.nodes.iter().take(c.kind.corner_count());
            if let Some(first) = own.next() {
                for n in own {
                    let (root, other) = (part_of(&mut parts, *first), part_of(&mut parts, *n));
                    if let Some(p) = parts.get_mut(other) {
                        *p = root;
                    }
                }
            }
        }
        let given: BTreeSet<usize> = held.keys().chain(films.iter().flat_map(|f| &f.nodes)).map(|n| part_of(&mut parts, *n)).collect();
        if free.iter().any(|n| !given.contains(&part_of(&mut parts, *n))) {
            return Err(Error::Invalid(
                "a part of the fluid and the solids touches nothing with a given temperature, which leaves its own open: give one on its boundary"
                    .into(),
            ));
        }
        let numbered = |of: &BTreeMap<usize, usize>| {
            let elements = all().map(|c| corners(c).iter().filter_map(|n| of.get(n).copied()).collect::<Vec<usize>>());
            NodeGraph::new(free.len(), elements)
        };
        let places: Vec<[f64; 3]> = free.iter().filter_map(|n| xyz.get(*n).copied()).collect();
        let order = fill_reducing_order(&places, &numbered(&free.iter().enumerate().map(|(i, n)| (*n, i)).collect()).adjacency);
        let slots: BTreeMap<usize, usize> = order.iter().enumerate().filter_map(|(slot, i)| free.get(*i).map(|n| (*n, slot))).collect();
        let graph = numbered(&slots);
        let mut builder = DofLayout::builder();
        for slot in 0..free.len() {
            let label = u32::try_from(slot).map_err(|_| Error::Limit("the flow has too many temperatures".into()))?;
            // y and x of the module docs: two unknowns to a slot, whatever their names.
            builder.node(label, DofSet::of(&[DofKind::Ux, DofKind::Uy]));
        }
        Ok(Warmth { rows, fluid, solids, held, films, slots, layout: builder.build(), graph, symbolic: None })
    }

    /// The entries of the matrix [`Warmth::assemble`] stores.
    pub(super) fn entries(&self) -> usize {
        self.graph.entries(&self.layout)
    }

    /// Temperatures to start from: the given ones, and the highest of them everywhere else.
    pub(super) fn start(&self, nodes: usize) -> Vec<f64> {
        let hottest = self.rows.iter().map(|r| r.temperature).fold(0.0, f64::max);
        (0..nodes).map(|n| self.held.get(&n).and_then(|i| self.rows.get(*i)).map_or(hottest, |r| r.temperature)).collect()
    }

    /// The first equation of a node's two, if it is a free corner.
    fn equation(&self, node: usize) -> Option<usize> {
        self.slots.get(&node).map(|s| self.layout.range(*s).start)
    }

    /// A matrix over corners, doubled as the module docs say, with its equations.
    fn doubled(&self, nodes: &[usize], a: &Matrix) -> (Vec<usize>, Vec<f64>) {
        let free: Vec<(usize, usize)> = nodes.iter().enumerate().filter_map(|(i, n)| self.equation(*n).map(|e| (i, e))).collect();
        let mut out = Matrix::zeros(2 * free.len());
        for (r, (i, _)) in free.iter().enumerate() {
            for (c, (j, _)) in free.iter().enumerate() {
                out.add(2 * r, 2 * c + 1, a.get(*i, *j));
                out.add(2 * c + 1, 2 * r, a.get(*i, *j));
            }
        }
        (free.iter().flat_map(|(_, e)| [*e, e + 1]).collect(), out.data)
    }

    /// The heat at `state`, whose root mean square shear rate is `typical`.
    pub(super) fn assemble(&self, problem: &Problem<'_>, state: &State, typical: f64) -> Result<Assembled> {
        let law = problem.law(typical, false);
        // Nothing shears: no heat is made, whatever the viscosity.
        let at = |rate: f64, here: f64| if typical > 0.0 { law.warming(rate, here) } else { (0.0, 0.0) };
        let mut matrix = self.graph.zero_matrix(&self.layout);
        let mut scatter = Scatter::new(self.layout.slots());
        let count = state.temperature.len();
        let (mut rest, mut size) = (vec![0.0; count], vec![0.0; count]);
        let mut gather = |nodes: &[usize], own: &[f64], sizes: &[f64]| {
            for ((n, r), s) in nodes.iter().zip(own).zip(sizes) {
                if let (Some(x), Some(y)) = (rest.get_mut(*n), size.get_mut(*n)) {
                    *x += r;
                    *y += s;
                }
            }
        };
        let mut add = |cells: &[Cell], parts: Vec<(Heat, (Vec<usize>, Vec<f64>))>| -> Result<()> {
            for (cell, (Heat { rest, size, .. }, _)) in cells.iter().zip(&parts) {
                gather(cell.corners(), rest, size);
            }
            let blocks: Vec<ElementMatrix<'_>> = parts.iter().map(|(_, (dofs, data))| ElementMatrix::Dofs { dofs, data }).collect();
            scatter.add(&mut matrix, &self.layout, &blocks)
        };
        let doubled = |cell: &Cell, heat: Heat| {
            let doubled = self.doubled(cell.corners(), &heat.matrix);
            (heat, doubled)
        };
        each(
            &problem.cells,
            |cell, flow| {
                let u = problem.local(cell, state).0;
                doubled(cell, flow.heat(&u, &problem.temperatures(cell, state), |t| self.fluid.at(t), at))
            },
            &mut add,
        )?;
        for part in &self.solids {
            // No velocities: nothing is carried and nothing sheared.
            each(
                &part.cells,
                |cell, flow| doubled(cell, flow.heat(&[], &problem.temperatures(cell, state), |t| part.medium.at(t), |_, _| (0.0, 0.0))),
                &mut add,
            )?;
        }
        let mut films = vec![0.0; self.rows.len()];
        let mut doubled = Vec::with_capacity(self.films.len());
        for film in &self.films {
            let at: Vec<f64> = film.nodes.iter().map(|n| state.temperature.get(*n).copied().unwrap_or(0.0)).collect();
            let own = film.matrix.mul_vec(&at.iter().map(|t| t - film.sink).collect::<Vec<f64>>());
            gather(&film.nodes, &own, &film.matrix.mul_vec(&at.iter().map(|t| t + film.sink).collect::<Vec<f64>>()));
            if let Some(x) = films.get_mut(film.row) {
                *x -= own.iter().sum::<f64>();
            }
            doubled.push(self.doubled(&film.nodes, &film.matrix));
        }
        let blocks: Vec<ElementMatrix<'_>> = doubled.iter().map(|(dofs, data)| ElementMatrix::Dofs { dofs, data }).collect();
        scatter.add(&mut matrix, &self.layout, &blocks)?;
        // A NaN anywhere stays one.
        let largest = |v: &mut dyn Iterator<Item = f64>| v.fold(0.0f64, |m, x| if x.abs() > m || x.is_nan() { x.abs() } else { m });
        let left = ratio(largest(&mut self.slots.keys().map(|n| rest.get(*n).copied().unwrap_or(0.0))), largest(&mut size.into_iter()));
        Ok(Assembled { matrix, rest, left, films })
    }

    /// The temperatures that `heat`, assembled at `from`, asks for: `from` itself where every corner has
    /// a given one.
    pub(super) fn step(&mut self, heat: &Assembled, from: &[f64], max_factor_entries: usize) -> Result<Vec<f64>> {
        if self.slots.is_empty() {
            return Ok(from.to_vec());
        }
        let upper = UpperColumns::from_symmetric(&heat.matrix);
        let located = |e: FactorError| match e {
            FactorError::Singular { .. } | FactorError::NotPositiveDefinite { .. } => {
                Error::Singular("the heat's matrix is singular: part of the fluid, or a solid, has no temperature given to it or carried in".into())
            }
            e => factor_error(e),
        };
        let symbolic = match self.symbolic.take() {
            Some(s) => s,
            None => Symbolic::new(&upper, max_factor_entries).map_err(located)?,
        };
        let factor = LdltFactor::from_symbolic(&symbolic, &upper).map_err(located)?;
        self.symbolic = Some(symbolic);
        let mut b = vec![0.0; self.layout.dofs()];
        for n in self.slots.keys() {
            if let Some(x) = self.equation(*n).and_then(|e| b.get_mut(e)) {
                *x = -heat.rest.get(*n).copied().unwrap_or(0.0);
            }
        }
        factor.solve_refined(&heat.matrix, &mut b, REFINEMENT_STEPS)?;
        let mut out = from.to_vec();
        for n in self.slots.keys() {
            if let (Some(t), Some(step)) = (out.get_mut(*n), self.equation(*n).and_then(|e| b.get(e + 1))) {
                *t += step;
                if !(t.is_finite() && *t > 0.0) {
                    return Err(Error::NotConverged(
                        "the flow's temperatures leave what is physical: refine the mesh where they change fast, or give a temperature where the fluid comes in"
                            .into(),
                    ));
                }
            }
        }
        Ok(out)
    }

    /// What the reply gives of the heat, `heat` assembled at `state`. `openings` are the sides of each
    /// opening, `crossed` every side the fluid may cross, with its set's name, and `labels` the nodes',
    /// the fluid's first.
    pub(super) fn result(
        &self,
        labels: &[u32],
        heat: &Assembled,
        state: &State,
        openings: &[Vec<&Side>],
        crossed: &[(&str, &Side)],
        solid: bool,
    ) -> Result<CreepingHeat> {
        // Nothing says how hot the fluid is that comes in where no temperature is held: insulated there,
        // it is as hot as what it meets.
        let (mut most, mut unknown) = (0.0, (0.0f64, ""));
        for (set, side) in crossed {
            let [_, _, size, inward] = outflow(side, solid, state)?;
            most += size;
            let given = side.nodes.iter().all(|n| self.held.contains_key(n));
            if !given && inward > unknown.0 {
                unknown = (inward, *set);
            }
        }
        let open_inflow = (unknown.0 > NO_FLOW * most).then(|| unknown.1.to_string());
        let mixed = openings
            .iter()
            .map(|sides| {
                let mut sum = [0.0; 4];
                for side in sides {
                    sum.iter_mut().zip(outflow(side, solid, state)?).for_each(|(x, y)| *x += y);
                }
                Ok((sum[0].abs() > NO_FLOW * sum[2]).then(|| sum[1] / sum[0]))
            })
            .collect::<Result<Vec<Option<f64>>>>()?;
        let mut taken = heat.films.clone();
        for (n, i) in &self.held {
            if let (Some(x), Some(r)) = (taken.get_mut(*i), heat.rest.get(*n)) {
                *x += r;
            }
        }
        let temperature = state.temperature.get(..state.velocity.len()).unwrap_or_default().to_vec();
        let mut table_ranges: Vec<TableRange> = self.fluid.range(temperature.iter().copied()).into_iter().collect();
        let mut solids = Vec::with_capacity(self.solids.len());
        for part in &self.solids {
            let nodes: BTreeSet<usize> = part.cells.iter().flat_map(|c| &c.nodes).copied().collect();
            let mut at: Vec<(u32, f64)> = nodes.iter().filter_map(|n| labels.get(*n).copied().zip(state.temperature.get(*n).copied())).collect();
            at.sort_unstable_by_key(|x| x.0);
            table_ranges.extend(part.medium.range(at.iter().map(|x| x.1)));
            let (nodes, temperature) = at.into_iter().unzip();
            solids.push(SolidTemperature { elements: part.cells.iter().map(|c| c.label).collect(), nodes, temperature });
        }
        Ok(CreepingHeat { temperature, solids, openings: mixed, taken, table_ranges, open_inflow })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The corners' functions add up to one and are linear: 1/2 at a mid-side node of theirs.
    #[test]
    fn a_sides_corners_have_linear_functions() {
        assert_eq!(corner_values(&[0.0, 0.0, 1.0]), [0.5, 0.5]);
        assert_eq!(corner_values(&[0.0, 0.0, 0.0, 0.0, 1.0, 0.0]), [0.0, 0.5, 0.5]);
        assert_eq!(corner_values(&[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0]), [0.5, 0.0, 0.0, 0.5]);
        assert_eq!(corner_values(&[0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]), [0.0, 1.0, 0.0, 0.0]);
    }

    /// The end of a ring from r = 1 to 2: its area 3π, upwards.
    #[test]
    fn a_rings_end_has_its_area() {
        // The section lies below the edge, which runs from the outside in.
        let side = Side { nodes: vec![0, 1, 2], weights: Vec::new(), xyz: vec![[2.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.5, 0.0, 0.0]] };
        let sum = side_points(&side, false).unwrap().iter().fold([0.0; 2], |s, (_, n)| [s[0] + n[0], s[1] + n[1]]);
        assert!(sum[0].abs() < 1e-12 && (sum[1] / (3.0 * std::f64::consts::PI) - 1.0).abs() < 1e-12, "{sum:?}");
    }

    /// More goes out at the outside of a ring's end than comes in at its inside.
    #[test]
    fn what_comes_in_beside_what_goes_out_is_seen() {
        let side = Side { nodes: vec![0, 1, 2], weights: Vec::new(), xyz: vec![[2.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.5, 0.0, 0.0]] };
        let state = State {
            velocity: vec![[0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [0.0; 3]],
            pressure: vec![0.0; 3],
            temperature: vec![400.0; 3],
            openings: Vec::new(),
            pull: Vec::new(),
        };
        let [out, carried, size, inward] = outflow(&side, false, &state).unwrap();
        // 2π ∫ 2(r − 3/2) r dr from 1 to 2.
        assert!((out / (std::f64::consts::PI / 3.0) - 1.0).abs() < 1e-12 && (carried / (400.0 * out) - 1.0).abs() < 1e-12, "{out} {carried}");
        assert!(inward > 1.0 && (size - (out + 2.0 * inward)).abs() < 1e-12 * size, "{inward} {size}");
    }

    /// Joined back to front, the parts make one chain, which the first to walk it halves.
    #[test]
    fn the_way_to_a_part_is_halved() {
        let mut parts: Vec<usize> = (0..9).map(|n: usize| n.saturating_sub(1)).collect();
        assert_eq!(part_of(&mut parts, 8), 0);
        assert_eq!(parts, [0, 0, 0, 2, 2, 4, 4, 6, 6]);
        assert_eq!(part_of(&mut parts, 20), 20);
    }

    #[test]
    fn given_temperatures_are_checked() {
        let row = |temperature, film| GivenTemperature { set: "in".into(), temperature, film };
        assert!(check(&[row(400.0, None), row(300.0, Some(50.0))]).is_ok());
        for bad in [row(0.0, None), row(f64::NAN, None), row(400.0, Some(0.0)), row(400.0, Some(f64::INFINITY))] {
            assert!(check(&[bad]).is_err());
        }
        assert!(matches!(check(&vec![row(400.0, None); MAX_BOUNDARIES + 1]), Err(Error::Limit(_))));
    }
}
