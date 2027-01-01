//! Cyclic symmetry in linear static steps: one sector of a rotationally periodic part, solved as
//! the whole part.
//!
//! A part of `N` equal sectors under a load that repeats in every sector deforms alike in every
//! sector: the motion of sector j + 1 is that of sector j turned by 2π/N about the axis. This is
//! the harmonic index k = 0 of D. L. Thomas, *Dynamics of rotationally periodic structures*, Int.
//! J. Numer. Meth. Engng 14:81–102, 1979. The high cut is the next sector's low cut, so with R the
//! rotation through 2π/N
//!
//!   u_high = R u_low,  θ_high = R θ_low
//!
//! at each pair of nodes: real constraint rows, eliminated like every other
//! ([`crate::constraints`]). R is the change between the cuts' cylindrical frames written in
//! global components, so the mesh needs no orientation of its own.
//!
//! **The axis.** A node on the axis is its own partner, (I − R) u = 0. R turns every vector across
//! the axis, so only the motion along the axis is free there (Thomas 1979: the k = 0 motion of an
//! axis node), held as t₁ · u = t₂ · u = 0 with t₁, t₂ normal to the axis; its rotation alike. The
//! reactions of all sectors there add up to one along the axis, so what a step holds at the node
//! must be able to push along the axis or not at all: the axis lies in the span of the held
//! directions, or across all of them. Anything else is refused ([`Sector::repeats_on_axis`]).
//!
//! **What repeats.** Pressure, a rotation about the part's own axis and any vector along the axis
//! are the same seen from every sector. A field given in space (gravity) that leans off the axis
//! is not, and is refused by name. A vector given on a set (a force, a traction, a held
//! direction) turns with the sector, as the force on each blade does; on a set that holds both
//! nodes of a pair it would point two ways at one place, so it is refused there. Orthotropic
//! constants act along the global axes, which do not turn with the sectors: refused.
//!
//! **Supports.** A frictionless or cylindrical support, or an inclined symmetry plane, holds the
//! two nodes of a pair by two rows that say the same up to the round-off of the nodes' positions.
//! Together with the tie, eliminating the second would divide by that round-off, so it is left
//! out ([`Sector::supports`]).
//!
//! **Results.** The nodes of a pair are one node of the part. Their stresses are averaged over the
//! elements of both cuts, and the forces of both are gathered at the low node, so the reactions
//! are those of the whole node and the sector's sum is the part's divided by N.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::DofKind;
use fieldcraft_fem::frame::{Vec3, add, cross, dot, norm, scale, sub};
use fieldcraft_fem::plane::Theory;
use fieldcraft_fem::rotation::{IDENTITY, Mat3, apply, mul, rotate, transpose};
use fieldcraft_model::cyclic::{SECTOR_STEPS, axis_unit, rotate_about};
use fieldcraft_model::{Directional, Elastic, Load, Model, Resolved, Step, Symmetry};

use crate::constraints::{NEARLY_REPEATED, Reduction, Row, Source, largest_term};
use crate::sparse::Csr;
use crate::system::Mesh;
use crate::{Error, Result};

/// Two directions or projections closer than this are the same: a few units of round-off of
/// unit vectors, and far below the coefficient the elimination takes for a constraint (1e-10).
const SAME: f64 = 1e-12; // unit-factors: relative to unit vectors

/// The largest angle (rad) between the held directions of a pair's nodes that are taken for one,
/// whatever the pairing tolerance allows near the axis: where the elimination calls a row a near
/// repeat ([`NEARLY_REPEATED`]). For unit directions a and b at an angle φ, eliminating a from b
/// leaves b − (a · b) a, of length sin φ, from terms of length 1 and cos φ that cancelled; that is
/// less than the fraction ε of them for sin φ < ε (1 + cos φ), so for φ < 2 ε at small angles. A
/// row beyond it is a constraint of its own.
const LARGEST_TURN: f64 = 2.0 * NEARLY_REPEATED;

/// Two values at a pair's nodes (temperatures, stresses) that differ by less than this fraction
/// of the field are the same, as nodes nearer than this fraction of the cuts are.
const SAME_VALUE: f64 = fieldcraft_model::cyclic::DEFAULT_RELATIVE_TOLERANCE;

/// The part of `v` across a unit axis.
fn across(axis: Vec3, v: Vec3) -> Vec3 {
    sub(v, scale(axis, dot(v, axis)))
}

fn label(mesh: &Mesh, slot: usize) -> u32 {
    mesh.labels.get(slot).copied().unwrap_or(0)
}

fn largest<'a>(m: impl IntoIterator<Item = &'a f64>) -> f64 {
    m.into_iter().fold(0.0, |a, v| a.max(v.abs()))
}

/// What is left of a held direction (d · u = value) once the orthonormal directions of `basis`,
/// each held at its value, are taken out of it.
fn off_span(basis: &[(Vec3, f64)], d: Vec3, value: f64) -> (Vec3, f64) {
    basis.iter().fold((d, value), |(d, value), (b, held)| {
        let along = dot(d, *b);
        (sub(d, scale(*b, along)), value - along * held)
    })
}

/// The directions that rows at one node hold (unit direction, value, name), as an orthonormal
/// basis with the value along each; a near repeat of those before it adds none.
fn span(rows: &[(Vec3, f64, &str)]) -> Vec<(Vec3, f64)> {
    let mut basis = Vec::with_capacity(3);
    for (d, value, _) in rows {
        let (rest, value) = off_span(&basis, *d, *value);
        let length = norm(rest);
        if length > LARGEST_TURN {
            basis.push((scale(rest, 1.0 / length), value / length));
        }
    }
    basis
}

/// The degrees of freedom of a node's translations or rotations.
fn triple(mesh: &Mesh, slot: usize, rotation: bool) -> [Option<usize>; 3] {
    [0, 1, 2].map(|k| if rotation { DofKind::rotation(k) } else { DofKind::translation(k) }.and_then(|k| mesh.layout.dof(slot, k)))
}

/// The terms of a direction at a node's degrees of freedom (in 2D the missing ones have
/// coefficient zero: the axis is along Z).
fn terms(dofs: [Option<usize>; 3], direction: Vec3) -> impl Iterator<Item = (usize, f64)> {
    dofs.into_iter().zip(direction).filter(|(_, c)| *c != 0.0).filter_map(|(d, c)| d.map(|d| (d, c)))
}

fn read(v: &[f64], dofs: [Option<usize>; 3]) -> Vec3 {
    dofs.map(|d| d.and_then(|d| v.get(d)).copied().unwrap_or(0.0))
}

fn write(v: &mut [f64], dofs: [Option<usize>; 3], value: Vec3) {
    for (d, value) in dofs.into_iter().zip(value) {
        if let Some(slot) = d.and_then(|d| v.get_mut(d)) {
            *slot = value;
        }
    }
}

/// The sector a model is, on a solver mesh.
pub(crate) struct Sector<'m> {
    name: &'m str,
    origin: Vec3,
    axis: Vec3,
    sectors: u32,
    tolerance: f64,
    /// R: the rotation from the low cut to the high cut.
    turn: Mat3,
    /// (low, high) node slots; a node on the axis is in `on_axis` instead.
    pairs: Vec<(usize, usize)>,
    on_axis: Vec<usize>,
}

impl<'m> Sector<'m> {
    /// The model's sector (`None` when it is a whole part), its cuts paired, with everything
    /// that does not repeat in every sector refused by name.
    pub fn new(model: &'m Model, resolved: &Resolved, mesh: &Mesh, step: &Step) -> Result<Option<Sector<'m>>> {
        // The model check refuses a second one.
        let Some((name, c)) = model.cyclic_symmetries().iter().next() else { return Ok(None) };
        let own = |e: &dyn std::fmt::Display| Error::Invalid(format!("cyclic symmetry `{name}`: {e}"));
        if !Model::solves_a_sector(step) {
            return Err(Error::NotSupported(format!("cyclic symmetry `{name}` in step `{}`: {SECTOR_STEPS}", step.name)));
        }
        let mut axis = axis_unit(c.axis_direction)?;
        match mesh.theory {
            None => {}
            Some(Theory::PlaneStress { .. } | Theory::PlaneStrain { .. }) => {
                if norm(across(axis, [0.0, 0.0, 1.0])) > SAME {
                    return Err(own(&"in a 2D model the axis is along Z"));
                }
                // Exactly: a round-off of Z in the directions across the axis would hold the
                // rotation about it at a node on the axis.
                axis = [0.0, 0.0, 1.0f64.copysign(axis[2])];
            }
            Some(Theory::GeneralizedPlaneStrain { .. } | Theory::Axisymmetric) => {
                return Err(Error::NotSupported(format!(
                    "cyclic symmetry `{name}` with axisymmetric or generalized plane strain sections (plane stress, plane strain and 3D models take it)"
                )));
            }
        }
        refuse_interactions(model, name)?;
        let found = model.sector_pairs(c).map_err(|e| own(&e))?;
        let slot = |label: u32| mesh.layout.slot(label).ok_or_else(|| own(&format!("node {label} of a cut belongs to no element")));
        let (mut pairs, mut on_axis) = (Vec::with_capacity(found.pairs.len()), Vec::new());
        for (low, high) in &found.pairs {
            if low != high {
                pairs.push((slot(*low)?, slot(*high)?));
                continue;
            }
            // With many sectors the cuts are closer than the tolerance some way off the axis.
            let n = slot(*low)?;
            if mesh.xyz.get(n).is_some_and(|x| norm(across(axis, sub(*x, c.axis_origin))) > found.tolerance) {
                return Err(own(&format!("node {low} is on both cuts, off the axis")));
            }
            on_axis.push(n);
        }
        let lows: BTreeSet<usize> = pairs.iter().map(|p| p.0).collect();
        if let Some((_, both)) = pairs.iter().find(|(_, high)| lows.contains(high)) {
            return Err(own(&format!("node {} is on both cuts, off the axis", label(mesh, *both))));
        }
        // The axis through a sector's inside: its nodes there need the condition of the axis.
        let cut: BTreeSet<usize> = pairs.iter().flat_map(|p| [p.0, p.1]).chain(on_axis.iter().copied()).collect();
        let inside = mesh.xyz.iter().enumerate().find(|(n, x)| norm(across(axis, sub(**x, c.axis_origin))) <= found.tolerance && !cut.contains(n));
        if let Some((n, _)) = inside {
            return Err(own(&format!("node {} lies on the axis but on neither cut (add it to both sets)", label(mesh, n))));
        }
        // The columns of R are the turned unit vectors.
        let angle = std::f64::consts::TAU / f64::from(c.sectors);
        let turn = transpose(&IDENTITY.map(|e| rotate_about(e, [0.0; 3], axis, angle)));
        let sector = Sector { name, origin: c.axis_origin, axis, sectors: c.sectors, tolerance: found.tolerance, turn, pairs, on_axis };
        sector.check_materials(model)?;
        sector.check_loads(model, resolved, mesh, step)?;
        sector.check_conditions(model, resolved, mesh, step)?;
        Ok(Some(sector))
    }

    /// The component of `v` across the axis is round-off.
    fn along_axis(&self, v: Vec3) -> bool {
        let size = largest(&v);
        // Scaled first, so that squaring neither overflows nor underflows.
        size == 0.0 || norm(across(self.axis, v.map(|c| c / size))) <= SAME
    }

    /// The distance of a point from the axis.
    fn radius(&self, x: Vec3) -> f64 {
        norm(across(self.axis, sub(x, self.origin)))
    }

    /// A node of a set (labels, sorted) that is on both cuts through its pair, or on the axis: where a direction
    /// that turns with the sector would point two ways.
    fn crossed(&self, mesh: &Mesh, nodes: &[u32]) -> Option<u32> {
        let has = |slot: usize| mesh.labels.get(slot).copied().filter(|l| nodes.binary_search(l).is_ok());
        let paired = self.pairs.iter().find_map(|(low, high)| has(*high).and(has(*low)));
        paired.or_else(|| self.on_axis.iter().find_map(|n| has(*n)))
    }

    /// Whether nodal forces are the same in every sector where the cuts meet them: along the
    /// axis at the cuts and on it, and equal at the two nodes of each pair.
    fn repeats(&self, mesh: &Mesh, values: &BTreeMap<u32, Vec3>) -> bool {
        let value = |slot: usize| mesh.labels.get(slot).and_then(|l| values.get(l)).copied().unwrap_or([0.0; 3]);
        let size = values.values().fold(0.0, |m: f64, v| m.max(largest(v)));
        self.on_axis.iter().all(|s| self.along_axis(value(*s)))
            && self.pairs.iter().all(|(low, high)| {
                let (a, b) = (value(*low), value(*high));
                self.along_axis(a) && self.along_axis(b) && largest(&sub(a, b)) <= SAME_VALUE * size
            })
    }

    fn check_materials(&self, model: &Model) -> Result<()> {
        for section in model.sections().values() {
            let Some(m) = model.material(&section.material) else { continue };
            let expands = m.thermal.as_ref().and_then(|t| t.expansion);
            if matches!(m.elastic, Some(Elastic::EngineeringConstants { .. })) || matches!(expands, Some(Directional::Orthotropic(_))) {
                return Err(Error::NotSupported(format!(
                    "cyclic symmetry `{}` with the orthotropic material `{}`: its axes are the global ones, which do not turn with the sectors",
                    self.name, section.material
                )));
            }
        }
        Ok(())
    }

    /// Refuse a load of the step that does not repeat in every sector.
    fn check_loads(&self, model: &Model, resolved: &Resolved, mesh: &Mesh, step: &Step) -> Result<()> {
        for name in &step.loads {
            let Some(load) = model.load(name) else { continue };
            let refused =
                |why: String| Error::NotSupported(format!("load `{name}` is not the same in every sector of cyclic symmetry `{}`: {why}", self.name));
            let set_nodes = |set: &str| resolved.sets.get(set).map(|s| s.nodes.as_slice()).unwrap_or_default();
            // The nodes a vector on a set reaches, and whether it lies along the axis.
            let (nodes, along): (&[u32], bool) = match load {
                Load::Force { target, vector, .. } | Load::Moment { target, vector, .. } => (resolved.target_nodes(target), self.along_axis(*vector)),
                Load::Traction { set, vector } | Load::BodyForce { set, vector } => (set_nodes(set), self.along_axis(*vector)),
                // Its pressure varies about its own axis, along whatever the force points to.
                Load::BearingLoad { set, .. } => (set_nodes(set), false),
                Load::NodalForces { set, values, .. } => (set_nodes(set), self.repeats(mesh, values)),
                Load::RemoteLoad { set, point, force, moment } => {
                    (set_nodes(set), self.radius(*point) <= self.tolerance && self.along_axis(*force) && self.along_axis(*moment))
                }
                Load::Gravity { acceleration, .. } => {
                    if !self.along_axis(*acceleration) {
                        return Err(refused("gravity leans off the axis (model the whole part)".into()));
                    }
                    continue;
                }
                Load::Centrifugal { point, axis, .. } => {
                    if !self.along_axis(*axis) || self.radius(*point) > self.tolerance {
                        return Err(refused("it turns about another axis".into()));
                    }
                    continue;
                }
                Load::HydrostaticPressure { up, .. } => {
                    // Left out, it is opposite to the model's gravity loads.
                    let gravity =
                        model.loads().values().find_map(|l| if let Load::Gravity { acceleration, .. } = l { Some(*acceleration) } else { None });
                    if up.or(gravity).is_some_and(|up| !self.along_axis(up)) {
                        return Err(refused("its up direction leans off the axis (model the whole part)".into()));
                    }
                    continue;
                }
                // Normal to the faces or along the pipes, which turn with the sector.
                Load::Pressure { .. } | Load::PipePressure { .. } => continue,
                // Compared node by node ([`Sector::check_fields`]).
                Load::Temperature { .. } | Load::TemperatureField { .. } => continue,
                // Not loads of a static step.
                Load::SurfaceFlux { .. }
                | Load::Convection { .. }
                | Load::Radiation { .. }
                | Load::HeatSource { .. }
                | Load::CurrentDensity { .. }
                | Load::Dipole { .. }
                | Load::PlaneWave { .. } => continue,
            };
            if !along && let Some(node) = self.crossed(mesh, nodes) {
                return Err(refused(format!(
                    "it leans off the axis and acts at node {node} on the cuts, where it would point one way for this sector and another for the next (a load off the cuts turns with its sector)"
                )));
            }
        }
        Ok(())
    }

    /// Whether the directions held at a node on the axis (unit direction, value, name) hold the
    /// same in every sector: the motion c a along the axis a when a lies in their span (within
    /// `tolerance`), with every value that of c a, or nothing when they are all across it.
    fn repeats_on_axis(&self, rows: &[(Vec3, f64, &str)], tolerance: f64) -> bool {
        let (rest, value) = off_span(&span(rows), self.axis, 0.0);
        let across = rows.iter().all(|(d, _, _)| dot(*d, self.axis).abs() <= SAME);
        if !across && norm(rest) > tolerance {
            return false;
        }
        // c is the sum of the held values times the axis' components along them.
        let c = if across { 0.0 } else { -value };
        let size = rows.iter().fold(c.abs(), |m, (_, v, _)| m.max(v.abs()));
        rows.iter().all(|(d, v, _)| (dot(*d, self.axis) * c - v).abs() <= SAME_VALUE * size)
    }

    /// Refuse prescribed displacements that hold the two nodes of a pair along directions, or at
    /// values, that do not turn into each other, or a node on the axis to one side.
    fn check_conditions(&self, model: &Model, resolved: &Resolved, mesh: &Mesh, step: &Step) -> Result<()> {
        // Notes about reference points: none here (`refuse_interactions`).
        let prescribed = crate::system::prescribed(model, resolved, mesh, step, true, &vec![true; mesh.dofs()], &mut Vec::new())?;
        let held = |slot: usize, rotation: bool| triple(mesh, slot, rotation).map(|d| d.and_then(|d| prescribed.get(d).copied().flatten()));
        // The first boundary condition of the step that prescribes something at a node.
        let holder = |label: u32| {
            let holds = |n: &&String| {
                model.boundary_condition(n).is_some_and(|b| !b.dofs().is_empty() && resolved.target_nodes(b.target()).binary_search(&label).is_ok())
            };
            step.boundary_conditions.iter().find(holds).map_or("?", String::as_str)
        };
        for &node in &self.on_axis {
            for rotation in [false, true] {
                let rows: Vec<_> =
                    held(node, rotation).into_iter().zip(IDENTITY).filter_map(|(value, direction)| value.map(|v| (direction, v, ""))).collect();
                if !self.repeats_on_axis(&rows, SAME) {
                    let label = label(mesh, node);
                    return Err(self.leans_at_the_axis(holder(label), label));
                }
            }
        }
        for &(low, high) in &self.pairs {
            for rotation in [false, true] {
                let (l, h) = (held(low, rotation), held(high, rotation));
                if l.iter().all(Option::is_none) || h.iter().all(Option::is_none) {
                    continue;
                }
                if !self.agree(l, h) {
                    let label = label(mesh, high);
                    let name = holder(label);
                    return Err(Error::NotSupported(format!(
                        "boundary condition `{name}` is not the same in every sector of cyclic symmetry `{}`: at node {label} on the cuts it holds one direction for this sector and another for the next (hold every direction, the one along the axis, or use a cylindrical support about the axis)",
                        self.name
                    )));
                }
            }
        }
        // Inclined planes hold n · u = 0 (antisymmetry: the motion across n): the same in every
        // sector when the turn leaves the plane where it is (n along the axis, or across it with
        // two sectors, whose half turn reverses it).
        let stays = |n: Vec3| {
            let turned = apply(&self.turn, &n);
            self.along_axis(n) || norm(sub(turned, n)).min(norm(add(turned, n))) <= SAME
        };
        for name in &step.boundary_conditions {
            let Some(
                fieldcraft_model::BoundaryCondition::Symmetry { target, plane } | fieldcraft_model::BoundaryCondition::Antisymmetry { target, plane },
            ) = model.boundary_condition(name)
            else {
                continue;
            };
            if plane.inclined().is_some_and(|n| !stays(n))
                && let Some(node) = self.crossed(mesh, resolved.target_nodes(target))
            {
                return Err(Error::NotSupported(format!(
                    "boundary condition `{name}` is not the same in every sector of cyclic symmetry `{}`: its symmetry plane turns into another one and holds node {node} on the cuts",
                    self.name
                )));
            }
        }
        Ok(())
    }

    fn leans_at_the_axis(&self, boundary_condition: &str, node: u32) -> Error {
        Error::NotSupported(format!(
            "boundary condition `{boundary_condition}` is not the same in every sector of cyclic symmetry `{}`: node {node} is on the axis and moves along it only, but is held in a direction that leans off the axis or at a value across it (hold every direction, or the one along the axis)",
            self.name
        ))
    }

    /// Whether what is held at a high node (h) and what is held at its low node (l), turned, say
    /// the same where both hold: one node's held directions are among the other's, at one value.
    fn agree(&self, l: [Option<f64>; 3], h: [Option<f64>; 3]) -> bool {
        let projection = |held: [Option<f64>; 3]| -> Mat3 {
            let mut p = [[0.0; 3]; 3];
            for (k, row) in p.iter_mut().enumerate() {
                row[k] = if held[k].is_some() { 1.0 } else { 0.0 };
            }
            p
        };
        let (ph, pl) = (projection(h), mul(&mul(&self.turn, &projection(l)), &transpose(&self.turn)));
        // Both symmetric: row i of a b is b times row i of a.
        let within = |a: &Mat3, b: &Mat3| a.iter().all(|row| largest(&sub(apply(b, row), *row)) <= SAME);
        let (vh, vl) = (h.map(|v| v.unwrap_or(0.0)), apply(&self.turn, &l.map(|v| v.unwrap_or(0.0))));
        let common = if within(&ph, &pl) {
            ph
        } else if within(&pl, &ph) {
            pl
        } else {
            return false;
        };
        largest(&apply(&common, &sub(vh, vl))) <= SAME_VALUE * largest(vh.iter().chain(&vl))
    }

    /// The support rows of a step with those on the high cut left out or carried to the low cut
    /// (the module documentation): the rows of a pair that say the same become one, and a row at
    /// a high node alone holds the same direction turned back at the low node. Those at a node on
    /// the axis are refused unless they repeat ([`Sector::repeats_on_axis`]).
    pub fn supports(&self, mesh: &Mesh, rows: Vec<Row<'m>>) -> Result<Vec<Row<'m>>> {
        let directional = |row: &Row| matches!(row.source, Source::Support | Source::Symmetry);
        if !rows.iter().any(directional) {
            return Ok(rows);
        }
        let partner: BTreeMap<usize, usize> = self.pairs.iter().map(|(low, high)| (*high, *low)).collect();
        let mut held: BTreeMap<(usize, bool), Vec<(Vec3, f64, &str)>> = BTreeMap::new();
        for row in rows.iter().filter(|r| directional(r)) {
            let (slot, rotation, d) = direction_of(mesh, row)?;
            held.entry((slot, rotation)).or_default().push((d, row.value, row.coupling));
        }
        for &node in &self.on_axis {
            for rotation in [false, true] {
                let rows = held.get(&(node, rotation)).map(Vec::as_slice).unwrap_or_default();
                if let Some((_, _, name)) = rows.first()
                    && !self.repeats_on_axis(rows, LARGEST_TURN)
                {
                    return Err(self.leans_at_the_axis(name, label(mesh, node)));
                }
            }
        }
        let back = transpose(&self.turn);
        let mut out = Vec::with_capacity(rows.len());
        for mut row in rows {
            if !directional(&row) {
                out.push(row);
                continue;
            }
            let (high, rotation, direction) = direction_of(mesh, &row)?;
            let Some(&low) = partner.get(&high) else {
                out.push(row);
                continue;
            };
            let direction = apply(&back, &direction);
            let at_low = held.get(&(low, rotation)).map(Vec::as_slice).unwrap_or_default();
            // Whatever their names: two rows a round-off apart would hold a second direction.
            let turned = |d: Vec3| norm(sub(d, direction)).min(norm(add(d, direction)));
            let within = self.direction_tolerance(mesh, low);
            let one = within.min(LARGEST_TURN) + SAME;
            let same = |d: Vec3, value: f64| {
                let value = if dot(d, direction) < 0.0 { -value } else { value };
                turned(d) <= one && (value - row.value).abs() <= SAME_VALUE * value.abs().max(row.value.abs())
            };
            if at_low.iter().any(|(d, value, _)| same(*d, *value)) {
                continue;
            }
            // Several rows at the low node hold every direction in their span: a plane normal to
            // the axis holds the rotations across it by two directions that turn within it.
            let (rest, value) = off_span(&span(at_low), direction, row.value);
            let rest = norm(rest);
            let size = at_low.iter().fold(row.value.abs(), |m, (_, v, _)| m.max(v.abs()));
            if rest <= one && value.abs() <= SAME_VALUE * size {
                continue;
            }
            // One support with another direction at each cut; or, under any name, a direction
            // within the tolerance that is held at two values or is too far off to be one row.
            if rest <= within + SAME || at_low.iter().any(|(d, _, name)| *name == row.coupling || turned(*d) <= within + SAME) {
                return Err(Error::NotSupported(format!(
                    "boundary condition `{}` is not the same in every sector of cyclic symmetry `{}`: at node {} on the cuts one direction or value is held for this sector and another for the next (on a curved face the normals of one sector's faces differ at its two cuts; a cylindrical support about the axis holds both alike)",
                    row.coupling,
                    self.name,
                    label(mesh, high)
                )));
            }
            row.terms = terms(triple(mesh, low, rotation), direction).collect();
            row.pivot = largest_term(&row.terms).ok_or_else(|| Error::Internal("a support with no direction at its cut".into()))?;
            out.push(row);
        }
        Ok(out)
    }

    /// The angle (rad) the pairing tolerance leaves between the directions held at a pair: each of
    /// the two nodes, and the axis its direction is taken from, is off by the tolerance.
    fn direction_tolerance(&self, mesh: &Mesh, low: usize) -> f64 {
        let radius = mesh.xyz.get(low).map_or(0.0, |x| self.radius(*x));
        4.0 * self.tolerance / radius.max(self.tolerance)
    }

    /// The rows that tie the cuts, eliminating the high nodes' motion, and hold the nodes on the
    /// axis across it.
    pub fn rows(&self, mesh: &Mesh) -> Result<Vec<Row<'m>>> {
        let mut rows = Vec::with_capacity(3 * self.pairs.len());
        let row = |terms: Vec<(usize, f64)>, pivot: usize| Row { terms, pivot, value: 0.0, coupling: self.name, source: Source::Cyclic };
        for &(low, high) in &self.pairs {
            for rotation in [false, true] {
                let (l, h) = (triple(mesh, low, rotation), triple(mesh, high, rotation));
                if l.map(|d| d.is_some()) != h.map(|d| d.is_some()) {
                    return Err(Error::Invalid(format!(
                        "cyclic symmetry `{}`: nodes {} and {} are a pair, but shells or beams end at one and not at the other",
                        self.name,
                        label(mesh, low),
                        label(mesh, high)
                    )));
                }
                for (dof, turn) in h.into_iter().zip(&self.turn) {
                    let Some(pivot) = dof else { continue };
                    let mut tie = Vec::with_capacity(4);
                    tie.push((pivot, 1.0));
                    tie.extend(terms(l, scale(*turn, -1.0)));
                    rows.push(row(tie, pivot));
                }
            }
        }
        let across = Symmetry::Normal(self.axis).in_plane().ok_or_else(|| Error::Internal("a cyclic symmetry without an axis".into()))?;
        for &node in &self.on_axis {
            for rotation in [false, true] {
                let dofs = triple(mesh, node, rotation);
                for t in across {
                    let held: Vec<(usize, f64)> = terms(dofs, t).collect();
                    if let Some(pivot) = largest_term(&held) {
                        rows.push(row(held, pivot));
                    }
                }
            }
        }
        Ok(rows)
    }

    /// Refuse a temperature or initial stress field that differs between the nodes of a pair.
    pub fn check_fields(&self, mesh: &Mesh, temperatures: &[&[Option<f64>]], stress: &[Option<[f64; 6]>]) -> Result<()> {
        let refused = |what: &str, high: usize| {
            Error::Invalid(format!(
                "cyclic symmetry `{}`: the {what} at node {} on the high cut is not that of its partner on the low cut",
                self.name,
                label(mesh, high)
            ))
        };
        for field in temperatures {
            let scale = largest(field.iter().flatten());
            for &(low, high) in &self.pairs {
                let same = match (field.get(low).copied().flatten(), field.get(high).copied().flatten()) {
                    (Some(a), Some(b)) => (a - b).abs() <= SAME_VALUE * scale,
                    (a, b) => a == b,
                };
                if !same {
                    return Err(refused("temperature", high));
                }
            }
        }
        if stress.is_empty() {
            return Ok(());
        }
        let scale = largest(stress.iter().flatten().flatten());
        let at = |n: usize| stress.get(n).copied().flatten().unwrap_or_default();
        let axis_nodes = self.on_axis.iter().map(|n| (*n, *n));
        for (low, high) in self.pairs.iter().copied().chain(axis_nodes) {
            let (a, b) = (rotate(&self.turn, &at(low)), at(high));
            if a.iter().zip(&b).any(|(a, b)| (a - b).abs() > SAME_VALUE * scale) {
                return Err(refused("initial stress", high));
            }
        }
        Ok(())
    }

    /// The nodes' stress sums and element counts of the whole part: those of both cuts at each
    /// node of a pair, and of every sector at a node on the axis.
    pub fn gather_stress(&self, sum: &mut [[f64; 6]], count: &mut [u32]) {
        let back = transpose(&self.turn);
        let sum_of = |a: [f64; 6], b: [f64; 6]| -> [f64; 6] { std::array::from_fn(|k| a[k] + b[k]) };
        for &(low, high) in &self.pairs {
            let (Some(l), Some(h)) = (sum.get(low).copied(), sum.get(high).copied()) else { continue };
            let both = sum_of(l, rotate(&back, &h));
            let elements = count.get(low).copied().unwrap_or(0).saturating_add(count.get(high).copied().unwrap_or(0));
            for (n, s) in [(low, both), (high, rotate(&self.turn, &both))] {
                if let (Some(slot), Some(c)) = (sum.get_mut(n), count.get_mut(n)) {
                    (*slot, *c) = (s, elements);
                }
            }
        }
        for &n in &self.on_axis {
            let Some(slot) = sum.get_mut(n) else { continue };
            let (mut turning, mut total) = (*slot, [0.0; 6]);
            for _ in 0..self.sectors {
                total = sum_of(total, turning);
                turning = rotate(&self.turn, &turning);
            }
            *slot = total.map(|v| v / f64::from(self.sectors));
        }
    }

    /// The reactions of the whole part's nodes ([`Sector::gather_forces`]).
    pub fn reactions(&self, mesh: &Mesh, reduction: &Reduction, k: &Csr, u: &[f64], f: &[f64]) -> Vec<f64> {
        let mut g = vec![0.0; u.len()];
        k.mul(u, &mut g);
        g.iter_mut().zip(f).for_each(|(g, f)| *g -= f);
        self.gather_forces(mesh, &mut g);
        let mut reactions = reduction.reactions_of(&g);
        // A pair prescribed at its high node alone has its reaction there.
        self.gather_pairs(mesh, &mut reactions);
        reactions
    }

    /// The nodal forces of the whole part's nodes: the high node's, turned back, are added to the
    /// low node's and removed from the high one; across the axis those of all sectors cancel.
    fn gather_forces(&self, mesh: &Mesh, g: &mut [f64]) {
        self.gather_pairs(mesh, g);
        for rotation in [false, true] {
            for &n in &self.on_axis {
                let dofs = triple(mesh, n, rotation);
                let along = dot(read(g, dofs), self.axis);
                write(g, dofs, scale(self.axis, along));
            }
        }
    }

    /// Forces at the high nodes, turned back, moved to their low nodes.
    fn gather_pairs(&self, mesh: &Mesh, g: &mut [f64]) {
        let back = transpose(&self.turn);
        for rotation in [false, true] {
            for &(low, high) in &self.pairs {
                let (l, h) = (triple(mesh, low, rotation), triple(mesh, high, rotation));
                let both = add(read(g, l), apply(&back, &read(g, h)));
                write(g, l, both);
                write(g, h, [0.0; 3]);
            }
        }
    }

    /// A warning when the loads and reactions of the sector do not balance: their force along
    /// the axis and their torque about it. (Across the axis the neighbouring sectors push on the
    /// cuts, and only the whole part balances.)
    pub fn imbalance(&self, mesh: &Mesh, applied: &[f64], reactions: &[f64]) -> Option<String> {
        // Force and torque: their sum, and the largest share of a node or of all loads.
        let mut sum = [0.0f64; 2];
        let mut size = [0.0f64; 2];
        for forces in [applied, reactions] {
            let mut total = [0.0f64; 2];
            for (slot, x) in mesh.xyz.iter().enumerate() {
                let (force, moment) = (read(forces, triple(mesh, slot, false)), read(forces, triple(mesh, slot, true)));
                let torque = add(cross(sub(*x, self.origin), force), moment);
                // In every direction: a load across the axis alone leaves round-off along it.
                let sizes = [norm(force), self.radius(*x) * norm(force) + norm(moment)];
                for (k, v) in [force, torque].into_iter().enumerate() {
                    total[k] += dot(v, self.axis);
                    size[k] = size[k].max(sizes[k]);
                }
            }
            for k in 0..2 {
                sum[k] += total[k];
                size[k] = size[k].max(total[k].abs());
            }
        }
        let (what, k) =
            [("forces along", 0), ("torques about", 1)].into_iter().find(|(_, k)| sum[*k].abs() > crate::system::BALANCE_TOLERANCE * size[*k])?;
        Some(format!(
            "the {what} the axis of the sector's loads and reactions differ by {:.3e} (relative {:.1e})",
            sum[k].abs(),
            sum[k].abs() / size[k]
        ))
    }
}

/// The node a support row holds, whether it holds a rotation, and along what direction.
fn direction_of(mesh: &Mesh, row: &Row) -> Result<(usize, bool, Vec3)> {
    let mut direction = [0.0; 3];
    let mut at = None;
    for (dof, c) in &row.terms {
        let located = mesh.layout.locate(*dof).and_then(|(slot, kind)| kind.direction().map(|d| (slot, d)));
        let Some((slot, d)) = located else { return Err(Error::Internal("a support row that holds no motion".into())) };
        direction[d % 3] = *c;
        if at.is_some_and(|a| a != (slot, d >= 3)) {
            return Err(Error::Internal("a support row on more than one node".into()));
        }
        at = Some((slot, d >= 3));
    }
    let (slot, rotation) = at.ok_or_else(|| Error::Internal("an empty support row".into()))?;
    Ok((slot, rotation, direction))
}

/// What joins nodes in ways the sector does not carry over to its neighbours yet, by name.
fn refuse_interactions(model: &Model, name: &str) -> Result<()> {
    let first = [
        ("reference point", model.reference_points().keys().next()),
        ("coupling", model.couplings().keys().next()),
        ("tie", model.ties().keys().next()),
        ("bond", model.bonds().keys().next()),
        ("point mass", model.masses().keys().next()),
        ("spring", model.springs().keys().next()),
        ("connector", model.connectors().keys().next()),
    ];
    match first.into_iter().find_map(|(what, n)| n.map(|n| (what, n))) {
        None => Ok(()),
        Some((what, n)) => Err(Error::NotSupported(format!(
            "cyclic symmetry `{name}` in a model with {what} `{n}`: a sector takes no reference points, couplings, ties, bonds, point masses, springs or connectors yet"
        ))),
    }
}
