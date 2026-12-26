//! One-sided supports ([`BoundaryCondition::OneSided`]): contact of a set against a rigid,
//! frictionless stop, as an [`Interface`] with no main surface.
//!
//! The stop at a point of the set is the plane across the blocked unit direction b, a distance g₀
//! ahead of it. It is flat and does not move, so the weighted gap of node A,
//!
//!   g̃_A = ∫ Φ_A (g₀ − b · u) dA = g₀ A_A − Σ_B ∫ Φ_A N_B b · u_B dA,
//!
//! over the set's faces in the reference configuration, is linear in the displacements however
//! large they are: its integrals are found once, and the tangent has no geometric term. Φ is the
//! multiplier basis of contact ([`fieldcraft_fem::mortar::multiplier`]), which gives every node of
//! a quadratic face a positive area. Nodes opened and closed by the sign of their own reaction
//! would not do: a uniform pressure gives a tri6's corners none and a quad8's a pull, so those
//! would lift off a support that presses evenly. The pressure is per reference area.
//!
//! The law, the active set and the augmentation are those of contact (module docs of
//! [`crate::contact`]). Uzawa's update shrinks the gap by about k / (k + ε) each time, k the
//! stiffness of the part at the node: with ε [`STIFFENING`] times contact's (itself about ten times k)
//! by about 10⁻³, for three of the sixteen digits of the factorization, so a few updates reach
//! [`TOLERANCE`].
//!
//! Nodes of the set that are on none of its faces (an edge set, single nodes) carry a force each
//! instead of a pressure: their constraint is g₀ − b · u_A itself, with the penalty per
//! displacement ε h² and h the size of the smallest element at the node (V^⅓). They have no area, so
//! their reported pressure is zero and their force is in the multiplier and the reaction.
//!
//! **At rest.** A node that touches without pressure keeps its penalty in the tangent
//! ([`TOUCHING`]): a part that only stands on its support would otherwise have nothing under it
//! in the first iteration. Its force is still zero unless it presses.

use fieldcraft_fem::mortar::reversed;
use fieldcraft_model::{BoundaryCondition, Step, Target};

use super::*;

/// The penalty of a stop over that of contact between two bodies (module docs).
const STIFFENING: f64 = 100.0;

/// The gap tolerance of the augmentation, over the thickness of the element at the node.
const TOLERANCE: f64 = 1e-7; // unit-factors: relative to the element's thickness

/// A node nearer the stop than this fraction of its element's thickness is touching it.
const TOUCHING: f64 = 1e-9; // unit-factors: relative to the element's thickness

/// The cosine of the 30° beyond which two faces at a node meet at an edge (as a frictionless
/// support's): blocked along its faces' normals, such a node has no single one.
const SMOOTH: f64 = 0.866_025_403_784_438_6;

/// A one-sided support's constraint, per node of its [`Interface`].
#[derive(Debug, Clone)]
pub(super) struct Stop {
    /// g̃_A at zero displacement, and ∂g̃_A/∂u_B per node B it involves.
    rows: Vec<(f64, Vec<(usize, Vec3)>)>,
    dofs: Vec<[Option<usize>; 3]>,
    /// The blocked unit direction at each node.
    blocked: Vec<Vec3>,
    /// The area each node carries (0: a node on no face).
    support: Vec<f64>,
    normalization: Normalization,
}

impl Interface {
    /// The one-sided supports of a step, ready for the nonlinear solver.
    pub fn stops(model: &Model, resolved: &Resolved, mesh: &Mesh, step: &Step) -> Result<Vec<Interface>> {
        let mut out = Vec::new();
        for name in &step.boundary_conditions {
            let Some(bc @ BoundaryCondition::OneSided { target: Target::Set(set), gap, .. }) = model.boundary_condition(name) else { continue };
            if model.contacts().contains_key(name) {
                return Err(Error::Invalid(format!("contact `{name}` and boundary condition `{name}` report under one name: rename one of them")));
            }
            out.push(Interface::stop(model, resolved, mesh, name, set, bc.blocked_direction(), *gap)?);
        }
        Ok(out)
    }

    fn stop(model: &Model, resolved: &Resolved, mesh: &Mesh, name: &str, set: &str, direction: Option<Vec3>, gap: f64) -> Result<Interface> {
        let owner = format!("one-sided support `{name}`");
        let planar = mesh.theory.is_some();
        if planar && direction.is_some_and(|d| d[2] != 0.0) {
            return Err(Error::Invalid(format!("{owner}: in a 2D model the blocked direction lies in the model's plane (Z = 0)")));
        }
        let secondary = if planar { edges(model, resolved, mesh, &owner, set)? } else { faces(model, resolved, mesh, &owner, set, true)? };
        if secondary.len() > MAX_CONTACT_FACES {
            return Err(Error::Limit(format!("{owner} has more than {MAX_CONTACT_FACES} faces")));
        }
        let on_faces: std::collections::BTreeSet<usize> = secondary.iter().flat_map(|f| f.nodes.iter().copied()).collect();
        let mut nodes = on_faces.clone();
        nodes.extend(resolved.target_nodes(&Target::Set(set.into())).iter().filter_map(|l| mesh.node(*l)));
        let nodes: Vec<usize> = nodes.into_iter().collect();
        if nodes.is_empty() {
            return Err(Error::Invalid(format!("{owner}: set `{set}` has no nodes of the analysis")));
        }
        let label = |i: usize| nodes.get(i).and_then(|n| mesh.labels.get(*n)).copied().unwrap_or(0);
        if direction.is_none()
            && let Some(i) = nodes.iter().position(|n| !on_faces.contains(n))
        {
            return Err(Error::Invalid(format!(
                "{owner}: node {} is on none of the set's faces, so no normal is blocked there: give the direction (`blocked`)",
                label(i)
            )));
        }
        let n = nodes.len();
        let mut free = vec![0.0; n];
        let mut terms: Vec<BTreeMap<usize, Vec3>> = vec![BTreeMap::new(); n];
        let mut toward = vec![[0.0; 3]; n];
        let mut area = vec![0.0; n];
        let mut normals_at: Vec<Vec<Vec3>> = vec![Vec::new(); if direction.is_none() { n } else { 0 }];
        let mut reference_area = Vec::with_capacity(secondary.len());
        let mut corners: Vec<Vec<usize>> = Vec::with_capacity(secondary.len());
        for f in &secondary {
            let x: Vec<Vec3> = f.nodes.iter().map(|n| mesh.xyz.get(*n).copied().unwrap_or_default()).collect();
            let index: Vec<usize> = f.nodes.iter().filter_map(|x| nodes.binary_search(x).ok()).collect();
            let mut own = [0.0; FACE_NODES];
            let mut turned = [[0.0; 3]; FACE_NODES];
            // Over the face itself (the face against its own mirror image).
            integrate_pair(f.extent, &x, &reversed(&x), |p| {
                let b = direction.unwrap_or(p.normal);
                for (a, i) in index.iter().enumerate() {
                    let phi = p.weight * p.multiplier.get(a).copied().unwrap_or(0.0);
                    if let Some(o) = own.get_mut(a) {
                        *o += phi;
                    }
                    if let Some(t) = turned.get_mut(a) {
                        (0..3).for_each(|k| t[k] += phi * b[k]);
                    }
                    let Some(row) = terms.get_mut(*i) else { continue };
                    for (c, j) in index.iter().enumerate() {
                        let w = phi * p.secondary.get(c).copied().unwrap_or(0.0);
                        let entry = row.entry(*j).or_insert([0.0; 3]);
                        (0..3).for_each(|k| entry[k] -= w * b[k]);
                    }
                }
            });
            for ((i, o), t) in index.iter().zip(&own).zip(&turned) {
                if let (Some(a), Some(g), Some(d)) = (area.get_mut(*i), free.get_mut(*i), toward.get_mut(*i)) {
                    *a += o;
                    *g += gap * o;
                    (0..3).for_each(|k| d[k] += t[k]);
                }
                if let (Some(list), Some(u)) = (normals_at.get_mut(*i), unit(*t)) {
                    list.push(u);
                }
            }
            reference_area.push(own);
            corners.push(index);
        }
        if let Some(i) = normals_at.iter().position(|list| !smooth(list)) {
            return Err(Error::Invalid(format!(
                "{owner}: faces of set `{set}` meet at an edge at node {}, where they block two directions: use one support per side, or give the direction (`blocked`)",
                label(i)
            )));
        }
        let list = secondary.iter().zip(&reference_area).zip(&corners).map(|((f, own), c)| (f, own, c.as_slice()));
        let mut normalization = Normalization::over(n, STIFFENING, list);
        // The nodes on no face: a constraint, a penalty and a size of their own.
        let sizes = if on_faces.len() < n { point_sizes(mesh) } else { BTreeMap::new() };
        let mut dofs = Vec::with_capacity(n);
        for (i, node) in nodes.iter().enumerate() {
            let at = translations(mesh, *node)?;
            dofs.push([at.first().copied(), at.get(1).copied(), at.get(2).copied()]);
            if on_faces.contains(node) {
                if !area.get(i).is_some_and(|a| *a > 0.0 && a.is_finite()) {
                    return Err(Error::Invalid(format!("{owner}: the faces at node {} have no area", label(i))));
                }
                continue;
            }
            let (Some(b), Some(&(h, shear))) = (direction, sizes.get(node)) else {
                return Err(Error::Invalid(format!("{owner}: node {} is on no solid or 2D element of the analysis", label(i))));
            };
            if let (Some(g), Some(row), Some(t)) = (free.get_mut(i), terms.get_mut(i), toward.get_mut(i)) {
                *g = gap;
                row.insert(i, b.map(|c| -c));
                *t = b;
            }
            if let (Some(a), Some(e), Some(t)) = (normalization.area.get_mut(i), normalization.penalty.get_mut(i), normalization.thickness.get_mut(i))
            {
                (*a, *e, *t) = (1.0, STIFFENING * PENALTY_FACTOR * 3.0 * shear * h, h);
            }
        }
        let blocked = toward.into_iter().map(|t| unit(t).unwrap_or_default()).collect();
        let rows = free.into_iter().zip(terms).map(|(g, t)| (g, t.into_iter().collect())).collect();
        let mid_sides = mid_sides(&owner, &secondary, &nodes, label)?;
        Ok(Interface {
            name: name.to_string(),
            secondary,
            main: Vec::new(),
            nodes,
            reference_area,
            penalty_scale: STIFFENING,
            all_faces: normalization.clone(),
            offset: vec![0.0; n],
            fixed: None,
            friction: None,
            mid_sides,
            stop: Some(Stop { rows, dofs, blocked, support: area, normalization }),
        })
    }

    /// Whether it is a one-sided support rather than contact between two surfaces.
    pub fn is_stop(&self) -> bool {
        self.stop.is_some()
    }

    /// The gap tolerance of the augmentation, over the thickness of the element at a node.
    pub fn gap_tolerance(&self) -> f64 {
        if self.stop.is_some() { TOLERANCE } else { GAP_TOLERANCE }
    }

    /// The forces a one-sided support puts on its nodes, added to the reactions per degree of
    /// freedom (contact between two bodies is no reaction).
    pub fn add_reactions(&self, state: &State, reactions: &mut [f64]) {
        let Some(stop) = &self.stop else { return };
        for (dofs, force) in stop.dofs.iter().zip(&state.nodal_force) {
            for (d, f) in dofs.iter().zip(force) {
                if let Some(r) = d.and_then(|d| reactions.get_mut(d)) {
                    *r += f;
                }
            }
        }
    }
}

impl Stop {
    /// As [`Interface::evaluate`].
    pub(super) fn evaluate(
        &self,
        nodes: &[usize],
        u: &[f64],
        multipliers: &[f64],
        band: f64,
        tangent: bool,
        internal: &mut [f64],
        blocks: &mut Blocks,
    ) -> State {
        let n = nodes.len();
        let moved: Vec<Vec3> = self.dofs.iter().map(|d| d.map(|d| d.and_then(|d| u.get(d)).copied().unwrap_or(0.0))).collect();
        let mut state = State {
            normalization: self.normalization.clone(),
            gap: vec![None; n],
            pressure: vec![0.0; n],
            support: self.support.clone(),
            nodal_force: vec![[0.0; 3]; n],
            normal: self.blocked.clone(),
            ..State::default()
        };
        for (i, (free, terms)) in self.rows.iter().enumerate() {
            let Some((a, e, h)) = self.normalization.at(i) else { continue };
            let gap = (free + terms.iter().map(|(j, c)| moved.get(*j).map_or(0.0, |u| dot(*c, *u))).sum::<f64>()) / a;
            let trial = multipliers.get(i).copied().unwrap_or(0.0) - e * gap;
            let p = trial.max(0.0);
            if let (Some(g), Some(slot)) = (state.gap.get_mut(i), state.pressure.get_mut(i)) {
                (*g, *slot) = (Some(gap), p);
            }
            // The internal forces −p ∂g̃/∂u; the force on the nodes is their opposite.
            for (j, c) in terms {
                let (Some(dofs), Some(on)) = (self.dofs.get(*j), state.nodal_force.get_mut(*j)) else { continue };
                for k in 0..3 {
                    on[k] += p * c[k];
                    if let Some(x) = dofs[k].and_then(|d| internal.get_mut(d)) {
                        *x -= p * c[k];
                    }
                }
            }
            if tangent && trial > -e * band.max(TOUCHING) * h {
                let g: Vec<f64> = terms.iter().flat_map(|(_, c)| *c).collect();
                let data = g.iter().flat_map(|r| g.iter().map(move |s| e / a * r * s)).collect();
                blocks.push((terms.iter().filter_map(|(j, _)| nodes.get(*j).copied()).collect(), data));
            }
        }
        state
    }
}

/// Whether the unit normals of the faces at a node belong to one smooth surface: each within 30°
/// of another, chained from face to face.
fn smooth(normals: &[Vec3]) -> bool {
    let mut reached = vec![0usize];
    let mut seen = vec![false; normals.len()];
    if let Some(s) = seen.first_mut() {
        *s = true;
    }
    let mut next = 0;
    while let Some(a) = reached.get(next).and_then(|i| normals.get(*i)) {
        next += 1;
        for (j, b) in normals.iter().enumerate() {
            if let Some(s) = seen.get_mut(j).filter(|s| !**s)
                && dot(*a, *b) >= SMOOTH
            {
                *s = true;
                reached.push(j);
            }
        }
    }
    seen.iter().all(|s| *s)
}

/// Per node of the solid and 2D elements, the size of the smallest element at it (V^⅓) and the
/// largest shear modulus.
fn point_sizes(mesh: &Mesh) -> BTreeMap<usize, (f64, f64)> {
    let mut out: BTreeMap<usize, (f64, f64)> = BTreeMap::new();
    for e in &mesh.elements {
        let h = volume(e.kind, &e.xyz).filter(|v| *v > 0.0).map_or(size(&e.xyz), |v| if e.kind.dimension() == 3 { v.cbrt() } else { v.sqrt() });
        let shear = (e.d[3][3] + e.d[4][4] + e.d[5][5]) / 3.0;
        for n in &e.nodes {
            let at = out.entry(*n).or_insert((f64::INFINITY, 0.0));
            *at = (at.0.min(h), at.1.max(shear));
        }
    }
    out
}
