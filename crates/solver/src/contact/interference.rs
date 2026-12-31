//! Interference fits: the overlap of a contact pair as a load.
//!
//! **The law.** A shaft pressed or shrunk into a hub that is smaller by δ (on a cylinder the
//! difference of the two radii) settles where the hub's surface has moved out and the shaft's in
//! by δ together, u_hub − u_shaft = δ (S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*,
//! 3rd ed., McGraw-Hill 1970, §28, the built-up cylinder). For the contact that is a prescribed
//! separation of the surfaces as they are drawn: the main surface may come no closer to the
//! secondary one than d along the normal, so each secondary node's weighted gap is
//!
//!   g̃_A = Σ_segments ∫ Φ_A ((x_m − x_s) · n − d_A) dA
//!
//! and everything else of the mortar contact stays as it is ([`super`]): the pressure
//! p_A = ⟨λ_A − ε_A g̃_A / A_A⟩, its forces −p_A ∂g̃_A/∂x and the tangent are the derivatives of
//! this gap. With d_A inside the integral the change of the overlap's area with the deformation
//! multiplies the gap that is left (none, at the solution) and not the interference, so a fit that
//! slides or grows under finite sliding feels no force but the pressure along the normal.
//!
//! **The separation** grows from the state the parts are drawn in, d_A = d⁰_A + f · δ_A with the
//! share f of the interference applied. With ḡ_A = g̃_A / ∫ Φ_A dA the gap the mesh shows at the
//! node in the reference configuration (negative: an overlap):
//!
//! | interference | d⁰_A | δ_A |
//! |---|---|---|
//! | a length δ | ḡ_A | δ |
//! | `mesh` | min(ḡ_A, 0) | −min(ḡ_A, 0) |
//!
//! so at f = 0 the fit is stress-free, and at f = 1 a length has pushed the surfaces apart by δ
//! whatever the mesh shows (the facets of a curved surface included: non-matching meshes of a
//! cylinder overlap by a different amount at every node), while `mesh` has brought the surfaces
//! to touch where they were drawn overlapping. A node with no main face over it in the reference
//! configuration, which can slide into the fit later, takes the mean of the others over their
//! areas.
//!
//! **The load.** f is a load like the others: over a step it goes from the value the step starts
//! with (none in a first step, all of it after a step that applied it) to one, in proportion to
//! the load factor ([`applied`]). It is a function of the load factor alone, and a node keeps no
//! memory of it, so an increment that is cut back and solved again in smaller ones meets the same
//! separation at the same load factor; the value carried to the next step is that of the last
//! converged increment ([`super::Committed::applied`]). Nothing here depends on where f comes from:
//! an interference given by a load of its own would replace [`applied`] and that value.
//!
//! **Flush ends.** Under finite sliding the overlap of the surfaces is cut at the ends of the main
//! surface. Where the parts end flush, in a plane of symmetry or at the end of a hub, the ends of
//! both surfaces coincide, and the smallest tilt of a face decides whether the cut takes a sliver
//! off it. On the facets of a cylinder meshed differently on both sides the gap in that sliver is
//! not zero, so the contact force jumps there, and Newton's method finds no solution between its
//! two values. A fit therefore carries the linear faces at such an end on in their own plane, by
//! twice the distance e the fit reaches ([`Allowance`]), where the secondary surface ends within e
//! of the main one ([`Interface::flush_ends`]). A surface that slides off its end is so felt
//! 2e too long, of the order of the interference and the facets' height; ends that are drawn
//! farther apart than e are cut as they are. (The faces of quadratic elements follow the cylinder
//! so much closer that the jump is below the tolerances.)
//!
//! **What it refuses.** An interference, or an overlap of the meshes, that is more than the
//! thickness of the elements at the fit (the thinner of the two sides'): the surfaces would lie
//! beyond the first layer of elements, where the search no longer tells which faces belong
//! together. And surfaces with nothing facing each other within that thickness.
//!
//! **Friction.** Parts that are free to contract along the joint slide on each other near its ends
//! while they are pressed together. The pressure is there from the first iteration, so cutting the
//! increment back does not ease this: the same nodes slide at every size of the interference. Two
//! things make it converge. The Coulomb bound of a node is μ λ_A, with the multiplier of the last
//! augmentation in place of the pressure p_A that is being solved for (T. A. Laursen, J. C. Simo,
//! *Algorithmic symmetrization of Coulomb frictional problems using augmented Lagrangians*, CMAME
//! 108:133–146, 1993): the tangent is then symmetric without leaving the coupling to the pressure
//! out, and the bound is right once the multipliers have converged, to which the augmentation
//! continues ([`Interface::interference_error`]). And the Newton correction is cut to where its work vanishes
//! (`bracketed_step` in the nonlinear solver), as a node that slides has no stiffness of its own to
//! keep it from being thrown to the other side of its cone. Where every node slides nothing is left
//! to hold the parts along the joint and the tangent would be singular: sliding nodes keep [`grip`]
//! of their stiffness, so that the parts move on until a node that slid the other way comes to rest
//! and holds, or the step gives up because the friction is used up. The bounds and the stiffness are
//! those of the fit alone; the cut of the correction is one of the whole model, so it also acts on
//! other contacts in a model that has such a fit. A model without one is solved as ever.
//!
//! **Accuracy.** What the augmentation leaves of the gap is missing from the interference and,
//! in the same proportion, from the pressure of the fit. [`super::GAP_TOLERANCE`] of an element's
//! thickness does not notice that where the interference is small and the elements are large, so
//! an increment is also augmented until the mean gap of every pressed face, Σ_a A_a ĝ_a / Σ_a A_a
//! over its nodes with their areas A_a = ∫ Φ_a dA on the face, is within the step's force
//! tolerance of the interference ([`Interface::interference_error`]). The mean, because it is
//! what moves the surfaces: the multipliers of quadratic faces ring between corners and mid-side
//! nodes, and gaps that alternate with them carry next to no force.

use std::collections::BTreeMap;

use fieldcraft_fem::dual::Real;
use fieldcraft_fem::frame::{Vec3, cross, dot, norm, sub, unit};
use fieldcraft_model::Interference;

use super::{Committed, Found, Interface, ROUND_OFF, State, area_of};
use crate::system::Mesh;
use crate::{Error, Result};

/// The search for the surfaces of a fit, in depth limits of the main faces (each half an element's
/// thickness): faces up to two elements apart or deep, so that an overlap too deep to press is
/// named and not taken for surfaces that do not meet.
const PROBE_REACH: f64 = 4.0;

/// The round-off of a gap over how far from the origin its surfaces are. A gap is the difference
/// of two points Σ N_i x_i of up to eight nodes. Their coordinates were rounded when they were
/// drawn and when they became metres (2 u, u = ε/2), and the sum adds up to γ_8 ≈ 8 u of
/// Σ |N_i| |x_i| (N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM
/// 2002, §3.1), where Σ |N_i| is up to 3 on a quad8: for both points and the three components
/// 2 · 10 u · 3 · √3 = 52 ε, and with the rounding of the shape functions themselves 64 ε.
const COORDINATE_ROUND_OFF: f64 = 64.0 * f64::EPSILON;

/// Sliding tangent in units of the secant stiffness c = ε_A μ λ_A / |t*|. Along the slip
/// direction the exact derivative is zero. Retaining g c perturbs the local tangent by g in
/// these units. Conversely, for the step's relative force tolerance τ, a residual of τ times
/// the Coulomb bound gives a correction of τ/g times the trial slip scale |t*|/ε_A in an
/// otherwise free sliding mode. Minimise the larger of these two dimensionless errors:
/// g = τ/g, hence g = √τ = 0.001 for the default
/// relative force tolerance of 10⁻⁶. This is a local scaling rule, not a bound on the assembled
/// system. The return map and the step's own convergence tests are unchanged.
fn grip(force_tolerance: f64) -> f64 {
    force_tolerance.sqrt()
}

/// The share of the interference applied at load factor `lambda` of a step that started with the
/// share `start` of it: like the loads, it goes from what the step starts with to all of it.
pub fn applied(start: f64, lambda: f64) -> f64 {
    start + lambda * (1.0 - start)
}

/// How much farther than a plain contact a fit's search looks, for the separations it presses the
/// surfaces to: `deeper` behind a main face, and `around` it on either side.
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct Allowance {
    pub(super) deeper: f64,
    pub(super) around: f64,
}

/// The separation of a fit's surfaces, per secondary node (in [`Interface::nodes`] order).
#[derive(Debug, Clone)]
pub(super) struct Fit {
    /// The separation with no interference applied, and the whole of the node's interference.
    start: Vec<f64>,
    growth: Vec<f64>,
    /// Whether any node is separated at any share of the interference.
    pub(super) separates: bool,
    /// The interference: the length given, or the deepest overlap of the mesh.
    pub(super) size: f64,
}

/// The corners x'_i = Σ_j W_ij x_j of a linear face carried on past its ends.
pub(super) type Carried = [[f64; 4]; 4];

/// The corners of a face with nodes `x`, carried on by `weights`.
pub(super) fn carry<T: Real>(weights: Option<&Carried>, x: Vec<[T; 3]>) -> Vec<[T; 3]> {
    let Some(weights) = weights else { return x };
    let corner = |row: &[f64; 4]| x.iter().zip(row).fold([T::cst(0.0); 3], |sum, (xj, w)| std::array::from_fn(|k| sum[k] + xj[k] * *w));
    weights.iter().take(x.len()).map(corner).collect()
}

/// A row of a pair's operator on its corners' translations (`own` secondary corners, then the main
/// ones) as one on its nodes', the main face carried on by `weights`.
pub(super) fn on_nodes(weights: Option<&Carried>, own: usize, row: Vec<f64>) -> Vec<f64> {
    let Some(weights) = weights else { return row };
    let corners = row.len() / 3;
    (0..row.len())
        .map(|i| match (i / 3).checked_sub(own) {
            None => row.get(i).copied().unwrap_or(0.0),
            Some(j) => {
                let of = |(w, corner): (&[f64; 4], usize)| w.get(j).copied().unwrap_or(0.0) * row.get(3 * corner + i % 3).copied().unwrap_or(0.0);
                weights.iter().zip(own..corners).map(of).sum()
            }
        })
        .collect()
}

/// Per secondary node the gradient of its weighted gap over a pair's translations, and the pair's
/// tangent block (`own` secondary nodes, then the main ones).
pub(super) type Terms = (Vec<Vec<f64>>, Option<Vec<f64>>);

/// The terms of a pair whose main face is carried on by `weights`, from those over the corners
/// it is carried on to. The corners x' = W x are fixed combinations of the nodes, so the gap
/// g̃(x_s, W x_m) has with P = diag(1, W) the gradient ∂g̃/∂x = (∂g̃/∂x') P ([`on_nodes`]) and
/// the second derivatives Pᵀ (∂²g̃/∂x'²) P, with no other term.
pub(super) fn terms_on_nodes(weights: Option<&Carried>, own: usize, (gradient, block): Terms) -> Terms {
    if weights.is_none() {
        return (gradient, block);
    }
    let width = gradient.first().map_or(0, Vec::len).max(1);
    // (B P)ᵀ, which taken twice is Pᵀ B P.
    let turned = |block: Vec<f64>| -> Vec<f64> {
        let rows: Vec<Vec<f64>> = block.chunks(width).map(|row| on_nodes(weights, own, row.to_vec())).collect();
        (0..width).flat_map(|c| rows.iter().map(move |row| row.get(c).copied().unwrap_or(0.0))).collect()
    };
    let block = block.map(|b| turned(turned(b)));
    (gradient.into_iter().map(|row| on_nodes(weights, own, row)).collect(), block)
}

/// A side of a face by its index, with its corners as [`sides`] gives them.
type Side = (usize, Vec<(usize, usize)>);

/// The sides of a linear face of `n` corners (an edge of a 2D model: its ends): the corners on
/// each, every one with its neighbour across the face.
fn sides(n: usize) -> Vec<Vec<(usize, usize)>> {
    match n {
        2 => vec![vec![(0, 1)], vec![(1, 0)]],
        3 | 4 => (0..n).map(|k| vec![(k, (k + n - 1) % n), ((k + 1) % n, (k + 2) % n)]).collect(),
        _ => Vec::new(),
    }
}

impl Fit {
    /// d_A with the share `applied` of the interference.
    pub(super) fn separation(&self, applied: f64) -> Vec<f64> {
        self.start.iter().zip(&self.growth).map(|(d, growth)| d + applied * growth).collect()
    }
}

/// A node's separation at the start and its interference, where the mesh shows the gap `drawn`.
fn law(interference: Interference, drawn: f64) -> (f64, f64) {
    match interference {
        Interference::Length(length) => (drawn, length),
        Interference::Mesh => (drawn.min(0.0), (-drawn).max(0.0)),
    }
}

/// The largest mean of the nodes' normalised gaps `gap` over a secondary face with a `pressure` at
/// all its nodes, each node counting by its share of the face's area (each face's `pairs`, its
/// nodes in `corner_index`).
pub(super) fn missing(pairs: &[Vec<Found>], corner_index: &[Vec<usize>], gap: &[Option<f64>], pressure: &[f64]) -> f64 {
    let mut largest = 0.0f64;
    for (found, corners) in pairs.iter().zip(corner_index) {
        if !corners.iter().all(|i| pressure.get(*i).is_some_and(|p| *p > 0.0)) {
            continue; // the edge of the contact: its open nodes have a gap of their own
        }
        let (mut left, mut area) = (0.0, 0.0);
        for pair in found {
            for (support, i) in pair.support.iter().zip(corners) {
                left += support * gap.get(*i).copied().flatten().unwrap_or(0.0);
                area += support;
            }
        }
        if area > 0.0 {
            largest = largest.max((left / area).abs());
        }
    }
    largest
}

impl Interface {
    /// How far a fit is from pressed in at `state`, computed with `multipliers`: the share of its
    /// interference that is missing, and with friction the largest difference of a node's pressure
    /// from the multiplier that bounds its friction, over the largest pressure (0 for any other
    /// contact).
    pub fn interference_error(&self, multipliers: &[f64], state: &State) -> f64 {
        let missing = self.fit.as_ref().filter(|f| f.size > 0.0).map_or(0.0, |f| state.missing / f.size);
        if !self.rubs_a_fit() {
            return missing;
        }
        let largest = state.pressure.iter().fold(0.0f64, |m, p| m.max(*p));
        let behind = state.pressure.iter().zip(multipliers).fold(0.0f64, |m, (p, l)| m.max((p - l).abs()));
        if largest > 0.0 { missing.max(behind / largest) } else { missing }
    }

    /// Whether friction acts on an interference fit.
    pub fn rubs_a_fit(&self) -> bool {
        self.friction.is_some() && self.fit.as_ref().is_some_and(|f| f.size > 0.0)
    }

    /// Whether every node a fit with friction presses slides at `state`: nothing holds the parts
    /// along the joint.
    pub fn slides(&self, state: &State) -> bool {
        let mut pressed = state.pressure.iter().zip(&state.slipping).filter(|(p, _)| **p > 0.0).map(|(_, slips)| *slips).peekable();
        self.rubs_a_fit() && pressed.peek().is_some() && pressed.all(|slips| slips)
    }

    /// The pressure that bounds the friction of node `i` of a fit with the penalty `eps` while the
    /// share `applied` of the interference is pressed in: the multiplier of the last augmentation,
    /// or before the first one the penalty's share of what the interference grew by since the last
    /// converged increment. `None` where neither presses (and for any other contact): the node's own.
    pub(super) fn friction_pressure(&self, i: usize, eps: f64, committed: &Committed, applied: f64) -> Option<f64> {
        let fit = self.fit.as_ref().filter(|_| self.rubs_a_fit())?;
        let multiplier = committed.multipliers.get(i).copied().unwrap_or(0.0);
        let grown = eps * (applied - committed.applied) * fit.growth.get(i).copied().unwrap_or(0.0);
        [multiplier, grown].into_iter().find(|p| *p > 0.0)
    }

    /// Look as far as the interference will press the surfaces, applied by shares in
    /// `shares` (the least and the largest), or refuse one the elements at the fit cannot take.
    pub(super) fn reach_for(&mut self, mesh: &Mesh, interference: Interference, shares: (f64, f64)) -> Result<()> {
        let zero = vec![0.0; mesh.dofs()];
        // Every overlap, however deep.
        self.allowance.deeper = f64::INFINITY;
        let pairs = self.search(mesh, &zero, PROBE_REACH, |_, _, _, found| found)?;
        let (gaps, support, corner_index) = self.sums(&pairs, &[]);
        // Only faces contributing contact pairs limit the fit at a shared node.
        let mut thinnest = vec![f64::INFINITY; self.nodes.len()];
        for ((face, found), corners) in self.secondary.iter().zip(&pairs).zip(&corner_index) {
            if found.is_empty() {
                continue;
            }
            let main = found.iter().filter_map(|p| self.main.get(p.main)).fold(f64::INFINITY, |h, m| h.min(m.thickness));
            for i in corners {
                if let Some(h) = thinnest.get_mut(*i) {
                    *h = h.min(face.thickness).min(main);
                }
            }
        }
        let share = shares.0.abs().max(shares.1.abs());
        let mut allowance = Allowance::default();
        let mut facing = false;
        for (i, ((gap, area), h)) in gaps.iter().zip(&support).zip(&thinnest).enumerate() {
            let Some(drawn) = gap.filter(|_| *area > 0.0).map(|g| g / area) else { continue };
            if drawn > *h {
                continue; // too far apart to be part of the fit
            }
            facing = true;
            let (start, growth) = law(interference, drawn);
            for (what, length) in [("the meshes overlap by", -drawn), ("the interference is", share * growth)] {
                // Negated, so that a length that is not a number is refused too.
                if !(length <= *h) {
                    return Err(Error::Invalid(format!(
                        "contact `{}`: {what} {length:.4e} m at node {}, more than the {h:.4e} m thickness of the elements there; an interference fit presses surfaces apart by less than an element (check its unit and the positions of the parts, or use thicker elements at the fit)",
                        self.name,
                        self.label(mesh, i)
                    )));
                }
            }
            for d in [drawn, start + shares.0 * growth, start + shares.1 * growth] {
                allowance.deeper = allowance.deeper.max(-d);
                allowance.around = allowance.around.max(d.abs());
            }
        }
        if !facing {
            return Err(Error::Invalid(format!(
                "contact `{}`: its surfaces do not face each other within the thickness of an element, so its interference has nothing to press together (check its sets and the positions of the parts)",
                self.name
            )));
        }
        self.allowance = allowance;
        Ok(())
    }

    /// Extending flush ends needs a geometric tolerance. A real overlap used as a load,
    /// however, is lost only when the coordinates cannot resolve it.
    fn fit_tolerances(&self, mesh: &Mesh) -> (f64, f64) {
        let places: Vec<Vec3> = self.nodes.iter().filter_map(|n| mesh.xyz.get(*n)).copied().collect();
        let farthest = places.iter().flatten().fold(0.0f64, |m, c| m.max(c.abs()));
        let roundoff = COORDINATE_ROUND_OFF * farthest;
        (ROUND_OFF * super::size(&places) + roundoff, roundoff)
    }

    /// Set the separation the fit presses the surfaces to, from the gap the mesh shows at each
    /// node ([`Interface::reach_for`] first, and in small sliding the fixed pairs).
    pub(super) fn press(mut self, mesh: &Mesh, interference: Interference, force_tolerance: f64, warnings: &mut Vec<String>) -> Result<Interface> {
        let zero = vec![0.0; mesh.dofs()];
        let (touching, roundoff) = self.fit_tolerances(mesh);
        let gap_tolerance = match interference {
            Interference::Mesh => roundoff,
            Interference::Length(_) => touching,
        };
        let mut pairs = self.pairs(mesh, &zero)?;
        let reach = self.allowance.around;
        if self.fixed.is_none() && reach > touching {
            self.carried = self.flush_ends(mesh, &pairs, reach);
            if !self.carried.is_empty() {
                pairs = self.pairs(mesh, &zero)?;
            }
        }
        let (gaps, support, _) = self.sums(&pairs, &[]);
        let nodes: Vec<Option<(f64, f64)>> = gaps
            .iter()
            .zip(&support)
            .map(|(gap, area)| {
                let drawn = gap.filter(|_| *area > 0.0).map(|g| g / area)?;
                Some(law(interference, if drawn.abs() <= gap_tolerance { 0.0 } else { drawn }))
            })
            .collect();
        let (mut area, mut mean) = (0.0, (0.0, 0.0));
        for ((start, growth), a) in nodes.iter().zip(&support).filter_map(|(n, a)| n.map(|n| (n, a))) {
            area += a;
            mean = (mean.0 + a * start, mean.1 + a * growth);
        }
        let mean = if area > 0.0 { (mean.0 / area, mean.1 / area) } else { (0.0, 0.0) };
        let size = match interference {
            Interference::Length(length) => length,
            Interference::Mesh => {
                let overlaps = || nodes.iter().flatten().map(|(_, growth)| *growth).filter(|o| *o > 0.0);
                let (least, most) = overlaps().fold((f64::INFINITY, 0.0f64), |(least, most), o| (least.min(o), most.max(o)));
                warnings.push(if most > 0.0 {
                    format!(
                        "contact `{}`: its interference is the overlap of the meshes, {least:.4e} m to {most:.4e} m at {} of its {} nodes",
                        self.name,
                        overlaps().count(),
                        self.nodes.len()
                    )
                } else {
                    format!("contact `{}`: the meshes do not overlap, so its interference is zero (give it a length)", self.name)
                });
                most
            }
        };
        let (start, growth): (Vec<f64>, Vec<f64>) = nodes.into_iter().map(|n| n.unwrap_or(mean)).unzip();
        let separates = start.iter().chain(&growth).any(|d| *d != 0.0);
        self.fit = Some(Fit { start, growth, separates, size });
        if self.rubs_a_fit() {
            self.sliding_grip = grip(force_tolerance);
        }
        Ok(self)
    }

    /// How main face `index`'s corners are carried on past the end of the fit, if they are.
    pub(super) fn carried(&self, index: usize) -> Option<&Carried> {
        self.carried.get(index)?.as_ref()
    }

    /// Per main face its corners carried on by 2 `reach` over the sides where the main surface
    /// ends and the secondary one ends within `reach` of it, in the reference configuration
    /// (`pairs`: each secondary face's overlaps there). Empty where no face is carried on.
    fn flush_ends(&self, mesh: &Mesh, pairs: &[Vec<Found>], reach: f64) -> Vec<Option<Carried>> {
        let place = |n: &usize| mesh.xyz.get(*n).copied().unwrap_or_default();
        let key = |nodes: &[usize], side: &[(usize, usize)]| -> Vec<usize> {
            let mut key: Vec<usize> = side.iter().filter_map(|(c, _)| nodes.get(*c)).copied().collect();
            key.sort_unstable();
            key
        };
        let mut shared: BTreeMap<Vec<usize>, usize> = BTreeMap::new();
        for m in &self.main {
            for side in sides(m.nodes.len()) {
                *shared.entry(key(&m.nodes, &side)).or_default() += 1;
            }
        }
        // Per main face the sides that are ends of its surface.
        let rims: Vec<Vec<Side>> = self
            .main
            .iter()
            .map(|m| sides(m.nodes.len()).into_iter().enumerate().filter(|(_, side)| shared.get(&key(&m.nodes, side)) == Some(&1)).collect())
            .collect();
        if rims.iter().all(Vec::is_empty) {
            return Vec::new();
        }
        // The secondary nodes around each: a face whose neighbour goes on past an end does not
        // end there.
        let mut around: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for f in &self.secondary {
            for n in &f.nodes {
                around.entry(*n).or_default().extend(&f.nodes);
            }
        }
        // Per main face and side, how far the secondary surface goes past it.
        let mut past: Vec<[f64; 4]> = vec![[f64::NEG_INFINITY; 4]; self.main.len()];
        for (f, found) in self.secondary.iter().zip(pairs) {
            if found.iter().all(|pair| rims.get(pair.main).is_none_or(Vec::is_empty)) {
                continue;
            }
            let xs: Vec<Vec3> = f.nodes.iter().map(place).collect();
            let Some(along) = area_of(f.extent, &xs).and_then(unit) else { continue };
            let near: Vec<Vec3> = f.nodes.iter().filter_map(|n| around.get(n)).flatten().map(place).collect();
            for pair in found {
                let (Some(m), Some(rim), Some(past)) = (self.main.get(pair.main), rims.get(pair.main), past.get_mut(pair.main)) else { continue };
                let xm: Vec<Vec3> = m.nodes.iter().map(place).collect();
                let Some(normal) = area_of(m.extent, &xm).and_then(unit) else { continue };
                for (s, side) in rim {
                    let (Some((at, out)), Some(past)) = (outward(&xm, side, normal), past.get_mut(*s)) else { continue };
                    for x in &near {
                        // Projected on the main face along the secondary one's normal.
                        let d = sub(*x, at);
                        let height = dot(d, normal) / dot(along, normal);
                        *past = past.max(dot(d, out) - height * dot(along, out));
                    }
                }
            }
        }
        let carried = |(m, rim): (&super::Face, &Vec<Side>), past: &[f64; 4]| {
            let mut weights: Carried = std::array::from_fn(|i| std::array::from_fn(|j| f64::from(u8::from(i == j))));
            let mut any = false;
            for (s, side) in rim {
                if !past.get(*s).is_some_and(|past| past.abs() <= reach) {
                    continue;
                }
                for (corner, across) in side {
                    let (Some(a), Some(b)) = (m.nodes.get(*corner), m.nodes.get(*across)) else { continue };
                    let length = norm(sub(place(a), place(b)));
                    if let Some(row) = weights.get_mut(*corner).filter(|_| length > 0.0) {
                        let share = 2.0 * reach / length;
                        row[*corner] += share;
                        row[*across] -= share;
                        any = true;
                    }
                }
            }
            any.then_some(weights)
        };
        let all: Vec<Option<Carried>> = self.main.iter().zip(&rims).zip(&past).map(|(face, past)| carried(face, past)).collect();
        if all.iter().any(Option::is_some) { all } else { Vec::new() }
    }
}

/// A point on a side of a face with corners `x` and unit normal `normal`, and the unit direction
/// out of the face there.
fn outward(x: &[Vec3], side: &[(usize, usize)], normal: Vec3) -> Option<(Vec3, Vec3)> {
    let (corner, across) = side.first()?;
    let (at, inside) = (*x.get(*corner)?, *x.get(*across)?);
    let away = sub(at, inside);
    let out = match side.get(1) {
        None => unit(away)?,
        Some((next, _)) => {
            let out = unit(cross(sub(*x.get(*next)?, at), normal))?;
            if dot(out, away) < 0.0 { out.map(|c| -c) } else { out }
        }
    };
    Some((at, out))
}
