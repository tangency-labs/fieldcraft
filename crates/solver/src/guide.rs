//! The mode of a port with more than one medium behind its faces, such as a shielded microstrip
//! line's (docs/rfc/0001-phase3-driven.md §3.3): the 2D eigenproblem of docs/rfc/0001-electromagnetics.md §3.4.
//!
//! **Problem.** A line uniform along z carries E = (e_t + ẑ e_z) e^{−jβz}. Where its media differ
//! across the section the mode has a field along the line, e_z = j w with e_t and w real in a
//! lossless line, and β is not proportional to the frequency. With W and v the test functions of
//! e_t and w, both zero along conductors, curl (1/μᵣ) curl E = k₀² εᵣ E is
//!
//! ∫ ν (∇ₜ × e_t) · (∇ₜ × W) + ν (β e_t + ∇w) · (β W + ∇v) dS = k₀² ∫ ε (e_t · W + w v) dS,
//!
//! ν = 1/μᵣ: e_t on edge elements and w on nodal ones of the same triangles (J.-F. Lee, D.-K. Sun,
//! Z. J. Cendes, *Full-wave analysis of dielectric waveguides using tangential vector finite
//! elements*, IEEE Trans. Microwave Theory Tech. 39(8):1262–1271, 1991). The edge elements are the
//! traces of the tetrahedra's, of their order, and w has their order too, so that they hold ∇w.
//!
//! **Eigenvalue.** Solved for β² at a given k₀, as in the paper, the pencil has no definite matrix. For k₀² at a given β
//! it has: S(β) x = k₀² M x, S positive semidefinite and M positive definite, which the Lanczos method of
//! [`crate::eigen`] takes. So the mode at k₀ is the β at which the lowest eigenvalue λ(β) but zero is k₀².
//! Zero's eigenvectors are the fields with β e_t = −∇w, which have no curl.
//!
//! **Bounds.** With κ the largest εᵣ μᵣ bound max ε / min ν of the section, λ(β) ≥ β²/κ: replacing the media by uniform ones of min ν
//! and max ε lowers every Rayleigh quotient and keeps the null space, and a uniform guide has λ = (β² + k_c²)/κ. So
//! the largest β at k₀ is at most k₀ √κ, where the search starts, and a shift of half of β²/κ lies between zero and λ(β).
//!
//! **Search.** Newton's method on λ(β) = k₀² in t = β², with the slope of a simple eigenvalue
//! dλ/dt = ∫ ν e_t · (e_t + ∇w/β) dS for ∫ ε (e_t² + w²) dS = 1 (the derivative of xᵀ S x, x held), halving
//! the bracket where a step would leave it.
//!
//! **Power.** Faraday's law gives h_t × ẑ = (β e_t − j ∇e_z) ν / (ω μ₀) = β g / (ω μ₀), g = ν (e_t + ∇w/β). The mode
//! is scaled to ∫ e_t · g dS = 1, which is the slope above: a wave of amplitude a carries
//! |a|² β / (2 ω μ₀), and a mode of negative slope would carry its power against its phase (refused).
//! Modes of one β-spectrum are orthogonal in ∫ e_t × h_t' · ẑ dS in a lossless line (R. E. Collin,
//! *Field Theory of Guided Waves*, 2nd ed., IEEE Press 1991), so g projects a field on the mode.
//!
//! **Cutoffs.** At β = 0 the problem falls apart into e_t alone, equivalent to −∇ · (1/ε) ∇h = k₀² μ h
//! with ∂h/∂n = 0 on the conductors (but its zero), and w alone, −∇ · ν ∇w = k₀² ε w with w = 0 there. A section with
//! a strip inside its shield has a mode without cutoff besides. They are found on quadratic triangles, from above.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_fem::frame::{Vec3, add, cross, dot, scale, sub};
use fieldcraft_fem::quadrature::Rule;

use crate::analysis::{TOLERANCE, factor_symmetric, lanczos_basis};
use crate::cavity::{SPEED_OF_LIGHT, factor_error, restrict};
use crate::cholesky::FactorError;
use crate::eigen::{Operator, Wanted, lanczos};
use crate::ldlt::{Kind, Symmetric};
use crate::ordering::fill_reducing_order;
use crate::sparse::{Csr, NodeGraph, add_dofs};
use crate::tem::{
    FunctionSite, SectionSystem, Triangle, conductors, edge_triangles, lagrange_functions, open_along_conductors, split_shield, zero_matrix,
};
use crate::{Error, Limits, Result};

/// The most steps of the search for β: more than bisection needs to reach [`TOLERANCE`].
const MAX_STEPS: usize = 60;

/// An unknown of a section: of an edge element function of e_t or of a nodal one of w.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Unknown {
    /// λ_a ∇λ_b − λ_b ∇λ_a of the edge a < b.
    Whitney([u32; 2]),
    /// ∇(λ_a λ_b) (order 2).
    Gradient([u32; 2]),
    /// λ_a w_bc and λ_b w_ca of the triangle a < b < c (order 2).
    Face([u32; 3], usize),
    /// w's function of a node, or of an edge's middle (order 2).
    Along(FunctionSite),
}

/// One function at a point: its part across the line, the curl of that, and its part along the
/// line with its gradient.
#[derive(Clone, Copy, Default)]
struct Value {
    across: Vec3,
    curl: Vec3,
    along: f64,
    slope: Vec3,
}

/// A triangle with its corners by ascending label, as the tetrahedra's functions have them.
struct Element {
    labels: [u32; 3],
    area: f64,
    gradients: [Vec3; 3],
    /// 1/μᵣ and εᵣ.
    medium: [f64; 2],
    /// For each corner of the triangle given, its place here.
    places: [usize; 3],
}

impl Element {
    fn new(t: &Triangle, medium: [f64; 2]) -> Result<Element> {
        let mut corners: [(u32, usize); 3] = [0, 1, 2].map(|i| (t.labels[i], i));
        corners.sort_unstable();
        let mut places = [0; 3];
        for (at, (_, i)) in corners.iter().enumerate() {
            places[*i] = at;
        }
        let sorted = Triangle { labels: corners.map(|c| c.0), corners: corners.map(|c| t.corners[c.1]) };
        let (area, gradients) = sorted.gradients()?;
        Ok(Element { labels: sorted.labels, area, gradients, medium, places })
    }

    fn unknowns(&self, degree: u8) -> Vec<Unknown> {
        let [a, b, c] = self.labels;
        let edges = [[a, b], [b, c], [a, c]];
        let mut out: Vec<Unknown> = edges.map(Unknown::Whitney).to_vec();
        if degree == 2 {
            out.extend(edges.map(Unknown::Gradient));
            out.extend([0, 1].map(|which| Unknown::Face(self.labels, which)));
        }
        out.extend(self.labels.map(|n| Unknown::Along([n, n])));
        if degree == 2 {
            out.extend(edges.map(Unknown::Along));
        }
        out
    }

    /// The functions at area coordinates `l`, in the order of [`Element::unknowns`].
    fn values(&self, degree: u8, l: [f64; 3]) -> Vec<Value> {
        let g = &self.gradients;
        let whitney = |i: usize, j: usize| sub(scale(g[j], l[i]), scale(g[i], l[j]));
        let twist = |i: usize, j: usize| scale(cross(g[i], g[j]), 2.0);
        let edges = [(0, 1), (1, 2), (0, 2)];
        let across = |across: Vec3, curl: Vec3| Value { across, curl, ..Value::default() };
        let mut out: Vec<Value> = edges.map(|(i, j)| across(whitney(i, j), twist(i, j))).to_vec();
        if degree == 2 {
            out.extend(edges.map(|(i, j)| across(add(scale(g[j], l[i]), scale(g[i], l[j])), [0.0; 3])));
            // curl (λ_i w_jk) = ∇λ_i × w_jk + λ_i curl w_jk.
            out.extend([(0, 1, 2), (1, 2, 0)].map(|(i, j, k)| {
                let w = whitney(j, k);
                across(scale(w, l[i]), add(cross(g[i], w), scale(twist(j, k), l[i])))
            }));
        }
        out.extend(lagrange_functions(degree, l, g).into_iter().map(|(along, slope)| Value { along, slope, ..Value::default() }));
        out
    }
}

/// A port's section of more than one medium in a closed shield, with one conductor inside it or
/// none.
pub(crate) struct Section {
    /// The port's, for messages.
    name: String,
    degree: u8,
    elements: Vec<Element>,
    /// Each element's unknowns among the free ones; `None` for one held on a conductor.
    places: Vec<Vec<Option<usize>>>,
    /// S(β) = `curl` + β `mixed` + β² `across` on the free unknowns, and M.
    curl: Csr,
    mixed: Csr,
    across: Csr,
    mass: Csr,
    /// κ = max ε / min ν.
    kappa: f64,
    /// The corners on the conductor inside the shield, if there is one.
    strip: Option<BTreeSet<u32>>,
    /// The k₀² from which the mode and the next one propagate, 1/m²; 0 for a strip's mode.
    pub(crate) cutoff2: f64,
    pub(crate) next_cutoff2: f64,
}

/// A mode at one frequency.
pub(crate) struct GuideMode {
    /// The propagation constant, 1/m.
    pub(crate) beta: f64,
    /// g = ν (e_t + ∇w/β) on each triangle, scaled to ∫ e_t · g dS = 1: by its values at the corners and the
    /// middles of the edges ab, bc and ac, between which it is quadratic ([`quadratic`]).
    pub(crate) field: Vec<[Vec3; 6]>,
}

/// The value at area coordinates `l` of what is quadratic on a triangle, from its values at the
/// corners and the middles of ab, bc and ac.
pub(crate) fn quadratic(values: &[Vec3; 6], l: [f64; 3]) -> Vec3 {
    lagrange_functions(2, l, &[[0.0; 3]; 3]).iter().zip(values).fold([0.0; 3], |sum, ((n, _), v)| add(sum, scale(*v, *n)))
}

impl Section {
    /// The section that `triangles` of the plane normal to `axis` tile, `media` their (1/μᵣ, εᵣ), from the
    /// edges on conductors (`on_conductor`, by an edge's sorted labels).
    pub(crate) fn new(
        name: &str,
        triangles: &[Triangle],
        media: &[[f64; 2]],
        axis: usize,
        on_conductor: impl Fn([u32; 2]) -> bool,
        degree: u8,
        limits: &Limits,
    ) -> Result<Section> {
        let edges = edge_triangles(triangles);
        if edges.values().any(|on| on.len() > 2) {
            return Err(Error::NotSupported(format!("port `{name}`: its faces overlap (an edge on more than two of them)")));
        }
        if edges.iter().any(|(e, on)| on.len() == 1 && !on_conductor(*e)) {
            return Err(Error::NotSupported(format!(
                "port `{name}`: more than one material behind its faces, and a rim of them is not on a conductor (a perfect_conductor or conductor boundary condition); such a port needs a closed shield round it, for now"
            )));
        }
        let Some(opened) = open_along_conductors(triangles, &edges, &on_conductor)? else {
            return Err(Error::NotSupported(format!(
                "port `{name}`: its faces are in separate parts, or conductors cut them into some; give each part a port of its own"
            )));
        };
        let positions: BTreeMap<u32, Vec3> = triangles.iter().flat_map(|t| t.labels.into_iter().zip(t.corners)).collect();
        let conductors = conductors(&edges, &on_conductor);
        let held: BTreeSet<FunctionSite> = conductors.iter().flatten().copied().collect();
        let (_, inside) = split_shield(name, conductors, &positions, (axis + 1) % 3)?;
        let strip = match inside.as_slice() {
            [] => None,
            [strip] => Some(strip.iter().filter(|[a, b]| a == b).map(|[a, _]| *a).collect()),
            more => {
                return Err(Error::NotSupported(format!(
                    "port `{name}`: more than one material behind its faces and {} conductors inside its shield (one at most, for now)",
                    more.len()
                )));
            }
        };

        // The cutoffs, on faces cut open along the conductors for h, which differs across them.
        let (least_nu, most_nu) = media.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), [nu, _]| (lo.min(*nu), hi.max(*nu)));
        let (least_eps, most_eps) = media.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), [_, eps]| (lo.min(*eps), hi.max(*eps)));
        let kappa = most_eps / least_nu;
        if !(kappa.is_finite() && kappa > 0.0 && least_eps > 0.0 && most_nu.is_finite()) {
            return Err(Error::Invalid(format!("port `{name}`: the materials behind its faces are too extreme")));
        }
        let h_weights: Vec<[f64; 2]> = media.iter().map(|[nu, eps]| [1.0 / eps, 1.0 / nu]).collect();
        let h = SectionSystem::weighted(&opened, &h_weights, 2)?.lowest(&BTreeSet::new(), 3, 1.0 / kappa, limits)?;
        let w = SectionSystem::weighted(triangles, media, 2)?.lowest(&held, 2, 1.0 / kappa, limits)?;
        let mut cutoffs: Vec<f64> = h.into_iter().skip(1).chain(w).collect();
        cutoffs.sort_by(f64::total_cmp);
        let at = |i: usize| cutoffs.get(i).copied().ok_or_else(|| Error::NotConverged(format!("port `{name}`: its next mode was not found")));
        let (cutoff2, next_cutoff2) = if strip.is_some() { (0.0, at(0)?) } else { (at(0)?, at(1)?) };

        // The unknowns and their places: the corners' and edges' middles, and the triangles' centres.
        let elements = triangles.iter().zip(media).map(|(t, medium)| Element::new(t, *medium)).collect::<Result<Vec<_>>>()?;
        let middle = |[a, b]: [u32; 2]| {
            let at = |n: u32| positions.get(&n).copied().unwrap_or([0.0; 3]);
            scale(add(at(a), at(b)), 0.5)
        };
        let mut free: BTreeMap<Unknown, Vec3> = BTreeMap::new();
        for e in &elements {
            for unknown in e.unknowns(degree) {
                let point = match unknown {
                    Unknown::Whitney(site) | Unknown::Gradient(site) | Unknown::Along(site) if held.contains(&site) => continue,
                    Unknown::Whitney(site) | Unknown::Gradient(site) | Unknown::Along(site) => middle(site),
                    Unknown::Face([a, b, c], _) => scale(add(scale(middle([a, b]), 2.0), middle([c, c])), 1.0 / 3.0),
                };
                free.insert(unknown, point);
            }
        }
        let index: BTreeMap<Unknown, usize> = free.keys().enumerate().map(|(i, u)| (*u, i)).collect();
        let mut places: Vec<Vec<Option<usize>>> =
            elements.iter().map(|e| e.unknowns(degree).iter().map(|u| index.get(u).copied()).collect()).collect();
        let graph = NodeGraph::new(free.len(), places.iter().map(|p| p.iter().flatten().copied().collect::<Vec<_>>()));
        let [mut curl, mut mixed, mut across, mut mass] = std::array::from_fn(|_| zero_matrix(&graph));
        // Exact for polynomials of degree 4, those of the matrices at order 2.
        let rule = Rule::TriConical(3).points();
        for (e, places) in elements.iter().zip(&places) {
            let kept: Vec<(usize, usize)> = places.iter().enumerate().filter_map(|(k, p)| Some((k, (*p)?))).collect();
            let size = kept.len() * kept.len();
            let [mut ce, mut xe, mut ae, mut me] = std::array::from_fn(|_| vec![0.0; size]);
            let [nu, eps] = e.medium;
            for q in &rule {
                let values = e.values(degree, [1.0 - q.xi[0] - q.xi[1], q.xi[0], q.xi[1]]);
                let values: Vec<Value> = kept.iter().filter_map(|(k, _)| values.get(*k).copied()).collect();
                // The rule's weights sum to the reference triangle's area, 1/2.
                let weight = 2.0 * q.weight * e.area;
                let pairs = values.iter().flat_map(|a| values.iter().map(move |b| (a, b)));
                for ((((c, x), a), m), (p, q)) in ce.iter_mut().zip(&mut xe).zip(&mut ae).zip(&mut me).zip(pairs) {
                    *c += weight * nu * (dot(p.curl, q.curl) + dot(p.slope, q.slope));
                    *x += weight * nu * (dot(p.across, q.slope) + dot(p.slope, q.across));
                    *a += weight * nu * dot(p.across, q.across);
                    *m += weight * eps * (dot(p.across, q.across) + p.along * q.along);
                }
            }
            let dofs: Vec<usize> = kept.iter().map(|(_, d)| *d).collect();
            for (matrix, element) in [(&mut curl, &ce), (&mut mixed, &xe), (&mut across, &ae), (&mut mass, &me)] {
                add_dofs(matrix, &dofs, element)?;
            }
        }
        // All in a fill-reducing order, which the factors keep.
        let points: Vec<Vec3> = free.into_values().collect();
        let order = fill_reducing_order(&points, &graph.adjacency);
        let mut row = vec![0; order.len()];
        for (new, old) in order.iter().enumerate() {
            if let Some(r) = row.get_mut(*old) {
                *r = new;
            }
        }
        for place in places.iter_mut().flatten().flatten() {
            *place = row.get(*place).copied().unwrap_or(0);
        }
        let [curl, mixed, across, mass] = [curl, mixed, across, mass].map(|a| restrict(&a, &order));
        Ok(Section { name: name.to_owned(), degree, elements, places, curl, mixed, across, mass, kappa, strip, cutoff2, next_cutoff2 })
    }

    /// Whether a conductor lies inside the shield.
    pub(crate) fn has_strip(&self) -> bool {
        self.strip.is_some()
    }

    /// The mode of the largest β at `k0`, above its cutoff.
    pub(crate) fn mode(&self, k0: f64, limits: &Limits) -> Result<GuideMode> {
        let target = k0 * k0;
        let (mut low, mut high) = (0.0, target * self.kappa);
        let mut t = high;
        for _ in 0..MAX_STEPS {
            fieldcraft_model::progress::check()?;
            let beta = t.sqrt();
            let (value, x) = self.lowest(beta, limits)?;
            let mut image = vec![0.0; x.len()];
            let mut form = |a: &Csr| -> f64 {
                a.mul(&x, &mut image);
                x.iter().zip(&image).map(|(x, y)| x * y).sum()
            };
            // xᵀ M x is 1, and xᵀ `mixed` x is 2 ∫ ν e_t · ∇w dS.
            let slope = form(&self.across) + form(&self.mixed) / (2.0 * beta);
            if !(slope.is_finite() && slope > 0.0) {
                return Err(Error::NotSupported(format!(
                    "port `{}`: its mode carries its power against its phase (a backward wave), which the port does not absorb",
                    self.name
                )));
            }
            let next = t - (value - target) / slope;
            // What rounding leaves of the value, and so of t: the terms of ∇ₜ × e_t, of the size 1/h², cancel
            // to k₀².
            let rounding = f64::EPSILON * self.size(beta, &x) / slope;
            if !(rounding <= TOLERANCE.sqrt() * t) {
                return Err(self.too_low(k0));
            }
            if (next - t).abs() <= (TOLERANCE * t).max(rounding) {
                return Ok(GuideMode { beta, field: self.field(&x, beta, slope)? });
            }
            if value > target {
                high = t;
            } else {
                low = t;
            }
            t = if next > low && next < high { next } else { 0.5 * (low + high) };
        }
        Err(Error::NotConverged(format!("port `{}`: its mode's propagation constant was not found in {MAX_STEPS} steps", self.name)))
    }

    /// Σ |x_i| |S(β)_ij| |x_j|, which bounds the terms of xᵀ S x.
    fn size(&self, beta: f64, x: &[f64]) -> f64 {
        let of = |a: &Csr| -> f64 {
            let row = |(i, xi): (usize, &f64)| -> f64 {
                let (columns, values) = a.row(i);
                xi.abs() * columns.iter().zip(values).filter_map(|(c, v)| Some(v.abs() * x.get(*c)?.abs())).sum::<f64>()
            };
            x.iter().enumerate().map(row).sum()
        };
        of(&self.curl) + beta * of(&self.mixed) + beta * beta * of(&self.across)
    }

    /// The lowest eigenvalue but zero of S(β) x = λ M x, and its vector with xᵀ M x = 1.
    fn lowest(&self, beta: f64, limits: &Limits) -> Result<(f64, Vec<f64>)> {
        let shift = 0.5 * beta * beta / self.kappa;
        let s = self.curl.add_scaled(beta, &self.mixed)?.add_scaled(beta * beta, &self.across)?;
        let factor = factor_symmetric(&s.add_scaled(-shift, &self.mass)?, limits, Kind::Auto).map_err(|e| match e {
            // The shift is no eigenvalue, so only rounding makes the matrix singular.
            FactorError::Singular { .. } | FactorError::NotPositiveDefinite { .. } => self.too_low(beta / self.kappa.sqrt()),
            e => factor_error(e),
        })?;
        let wanted = Wanted { count: 1, min: shift, max: f64::INFINITY };
        // A block of two: the mode, and one nearly degenerate with it.
        let op = Shifted { mass: &self.mass, factor };
        let pairs = lanczos(&op, shift, wanted, 2, lanczos_basis(limits, self.mass.n), TOLERANCE)?;
        pairs.values.into_iter().zip(pairs.vectors).next().ok_or_else(|| Error::NotConverged(format!("port `{}`: its mode was not found", self.name)))
    }

    /// g of the eigenvector `x`, `power` its ∫ e_t · g dS. It points from the strip to the shield; without a strip
    /// its mean ∫ ε e_t dS points along the axis it is longest on.
    fn field(&self, x: &[f64], beta: f64, power: f64) -> Result<Vec<[Vec3; 6]>> {
        const POINTS: [[f64; 3]; 6] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5]];
        let rule = Rule::TriConical(3).points();
        let (mut charge, mut mean) = (0.0, [0.0; 3]);
        let mut field = Vec::with_capacity(self.elements.len());
        for (e, places) in self.elements.iter().zip(&self.places) {
            let [nu, eps] = e.medium;
            // e_t and ∇w at area coordinates of the sorted corners.
            let at = |l: [f64; 3]| -> (Vec3, Vec3) {
                places.iter().zip(e.values(self.degree, l)).fold(([0.0; 3], [0.0; 3]), |(et, slope), (place, v)| {
                    let c = place.and_then(|p| x.get(p)).copied().unwrap_or(0.0);
                    (add(et, scale(v.across, c)), add(slope, scale(v.slope, c)))
                })
            };
            let lift = e.labels.iter().zip(&e.gradients).filter(|(n, _)| self.strip.as_ref().is_some_and(|s| s.contains(n)));
            let lift = lift.fold([0.0; 3], |sum, (_, g)| add(sum, *g));
            for q in &rule {
                let d = scale(at([1.0 - q.xi[0] - q.xi[1], q.xi[0], q.xi[1]]).0, 2.0 * q.weight * e.area * eps);
                // The strip's charge: the flux of ε e_t against a potential of 1 on it alone.
                charge -= dot(d, lift);
                mean = add(mean, d);
            }
            field.push(POINTS.map(|l| {
                let (et, slope) = at(std::array::from_fn(|k| e.places.iter().position(|p| *p == k).and_then(|i| l.get(i)).copied().unwrap_or(0.0)));
                scale(add(et, scale(slope, 1.0 / beta)), nu / power.sqrt())
            }));
        }
        let side = if self.strip.is_some() {
            charge
        } else {
            // A tie goes to the first axis, whatever the rounding.
            mean.iter().copied().fold(0.0, |most: f64, m| if m.abs() > most.abs() * (1.0 + TOLERANCE) { m } else { most })
        };
        if side < 0.0 {
            field.iter_mut().flatten().flatten().for_each(|v| *v = -*v);
        }
        if !field.iter().flatten().flatten().all(|v| v.is_finite()) {
            return Err(Error::Internal(format!("port `{}`: its mode is not finite", self.name)));
        }
        Ok(field)
    }

    /// The refusal of a k₀ so small that rounding hides it in the matrices.
    fn too_low(&self, k0: f64) -> Error {
        let hz = k0 * SPEED_OF_LIGHT / (2.0 * std::f64::consts::PI);
        Error::Invalid(format!(
            "port `{}`: at about {hz:.3e} Hz the wavelength is so long against the elements on its faces that rounding hides its mode's propagation constant; raise the sweep's lowest frequency or mesh the port coarser",
            self.name
        ))
    }
}

/// (S − σM)⁻¹ M of a section.
struct Shifted<'a> {
    mass: &'a Csr,
    factor: Symmetric,
}

impl Operator for Shifted<'_> {
    fn n(&self) -> usize {
        self.mass.n
    }

    fn mass(&self, x: &[f64], y: &mut [f64]) {
        self.mass.mul(x, y);
    }

    fn solve(&self, x: &mut [f64]) -> Result<()> {
        self.factor.solve(x)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    /// The plane z = 0 over `xs` × `ys`, each cell cut in two, with each triangle's medium by its centre.
    fn section(xs: &[f64], ys: &[f64], medium: impl Fn(f64, f64) -> [f64; 2]) -> (Vec<Triangle>, Vec<[f64; 2]>) {
        let node = |i: usize, j: usize| ((1 + i + xs.len() * j) as u32, [xs[i], ys[j], 0.0]);
        let mut out = (Vec::new(), Vec::new());
        for i in 0..xs.len() - 1 {
            for j in 0..ys.len() - 1 {
                let (p, q, r, s) = (node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1));
                for t in [[p, q, r], [p, r, s]] {
                    let centre: [f64; 3] = std::array::from_fn(|d| t.iter().map(|x| x.1[d]).sum::<f64>() / 3.0);
                    out.0.push(Triangle { labels: t.map(|x| x.0), corners: t.map(|x| x.1) });
                    out.1.push(medium(centre[0], centre[1]));
                }
            }
        }
        out
    }

    fn cells(n: usize, length: f64) -> Vec<f64> {
        (0..=n).map(|i| length * i as f64 / n as f64).collect()
    }

    /// Whether an edge lies on the rim, or on the strip from `strip[0]` to `strip[1]` at the height `strip[2]`.
    fn metal<'a>(t: &[Triangle], xs: &'a [f64], ys: &'a [f64], strip: Option<[f64; 3]>) -> impl Fn([u32; 2]) -> bool + 'a {
        let at: BTreeMap<u32, Vec3> = t.iter().flat_map(|t| t.labels.into_iter().zip(t.corners)).collect();
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9 * xs[xs.len() - 1];
        move |e| {
            let [p, q] = e.map(|n| at[&n]);
            let on = |d: usize, v: f64| near(p[d], v) && near(q[d], v);
            let inside = |x: f64| strip.is_some_and(|[from, to, _]| x > from && x < to);
            on(0, 0.0)
                || on(0, xs[xs.len() - 1])
                || on(1, 0.0)
                || on(1, ys[ys.len() - 1])
                || (strip.is_some_and(|s| on(1, s[2])) && inside(0.5 * (p[0] + q[0])))
        }
    }

    fn solve(xs: &[f64], ys: &[f64], strip: Option<[f64; 3]>, degree: u8, medium: impl Fn(f64, f64) -> [f64; 2]) -> Section {
        let (t, media) = section(xs, ys, medium);
        let on = metal(&t, xs, ys, strip);
        Section::new("p", &t, &media, 2, on, degree, &Limits::default()).unwrap()
    }

    fn k0(hz: f64) -> f64 {
        2.0 * PI * hz / SPEED_OF_LIGHT
    }

    /// β of the dominant mode of a guide a × b with a slab of `eps` on its floor up to d: the root of
    /// (k₁/ε) tan(k₁ d) + k₂ tan(k₂ (b − d)) = 0, k₁² = ε k₀² − (π/a)² − β² and k₂² = k₀² − (π/a)² − β²
    /// (R. F. Harrington, *Time-Harmonic Electromagnetic Fields*, McGraw-Hill 1961, §4-6), by bisection
    /// where k₁ is real and k₂ imaginary.
    fn slab_beta([a, b, d]: [f64; 3], eps: f64, k0: f64) -> f64 {
        let across = (PI / a) * (PI / a);
        let f = |t: f64| {
            let (k1, k2) = ((eps * k0 * k0 - across - t).sqrt(), (across + t - k0 * k0).sqrt());
            k1 / eps * (k1 * d).tan() - k2 * (k2 * (b - d)).tanh()
        };
        let (mut lo, mut hi) = ((k0 * k0 - across).max(0.0), eps * k0 * k0 - across);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if f(mid) > 0.0 { lo = mid } else { hi = mid }
        }
        lo.sqrt()
    }

    const GUIDE: [f64; 3] = [0.02, 0.01, 0.004];

    fn slab(n: usize, degree: u8) -> Section {
        let [a, b, d] = GUIDE;
        solve(&cells(2 * n, a), &cells(5 * n, b), None, degree, move |_, y| [1.0, if y < d { 4.0 } else { 1.0 }])
    }

    /// The exact β at 8, 10 and 12 GHz (#2454), and the errors' rates h² and h⁴.
    #[test]
    fn a_partly_filled_guide_has_its_exact_beta() {
        for (hz, beta) in [(8e9, 155.262), (10e9, 252.566), (12e9, 353.137)] {
            assert!((slab_beta(GUIDE, 4.0, k0(hz)) - beta).abs() < 5e-4, "{}", slab_beta(GUIDE, 4.0, k0(hz)));
        }
        for (degree, rate, sizes) in [(1, 2.0, [4, 8, 16]), (2, 4.0, [2, 4, 8])] {
            let errors = sizes.map(|n| {
                let section = slab(n, degree);
                [8e9, 10e9, 12e9].map(|hz| section.mode(k0(hz), &Limits::default()).unwrap().beta / slab_beta(GUIDE, 4.0, k0(hz)) - 1.0)
            });
            for i in 0..3 {
                let measured = (errors[1][i] / errors[2][i]).abs().log2();
                assert!(measured > rate - 0.3, "order {degree}: {errors:?}");
            }
        }
    }

    const BOX: [f64; 2] = [0.01, 0.006];
    /// From, to and height.
    const STRIP: [f64; 3] = [0.0045, 0.0055, 0.001];

    fn microstrip_rows(n: usize) -> Vec<f64> {
        cells(2 * n, 0.001).into_iter().chain(cells(5 * n, 0.005).into_iter().skip(1).map(|y| 0.001 + y)).collect()
    }

    /// A strip 1 mm wide on a substrate 1 mm high and of `eps`, in a shield 10 mm by 6 mm.
    fn microstrip(n: usize, degree: u8, eps: f64) -> Section {
        solve(&cells(20 * n, BOX[0]), &microstrip_rows(n), Some(STRIP), degree, move |_, y| [1.0, if y < STRIP[2] { eps } else { 1.0 }])
    }

    fn slowing(section: &Section, hz: f64) -> f64 {
        (section.mode(k0(hz), &Limits::default()).unwrap().beta / k0(hz)).powi(2)
    }

    /// At low frequency (β/k₀)² = C/C₀, the strip's capacitances with the substrate and without it,
    /// each ∫ ε |∇φ|² dS of the static potential (D. M. Pozar, *Microwave Engineering*, 4th ed., Wiley 2012, §3.8). It
    /// departs from that as f².
    #[test]
    fn a_microstrip_is_quasi_static_at_low_frequency() {
        for degree in [1, 2] {
            let (xs, ys) = (cells(20, BOX[0]), microstrip_rows(1));
            let capacitance = |eps: f64| {
                let (t, _) = section(&xs, &ys, |_, _| [1.0; 2]);
                let on = metal(&t, &xs, &ys, Some(STRIP));
                let edges = edge_triangles(&t);
                let positions = t.iter().flat_map(|t| t.labels.into_iter().zip(t.corners)).collect();
                let (shield, inside) = split_shield("p", conductors(&edges, &on), &positions, 0).unwrap();
                let weights: Vec<[f64; 2]> =
                    t.iter().map(|t| if t.corners.iter().map(|c| c[1]).sum::<f64>() / 3.0 < STRIP[2] { [eps, 1.0] } else { [1.0; 2] }).collect();
                SectionSystem::weighted(&t, &weights, degree).unwrap().energy(&inside[0], &shield, &Limits::default()).unwrap()
            };
            let fixed = capacitance(4.0) / capacitance(1.0);
            let section = microstrip(1, degree, 4.0);
            assert_eq!(section.cutoff2, 0.0);
            let excess = [1e7, 1e8, 1e9].map(|hz| slowing(&section, hz) / fixed - 1.0);
            assert!(excess[0].abs() < 1e-6, "{excess:?}");
            assert!((excess[2] / excess[1] - 100.0).abs() < 2.0, "{excess:?}");
            assert!(slowing(&section, 1e10) > slowing(&section, 1e9));
        }
    }

    /// The field g of a mode points from the strip to the shield at each frequency, holds ∫ e_t · g dS = 1 and is that of the
    /// uniform line when the media are one.
    #[test]
    fn one_medium_gives_the_tem_mode() {
        for degree in [1, 2] {
            let section = microstrip(1, degree, 1.0);
            for hz in [1e8, 1e9, 1e10] {
                let mode = section.mode(k0(hz), &Limits::default()).unwrap();
                assert!((mode.beta / k0(hz) - 1.0).abs() < 1e-7, "{}", mode.beta / k0(hz));
                // With ν = 1 and w = 0, g = e_t, so ∫ g² = 1.
                let (t, _) = self::section(&cells(20, BOX[0]), &microstrip_rows(1), |_, _| [1.0; 2]);
                let square: f64 = Rule::TriConical(3)
                    .points()
                    .iter()
                    .flat_map(|q| t.iter().zip(&mode.field).map(move |(t, f)| (q, t, f)))
                    .map(|(q, t, f)| {
                        let g = quadratic(f, [1.0 - q.xi[0] - q.xi[1], q.xi[0], q.xi[1]]);
                        2.0 * q.weight * t.gradients().unwrap().0 * dot(g, g)
                    })
                    .sum();
                assert!((square - 1.0).abs() < 1e-6, "{square}");
                // Below the strip's middle the field points down.
                let below = t.iter().zip(&mode.field).find(|(t, _)| t.corners.iter().all(|c| near(c[0], 0.005, 6e-4) && c[1] < 0.00101)).unwrap();
                assert!(quadratic(below.1, [1.0 / 3.0; 3])[1] < 0.0);
            }
        }
    }

    fn near(a: f64, b: f64, by: f64) -> bool {
        (a - b).abs() < by
    }

    #[test]
    fn a_frequency_lost_in_rounding_is_refused() {
        let message = microstrip(1, 2, 4.0).mode(k0(1e4), &Limits::default()).err().map(|e| e.to_string()).unwrap_or_default();
        assert!(message.contains("port `p`") && message.contains("rounding hides"), "{message}");
    }

    #[test]
    fn a_second_strip_and_an_open_rim_are_refused() {
        let (xs, ys) = (cells(20, BOX[0]), microstrip_rows(1));
        let (t, media) = section(&xs, &ys, |_, y| [1.0, if y < STRIP[2] { 4.0 } else { 1.0 }]);
        let refused = |on: &dyn Fn([u32; 2]) -> bool| {
            Section::new("p", &t, &media, 2, on, 1, &Limits::default()).err().map(|e| e.to_string()).unwrap_or_default()
        };
        let (one, two) = (metal(&t, &xs, &ys, Some(STRIP)), metal(&t, &xs, &ys, Some([0.002, 0.003, 0.001])));
        assert!(refused(&|e| one(e) || two(e)).contains("2 conductors inside its shield"));
        let at: BTreeMap<u32, Vec3> = t.iter().flat_map(|t| t.labels.into_iter().zip(t.corners)).collect();
        assert!(refused(&|e| one(e) && !e.iter().all(|n| at[n][1] == ys[ys.len() - 1])).contains("closed shield"));
    }
}
