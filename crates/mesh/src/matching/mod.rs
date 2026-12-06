//! Maximum-weight matching on general graphs, and the optimal pairing of triangles into
//! quadrilaterals built on it.
//!
//! # The algorithm: [`max_weight_matching`]
//! Edmonds' primal–dual blossom algorithm: J. Edmonds, *Paths, trees, and flowers*, Canad. J.
//! Math. 17:449–467, 1965 (DOI 10.4153/CJM-1965-045-4), for the blossoms; J. Edmonds, *Maximum
//! matching and a polyhedron with 0,1-vertices*, J. Res. NBS 69B:125–130, 1965 (DOI
//! 10.6028/jres.069B.013), for the weighted version and its linear programme; implemented as
//! Z. Galil, *Efficient algorithms for finding maximum matching in graphs*, ACM Comput. Surv.
//! 18(1):23–38, 1986 (DOI 10.1145/6462.6502), describes it: stages of one augmentation each, the
//! duals changed by the largest amount that keeps them feasible, at most `n` stages.
//!
//! Two additions, both from the same theory:
//! - **Greedy start.** Every vertex starts at the largest weight of its edges (a feasible dual);
//!   then, vertex by vertex, its dual is lowered by its least slack and it is matched along an edge
//!   that became tight to an exposed neighbour. This is the greedy initialisation of V. Kolmogorov,
//!   *Blossom V*, Math. Prog. Comp. 1(1):43–67, 2009 (DOI 10.1007/s12532-009-0002-8; the paper only,
//!   its code is under a research licence and was not read), stated for the maximisation. On the
//!   graphs of triangle meshes it matches about 85% of the vertices (measured), so few stages remain.
//! - **Lazy duals and an event queue.** A stage grows one alternating tree. Its vertices keep their
//!   dual as a value and a rate, and the times at which an edge becomes tight or a blossom's dual
//!   reaches zero wait in a priority queue, the organisation of Z. Galil, S. Micali, H. Gabow, *An
//!   O(EV log V) algorithm for finding a maximal weighted matching in general graphs*, SIAM J.
//!   Comput. 15(1):120–130, 1986 (DOI 10.1137/0215009). A stage costs about its tree times a
//!   logarithm, not the graph: O(nm log n) in the worst case, and on a triangle mesh of 180,000
//!   triangles about 330 steps per triangle, a few seconds (measured, `large_triangle_mesh_graph`).
//!
//! The start makes exposed vertices' duals unequal, which Galil's stopping rule assumes away; the
//! rule that replaces it (one tree per stage, and an augmentation to a zero-weight dummy partner) is
//! explained in the `blossom` module.
//!
//! **Certified.** The result is checked against the linear programme's optimality conditions
//! before it is returned (feasible duals, tight matched edges, zero duals on exposed vertices, full
//! blossoms where the blossom dual is positive): by LP duality, a matching that passes is a
//! maximum-weight matching. A defect in the algorithm is an [`Error::Failed`], never a wrong
//! answer.
//!
//! **Deterministic.** Integer weights and exact integer arithmetic, vertices and edges visited in
//! index order, no hash maps, no threads: the same graph gives the same matching on every
//! platform.
//!
//! **Bounded.** Graph size and the number of steps are capped ([`Limits`]); past a cap the result
//! is [`Error::Limit`], never a long hang.
//!
//! # Triangles into quadrilaterals: [`pair`]
//! Blossom-Quad (J.-F. Remacle, J. Lambrechts, B. Seny, E. Marchandise, A. Johnen, C. Geuzaine,
//! *Blossom-Quad: a non-uniform quadrilateral mesh generator using a minimum-cost perfect-matching
//! algorithm*, IJNME 89(9):1102–1119, 2012, DOI 10.1002/nme.3279; the paper only, Gmsh is GPL and
//! was not read) pairs the triangles of a mesh into quadrilaterals by an optimal matching of the
//! graph whose vertices are the triangles and whose edges join two triangles that make an
//! acceptable quadrilateral. [`pair`] solves it as one maximum-weight matching whose weights put
//! three goals in strict order (the quad-dominant shell study, #1383, §5.2):
//! 1. as many quadrilaterals as possible (as few triangles left as the candidates allow);
//! 2. then the least total badness, `c = round(C·(1 − η))` with `C` = [`BADNESS_SCALE`] and
//!    η the quadrilateral's quality (1 for a square, Blossom-Quad eq. 4);
//! 3. then as many triangles on a curve paired as possible, so any triangle that has to stay sits
//!    inside the face, away from the edges that carry loads, supports and set boundaries.
//!
//! With `n` triangles, every weight is `w = K − D·c + b_a + b_b`, where `b` is 1 for a triangle on
//! a curve and 0 otherwise, `D = n + 1` and `K = D·C·⌊n/2⌋ + n + 1`. **Why the order is strict:** a
//! matching of `m` pairs weighs `m·K − D·Σc + Σb`, with `0 ≤ Σc ≤ C·m`, `m ≤ ⌊n/2⌋` and
//! `0 ≤ Σb ≤ n`. One more pair adds `K`, more than the badness and bonus terms can take away
//! (`D·C·⌊n/2⌋ + n`); with as many pairs, one unit less badness adds `D`, more than any change of
//! bonus (`n`). So the heaviest matching is the one the three goals choose, in that order. (The
//! study writes `w = K − c + b_a + b_b` with a small bonus `B`; scaling the badness by `D` makes
//! the order exact and leaves no constant to choose.)
//!
//! When the matching stops at a cap, [`pair`] pairs greedily instead (best quadrilateral first) and
//! says so ([`Method::Greedy`]).

mod blossom;

use crate::{Error, Result};

/// Largest accepted edge weight (2⁵⁵; see the bounds in the `blossom` module).
pub const MAX_WEIGHT: i64 = 1 << 55;

/// The badness scale `C`: a quadrilateral of quality η costs `round(C·(1 − η))`.
pub const BADNESS_SCALE: u32 = 1000;

/// Caps on one matching.
#[derive(Debug, Clone, PartialEq)]
pub struct Limits {
    pub max_vertices: usize,
    pub max_edges: usize,
    /// Elementary steps (edge scans, blossom and dual updates, certificate checks).
    pub max_work: u64,
}

impl Default for Limits {
    fn default() -> Self {
        // 2²⁸ steps is about fifteen seconds; a triangle mesh of 180,000 triangles takes a fifth of it.
        Limits { max_vertices: 1 << 22, max_edges: 1 << 24, max_work: 1 << 28 }
    }
}

/// One weighted edge between vertices `a` and `b`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Edge {
    pub a: u32,
    pub b: u32,
    pub weight: i64,
}

/// A maximum-weight matching.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Matching {
    /// Indices of the matched edges, ascending.
    pub edges: Vec<usize>,
    /// Their total weight.
    pub weight: i128,
    /// Steps used (compare with [`Limits::max_work`]).
    pub work: u64,
}

/// A maximum-weight matching of the graph with `vertices` vertices and `edges` (see the module
/// docs). Edges of weight zero or less are never matched (they cannot add weight); parallel edges
/// are allowed. A loop, a vertex out of range or a weight above [`MAX_WEIGHT`] is
/// [`Error::Invalid`]; a graph or a run beyond `limits` is [`Error::Limit`].
pub fn max_weight_matching(vertices: usize, edges: &[Edge], limits: &Limits) -> Result<Matching> {
    solve_counting(vertices, edges, limits, true).map(|(m, _)| m)
}

#[cfg(test)]
use blossom::{EVENT_NAMES, EVENTS};

#[cfg(test)]
fn solve(vertices: usize, edges: &[Edge], limits: &Limits, warm: bool) -> Result<Matching> {
    solve_counting(vertices, edges, limits, warm).map(|(m, _)| m)
}

/// Whether the solver's arrays for `vertices` and `edges` can exist on this platform, whatever the
/// [`Limits`]: its largest arrays hold `2n + 1` and `2m + 1` entries of eight bytes, and no
/// allocation may pass `isize::MAX` bytes.
fn fits(vertices: usize, edges: usize) -> bool {
    let bytes = |x: usize| x.checked_mul(2).and_then(|c| c.checked_add(1)).and_then(|c| c.checked_mul(8));
    [vertices, edges].iter().all(|&x| bytes(x).is_some_and(|b| b <= isize::MAX as usize))
}

/// The matching, and what the solver did ([`blossom::EVENT_NAMES`]).
fn solve_counting(vertices: usize, edges: &[Edge], limits: &Limits, warm: bool) -> Result<(Matching, [u64; blossom::EVENTS])> {
    if vertices > limits.max_vertices {
        return Err(Error::Limit(format!("the matching graph has {vertices} vertices; the limit is {}", limits.max_vertices)));
    }
    if edges.len() > limits.max_edges {
        return Err(Error::Limit(format!("the matching graph has {} edges; the limit is {}", edges.len(), limits.max_edges)));
    }
    if !fits(vertices, edges.len()) {
        return Err(Error::Limit(format!("a matching graph of {vertices} vertices and {} edges does not fit in memory", edges.len())));
    }
    let mut kept = Vec::with_capacity(edges.len());
    let mut original = Vec::with_capacity(edges.len());
    for (k, e) in edges.iter().enumerate() {
        let (a, b) = (e.a as usize, e.b as usize);
        if a >= vertices || b >= vertices {
            return Err(Error::Invalid(format!("matching edge {k} joins vertex {a} and {b}; the graph has {vertices} vertices")));
        }
        if a == b {
            return Err(Error::Invalid(format!("matching edge {k} is a loop at vertex {a}")));
        }
        if e.weight > MAX_WEIGHT {
            return Err(Error::Invalid(format!("matching edge {k} weighs {}; the limit is {MAX_WEIGHT}", e.weight)));
        }
        if e.weight > 0 {
            kept.push((a, b, e.weight));
            original.push(k);
        }
    }
    let mut solver = blossom::Solver::new(vertices, &kept, limits.max_work)?;
    if warm {
        solver.warm_start()?;
    }
    solver.solve()?;
    solver.certify()?;
    let mut matched = Vec::new();
    let mut weight = 0i128;
    for &p in solver.mates() {
        // Each matched edge once: from its first endpoint, whose mate is the far endpoint 2k + 1.
        if p == blossom::NONE || p % 2 == 0 {
            continue;
        }
        let k = p / 2;
        let e = original.get(k).copied().ok_or_else(|| Error::Failed("matching edge index".into()))?;
        let w = kept.get(k).map(|x| x.2).ok_or_else(|| Error::Failed("matching edge index".into()))?;
        matched.push(e);
        weight += i128::from(w);
    }
    matched.sort_unstable();
    Ok((Matching { edges: matched, weight, work: solver.work() }, solver.counts()))
}

/// A candidate pair: graph vertices `a` and `b` (two triangles) and the badness of the
/// quadrilateral they make, `0 ..= BADNESS_SCALE`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Candidate {
    pub a: u32,
    pub b: u32,
    pub badness: u32,
}

/// The quality η of a strictly convex quadrilateral whose smallest corner scaled Jacobian is `s`
/// (Blossom-Quad eq. 4: η = 1 − (2/π)·max|π/2 − α| over its corners α). In a convex quadrilateral
/// the corner farthest from a right angle is the one with the smallest `sin α = s`, so
/// η = (2/π)·asin(s), in `[0, 1]`; a value that is not finite counts as the worst. `libm`'s `asin`
/// gives the same bits on every platform.
pub fn eta(s: f64) -> f64 {
    let s = if s.is_finite() { s.clamp(0.0, 1.0) } else { 0.0 };
    (std::f64::consts::FRAC_2_PI * libm::asin(s)).clamp(0.0, 1.0)
}

/// The badness `round(C·(1 − η))` of a candidate, from its quality η ([`eta`]).
pub fn badness(eta: f64) -> u32 {
    let eta = if eta.is_finite() { eta.clamp(0.0, 1.0) } else { 0.0 };
    (f64::from(BADNESS_SCALE) * (1.0 - eta)).round() as u32
}

/// How a pairing was found.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Method {
    /// The maximum-weight matching: fewest triangles left, then least badness.
    Optimal,
    /// Greedy, best first, and why: the matching stopped at a cap.
    Greedy(String),
}

/// Which candidates were chosen.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Pairing {
    /// Indices into the candidates, ascending.
    pub chosen: Vec<usize>,
    pub method: Method,
}

/// The weights `K − D·c + b_a + b_b` of the module docs, one per candidate.
pub(crate) fn lexicographic_weights(vertices: usize, candidates: &[Candidate], on_curve: &[bool]) -> Result<Vec<i64>> {
    if on_curve.len() != vertices {
        return Err(Error::Invalid(format!("{} curve flags for {vertices} vertices", on_curve.len())));
    }
    let n = i64::try_from(vertices).map_err(|_| Error::Limit("too many vertices to weigh".into()))?;
    let c = i64::from(BADNESS_SCALE);
    let too_big = || Error::Limit(format!("{vertices} triangles are too many for exact matching weights"));
    let d = n.checked_add(1).ok_or_else(too_big)?;
    let k = d.checked_mul(c).and_then(|x| x.checked_mul(n / 2)).and_then(|x| x.checked_add(n + 1)).ok_or_else(too_big)?;
    if k.checked_add(2).is_none_or(|top| top > MAX_WEIGHT) {
        return Err(too_big());
    }
    candidates
        .iter()
        .enumerate()
        .map(|(i, cand)| {
            if cand.badness > BADNESS_SCALE {
                return Err(Error::Invalid(format!("candidate {i} has badness {}; the scale is {BADNESS_SCALE}", cand.badness)));
            }
            let bonus = |v: u32| {
                on_curve
                    .get(v as usize)
                    .copied()
                    .map(i64::from)
                    .ok_or_else(|| Error::Invalid(format!("candidate {i} names vertex {v} of {vertices}")))
            };
            Ok(k - d * i64::from(cand.badness) + bonus(cand.a)? + bonus(cand.b)?)
        })
        .collect()
}

/// Pair graph vertices (triangles) along the candidates: the optimal pairing of the module docs,
/// or the greedy one when the matching stops at a cap in `limits`. `on_curve[v]` says vertex `v`
/// lies on a curve.
/// Invalid candidates (a loop, a vertex out of range, a badness above [`BADNESS_SCALE`]) are
/// refused whichever way the pairing would be found.
pub fn pair(vertices: usize, candidates: &[Candidate], on_curve: &[bool], limits: &Limits) -> Result<Pairing> {
    if on_curve.len() != vertices {
        return Err(Error::Invalid(format!("{} curve flags for {vertices} vertices", on_curve.len())));
    }
    for (i, c) in candidates.iter().enumerate() {
        if c.a == c.b {
            return Err(Error::Invalid(format!("candidate {i} pairs vertex {} with itself", c.a)));
        }
        if c.a as usize >= vertices || c.b as usize >= vertices {
            return Err(Error::Invalid(format!("candidate {i} names a vertex beyond {vertices}")));
        }
        if c.badness > BADNESS_SCALE {
            return Err(Error::Invalid(format!("candidate {i} has badness {}; the scale is {BADNESS_SCALE}", c.badness)));
        }
    }
    let optimal = lexicographic_weights(vertices, candidates, on_curve).and_then(|weights| {
        let edges: Vec<Edge> = candidates.iter().zip(&weights).map(|(c, &weight)| Edge { a: c.a, b: c.b, weight }).collect();
        max_weight_matching(vertices, &edges, limits)
    });
    match optimal {
        Ok(m) => Ok(Pairing { chosen: m.edges, method: Method::Optimal }),
        // A cap, or (never seen) a certificate that does not hold: a defect in an optimisation
        // must not cost the user their mesh, so pair greedily and say why (the reason names it).
        Err(e) if matches!(e.kind(), Some(crate::Kind::Limit) | Some(crate::Kind::Failed)) => {
            Ok(Pairing { chosen: greedy(vertices, candidates)?, method: Method::Greedy(e.to_string()) })
        }
        Err(e) => Err(e),
    }
}

/// Greedy pairing, least badness first (ties by candidate index): each candidate is taken when
/// both its vertices are still free. Indices into the candidates, ascending.
pub fn greedy(vertices: usize, candidates: &[Candidate]) -> Result<Vec<usize>> {
    let mut order: Vec<usize> = (0..candidates.len()).collect();
    order.sort_by_key(|&i| (candidates.get(i).map_or(u32::MAX, |c| c.badness), i));
    let mut used = vec![false; vertices];
    let mut chosen = Vec::new();
    for i in order {
        let c = candidates.get(i).ok_or_else(|| Error::Failed("candidate index".into()))?;
        let (a, b) = (c.a as usize, c.b as usize);
        match (used.get(a), used.get(b)) {
            (Some(false), Some(false)) if a != b => {}
            (Some(_), Some(_)) => continue,
            _ => return Err(Error::Invalid(format!("candidate {i} names a vertex beyond {vertices}"))),
        }
        for v in [a, b] {
            if let Some(u) = used.get_mut(v) {
                *u = true;
            }
        }
        chosen.push(i);
    }
    chosen.sort_unstable();
    Ok(chosen)
}

#[cfg(test)]
mod tests;
