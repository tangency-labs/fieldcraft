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
//!   triangles about 610 steps per triangle, about four seconds (measured, `large_triangle_mesh_graph`).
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
//! **Budgets.** A mesher may also need some candidates not to be chosen together: a boundary
//! vertex keeps the elements its fan needs, and each pair whose diagonal ends there removes one.
//! [`pair`] takes such side constraints as [`Budget`]s and keeps them exactly, by branch and bound
//! over the matching (see [`pair`]), so the result is the heaviest pairing within them and no
//! repair follows it.
//!
//! When the matching stops at a cap, [`pair`] returns the best pairing within the budgets it has
//! ([`Method::Bounded`]), or pairs greedily within them (best quadrilateral first) when it has none
//! yet, and says so ([`Method::Greedy`]).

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
        // 2²⁸ steps is about ten seconds; a triangle mesh of 180,000 triangles takes two fifths of it.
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

/// A vector with room for `len` entries, or [`Error::Limit`] when that does not fit in memory.
fn reserved<X>(len: usize) -> Result<Vec<X>> {
    let mut v = Vec::new();
    v.try_reserve_exact(len).map_err(|_| Error::Limit(format!("a matching needing {len} entries does not fit in memory")))?;
    Ok(v)
}

/// The size caps of `limits`, and the work the solver's set-up will charge (one step per vertex
/// and two per edge), checked before anything graph-sized is allocated.
fn check_caps(vertices: usize, edges: usize, limits: &Limits) -> Result<()> {
    if vertices > limits.max_vertices {
        return Err(Error::Limit(format!("the matching graph has {vertices} vertices; the limit is {}", limits.max_vertices)));
    }
    if edges > limits.max_edges {
        return Err(Error::Limit(format!("the matching graph has {edges} edges; the limit is {}", limits.max_edges)));
    }
    let setup = (vertices as u64).saturating_add((edges as u64).saturating_mul(2));
    if setup > limits.max_work {
        return Err(Error::Limit(format!("the matching needs {setup} steps to set up; its cap is {} steps", limits.max_work)));
    }
    Ok(())
}

/// The matching, and what the solver did (one count per kind of event, named in the `blossom`
/// module's test table).
fn solve_counting(vertices: usize, edges: &[Edge], limits: &Limits, warm: bool) -> Result<(Matching, [u64; blossom::EVENTS])> {
    check_caps(vertices, edges.len(), limits)?;
    let mut kept = reserved(edges.len())?;
    let mut original = reserved(edges.len())?;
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
    // Every input edge was scanned, the ones dropped here too: they are charged with the set-up
    // (`check_caps` has made sure the budget covers them).
    let discarded = (edges.len() - kept.len()) as u64;
    let mut solver = blossom::Solver::new(vertices, &kept, limits.max_work.saturating_sub(discarded))?;
    if warm {
        solver.warm_start()?;
    }
    solver.solve()?;
    solver.certify()?;
    let mut matched = solver.matched_edges()?;
    let mut weight = 0i128;
    for k in matched.iter_mut() {
        let w = kept.get(*k).map(|x| x.2).ok_or_else(|| Error::Failed("matching edge index".into()))?;
        *k = original.get(*k).copied().ok_or_else(|| Error::Failed("matching edge index".into()))?;
        weight += i128::from(w);
    }
    // `original` is ascending, so the indices still are; sorting keeps that a stated property.
    matched.sort_unstable();
    Ok((Matching { edges: matched, weight, work: solver.work().saturating_add(discarded) }, solver.counts()))
}

/// A candidate pair: graph vertices `a` and `b` (two triangles) and the badness of the
/// quadrilateral they make, `0 ..= BADNESS_SCALE`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Candidate {
    pub a: u32,
    pub b: u32,
    pub badness: u32,
}

/// A side constraint of [`pair`]: at most `at_most` of `candidates` (indices into the pairing's
/// candidates; a repeated index counts once) may be chosen. A boundary vertex that must keep some
/// of its elements gives one: each pair whose diagonal ends there removes one of them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Budget {
    pub candidates: Vec<usize>,
    pub at_most: usize,
}

/// The most matchings [`pair`] solves while it branches on budgets.
pub const MAX_BRANCHES: usize = 64;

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
    /// The maximum-weight matching within the budgets: fewest triangles left, then least badness.
    Optimal,
    /// The best pairing within the budgets that the branch search had found when it stopped at a
    /// cap, and why.
    Bounded(String),
    /// Greedy, best first, within the budgets, and why: the matching stopped at a cap before it
    /// found any pairing within them.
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
    let mut weights = reserved(candidates.len())?;
    for (i, cand) in candidates.iter().enumerate() {
        if cand.badness > BADNESS_SCALE {
            return Err(Error::Invalid(format!("candidate {i} has badness {}; the scale is {BADNESS_SCALE}", cand.badness)));
        }
        let bonus = |v: u32| {
            on_curve.get(v as usize).copied().map(i64::from).ok_or_else(|| Error::Invalid(format!("candidate {i} names vertex {v} of {vertices}")))
        };
        weights.push(k - d * i64::from(cand.badness) + bonus(cand.a)? + bonus(cand.b)?);
    }
    Ok(weights)
}

/// Pair graph vertices (triangles) along the candidates: the optimal pairing of the module docs
/// that keeps every budget, or a greedy one when the matching stops at a cap in `limits`.
/// `on_curve[v]` says vertex `v` lies on a curve.
///
/// **Budgets, exactly.** A budget is a side constraint, not part of the matching graph, so it is
/// kept by branch and bound (Land and Doig, *An automatic method of solving discrete programming
/// problems*, Econometrica 28(3):497–520, 1960, DOI 10.2307/1910129), with the matching as the
/// relaxation: solve the matching; if a budget holds more chosen candidates than it allows, every
/// pairing within it leaves out at least one of them, so branch once per chosen candidate there
/// with that candidate forbidden (weight zero), and search depth first. A matching that keeps
/// every budget is a pairing; one no heavier than the best pairing so far is pruned, since
/// forbidding more can only make it lighter. The search ends with the heaviest pairing within the
/// budgets, which is what the three goals choose. It solves at most [`MAX_BRANCHES`] matchings,
/// all sharing `limits.max_work`; stopped there with a pairing in hand, it returns it as
/// [`Method::Bounded`], and before any, it pairs greedily within the budgets ([`Method::Greedy`]).
///
/// Invalid candidates (a loop, a vertex out of range, a badness above [`BADNESS_SCALE`]) and
/// budgets naming a candidate out of range are refused whichever way the pairing would be found.
pub fn pair(vertices: usize, candidates: &[Candidate], on_curve: &[bool], budgets: &[Budget], limits: &Limits) -> Result<Pairing> {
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
    let budgets = normalized(budgets, candidates.len())?;
    let greedily =
        |why: String| -> Result<Pairing> { Ok(Pairing { chosen: greedy_within(vertices, candidates, &budgets)?, method: Method::Greedy(why) }) };
    // The optimal attempt's buffers; a limit on any of them goes to the greedy pairing, with the
    // buffers already released.
    let prepared =
        check_caps(vertices, candidates.len(), limits).and_then(|()| lexicographic_weights(vertices, candidates, on_curve)).and_then(|weights| {
            let mut edges = reserved(candidates.len())?;
            edges.extend(candidates.iter().zip(&weights).map(|(c, &weight)| Edge { a: c.a, b: c.b, weight }));
            Ok((weights, edges))
        });
    let (weights, mut edges) = match prepared {
        Ok(x) => x,
        Err(e) if e.is_limit() => return greedily(e.to_string()),
        Err(e) => return Err(e),
    };
    // Depth first over one path of forbidden candidates. Each frame holds the chosen candidates of
    // the budget a matching broke (its alternatives: forbid one of them), a cursor to the next,
    // the weight of that matching (a bound on everything below it) and the path's length there.
    // An alternative is generated only when it is tried, after the cap is checked, so the search
    // holds at most one frame per matching solved. A budget that allows none forbids its
    // candidates from the start.
    struct Frame {
        alternatives: Vec<usize>,
        next: usize,
        bound: i128,
        at: usize,
    }
    let mut path: Vec<usize> = Vec::new();
    for b in budgets.iter().filter(|b| b.at_most == 0) {
        for &k in &b.candidates {
            put(&mut path, k)?;
        }
    }
    path.sort_unstable();
    path.dedup();
    let mut frames: Vec<Frame> = Vec::new();
    let mut best: Option<(i128, Vec<usize>)> = None;
    let (mut solved, mut work) = (0usize, 0u64);
    let mut stopped = None;
    let mut first = true;
    loop {
        if !first {
            let Some(top) = frames.last_mut() else { break };
            let pruned = best.as_ref().is_some_and(|(w, _)| top.bound <= *w);
            let next = match top.alternatives.get(top.next).copied() {
                Some(k) if !pruned => {
                    top.next += 1;
                    Some((k, top.at))
                }
                _ => None,
            };
            let Some((k, at)) = next else {
                frames.pop();
                continue;
            };
            path.truncate(at);
            put(&mut path, k)?;
        }
        first = false;
        if solved == MAX_BRANCHES {
            stopped = Some(format!("the pairing's budgets needed more than {MAX_BRANCHES} matchings"));
            break;
        }
        solved += 1;
        for &k in &path {
            if let Some(e) = edges.get_mut(k) {
                e.weight = 0;
            }
        }
        let left = Limits { max_work: limits.max_work.saturating_sub(work), ..limits.clone() };
        let found = max_weight_matching(vertices, &edges, &left);
        for &k in &path {
            if let (Some(e), Some(&w)) = (edges.get_mut(k), weights.get(k)) {
                e.weight = w;
            }
        }
        let m = match found {
            Ok(m) => m,
            Err(e) if e.is_limit() => {
                stopped = Some(e.to_string());
                break;
            }
            Err(e) => return Err(e),
        };
        work = work.saturating_add(m.work);
        if best.as_ref().is_some_and(|(w, _)| m.weight <= *w) {
            continue;
        }
        match over_budget(&m.edges, &budgets)? {
            None => best = Some((m.weight, m.edges)),
            Some(alternatives) => put(&mut frames, Frame { alternatives, next: 0, bound: m.weight, at: path.len() })?,
        }
    }
    match (best, stopped) {
        (Some((_, chosen)), None) => Ok(Pairing { chosen, method: Method::Optimal }),
        (Some((_, chosen)), Some(why)) => Ok(Pairing { chosen, method: Method::Bounded(why) }),
        (None, Some(why)) => greedily(why),
        // Forbidding candidates ends at the empty matching, which keeps every budget.
        (None, None) => Err(Error::Failed("the pairing's branch search ended without a pairing".into())),
    }
}

/// The budgets with their candidates ascending and once each; a candidate out of range is
/// [`Error::Invalid`]. A budget no choice can exceed is dropped.
fn normalized(budgets: &[Budget], candidates: usize) -> Result<Vec<Budget>> {
    let mut out = reserved(budgets.len())?;
    for (i, b) in budgets.iter().enumerate() {
        if let Some(&k) = b.candidates.iter().find(|&&k| k >= candidates) {
            return Err(Error::Invalid(format!("budget {i} names candidate {k}; there are {candidates}")));
        }
        let mut ks = reserved(b.candidates.len())?;
        ks.extend_from_slice(&b.candidates);
        ks.sort_unstable();
        ks.dedup();
        if ks.len() > b.at_most {
            out.push(Budget { candidates: ks, at_most: b.at_most });
        }
    }
    Ok(out)
}

/// The chosen candidates (ascending) inside the first budget they exceed, if any.
fn over_budget(chosen: &[usize], budgets: &[Budget]) -> Result<Option<Vec<usize>>> {
    for b in budgets {
        let mut inside = Vec::new();
        for &k in &b.candidates {
            if chosen.binary_search(&k).is_ok() {
                put(&mut inside, k)?;
            }
        }
        if inside.len() > b.at_most {
            return Ok(Some(inside));
        }
    }
    Ok(None)
}

/// Append `x` to `v`, or [`Error::Limit`] when `v` cannot grow.
fn put<X>(v: &mut Vec<X>, x: X) -> Result<()> {
    v.try_reserve(1).map_err(|_| Error::Limit("the pairing ran out of memory".into()))?;
    v.push(x);
    Ok(())
}

/// Greedy pairing, least badness first (ties by candidate index): each candidate is taken when
/// both its vertices are still free. Indices into the candidates, ascending.
pub fn greedy(vertices: usize, candidates: &[Candidate]) -> Result<Vec<usize>> {
    greedy_within(vertices, candidates, &[])
}

/// [`greedy`], taking a candidate only while every budget that names it has room (budgets as
/// [`normalized`] leaves them).
fn greedy_within(vertices: usize, candidates: &[Candidate], budgets: &[Budget]) -> Result<Vec<usize>> {
    if candidates.is_empty() {
        return Ok(Vec::new());
    }
    let mut order: Vec<usize> = reserved(candidates.len())?;
    order.extend(0..candidates.len());
    order.sort_unstable_by_key(|&i| (candidates.get(i).map_or(u32::MAX, |c| c.badness), i));
    let mut used = reserved(vertices)?;
    used.resize(vertices, false);
    // (candidate, budget) for every candidate a budget names, by candidate; and each budget's room.
    let mut named = reserved(budgets.iter().map(|b| b.candidates.len()).sum())?;
    for (j, b) in budgets.iter().enumerate() {
        named.extend(b.candidates.iter().map(|&k| (k, j)));
    }
    named.sort_unstable();
    let mut room: Vec<usize> = reserved(budgets.len())?;
    room.extend(budgets.iter().map(|b| b.at_most));
    let mut chosen = Vec::new();
    for i in order {
        let c = candidates.get(i).ok_or_else(|| Error::Failed("candidate index".into()))?;
        let (a, b) = (c.a as usize, c.b as usize);
        match (used.get(a), used.get(b)) {
            (Some(false), Some(false)) if a != b => {}
            (Some(_), Some(_)) => continue,
            _ => return Err(Error::Invalid(format!("candidate {i} names a vertex beyond {vertices}"))),
        }
        let from = named.partition_point(|&(k, _)| k < i);
        let to = named.partition_point(|&(k, _)| k <= i);
        let its = named.get(from..to).unwrap_or_default();
        if its.iter().any(|&(_, j)| room.get(j).copied().unwrap_or(0) == 0) {
            continue;
        }
        for &(_, j) in its {
            if let Some(r) = room.get_mut(j) {
                *r -= 1;
            }
        }
        for v in [a, b] {
            if let Some(u) = used.get_mut(v) {
                *u = true;
            }
        }
        put(&mut chosen, i)?;
    }
    chosen.sort_unstable();
    Ok(chosen)
}

#[cfg(test)]
mod tests;
