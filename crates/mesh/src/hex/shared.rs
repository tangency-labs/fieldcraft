//! One set of division counts for the edges that bodies meshed apart share where their faces
//! touch, so their structured meshes can meet node for node.
//!
//! Each body's mesher assigns its own counts ([`super::interval`]), each curve's rounded from its
//! goal, so two bodies under a third (two cubes under a slab across both) divide the slab's edge
//! and the cubes' edges on it independently, and `2 · round(L / 2h)` need not be `round(L / h)`.
//! The counts of the edges on touching faces are instead assigned together, as one interval
//! assignment over the bodies (Tam and Armstrong 1993; Mitchell, *High fidelity interval
//! assignment*, 6th IMR 1997): edges of two bodies that coincide are one variable, and an edge
//! that edges of other bodies tile, all of one length, has as many divisions as they have
//! together, each the same: `x_e = Σ x_i` and `x_i = x_j`. With uniform spacing along each edge,
//! the tiling's nodes are then the long edge's nodes. Tilings by pieces of different lengths are
//! left out: equal counts could not put the long edge's nodes on the pieces' ends.
//!
//! The counts go to the bodies' meshers as free edge seeds (goals they may still raise to meet
//! their own constraints), which an increments-only assignment keeps wherever the body allows.

use super::interval::{Intervals, round_goal};
use crate::seeds::{EdgeSeed, distance_to, matches};
use crate::vec3::{P, dist};
use crate::{Error, Result};

/// An edge of a body on a face that touches another body's face.
#[derive(Debug, Clone, PartialEq)]
pub struct SharedEdge {
    /// The body (an index the caller gives).
    pub body: usize,
    /// The edge's polyline, start to end.
    pub points: Vec<P>,
    /// Its goal (its length in units of its body's size field) and its least count.
    pub goal: f64,
    pub min: usize,
}

fn length(poly: &[P]) -> f64 {
    poly.windows(2).map(|w| dist(w[0], w[1])).sum()
}

/// Whether polyline `a` lies on polyline `b` within `tol`: each of its points does.
fn lies_on(a: &[P], b: &[P], tol: f64) -> bool {
    a.iter().all(|&p| distance_to(b, p) <= tol)
}

/// The count of each of `edges` assigned together across the bodies, within `tol` (how far two
/// tessellations of one edge may lie apart), or `None` for an edge that keeps its own count (no
/// tiling ties it and its class rounds as it does alone) or a seed of the user's: `seeds` hold
/// the edges they match as they hold a body's own curves. Errors where the seeds conflict with
/// the shared counts or the assignment does not settle ([`Intervals::solve`]).
pub fn shared_counts(edges: &[SharedEdge], seeds: &[EdgeSeed], tol: f64) -> Result<Vec<Option<usize>>> {
    // Edges that coincide (end to end, either way, each lying on the other) are one variable.
    let mut class: Vec<usize> = Vec::with_capacity(edges.len());
    let mut reps: Vec<usize> = Vec::new();
    for (i, e) in edges.iter().enumerate() {
        let same = |r: &usize| {
            let Some(o) = edges.get(*r) else { return false };
            let ends = match (e.points.first(), e.points.last(), o.points.first(), o.points.last()) {
                (Some(&a), Some(&b), Some(&c), Some(&d)) => (dist(a, c) <= tol && dist(b, d) <= tol) || (dist(a, d) <= tol && dist(b, c) <= tol),
                _ => false,
            };
            ends && lies_on(&e.points, &o.points, tol) && lies_on(&o.points, &e.points, tol)
        };
        match reps.iter().position(same) {
            Some(c) => class.push(c),
            None => {
                class.push(reps.len());
                reps.push(i);
            }
        }
    }
    let mut ia = Intervals::default();
    for (c, &r) in reps.iter().enumerate() {
        let members = || class.iter().enumerate().filter(move |(_, k)| **k == c).filter_map(|(i, _)| edges.get(i));
        let goal = members().map(|e| e.goal).fold(0.0, f64::max);
        let min = members().map(|e| e.min).max().unwrap_or(1);
        let v = ia.var(goal, min);
        let rep = edges.get(r).map(|e| e.points.as_slice()).unwrap_or(&[]);
        if let Some(seed) = seeds.iter().find(|s| matches(s, rep, tol).is_some()) {
            ia.seed(v, seed);
        }
    }
    // The variables a tiling ties.
    let mut tied = vec![false; reps.len()];
    // Tilings: an edge covered end to end by shorter edges of other bodies, all of one length.
    let lengths: Vec<f64> = reps.iter().map(|&r| edges.get(r).map_or(0.0, |e| length(&e.points))).collect();
    for (c, &r) in reps.iter().enumerate() {
        let Some(e) = edges.get(r) else { continue };
        let len = lengths.get(c).copied().unwrap_or(0.0);
        let body_of = |k: usize| reps.get(k).and_then(|&i| edges.get(i)).map(|x| x.body);
        let pieces: Vec<usize> = (0..reps.len())
            .filter(|&k| k != c && body_of(k) != Some(e.body))
            .filter(|&k| lengths.get(k).is_some_and(|&l| l < len - tol))
            .filter(|&k| reps.get(k).and_then(|&i| edges.get(i)).is_some_and(|p| lies_on(&p.points, &e.points, tol)))
            .collect();
        let [first, rest @ ..] = pieces.as_slice() else { continue };
        if rest.is_empty() {
            continue;
        }
        let total: f64 = pieces.iter().filter_map(|&k| lengths.get(k)).sum();
        let one = lengths.get(*first).copied().unwrap_or(0.0);
        let even = pieces.iter().all(|&k| lengths.get(k).is_some_and(|&l| (l - one).abs() <= tol));
        if (total - len).abs() > tol * pieces.len() as f64 || !even {
            continue;
        }
        ia.equal.push((vec![c], pieces.clone()));
        for &k in rest {
            ia.equal.push((vec![*first], vec![k]));
        }
        for k in pieces.iter().copied().chain([c]) {
            if let Some(t) = tied.get_mut(k) {
                *t = true;
            }
        }
    }
    let counts = ia.solve()?;
    if counts.len() != reps.len() {
        return Err(Error::Failed("shared counts: one per edge class".into()));
    }
    // An edge keeps the count its own mesher would give it unless a tiling ties it or the class
    // it shares with other bodies' edges takes another; one the user seeds keeps that seed.
    Ok(edges
        .iter()
        .zip(&class)
        .map(|(e, &c)| {
            if seeds.iter().any(|s| matches(s, &e.points, tol).is_some()) {
                return None;
            }
            let n = counts.get(c).copied()?;
            (tied.get(c).copied().unwrap_or(false) || n != (round_goal(e.goal) as usize).max(e.min)).then_some(n)
        })
        .collect())
}

/// The free seed that holds an edge to its shared count.
pub fn shared_seed(name: String, points: Vec<P>, tolerance: f64, count: usize) -> EdgeSeed {
    EdgeSeed { name, points, tolerance, count, bias: None, constraint: fieldcraft_model::SeedConstraint::Free }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn edge(body: usize, a: P, b: P, h: f64) -> SharedEdge {
        SharedEdge { body, points: vec![a, b], goal: dist(a, b) / h, min: 1 }
    }

    /// Two 20 mm cubes under a 40 mm slab at a size of 2.154 (goals 9.28 and 18.57): the slab's
    /// edge takes as many divisions as the cubes' two together, each the same, where rounding
    /// apart gave 19 against 9 + 9.
    #[test]
    fn an_edge_tiled_by_two_equal_edges_takes_their_sum() {
        let h = 2.154;
        let edges = [
            edge(0, [0.0, 0.0, 20.0], [20.0, 0.0, 20.0], h),
            edge(1, [20.0, 0.0, 20.0], [40.0, 0.0, 20.0], h),
            edge(2, [0.0, 0.0, 20.0], [40.0, 0.0, 20.0], h),
            // A cube's edge and the slab's that coincides with it.
            edge(0, [0.0, 0.0, 20.0], [0.0, 20.0, 20.0], h),
            edge(2, [0.0, 20.0, 20.0], [0.0, 0.0, 20.0], h),
        ];
        let counts = shared_counts(&edges, &[], 1e-6).unwrap();
        let (a, b, slab) = (counts[0].unwrap(), counts[1].unwrap(), counts[2].unwrap());
        assert_eq!((a, b, slab), (a, a, 2 * a));
        assert!(a >= 9, "{counts:?}");
        // The coinciding edges round alike on their own: no seed.
        assert_eq!((counts[3], counts[4]), (None, None));
    }

    /// Pieces of different lengths (15 and 25 under 40) are not tied: equal counts would not
    /// put the long edge's nodes on their ends.
    #[test]
    fn an_edge_tiled_by_unequal_edges_is_left_alone() {
        let h = 2.0;
        let edges = [
            edge(0, [0.0, 0.0, 0.0], [15.0, 0.0, 0.0], h),
            edge(1, [15.0, 0.0, 0.0], [40.0, 0.0, 0.0], h),
            edge(2, [0.0, 0.0, 0.0], [40.0, 0.0, 0.0], h),
        ];
        assert_eq!(shared_counts(&edges, &[], 1e-6).unwrap(), vec![None, None, None]);
    }
}
