//! Edmonds' primal–dual blossom algorithm for a maximum-weight matching of a general graph, with a
//! dual-feasible greedy start, one alternating tree per stage, and the dual changes of a stage
//! found from a priority queue of events. See [`super`] for the sources and the certificate.
//!
//! **Representation.** Edge `k` has the endpoints `2k` and `2k + 1`; `endpoint[p]` is the vertex
//! of endpoint `p` and `p ^ 1` is the other end of the same edge. `mate[v]` is the far endpoint of
//! the matched edge at `v`. Ids `0..n` are the vertices (each also its own trivial blossom) and
//! `n..2n` the non-trivial blossoms. A blossom lists its children in cycle order starting with the
//! child that holds the base, and `links[b][i]` is the endpoint *in child `i`* of the edge joining
//! child `i` to child `i + 1` (cyclically); the links leaving odd children are matched.
//!
//! **Duals.** Weights are doubled on entry, so every edge weight `W` is even. The dual `d_v` of a
//! vertex is twice the LP dual `y_v` measured in `W`, `z_b` of a blossom is its LP dual, and the
//! slack of an edge `(u, v)` whose ends lie in different top-level blossoms is `d_u + d_v − 2W`;
//! inside blossoms add `2 z` for every blossom holding both ends. The LP (Edmonds 1965b) is feasible
//! when every slack is `≥ 0`, every `y ≥ 0`, every `z ≥ 0`; the matching is optimal when, in
//! addition, matched edges have zero slack, exposed vertices have `y = 0` and blossoms with `z > 0`
//! are full.
//!
//! **Stages and events.** A stage grows one alternating tree from one exposed vertex with a
//! positive dual (the root). As the stage's clock `τ` advances, every S-vertex dual falls at rate
//! 1, every T-vertex dual rises at rate 1, top-level S-blossom duals rise and T-blossom duals fall
//! (Galil 1986). So each vertex stores its dual at `τ = 0` and a rate, and the stage keeps the
//! times at which something happens in a priority queue (the organisation of Galil, Micali and
//! Gabow 1986): an edge from the tree to a free vertex becomes tight (its slack falls at rate 1), an
//! edge between two S-blossoms becomes tight (rate 2), a T-blossom's dual reaches zero (it is
//! expanded), and an S-vertex's dual reaches zero. A queued time can go stale (the vertex it was
//! about has since joined the tree); it is checked when it comes up and dropped. A stage therefore
//! costs about the size of its tree times a logarithm, not the size of the graph.
//!
//! **The exposed-vertex rule.** Galil's algorithm starts every vertex at one dual, so all exposed
//! vertices keep equal duals and the stage that drives them to zero ends the algorithm. The greedy
//! start breaks that equality, so here a stage grows its tree from one exposed vertex with a
//! positive dual; every other exposed vertex is a free target, and a tree that reaches one by a
//! tight edge augments. When the dual of a *matched* S-vertex `v` reaches zero first, the even
//! alternating path from `v` to the root is flipped, which leaves `v` exposed at zero and the root
//! matched. That is an augmentation along a zero-weight edge from `v` to a private dummy vertex,
//! the standard reduction of a maximum-weight matching to a perfect one, so every complementary
//! slackness condition still holds. An exposed vertex whose dual is zero meets its condition and is
//! never a root again. Every stage ends with its root matched or at zero, so there are at most `n`
//! stages.
//!
//! **Integrality.** All initial duals are even. Vertices joined by zero-slack edges have duals of
//! equal parity and a tree hangs from its root by such edges, so all its S-vertices share the root's
//! parity, the slack between two of its S-blossoms is even and the time it takes to close (half of
//! it) is an integer. The computation is exact integer arithmetic throughout.
//!
//! **Bounds.** Weights are at most [`super::MAX_WEIGHT`] (2⁵⁵). Doubled, they are at most 2⁵⁶; a
//! vertex dual stays in `[0, 2⁵⁷]` (an S-dual only falls, a T-vertex is matched to an S-vertex by a
//! zero-slack edge), a blossom dual and the clock stay below 2⁵⁷, so no stored value or sum comes
//! near `i64::MAX`. Every step adds to a work counter, and the run stops with [`Error::Limit`] at
//! the cap. Blossoms nest up to `n / 2` deep, so every walk over them uses an explicit stack, never
//! recursion.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use crate::{Error, Result};

pub(super) const NONE: usize = usize::MAX;

/// What the solver did, counted for tests: [`EVENT_NAMES`] names each slot.
pub(super) const EVENTS: usize = 8;
#[cfg(test)]
pub(super) const EVENT_NAMES: [&str; EVENTS] = [
    "an S-vertex dual reached zero (path flipped)",
    "an edge to a free vertex became tight",
    "an edge between S-blossoms became tight",
    "a T-blossom expanded in mid-stage",
    "a blossom made",
    "a blossom nested in a new one",
    "a blossom expanded at the end of a stage",
    "an augmentation to an exposed vertex at zero dual",
];
const FLIPPED: usize = 0;
const TIGHT_TO_FREE: usize = 1;
const TIGHT_BETWEEN_S: usize = 2;
const EXPANDED_MID_STAGE: usize = 3;
const MADE: usize = 4;
const NESTED: usize = 5;
const EXPANDED_AT_END: usize = 6;
const TO_EXPOSED_ZERO: usize = 7;
const FREE: u8 = 0;
const S: u8 = 1;
const T: u8 = 2;
/// Added to an S label while [`Solver::scan_blossom`] walks the two paths.
const MARK: u8 = 4;

/// Queued events: an edge to a free vertex becomes tight, an edge between S-blossoms becomes tight,
/// a T-blossom's dual reaches zero.
const TO_FREE: u8 = 2;
const BETWEEN_S: u8 = 3;
const EXPAND: u8 = 4;

fn bug(what: &str) -> Error {
    Error::Failed(format!("weighted matching: {what}"))
}

fn at<X: Copy>(v: &[X], i: usize) -> Result<X> {
    v.get(i).copied().ok_or_else(|| bug("index out of range"))
}

fn slot<X>(v: &mut [X], i: usize) -> Result<&mut X> {
    v.get_mut(i).ok_or_else(|| bug("index out of range"))
}

/// Position of `j` (possibly negative) in a cycle of `len` children.
fn wrap(j: i64, len: usize) -> usize {
    j.rem_euclid(len.max(1) as i64) as usize
}

/// Where the next child of a blossom's cycle lies when walking the even side from child `i` to the
/// base child: backwards from an even child, forwards from an odd one. Returns the start of the
/// walk, its step and the offset of the link to read (the "endpoint trick" of the representation).
fn even_side(i: usize, len: usize) -> (i64, i64, usize) {
    if i % 2 == 1 { (i as i64 - len as i64, 1, 0) } else { (i as i64, -1, 1) }
}

/// The link that leaves child `j` (possibly negative) on the even-side walk with offset `trick`.
fn link(links: &[usize], j: i64, trick: usize) -> Result<usize> {
    Ok(at(links, wrap(j - trick as i64, links.len()))? ^ trick)
}

pub(super) struct Solver {
    n: usize,
    endpoint: Vec<usize>,
    /// Doubled weights.
    weight: Vec<i64>,
    /// Far endpoints of the edges at each vertex (compressed rows, in edge order).
    adj_start: Vec<usize>,
    adj: Vec<usize>,
    mate: Vec<usize>,
    label: Vec<u8>,
    labelend: Vec<usize>,
    inblossom: Vec<usize>,
    parent: Vec<usize>,
    children: Vec<Vec<usize>>,
    links: Vec<Vec<usize>>,
    base: Vec<usize>,
    /// For a vertex outside the tree (free, or inside a T-blossom): the least-slack edge from an
    /// S-vertex.
    bestedge: Vec<usize>,
    unused: Vec<usize>,
    /// Dual at `τ = 0` of the stage, and its rate: the dual is `dual + rate·τ` (vertices `0..n`,
    /// blossoms `n..2n`).
    dual: Vec<i64>,
    rate: Vec<i8>,
    tau: i64,
    allowed: Vec<bool>,
    queue: Vec<usize>,
    events: BinaryHeap<Reverse<(i64, u8, usize)>>,
    /// The first time an S-vertex's dual reaches zero, and the vertex (S-vertices stay S for the
    /// rest of the stage, so this is a running minimum).
    zero: (i64, usize),
    /// What this stage touched, to reset.
    stage: u32,
    seen_vertex: Vec<u32>,
    seen_top: Vec<u32>,
    vertices: Vec<usize>,
    tops: Vec<usize>,
    best_set: Vec<usize>,
    allowed_set: Vec<usize>,
    work: u64,
    max_work: u64,
    counts: [u64; EVENTS],
}

impl Solver {
    /// `edges`: `(u, v, w)` with `u ≠ v`, both below `n`, and `0 < w ≤ MAX_WEIGHT` (checked by the
    /// caller). Every vertex starts at the largest doubled weight at it, a feasible dual.
    pub(super) fn new(n: usize, edges: &[(usize, usize, i64)], max_work: u64) -> Result<Solver> {
        let m = edges.len();
        let mut endpoint = Vec::with_capacity(2 * m);
        let mut weight = Vec::with_capacity(m);
        let mut degree = vec![0usize; n + 1];
        for &(u, v, w) in edges {
            endpoint.push(u);
            endpoint.push(v);
            weight.push(2 * w);
            *slot(&mut degree, u)? += 1;
            *slot(&mut degree, v)? += 1;
        }
        let mut adj_start = Vec::with_capacity(n + 1);
        let mut total = 0usize;
        for d in &degree {
            adj_start.push(total);
            total += d;
        }
        let mut fill = adj_start.clone();
        let mut adj = vec![0usize; total];
        for (k, &(u, v, _)) in edges.iter().enumerate() {
            let fu = slot(&mut fill, u)?;
            *slot(&mut adj, *fu)? = 2 * k + 1;
            *fu += 1;
            let fv = slot(&mut fill, v)?;
            *slot(&mut adj, *fv)? = 2 * k;
            *fv += 1;
        }
        let mut dual = vec![0i64; 2 * n];
        for (k, &w) in weight.iter().enumerate() {
            for v in [at(&endpoint, 2 * k)?, at(&endpoint, 2 * k + 1)?] {
                let d = slot(&mut dual, v)?;
                *d = (*d).max(w);
            }
        }
        Ok(Solver {
            n,
            endpoint,
            weight,
            adj_start,
            adj,
            mate: vec![NONE; n],
            label: vec![FREE; 2 * n],
            labelend: vec![NONE; 2 * n],
            inblossom: (0..n).collect(),
            parent: vec![NONE; 2 * n],
            children: vec![Vec::new(); 2 * n],
            links: vec![Vec::new(); 2 * n],
            base: (0..n).chain(std::iter::repeat_n(NONE, n)).collect(),
            bestedge: vec![NONE; n],
            unused: (n..2 * n).rev().collect(),
            dual,
            rate: vec![0; 2 * n],
            tau: 0,
            allowed: vec![false; m],
            queue: Vec::new(),
            events: BinaryHeap::new(),
            zero: (i64::MAX, NONE),
            // The `seen_*` stamps start at 0, so the first stage is 1.
            stage: 1,
            seen_vertex: vec![0; n],
            seen_top: vec![0; 2 * n],
            vertices: Vec::new(),
            tops: Vec::new(),
            best_set: Vec::new(),
            allowed_set: Vec::new(),
            work: 0,
            max_work,
            counts: [0; EVENTS],
        })
    }

    pub(super) fn work(&self) -> u64 {
        self.work
    }

    pub(super) fn counts(&self) -> [u64; EVENTS] {
        self.counts
    }

    /// The far endpoint of the matched edge at each vertex, or [`NONE`].
    pub(super) fn mates(&self) -> &[usize] {
        &self.mate
    }

    fn count(&mut self, event: usize) {
        if let Some(e) = self.counts.get_mut(event) {
            *e += 1;
        }
    }

    fn tick(&mut self, steps: usize) -> Result<()> {
        self.work = self.work.saturating_add(steps as u64);
        if self.work > self.max_work {
            return Err(Error::Limit(format!("the weighted matching needs more than {} steps", self.max_work)));
        }
        Ok(())
    }

    /// Where `v`'s far endpoints lie in `adj`.
    fn adjacency(&self, v: usize) -> Result<std::ops::Range<usize>> {
        Ok(at(&self.adj_start, v)?..at(&self.adj_start, v + 1)?)
    }

    fn ends(&self, k: usize) -> Result<(usize, usize)> {
        Ok((at(&self.endpoint, 2 * k)?, at(&self.endpoint, 2 * k + 1)?))
    }

    /// The dual of vertex or blossom `x` now.
    fn dual_of(&self, x: usize) -> Result<i64> {
        Ok(at(&self.dual, x)? + i64::from(at(&self.rate, x)?) * self.tau)
    }

    /// Change the rate of `x`'s dual, keeping its present value.
    fn set_rate(&mut self, x: usize, rate: i8) -> Result<()> {
        let now = self.dual_of(x)?;
        *slot(&mut self.dual, x)? = now - i64::from(rate) * self.tau;
        *slot(&mut self.rate, x)? = rate;
        Ok(())
    }

    /// Slack of edge `k` (ends in different top-level blossoms).
    fn slack(&self, k: usize) -> Result<i64> {
        let (u, v) = self.ends(k)?;
        Ok(self.dual_of(u)? + self.dual_of(v)? - 2 * at(&self.weight, k)?)
    }

    fn top(&self, v: usize) -> Result<usize> {
        at(&self.inblossom, v)
    }

    fn top_label(&self, v: usize) -> Result<u8> {
        at(&self.label, self.top(v)?)
    }

    /// Whether `b` is a blossom in use, at the top level, with label `t`.
    fn live_top(&self, b: usize, t: u8) -> Result<bool> {
        Ok(b >= self.n && at(&self.base, b)? != NONE && at(&self.parent, b)? == NONE && at(&self.label, b)? == t)
    }

    /// The vertices of blossom `b`, children in cycle order.
    fn leaves(&mut self, b: usize) -> Result<Vec<usize>> {
        let mut out = Vec::new();
        let mut stack = vec![b];
        while let Some(x) = stack.pop() {
            self.tick(1)?;
            if x < self.n {
                out.push(x);
            } else {
                stack.extend(self.children.get(x).ok_or_else(|| bug("blossom id"))?.iter().rev());
            }
        }
        Ok(out)
    }

    fn see_vertex(&mut self, v: usize) -> Result<()> {
        let s = slot(&mut self.seen_vertex, v)?;
        if *s != self.stage {
            *s = self.stage;
            self.vertices.push(v);
        }
        Ok(())
    }

    fn see_top(&mut self, b: usize) -> Result<()> {
        let s = slot(&mut self.seen_top, b)?;
        if *s != self.stage {
            *s = self.stage;
            self.tops.push(b);
        }
        Ok(())
    }

    fn set_bestedge(&mut self, v: usize, k: usize) -> Result<()> {
        // Every best edge is reset at the end of a stage, so `NONE` means "not listed yet".
        if std::mem::replace(slot(&mut self.bestedge, v)?, k) == NONE {
            self.best_set.push(v);
        }
        Ok(())
    }

    fn allow(&mut self, k: usize) -> Result<()> {
        let a = slot(&mut self.allowed, k)?;
        if !*a {
            *a = true;
            self.allowed_set.push(k);
        }
        Ok(())
    }

    fn push_event(&mut self, time: i64, kind: u8, id: usize) -> Result<()> {
        self.tick(1)?;
        if time < self.tau {
            return Err(bug("an event in the past"));
        }
        self.events.push(Reverse((time, kind, id)));
        Ok(())
    }

    /// Vertex `v` becomes an S-vertex: its dual falls from now on, it is scanned, and the time its
    /// dual reaches zero joins the running minimum.
    fn become_s(&mut self, v: usize) -> Result<()> {
        self.set_rate(v, -1)?;
        let when = self.tau + self.dual_of(v)?;
        if when < self.zero.0 {
            self.zero = (when, v);
        }
        self.see_vertex(v)?;
        self.queue.push(v);
        Ok(())
    }

    /// Greedy start: lower each exposed vertex's dual by the least slack at it (never below zero),
    /// then match it along the first zero-slack edge to an exposed neighbour. Duals stay feasible
    /// and even, and matched edges have zero slack (Kolmogorov 2009, for the maximisation).
    pub(super) fn warm_start(&mut self) -> Result<()> {
        for u in 0..self.n {
            if at(&self.mate, u)? != NONE {
                continue;
            }
            let near = self.adjacency(u)?;
            if near.is_empty() {
                continue;
            }
            self.tick(2 * near.len())?;
            let mut least = i64::MAX;
            for i in near.clone() {
                least = least.min(self.slack(at(&self.adj, i)? / 2)?);
            }
            let d = slot(&mut self.dual, u)?;
            *d -= least.min(*d).max(0);
            for i in near {
                let p = at(&self.adj, i)?;
                let w = at(&self.endpoint, p)?;
                if at(&self.mate, w)? == NONE && self.slack(p / 2)? == 0 {
                    *slot(&mut self.mate, u)? = p;
                    *slot(&mut self.mate, w)? = p ^ 1;
                    break;
                }
            }
        }
        Ok(())
    }

    /// Run to optimality: one stage per exposed vertex with a positive dual, in index order. A
    /// stage ends with its root matched or at a zero dual, and no vertex becomes such a root later.
    pub(super) fn solve(&mut self) -> Result<()> {
        for r in 0..self.n {
            if at(&self.mate, r)? != NONE || at(&self.dual, r)? == 0 {
                continue;
            }
            self.assign_label(r, S, NONE)?;
            self.run_stage()?;
            self.end_stage()?;
            if at(&self.mate, r)? == NONE && at(&self.dual, r)? > 0 {
                return Err(bug("a stage ended with its root still exposed"));
            }
        }
        Ok(())
    }

    /// Grow the tree until one augmentation.
    fn run_stage(&mut self) -> Result<()> {
        loop {
            if self.scan()? {
                return Ok(());
            }
            // The next event: the earliest queued one, unless an S-dual reaches zero first.
            let next = self.events.peek().map(|Reverse(e)| *e);
            if next.is_none_or(|(time, _, _)| self.zero.0 <= time) {
                let (time, v) = self.zero;
                if v == NONE {
                    return Err(bug("a stage with nothing left to happen"));
                }
                self.tau = time;
                self.count(FLIPPED);
                self.augment_path(v, NONE)?;
                return Ok(());
            }
            let Some(Reverse((time, kind, id))) = self.events.pop() else { return Err(bug("event queue")) };
            self.tick(1)?;
            // Valid queued times are exact and none is earlier, so moving the clock here keeps
            // every dual feasible even when this event turns out stale.
            self.tau = time;
            match kind {
                TO_FREE | BETWEEN_S => {
                    let (u, v) = self.ends(id)?;
                    if self.top(u)? == self.top(v)? || self.slack(id)? != 0 {
                        continue;
                    }
                    self.count(if kind == TO_FREE { TIGHT_TO_FREE } else { TIGHT_BETWEEN_S });
                    self.allow(id)?;
                    self.queue.push(if self.top_label(u)? == S { u } else { v });
                }
                EXPAND => {
                    if self.live_top(id, T)? && self.dual_of(id)? == 0 {
                        self.count(EXPANDED_MID_STAGE);
                        self.expand(id, false)?;
                    }
                }
                _ => return Err(bug("event kind")),
            }
        }
    }

    /// Scan the queued S-vertices. Returns whether an augmentation happened.
    fn scan(&mut self) -> Result<bool> {
        while let Some(v) = self.queue.pop() {
            let near = self.adjacency(v)?;
            self.tick(near.len() + 1)?;
            for i in near {
                let p = at(&self.adj, i)?;
                let k = p / 2;
                let w = at(&self.endpoint, p)?;
                let (bv, bw) = (self.top(v)?, self.top(w)?);
                if bv == bw {
                    continue;
                }
                let mut slack = 0;
                if !at(&self.allowed, k)? {
                    slack = self.slack(k)?;
                    if slack <= 0 {
                        self.allow(k)?;
                    }
                }
                let lw = at(&self.label, bw)?;
                if at(&self.allowed, k)? {
                    if lw == FREE {
                        let target = at(&self.base, bw)?;
                        if at(&self.mate, target)? == NONE {
                            // An exposed vertex outside the tree: augment to it.
                            if self.dual_of(target)? == 0 {
                                self.count(TO_EXPOSED_ZERO);
                            }
                            self.augment(k)?;
                            return Ok(true);
                        }
                        self.assign_label(w, T, p ^ 1)?;
                    } else if lw == S {
                        let base = self.scan_blossom(v, w)?;
                        if base == NONE {
                            return Err(bug("two roots in one tree"));
                        }
                        self.add_blossom(base, k)?;
                    } else if at(&self.label, w)? == FREE {
                        // w is inside a T-blossom but not yet reached itself; remember the edge
                        // for when the blossom is expanded.
                        *slot(&mut self.label, w)? = T;
                        *slot(&mut self.labelend, w)? = p ^ 1;
                        self.see_vertex(w)?;
                    }
                } else if lw == S {
                    // Both ends fall at rate 1: the gap closes at rate 2 (even, see the docs).
                    if slack % 2 != 0 {
                        return Err(bug("odd slack between S-blossoms"));
                    }
                    self.push_event(self.tau + slack / 2, BETWEEN_S, k)?;
                } else if at(&self.label, w)? == FREE {
                    // Slacks to a vertex outside the tree all fall at rate 1, so the least one
                    // now is the first to close: only it needs an event.
                    let current = at(&self.bestedge, w)?;
                    if current == NONE || slack < self.slack(current)? {
                        self.set_bestedge(w, k)?;
                        if lw == FREE {
                            self.push_event(self.tau + slack, TO_FREE, k)?;
                        }
                    }
                }
            }
        }
        Ok(false)
    }

    /// Label the top-level blossom of `w` with `t` through endpoint `p` (`NONE` for a root); a
    /// T-blossom's mate is labelled S in turn.
    fn assign_label(&mut self, w: usize, t: u8, p: usize) -> Result<()> {
        let (mut w, mut t, mut p) = (w, t, p);
        loop {
            let b = self.top(w)?;
            self.label_top(b, t, p)?;
            *slot(&mut self.label, w)? = t;
            *slot(&mut self.labelend, w)? = p;
            self.see_vertex(w)?;
            if t == S {
                return Ok(());
            }
            let m = at(&self.mate, at(&self.base, b)?)?;
            if m == NONE {
                return Err(bug("a T-blossom with an exposed base"));
            }
            w = at(&self.endpoint, m)?;
            t = S;
            p = m ^ 1;
        }
    }

    /// Give top-level blossom `b` label `t` through endpoint `p`, and its duals the rates that go
    /// with it.
    fn label_top(&mut self, b: usize, t: u8, p: usize) -> Result<()> {
        *slot(&mut self.label, b)? = t;
        *slot(&mut self.labelend, b)? = p;
        self.see_top(b)?;
        if b < self.n {
            return self.label_vertex(b, t);
        }
        for v in self.leaves(b)? {
            self.label_vertex(v, t)?;
        }
        self.set_rate(b, if t == S { 1 } else { -1 })?;
        if t == T {
            let when = self.tau + self.dual_of(b)?;
            self.push_event(when, EXPAND, b)?;
        }
        Ok(())
    }

    /// Set the rate of vertex `v`'s dual for label `t` of its top-level blossom.
    fn label_vertex(&mut self, v: usize, t: u8) -> Result<()> {
        if t == S {
            return self.become_s(v);
        }
        self.set_rate(v, 1)?;
        self.see_vertex(v)
    }

    /// Walk up from the S-vertices `v` and `w` in turn: the base of the first blossom both reach
    /// (a new blossom), or `NONE` when they reach different roots.
    fn scan_blossom(&mut self, v: usize, w: usize) -> Result<usize> {
        let mut path = Vec::new();
        let mut found = NONE;
        let (mut v, mut w) = (v, w);
        while v != NONE {
            self.tick(1)?;
            let b = self.top(v)?;
            if at(&self.label, b)? & MARK != 0 {
                found = at(&self.base, b)?;
                break;
            }
            path.push(b);
            *slot(&mut self.label, b)? = S | MARK;
            let le = at(&self.labelend, b)?;
            if le == NONE {
                v = NONE;
            } else {
                let t = at(&self.endpoint, le)?;
                let bt = self.top(t)?;
                v = at(&self.endpoint, at(&self.labelend, bt)?)?;
            }
            if w != NONE {
                std::mem::swap(&mut v, &mut w);
            }
        }
        for b in path {
            *slot(&mut self.label, b)? = S;
        }
        Ok(found)
    }

    /// Make a new S-blossom from the cycle closed by edge `k` through the blossom of `base`.
    fn add_blossom(&mut self, base: usize, k: usize) -> Result<()> {
        let (v, w) = self.ends(k)?;
        let bb = self.top(base)?;
        let b = self.unused.pop().ok_or_else(|| bug("no free blossom id"))?;
        self.count(MADE);
        *slot(&mut self.base, b)? = base;
        *slot(&mut self.parent, b)? = NONE;
        *slot(&mut self.parent, bb)? = b;
        let (mut path, mut links) = (Vec::new(), Vec::new());
        self.walk_to_base(self.top(v)?, bb, b, 0, &mut path, &mut links)?;
        path.push(bb);
        path.reverse();
        links.reverse();
        links.push(2 * k);
        self.walk_to_base(self.top(w)?, bb, b, 1, &mut path, &mut links)?;
        if path.iter().any(|&c| c >= self.n) {
            self.count(NESTED);
        }
        // The children's duals stop changing (only top-level blossoms move), the new blossom's
        // starts at zero rising.
        for &c in &path {
            if c >= self.n {
                self.set_rate(c, 0)?;
            }
        }
        *slot(&mut self.label, b)? = S;
        *slot(&mut self.labelend, b)? = at(&self.labelend, bb)?;
        // Ids return to `unused` with dual and rate zero.
        self.set_rate(b, 1)?;
        *slot(&mut self.children, b)? = path;
        *slot(&mut self.links, b)? = links;
        self.see_top(b)?;
        for x in self.leaves(b)? {
            let was_t = self.top_label(x)? == T;
            *slot(&mut self.inblossom, x)? = b;
            if was_t {
                // T-vertices become S: their duals turn round and they are scanned.
                self.become_s(x)?;
            }
        }
        Ok(())
    }

    /// Walk the tree from top-level blossom `x` down to `bb`, making each blossom on the way a child
    /// of `b` and recording the links (flipped by `flip`, 0 or 1).
    fn walk_to_base(&mut self, mut x: usize, bb: usize, b: usize, flip: usize, path: &mut Vec<usize>, links: &mut Vec<usize>) -> Result<()> {
        while x != bb {
            self.tick(1)?;
            *slot(&mut self.parent, x)? = b;
            path.push(x);
            let le = at(&self.labelend, x)?;
            if le == NONE {
                return Err(bug("blossom path ends at a root"));
            }
            links.push(le ^ flip);
            x = self.top(at(&self.endpoint, le)?)?;
        }
        Ok(())
    }

    /// Expand blossom `b`: at the end of a stage (and then every child blossom whose dual is zero
    /// too), or in mid-stage when it is a T-blossom whose dual reached zero, relabelling the even
    /// path of children from where the tree enters to the base.
    fn expand(&mut self, b0: usize, end_of_stage: bool) -> Result<()> {
        let mut stack = vec![b0];
        while let Some(b) = stack.pop() {
            let children = std::mem::take(slot(&mut self.children, b)?);
            let links = std::mem::take(slot(&mut self.links, b)?);
            self.tick(children.len())?;
            for &s in &children {
                *slot(&mut self.parent, s)? = NONE;
                if end_of_stage && s >= self.n && self.dual_of(s)? == 0 {
                    stack.push(s);
                    continue;
                }
                let leaves = if s < self.n { None } else { Some(self.leaves(s)?) };
                for &x in leaves.as_deref().unwrap_or(std::slice::from_ref(&s)) {
                    *slot(&mut self.inblossom, x)? = s;
                    if !end_of_stage {
                        // Its vertices stop rising until they are labelled again.
                        self.set_rate(x, 0)?;
                    }
                }
            }
            if !end_of_stage && at(&self.label, b)? == T {
                self.relabel_expanded(b, &children, &links)?;
            }
            *slot(&mut self.label, b)? = FREE;
            *slot(&mut self.labelend, b)? = NONE;
            *slot(&mut self.base, b)? = NONE;
            *slot(&mut self.dual, b)? = 0;
            *slot(&mut self.rate, b)? = 0;
            self.unused.push(b);
        }
        Ok(())
    }

    /// Children of an expanded T-blossom: the even alternating path from the entry child to the
    /// base child becomes T, S, …, T; the other children become free unless an S-vertex already
    /// reaches one of their vertices by a zero-slack edge, which then labels them T. A child left
    /// free queues the time its least-slack edge from the tree becomes tight.
    fn relabel_expanded(&mut self, b: usize, children: &[usize], links: &[usize]) -> Result<()> {
        let len = children.len();
        let entry_vertex = at(&self.endpoint, at(&self.labelend, b)? ^ 1)?;
        let entry = self.top(entry_vertex)?;
        let i = children.iter().position(|&c| c == entry).ok_or_else(|| bug("entry child"))?;
        let (mut j, step, trick) = even_side(i, len);
        let mut p = at(&self.labelend, b)?;
        while j != 0 {
            self.tick(1)?;
            let inner = link(links, j, trick)?;
            *slot(&mut self.label, at(&self.endpoint, p ^ 1)?)? = FREE;
            *slot(&mut self.label, at(&self.endpoint, inner ^ 1)?)? = FREE;
            self.assign_label(at(&self.endpoint, p ^ 1)?, T, p)?;
            self.allow(inner / 2)?;
            j += step;
            p = link(links, j, trick)?;
            self.allow(p / 2)?;
            j += step;
        }
        // The base child is T, entered through `p`; its mate outside is S already.
        let first = at(children, 0)?;
        let v = at(&self.endpoint, p ^ 1)?;
        self.label_top(first, T, p)?;
        *slot(&mut self.label, v)? = T;
        *slot(&mut self.labelend, v)? = p;
        self.see_vertex(v)?;
        j += step;
        loop {
            self.tick(1)?;
            let c = at(children, wrap(j, len))?;
            if c == entry {
                break;
            }
            if at(&self.label, c)? != S {
                let mut reached = NONE;
                let leaves = self.leaves(c)?;
                for &x in &leaves {
                    if at(&self.label, x)? != FREE {
                        reached = x;
                        break;
                    }
                }
                if reached != NONE {
                    *slot(&mut self.label, reached)? = FREE;
                    let m = at(&self.mate, at(&self.base, c)?)?;
                    if m == NONE {
                        return Err(bug("an exposed base inside a T-blossom"));
                    }
                    *slot(&mut self.label, at(&self.endpoint, m)?)? = FREE;
                    let le = at(&self.labelend, reached)?;
                    self.assign_label(reached, T, le)?;
                } else {
                    // Free now: its vertices' least-slack edges from the tree start to close.
                    for x in leaves {
                        let k = at(&self.bestedge, x)?;
                        if k != NONE {
                            let when = self.tau + self.slack(k)?;
                            self.push_event(when, TO_FREE, k)?;
                        }
                    }
                }
            }
            j += step;
        }
        Ok(())
    }

    /// Make vertex `v` the base of blossom `b0`, re-pairing the links of every blossom on the way.
    /// The sub-blossoms are independent, so they go on a stack in place of recursion.
    fn augment_blossom(&mut self, b0: usize, v0: usize) -> Result<()> {
        let mut stack = vec![(b0, v0)];
        while let Some((b, v)) = stack.pop() {
            let mut t = v;
            while at(&self.parent, t)? != b {
                self.tick(1)?;
                t = at(&self.parent, t)?;
                if t == NONE {
                    return Err(bug("vertex outside its blossom"));
                }
            }
            if t >= self.n {
                stack.push((t, v));
            }
            let mut children = std::mem::take(slot(&mut self.children, b)?);
            let mut links = std::mem::take(slot(&mut self.links, b)?);
            let len = children.len();
            self.tick(len)?;
            let i = children.iter().position(|&c| c == t).ok_or_else(|| bug("child of blossom"))?;
            let (mut j, step, trick) = even_side(i, len);
            while j != 0 {
                j += step;
                let t1 = at(&children, wrap(j, len))?;
                let p = link(&links, j, trick)?;
                if t1 >= self.n {
                    stack.push((t1, at(&self.endpoint, p)?));
                }
                j += step;
                let t2 = at(&children, wrap(j, len))?;
                if t2 >= self.n {
                    stack.push((t2, at(&self.endpoint, p ^ 1)?));
                }
                *slot(&mut self.mate, at(&self.endpoint, p)?)? = p ^ 1;
                *slot(&mut self.mate, at(&self.endpoint, p ^ 1)?)? = p;
            }
            children.rotate_left(i);
            links.rotate_left(i);
            *slot(&mut self.children, b)? = children;
            *slot(&mut self.links, b)? = links;
            *slot(&mut self.base, b)? = v;
        }
        Ok(())
    }

    /// Flip the alternating path from S-vertex `s` to its root, matching `s` through endpoint `p`
    /// (`NONE`: leave `s` exposed).
    fn augment_path(&mut self, s: usize, p: usize) -> Result<()> {
        let (mut s, mut p) = (s, p);
        loop {
            self.tick(1)?;
            let bs = self.top(s)?;
            if bs >= self.n {
                self.augment_blossom(bs, s)?;
            }
            *slot(&mut self.mate, s)? = p;
            let le = at(&self.labelend, bs)?;
            if le == NONE {
                return Ok(());
            }
            let bt = self.top(at(&self.endpoint, le)?)?;
            let lt = at(&self.labelend, bt)?;
            if lt == NONE {
                return Err(bug("a T-blossom without a label edge"));
            }
            s = at(&self.endpoint, lt)?;
            let j = at(&self.endpoint, lt ^ 1)?;
            if bt >= self.n {
                self.augment_blossom(bt, j)?;
            }
            *slot(&mut self.mate, j)? = lt;
            p = lt ^ 1;
        }
    }

    /// Augment along edge `k` from the tree to an exposed vertex outside it.
    fn augment(&mut self, k: usize) -> Result<()> {
        let (v, w) = self.ends(k)?;
        self.augment_path(v, 2 * k + 1)?;
        self.augment_path(w, 2 * k)
    }

    /// Fix every dual touched at its present value, expand the top-level S-blossoms whose dual is
    /// zero, and reset the labels for the next stage.
    fn end_stage(&mut self) -> Result<()> {
        let mut touched = std::mem::take(&mut self.vertices);
        let tops = std::mem::take(&mut self.tops);
        for &x in touched.iter().chain(&tops) {
            self.set_rate(x, 0)?;
        }
        self.tau = 0;
        for &b in &tops {
            if self.live_top(b, S)? && at(&self.dual, b)? == 0 {
                self.count(EXPANDED_AT_END);
                self.expand(b, true)?;
            }
        }
        for &x in touched.iter().chain(&tops) {
            *slot(&mut self.label, x)? = FREE;
            *slot(&mut self.labelend, x)? = NONE;
        }
        for v in std::mem::take(&mut self.best_set) {
            *slot(&mut self.bestedge, v)? = NONE;
        }
        for k in std::mem::take(&mut self.allowed_set) {
            *slot(&mut self.allowed, k)? = false;
        }
        touched.clear();
        self.vertices = touched;
        self.queue.clear();
        self.events.clear();
        self.zero = (i64::MAX, NONE);
        self.stage = self.stage.checked_add(1).ok_or_else(|| bug("stage count"))?;
        Ok(())
    }

    /// Check the optimality certificate of the result against the LP of Edmonds 1965b: a valid
    /// matching, feasible duals (every slack, `y` and `z` at least zero), zero slack on matched
    /// edges, zero `y` on exposed vertices, and every blossom with `z > 0` full.
    /// Every check is charged to the work budget.
    pub(super) fn certify(&mut self) -> Result<()> {
        let n = self.n;
        self.tick(n)?;
        if self.rate.iter().any(|&r| r != 0) || self.tau != 0 {
            return Err(bug("duals still moving"));
        }
        for v in 0..n {
            let d = at(&self.dual, v)?;
            let m = at(&self.mate, v)?;
            if d < 0 {
                return Err(bug("a negative vertex dual"));
            }
            if m == NONE {
                if d != 0 {
                    return Err(bug("an exposed vertex with a positive dual"));
                }
            } else if at(&self.mate, at(&self.endpoint, m)?)? != (m ^ 1) || at(&self.endpoint, m ^ 1)? != v {
                return Err(bug("an inconsistent mate"));
            }
        }
        let mut member = vec![NONE; n];
        for b in n..2 * n {
            if at(&self.base, b)? == NONE {
                continue;
            }
            let z = at(&self.dual, b)?;
            if z < 0 {
                return Err(bug("a negative blossom dual"));
            }
            if z == 0 {
                continue;
            }
            let leaves = self.leaves(b)?;
            self.tick(2 * leaves.len())?;
            for &x in &leaves {
                *slot(&mut member, x)? = b;
            }
            let mut inside = 0usize;
            for &x in &leaves {
                let m = at(&self.mate, x)?;
                if m != NONE && at(&member, at(&self.endpoint, m)?)? == b {
                    inside += 1;
                }
            }
            if inside + 1 != leaves.len() {
                return Err(bug("a blossom with a positive dual is not full"));
            }
        }
        let mut chain = vec![NONE; 2 * n];
        for k in 0..self.weight.len() {
            self.tick(1)?;
            let (u, v) = self.ends(k)?;
            if self.top(u)? != self.top(v)? {
                // In no blossom together: the slack is the vertices' alone.
                let slack = self.slack(k)?;
                if slack < 0 || (at(&self.mate, u)? == 2 * k + 1 && slack != 0) {
                    return Err(bug("an edge with negative slack, or a matched edge with positive slack"));
                }
                continue;
            }
            let mut a = at(&self.parent, u)?;
            while a != NONE {
                self.tick(1)?;
                *slot(&mut chain, a)? = k;
                a = at(&self.parent, a)?;
            }
            let mut z = 0i64;
            let mut a = at(&self.parent, v)?;
            while a != NONE {
                self.tick(1)?;
                if at(&chain, a)? == k {
                    z += at(&self.dual, a)?;
                }
                a = at(&self.parent, a)?;
            }
            let slack = self.slack(k)? + 2 * z;
            if slack < 0 {
                return Err(bug("an edge with negative slack"));
            }
            if at(&self.mate, u)? == 2 * k + 1 && slack != 0 {
                return Err(bug("a matched edge with positive slack"));
            }
        }
        Ok(())
    }
}
