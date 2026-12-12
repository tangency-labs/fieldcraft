//! Edmonds' primal–dual blossom algorithm for a maximum-weight matching of a general graph, one
//! alternating tree per stage, with the tree's dual changes found from a queue of timed events.
//! See [`super`] for the sources and the certificate.
//!
//! **Duals and units.** The linear programme (Edmonds 1965b) has a dual `y_v ≥ 0` per vertex and
//! `z_B ≥ 0` per odd set `B`; edge `(a, b)` is feasible when `y_a + y_b + Σ z_B ≥ w` over the
//! blossoms holding both ends. Its optimal duals are half-integral, so everything here is kept in
//! one doubled unit: `W = 2w`, `U_v = 2y_v`, `Z_B = 2z_B`, and the slack of an edge is
//! `U_a + U_b + Σ Z_B − W`, all integers.
//!
//! **Blossoms.** Vertices are nodes `0..n`; a blossom is a node from `n` on, an odd cycle of child
//! nodes held as `children[0..k]` with `children[0]` the child holding the base, and
//! `links[i]` = the edge joining `children[i]` to `children[i + 1]` (cyclically), with its end in
//! the first child (`near`) and its end in the second (`far`). Link `i` is matched exactly when
//! `i` is odd, and the base of every child other than the first is the end of its matched link.
//! `top[v]` is the outermost blossom (or the vertex itself) holding `v`, and `parent` the blossom
//! directly holding a node. Every walk over blossoms uses an explicit stack, since they nest up to
//! `n / 2` deep.
//!
//! **Stages** (Galil 1986, §4). A stage grows one alternating tree from one exposed vertex with a
//! positive dual. Its top-level nodes are *outer* (S: the root and the far side of every matched
//! edge) or *inner* (T); the rest are free. As the stage's clock `τ` runs, outer vertices' duals
//! fall at rate 1, inner vertices' rise at rate 1, outer blossoms' `Z` rises at rate 2 and inner
//! ones' falls at rate 2, which keeps every edge in the tree tight and every edge feasible. Each
//! vertex and blossom keeps its dual as a value, the time it was set and a rate, so a change of
//! clock costs nothing; what happens next is one of four events, kept in a priority queue by time
//! (the organisation of Galil, Micali and Gabow 1986):
//! - an edge from an outer vertex to a free one becomes tight (its slack falls at rate 1): the free
//!   node joins as inner and its mate as outer, or, when the free node's base is exposed, the path
//!   through the tree is augmented;
//! - an edge between two outer nodes becomes tight (rate 2): the cycle they close through their
//!   nearest common outer ancestor becomes a new outer blossom;
//! - an inner blossom's `Z` reaches zero: it is expanded, the even side of its cycle staying in the
//!   tree as inner and outer children and the rest becoming free;
//! - an outer vertex's dual reaches zero: the stage ends (below).
//!
//! An event is queued when the nodes it is about take the labels it needs (an edge when one end
//! becomes outer or free, a vertex when it becomes outer, a blossom when it becomes inner) at the
//! time it will happen at the current rates; rates only change with labels, so an event whose
//! nodes have since changed label is checked when it comes up and dropped. A stage therefore costs
//! about the size of its tree times a logarithm, not the size of the graph.
//!
//! **Ending a stage with unequal exposed duals.** Galil's algorithm gives every vertex the same
//! starting dual, so all exposed vertices keep equal duals and the stage that drives them to zero
//! ends the algorithm. The greedy start (Kolmogorov 2009) breaks that equality, so a stage grows
//! from one exposed vertex with a positive dual and treats every other exposed vertex as a free
//! node it may augment to. When an outer vertex `v` reaches zero first: if `v` is the root, it is
//! exposed at zero and meets its condition; otherwise the even alternating path from `v` to the
//! root is flipped, which leaves `v` exposed at zero and the root matched. That is an augmentation
//! along a zero-weight edge from `v` to a private dummy vertex, the standard reduction of a
//! maximum-weight matching to a perfect one, so every complementary slackness condition still
//! holds. Every stage leaves its root matched or at zero, and an exposed vertex at zero is never a
//! root again, so there are at most `n` stages. At the end of a stage, blossoms whose `Z` is zero
//! are expanded (Galil 1986).
//!
//! **Integrality.** All starting duals are even. The vertices of one tree are joined by tight edges
//! (inside blossoms too, where `Z` is even), so they share the root's parity, and the slack between
//! two outer vertices is even: every event time is an integer and the arithmetic is exact.
//!
//! **Bounds.** Weights are at most [`super::MAX_WEIGHT`] (2⁵⁵), so `W ≤ 2⁵⁶` and a vertex starts at
//! most there; duals only fall while outer and rise while inner up to a matched edge's `W`, so
//! values stay far from `i64::MAX`, and every sum is formed in `i128` and checked on the way back.
//! Every step adds to a work counter, and the run stops with [`Error::Limit`] at the cap, set-up
//! included (charged before anything graph-sized is allocated). Arrays are reserved fallibly, so a
//! graph too large for memory is a limit, never an abort.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use crate::{Error, Result};

/// How many kinds of event [`Solver::counts`] reports.
pub(super) const EVENTS: usize = 9;

/// What each count of `Solver::counts` is (the tests' table; only they read it).
#[cfg(test)]
pub(super) const EVENT_NAMES: [&str; EVENTS] = [
    "augmentations to an exposed vertex with a positive dual",
    "augmentations to an exposed vertex at zero dual",
    "trees grown by a matched pair",
    "blossoms made",
    "blossoms made around a blossom",
    "inner blossoms expanded in mid-stage",
    "blossoms expanded at the end of a stage",
    "paths flipped from an outer vertex at zero dual",
    "roots at zero dual",
];

const AUGMENTED: usize = 0;
const AUGMENTED_TO_ZERO: usize = 1;
const GREW: usize = 2;
const MADE: usize = 3;
const MADE_AROUND: usize = 4;
const EXPANDED_IN_STAGE: usize = 5;
const EXPANDED_AT_END: usize = 6;
const FLIPPED: usize = 7;
const ROOT_AT_ZERO: usize = 8;

/// No vertex, edge or node.
const NONE: u32 = u32::MAX;

/// Event kinds, in the order they are taken at equal times.
const AT_ZERO: u8 = 0;
const TIGHT: u8 = 1;
const DISSOLVE: u8 = 2;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Label {
    Free,
    Outer,
    Inner,
}

impl Label {
    /// The rate of a vertex dual under this label (a blossom's `Z` moves at minus twice it).
    fn rate(self) -> i64 {
        match self {
            Label::Free => 0,
            Label::Outer => -1,
            Label::Inner => 1,
        }
    }
}

/// An edge seen from one side: `near` is its end on that side, `far` the other.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Link {
    edge: u32,
    near: u32,
    far: u32,
}

const NO_LINK: Link = Link { edge: NONE, near: NONE, far: NONE };

impl Link {
    fn reversed(self) -> Link {
        Link { edge: self.edge, near: self.far, far: self.near }
    }
}

#[derive(Debug, Clone)]
struct Blossom {
    children: Vec<u32>,
    links: Vec<Link>,
    base: u32,
    /// `Z` at time `zsince`, moving at `zrate` per unit of the clock.
    z: i64,
    zrate: i64,
    zsince: i64,
    alive: bool,
}

fn bug(what: &str) -> Error {
    Error::Failed(format!("maximum-weight matching: {what}"))
}

fn get<X: Copy>(v: &[X], i: u32) -> Result<X> {
    v.get(i as usize).copied().ok_or_else(|| bug("index out of range"))
}

fn get_mut<X>(v: &mut [X], i: u32) -> Result<&mut X> {
    v.get_mut(i as usize).ok_or_else(|| bug("index out of range"))
}

/// A vector of `len` copies of `value`, or [`Error::Limit`] when it cannot be allocated.
fn filled<X: Clone>(len: usize, value: X) -> Result<Vec<X>> {
    let mut v = Vec::new();
    v.try_reserve_exact(len).map_err(|_| Error::Limit(format!("a matching graph needing {len} entries does not fit in memory")))?;
    v.resize(len, value);
    Ok(v)
}

/// Append `x` to `v`, or [`Error::Limit`] when `v` cannot grow: a buffer that grows after set-up
/// never aborts the process.
fn put<X>(v: &mut Vec<X>, x: X) -> Result<()> {
    v.try_reserve(1).map_err(|_| Error::Limit("the matching ran out of memory".into()))?;
    v.push(x);
    Ok(())
}

fn narrow(x: i128) -> Result<i64> {
    i64::try_from(x).map_err(|_| bug("a dual left the range of its type"))
}

pub(super) struct Solver {
    n: usize,
    ends: Vec<[u32; 2]>,
    /// Doubled weights `W`.
    weight: Vec<i64>,
    /// The edges at vertex `v` are `incident[first[v]..first[v + 1]]`, in index order.
    first: Vec<u32>,
    incident: Vec<u32>,
    /// Vertex duals `U` at time `since`, moving at `rate`.
    dual: Vec<i64>,
    rate: Vec<i64>,
    since: Vec<i64>,
    /// The matched edge at each vertex.
    mate: Vec<u32>,
    top: Vec<u32>,
    /// Per node (vertices, then blossoms).
    parent: Vec<u32>,
    label: Vec<Label>,
    /// The edge to the node's parent in the tree: matched for an outer node, not for an inner one.
    tree: Vec<Link>,
    seen: Vec<u32>,
    blossoms: Vec<Blossom>,
    recycled: Vec<u32>,
    stamp: u32,
    clock: i64,
    queue: BinaryHeap<Reverse<(i64, u8, u32)>>,
    touched_vertices: Vec<u32>,
    touched_nodes: Vec<u32>,
    work: u64,
    max_work: u64,
    counts: [u64; EVENTS],
}

impl Solver {
    /// A solver for `n` vertices and the edges `(a, b, w)` (`a ≠ b`, both below `n`,
    /// `0 < w ≤ MAX_WEIGHT`), every vertex starting at the largest weight of its edges.
    pub(super) fn new(n: usize, edges: &[(usize, usize, i64)], max_work: u64) -> Result<Solver> {
        let mut s = Solver {
            n,
            ends: Vec::new(),
            weight: Vec::new(),
            first: Vec::new(),
            incident: Vec::new(),
            dual: Vec::new(),
            rate: Vec::new(),
            since: Vec::new(),
            mate: Vec::new(),
            top: Vec::new(),
            parent: Vec::new(),
            label: Vec::new(),
            tree: Vec::new(),
            seen: Vec::new(),
            blossoms: Vec::new(),
            recycled: Vec::new(),
            stamp: 0,
            clock: 0,
            queue: BinaryHeap::new(),
            touched_vertices: Vec::new(),
            touched_nodes: Vec::new(),
            work: 0,
            max_work,
            counts: [0; EVENTS],
        };
        let m = edges.len();
        // Set-up is charged before anything graph-sized is allocated or scanned.
        s.charge((n as u64).saturating_add((m as u64).saturating_mul(2)))?;
        // Node ids (vertices and up to n / 2 blossoms) and incidence offsets are u32.
        let cap = (u32::MAX / 2) as usize;
        if n > cap || m > cap {
            return Err(Error::Limit(format!("a matching graph of {n} vertices and {m} edges is too large for this solver")));
        }
        s.ends = filled(m, [0u32; 2])?;
        s.weight = filled(m, 0i64)?;
        s.first = filled(n + 1, 0u32)?;
        s.dual = filled(n, 0i64)?;
        for (k, &(a, b, w)) in edges.iter().enumerate() {
            if a >= n || b >= n || a == b || w <= 0 || w > super::MAX_WEIGHT {
                return Err(bug("an edge reached the solver unchecked"));
            }
            let (a, b) = (a as u32, b as u32);
            let big = 2 * w;
            *get_mut(&mut s.ends, k as u32)? = [a, b];
            *get_mut(&mut s.weight, k as u32)? = big;
            for v in [a, b] {
                *get_mut(&mut s.first, v + 1)? += 1;
                let d = get_mut(&mut s.dual, v)?;
                *d = (*d).max(big);
            }
        }
        for v in 0..n as u32 {
            let before = get(&s.first, v)?;
            *get_mut(&mut s.first, v + 1)? += before;
        }
        s.incident = filled(2 * m, NONE)?;
        let mut fill = filled(n, 0u32)?;
        for v in 0..n as u32 {
            *get_mut(&mut fill, v)? = get(&s.first, v)?;
        }
        for (k, &[a, b]) in s.ends.iter().enumerate() {
            for v in [a, b] {
                let slot = get_mut(&mut fill, v)?;
                let at = *slot;
                *slot += 1;
                *s.incident.get_mut(at as usize).ok_or_else(|| bug("incidence"))? = k as u32;
            }
        }
        s.rate = filled(n, 0i64)?;
        s.since = filled(n, 0i64)?;
        s.mate = filled(n, NONE)?;
        s.top = filled(n, 0u32)?;
        for (v, t) in s.top.iter_mut().enumerate() {
            *t = v as u32;
        }
        s.parent = filled(n, NONE)?;
        s.label = filled(n, Label::Free)?;
        s.tree = filled(n, NO_LINK)?;
        s.seen = filled(n, 0u32)?;
        Ok(s)
    }

    pub(super) fn work(&self) -> u64 {
        self.work
    }

    pub(super) fn counts(&self) -> [u64; EVENTS] {
        self.counts
    }

    fn charge(&mut self, steps: u64) -> Result<()> {
        self.work = self.work.saturating_add(steps);
        if self.work > self.max_work {
            return Err(Error::Limit(format!("the matching stopped at its cap of {} steps", self.max_work)));
        }
        Ok(())
    }

    // ---- Small accessors --------------------------------------------------------------------

    fn is_blossom(&self, x: u32) -> bool {
        x as usize >= self.n
    }

    fn blossom(&self, x: u32) -> Result<&Blossom> {
        let i = (x as usize).checked_sub(self.n).ok_or_else(|| bug("a vertex taken for a blossom"))?;
        self.blossoms.get(i).ok_or_else(|| bug("blossom id"))
    }

    fn blossom_mut(&mut self, x: u32) -> Result<&mut Blossom> {
        let i = (x as usize).checked_sub(self.n).ok_or_else(|| bug("a vertex taken for a blossom"))?;
        self.blossoms.get_mut(i).ok_or_else(|| bug("blossom id"))
    }

    fn base(&self, x: u32) -> Result<u32> {
        if self.is_blossom(x) { Ok(self.blossom(x)?.base) } else { Ok(x) }
    }

    fn other(&self, e: u32, v: u32) -> Result<u32> {
        let [a, b] = get(&self.ends, e)?;
        if a == v {
            Ok(b)
        } else if b == v {
            Ok(a)
        } else {
            Err(bug("a vertex taken for an end of an edge it is not on"))
        }
    }

    fn edges_at(&self, v: u32) -> Result<std::ops::Range<usize>> {
        Ok(get(&self.first, v)? as usize..get(&self.first, v + 1)? as usize)
    }

    /// The dual of vertex `v` now.
    fn current(&self, v: u32) -> Result<i64> {
        let d = i128::from(get(&self.dual, v)?);
        let r = i128::from(get(&self.rate, v)?);
        narrow(d + r * (i128::from(self.clock) - i128::from(get(&self.since, v)?)))
    }

    /// The `Z` of blossom `b` now.
    fn zcurrent(&self, b: u32) -> Result<i64> {
        let bl = self.blossom(b)?;
        narrow(i128::from(bl.z) + i128::from(bl.zrate) * (i128::from(self.clock) - i128::from(bl.zsince)))
    }

    /// Fold the dual of `v` up to now, then let it move at `rate`.
    fn settle(&mut self, v: u32, rate: i64) -> Result<()> {
        let now = self.current(v)?;
        *get_mut(&mut self.dual, v)? = now;
        *get_mut(&mut self.since, v)? = self.clock;
        *get_mut(&mut self.rate, v)? = rate;
        Ok(())
    }

    fn zsettle(&mut self, b: u32, zrate: i64) -> Result<()> {
        let now = self.zcurrent(b)?;
        let clock = self.clock;
        let bl = self.blossom_mut(b)?;
        bl.z = now;
        bl.zsince = clock;
        bl.zrate = zrate;
        Ok(())
    }

    /// The slack of edge `e` now, for ends in different top-level nodes.
    fn slack(&self, e: u32) -> Result<i64> {
        let [a, b] = get(&self.ends, e)?;
        narrow(i128::from(self.current(a)?) + i128::from(self.current(b)?) - i128::from(get(&self.weight, e)?))
    }

    /// The vertices inside node `x`.
    fn leaves(&mut self, x: u32) -> Result<Vec<u32>> {
        let mut out = Vec::new();
        let mut stack = Vec::new();
        put(&mut stack, x)?;
        while let Some(y) = stack.pop() {
            self.charge(1)?;
            if self.is_blossom(y) {
                let k = self.blossom(y)?.children.len();
                for i in (0..k).rev() {
                    let c = *self.blossom(y)?.children.get(i).ok_or_else(|| bug("child index"))?;
                    put(&mut stack, c)?;
                }
            } else {
                put(&mut out, y)?;
            }
        }
        Ok(out)
    }

    fn push(&mut self, time: i64, kind: u8, id: u32) -> Result<()> {
        if time < self.clock {
            return Err(bug("an event in the past"));
        }
        self.charge(1)?;
        self.queue.try_reserve(1).map_err(|_| Error::Limit("the matching's event queue ran out of memory".into()))?;
        self.queue.push(Reverse((time, kind, id)));
        Ok(())
    }

    // ---- The greedy start -------------------------------------------------------------------

    /// Kolmogorov's greedy start, for the maximisation: vertex by vertex, an exposed vertex's dual
    /// falls by its least slack (not below zero), and it is matched along the first edge that is
    /// then tight to an exposed neighbour.
    pub(super) fn warm_start(&mut self) -> Result<()> {
        for v in 0..self.n as u32 {
            self.charge(1)?;
            let dv = get(&self.dual, v)?;
            if get(&self.mate, v)? != NONE || dv == 0 {
                continue;
            }
            let range = self.edges_at(v)?;
            let mut least = dv;
            for i in range.clone() {
                self.charge(1)?;
                let e = get(&self.incident, i as u32)?;
                let o = self.other(e, v)?;
                let slack = narrow(i128::from(dv) + i128::from(get(&self.dual, o)?) - i128::from(get(&self.weight, e)?))?;
                least = least.min(slack);
            }
            let dv = dv - least;
            *get_mut(&mut self.dual, v)? = dv;
            for i in range {
                self.charge(1)?;
                let e = get(&self.incident, i as u32)?;
                let o = self.other(e, v)?;
                if get(&self.mate, o)? == NONE && i128::from(dv) + i128::from(get(&self.dual, o)?) == i128::from(get(&self.weight, e)?) {
                    *get_mut(&mut self.mate, v)? = e;
                    *get_mut(&mut self.mate, o)? = e;
                    break;
                }
            }
        }
        Ok(())
    }

    // ---- Stages -----------------------------------------------------------------------------

    pub(super) fn solve(&mut self) -> Result<()> {
        for v in 0..self.n as u32 {
            self.charge(1)?;
            if get(&self.mate, v)? == NONE && get(&self.dual, v)? > 0 {
                self.stage(v)?;
            }
        }
        Ok(())
    }

    /// One stage, rooted at the exposed vertex `r`.
    fn stage(&mut self, r: u32) -> Result<()> {
        self.clock = 0;
        self.queue.clear();
        let root = get(&self.top, r)?;
        self.label_node(root, Label::Outer, NO_LINK)?;
        loop {
            let Some(Reverse((time, kind, id))) = self.queue.pop() else {
                return Err(bug("a stage ran out of events"));
            };
            self.charge(1)?;
            if time < self.clock {
                return Err(bug("the clock ran backwards"));
            }
            self.clock = time;
            let done = match kind {
                AT_ZERO => self.at_zero(id, r)?,
                TIGHT => self.tight(id)?,
                DISSOLVE => {
                    self.dissolve(id)?;
                    false
                }
                _ => return Err(bug("an unknown event")),
            };
            if done {
                break;
            }
        }
        self.end_stage()
    }

    /// Give top-level node `x` a label and tree link, set its duals moving, and queue what can
    /// happen to it.
    fn label_node(&mut self, x: u32, label: Label, link: Link) -> Result<()> {
        *get_mut(&mut self.label, x)? = label;
        *get_mut(&mut self.tree, x)? = link;
        put(&mut self.touched_nodes, x)?;
        let leaves = self.leaves(x)?;
        for &v in &leaves {
            self.settle(v, label.rate())?;
            put(&mut self.touched_vertices, v)?;
            if label == Label::Outer {
                let at = narrow(i128::from(self.clock) + i128::from(get(&self.dual, v)?))?;
                self.push(at, AT_ZERO, v)?;
            }
        }
        if self.is_blossom(x) {
            self.zsettle(x, -2 * label.rate())?;
            if label == Label::Inner {
                let z = self.blossom(x)?.z;
                if z < 0 || z % 2 != 0 {
                    return Err(bug("an inner blossom's dual is odd or negative"));
                }
                let at = narrow(i128::from(self.clock) + i128::from(z / 2))?;
                self.push(at, DISSOLVE, x)?;
            }
        }
        match label {
            Label::Outer => {
                for &v in &leaves {
                    self.scan(v, false)?;
                }
            }
            Label::Free => {
                for &v in &leaves {
                    self.scan(v, true)?;
                }
            }
            Label::Inner => {}
        }
        Ok(())
    }

    /// Queue the edges at vertex `v` that can become tight: from an outer `v` to outer and free
    /// nodes, or (`free_side`) from a free `v` to outer nodes.
    fn scan(&mut self, v: u32, free_side: bool) -> Result<()> {
        let own = get(&self.top, v)?;
        for i in self.edges_at(v)? {
            self.charge(1)?;
            let e = get(&self.incident, i as u32)?;
            let o = self.other(e, v)?;
            let other = get(&self.top, o)?;
            if other == own {
                continue;
            }
            let slack = self.slack(e)?;
            if slack < 0 {
                return Err(bug("an infeasible edge"));
            }
            let wait = match (free_side, get(&self.label, other)?) {
                (false, Label::Outer) => {
                    if slack % 2 != 0 {
                        return Err(bug("an odd slack between outer vertices"));
                    }
                    slack / 2
                }
                (false, Label::Free) | (true, Label::Outer) => slack,
                _ => continue,
            };
            let at = narrow(i128::from(self.clock) + i128::from(wait))?;
            self.push(at, TIGHT, e)?;
        }
        Ok(())
    }

    /// Outer vertex `v` reached zero dual: the stage ends. Returns true.
    fn at_zero(&mut self, v: u32, r: u32) -> Result<bool> {
        if get(&self.label, get(&self.top, v)?)? != Label::Outer || self.current(v)? != 0 {
            return Err(bug("a zero-dual event out of step"));
        }
        if get(&self.mate, v)? == NONE {
            if v != r {
                return Err(bug("an exposed vertex in the tree other than its root"));
            }
            self.counts[ROOT_AT_ZERO] += 1;
        } else {
            self.counts[FLIPPED] += 1;
            self.augment_from(v, NONE)?;
        }
        Ok(true)
    }

    /// Edge `e` may have become tight. Returns true when the stage ended (an augmentation).
    fn tight(&mut self, e: u32) -> Result<bool> {
        let [a, b] = get(&self.ends, e)?;
        let (ta, tb) = (get(&self.top, a)?, get(&self.top, b)?);
        if ta == tb {
            return Ok(false);
        }
        let (la, lb) = (get(&self.label, ta)?, get(&self.label, tb)?);
        let (s, x) = match (la, lb) {
            (Label::Outer, Label::Outer) | (Label::Outer, Label::Free) => (a, b),
            (Label::Free, Label::Outer) => (b, a),
            _ => return Ok(false),
        };
        let slack = self.slack(e)?;
        if slack < 0 {
            return Err(bug("an edge passed tight without its event"));
        }
        if slack > 0 {
            return Ok(false);
        }
        if la == lb {
            self.make_blossom(a, b, e)?;
            return Ok(false);
        }
        self.reach(s, x, e)
    }

    /// The tight edge `e` from outer vertex `s` to free vertex `x`: grow the tree, or augment when
    /// `x`'s node has an exposed base. Returns true when it augmented.
    fn reach(&mut self, s: u32, x: u32, e: u32) -> Result<bool> {
        let free = get(&self.top, x)?;
        let base = self.base(free)?;
        let matched = get(&self.mate, base)?;
        if matched == NONE {
            let k = if self.current(base)? == 0 { AUGMENTED_TO_ZERO } else { AUGMENTED };
            self.counts[k] += 1;
            self.rebase(free, x)?;
            *get_mut(&mut self.mate, x)? = e;
            self.augment_from(s, e)?;
            return Ok(true);
        }
        self.counts[GREW] += 1;
        let m = self.other(matched, base)?;
        let beyond = get(&self.top, m)?;
        if get(&self.label, beyond)? != Label::Free {
            return Err(bug("the mate of a free node is in the tree"));
        }
        self.label_node(free, Label::Inner, Link { edge: e, near: x, far: s })?;
        self.label_node(beyond, Label::Outer, Link { edge: matched, near: m, far: base })?;
        Ok(false)
    }

    /// Match outer vertex `v` along `edge` (or leave it exposed, `NONE`) and flip the path from its
    /// node to the root of the tree.
    fn augment_from(&mut self, v: u32, edge: u32) -> Result<()> {
        let (mut v, mut edge) = (v, edge);
        loop {
            self.charge(1)?;
            let outer = get(&self.top, v)?;
            if get(&self.label, outer)? != Label::Outer {
                return Err(bug("an augmenting path left the outer nodes"));
            }
            let up = get(&self.tree, outer)?;
            self.rebase(outer, v)?;
            *get_mut(&mut self.mate, v)? = edge;
            if up.edge == NONE {
                return Ok(());
            }
            let inner = get(&self.top, up.far)?;
            if get(&self.label, inner)? != Label::Inner {
                return Err(bug("an augmenting path left the inner nodes"));
            }
            let next = get(&self.tree, inner)?;
            self.rebase(inner, next.near)?;
            *get_mut(&mut self.mate, next.near)? = next.edge;
            v = next.far;
            edge = next.edge;
        }
    }

    /// The child of blossom `b` that holds vertex `v`, and its index.
    fn child_holding(&mut self, b: u32, v: u32) -> Result<(u32, usize)> {
        let mut x = v;
        loop {
            self.charge(1)?;
            let p = get(&self.parent, x)?;
            if p == b {
                break;
            }
            if p == NONE {
                return Err(bug("a vertex outside the blossom asked of it"));
            }
            x = p;
        }
        let k = self.blossom(b)?.children.len() as u64;
        self.charge(k)?;
        let i = self.blossom(b)?.children.iter().position(|&c| c == x).ok_or_else(|| bug("a child missing from its blossom"))?;
        Ok((x, i))
    }

    /// Make vertex `v` the base of node `b`, re-matching the inside of `b` so that every vertex of
    /// it but `v` is matched within it. The match of `v` itself is the caller's.
    fn rebase(&mut self, b: u32, v: u32) -> Result<()> {
        let mut stack = Vec::new();
        put(&mut stack, (b, v))?;
        while let Some((b, v)) = stack.pop() {
            self.charge(1)?;
            if !self.is_blossom(b) {
                continue;
            }
            let (child, i) = self.child_holding(b, v)?;
            put(&mut stack, (child, v))?;
            let k = self.blossom(b)?.children.len();
            if i != 0 {
                // The even way round from child i to child 0 swaps matched and unmatched links;
                // the links that become matched are every other one, starting next to child 0.
                let newly = if i % 2 == 0 { (0..i - 1).step_by(2) } else { (i + 1..k).step_by(2) };
                self.charge(newly.len() as u64)?;
                for j in newly {
                    let bl = self.blossom(b)?;
                    let link = *bl.links.get(j).ok_or_else(|| bug("link index"))?;
                    let first = *bl.children.get(j).ok_or_else(|| bug("child index"))?;
                    let second = *bl.children.get((j + 1) % k).ok_or_else(|| bug("child index"))?;
                    *get_mut(&mut self.mate, link.near)? = link.edge;
                    *get_mut(&mut self.mate, link.far)? = link.edge;
                    put(&mut stack, (first, link.near))?;
                    put(&mut stack, (second, link.far))?;
                }
                let bl = self.blossom_mut(b)?;
                bl.children.rotate_left(i);
                bl.links.rotate_left(i);
            }
            self.blossom_mut(b)?.base = v;
        }
        Ok(())
    }

    /// The outer node above outer node `x` in the tree, or `NONE` at the root.
    fn outer_parent(&self, x: u32) -> Result<u32> {
        let up = get(&self.tree, x)?;
        if up.edge == NONE {
            return Ok(NONE);
        }
        let inner = get(&self.top, up.far)?;
        let next = get(&self.tree, inner)?;
        if next.edge == NONE {
            return Err(bug("an inner node without a parent"));
        }
        get(&self.top, next.far)
    }

    /// The nodes from outer node `from` up to outer node `to`, both included.
    fn path_up(&mut self, from: u32, to: u32) -> Result<Vec<u32>> {
        let mut path = Vec::new();
        put(&mut path, from)?;
        let mut x = from;
        while x != to {
            self.charge(1)?;
            let up = get(&self.tree, x)?;
            if up.edge == NONE {
                return Err(bug("a blossom's path missed its common ancestor"));
            }
            let inner = get(&self.top, up.far)?;
            let next = get(&self.top, get(&self.tree, inner)?.far)?;
            put(&mut path, inner)?;
            put(&mut path, next)?;
            x = next;
        }
        Ok(path)
    }

    fn new_blossom(&mut self, blossom: Blossom) -> Result<u32> {
        if let Some(id) = self.recycled.pop() {
            *self.blossom_mut(id)? = blossom;
            *get_mut(&mut self.parent, id)? = NONE;
            *get_mut(&mut self.label, id)? = Label::Free;
            *get_mut(&mut self.tree, id)? = NO_LINK;
            return Ok(id);
        }
        let id = u32::try_from(self.n + self.blossoms.len()).map_err(|_| bug("too many blossoms"))?;
        put(&mut self.blossoms, blossom)?;
        put(&mut self.parent, NONE)?;
        put(&mut self.label, Label::Free)?;
        put(&mut self.tree, NO_LINK)?;
        put(&mut self.seen, 0)?;
        Ok(id)
    }

    fn free_blossom(&mut self, b: u32) -> Result<()> {
        let bl = self.blossom_mut(b)?;
        bl.alive = false;
        bl.children = Vec::new();
        bl.links = Vec::new();
        put(&mut self.recycled, b)?;
        Ok(())
    }

    /// The tight edge `e` = (`a`, `b`) joins two outer nodes of the tree: the cycle through their
    /// nearest common outer ancestor becomes an outer blossom.
    fn make_blossom(&mut self, a: u32, b: u32, e: u32) -> Result<()> {
        self.counts[MADE] += 1;
        let (ta, tb) = (get(&self.top, a)?, get(&self.top, b)?);
        if self.stamp == u32::MAX {
            self.seen.iter_mut().for_each(|s| *s = 0);
            self.stamp = 0;
        }
        self.stamp += 1;
        let stamp = self.stamp;
        let (mut x, mut y) = (ta, tb);
        let common = loop {
            self.charge(1)?;
            if x == NONE && y == NONE {
                return Err(bug("two outer nodes of one tree without a common ancestor"));
            }
            if x != NONE {
                if get(&self.seen, x)? == stamp {
                    break x;
                }
                *get_mut(&mut self.seen, x)? = stamp;
                x = self.outer_parent(x)?;
            }
            if y != NONE {
                if get(&self.seen, y)? == stamp {
                    break y;
                }
                *get_mut(&mut self.seen, y)? = stamp;
                y = self.outer_parent(y)?;
            }
        };
        let xs = self.path_up(ta, common)?;
        let ys = self.path_up(tb, common)?;
        // The cycle: the common ancestor, down the path to `a`'s node, across `e`, and up the
        // path from `b`'s node; link i joins child i to child i + 1.
        let mut children = Vec::new();
        put(&mut children, common)?;
        let mut links = Vec::new();
        for &node in xs.iter().rev().skip(1) {
            put(&mut links, get(&self.tree, node)?.reversed())?;
            put(&mut children, node)?;
        }
        put(&mut links, Link { edge: e, near: a, far: b })?;
        for &node in ys.iter().take(ys.len().saturating_sub(1)) {
            put(&mut children, node)?;
            put(&mut links, get(&self.tree, node)?)?;
        }
        if children.len() != links.len() || children.len() % 2 == 0 {
            return Err(bug("a blossom that is not an odd cycle"));
        }
        let base = self.base(common)?;
        let up = get(&self.tree, common)?;
        let clock = self.clock;
        let count = children.len();
        let id = self.new_blossom(Blossom { children, links, base, z: 0, zrate: 2, zsince: clock, alive: true })?;
        *get_mut(&mut self.label, id)? = Label::Outer;
        *get_mut(&mut self.tree, id)? = up;
        put(&mut self.touched_nodes, id)?;
        let mut turned = Vec::new();
        let mut around = false;
        for i in 0..count {
            self.charge(1)?;
            let c = *self.blossom(id)?.children.get(i).ok_or_else(|| bug("child index"))?;
            if self.is_blossom(c) {
                around = true;
                self.zsettle(c, 0)?;
            }
            if get(&self.label, c)? == Label::Inner {
                for v in self.leaves(c)? {
                    self.settle(v, Label::Outer.rate())?;
                    let at = narrow(i128::from(self.clock) + i128::from(get(&self.dual, v)?))?;
                    self.push(at, AT_ZERO, v)?;
                    put(&mut turned, v)?;
                }
            }
            *get_mut(&mut self.label, c)? = Label::Free;
            *get_mut(&mut self.tree, c)? = NO_LINK;
            *get_mut(&mut self.parent, c)? = id;
        }
        if around {
            self.counts[MADE_AROUND] += 1;
        }
        for v in self.leaves(id)? {
            *get_mut(&mut self.top, v)? = id;
        }
        for v in turned {
            self.scan(v, false)?;
        }
        Ok(())
    }

    /// Detach the children of blossom `b` as top-level nodes and free `b`; returns its children
    /// and links.
    fn unpack(&mut self, b: u32) -> Result<(Vec<u32>, Vec<Link>)> {
        let bl = self.blossom_mut(b)?;
        let children = std::mem::take(&mut bl.children);
        let links = std::mem::take(&mut bl.links);
        self.free_blossom(b)?;
        for &c in &children {
            *get_mut(&mut self.parent, c)? = NONE;
            for v in self.leaves(c)? {
                *get_mut(&mut self.top, v)? = c;
            }
        }
        Ok((children, links))
    }

    /// An inner blossom's `Z` may have reached zero: expand it, keeping the even side of its cycle
    /// in the tree.
    fn dissolve(&mut self, b: u32) -> Result<()> {
        if !self.is_blossom(b) {
            return Err(bug("a vertex queued to dissolve"));
        }
        let bl = self.blossom(b)?;
        if !bl.alive || get(&self.parent, b)? != NONE || get(&self.label, b)? != Label::Inner || self.zcurrent(b)? != 0 {
            return Ok(());
        }
        self.counts[EXPANDED_IN_STAGE] += 1;
        let entry = get(&self.tree, b)?;
        let (_, j) = self.child_holding(b, entry.near)?;
        self.zsettle(b, 0)?;
        let (children, links) = self.unpack(b)?;
        let k = children.len();
        let link_at = |i: usize| links.get(i).copied().ok_or_else(|| bug("link index"));
        // The even way from the entry child to child 0, each child with its link to the one before.
        let mut path = Vec::new();
        put(&mut path, (j, entry))?;
        if j % 2 == 0 {
            for i in (0..j).rev() {
                put(&mut path, (i, link_at(i)?))?;
            }
        } else {
            for i in j + 1..=k {
                put(&mut path, (i % k, link_at(i - 1)?.reversed()))?;
            }
        }
        let mut on_path = filled(k, false)?;
        for (p, &(i, link)) in path.iter().enumerate() {
            let c = *children.get(i).ok_or_else(|| bug("child index"))?;
            if let Some(flag) = on_path.get_mut(i) {
                *flag = true;
            }
            let label = if p % 2 == 0 { Label::Inner } else { Label::Outer };
            self.label_node(c, label, link)?;
        }
        for (i, &c) in children.iter().enumerate() {
            if !on_path.get(i).copied().unwrap_or(true) {
                self.label_node(c, Label::Free, NO_LINK)?;
            }
        }
        Ok(())
    }

    /// Stop every dual, clear the labels, and expand the top-level blossoms whose `Z` is zero.
    fn end_stage(&mut self) -> Result<()> {
        let vertices = std::mem::take(&mut self.touched_vertices);
        for &v in &vertices {
            self.charge(1)?;
            self.settle(v, 0)?;
        }
        let nodes = std::mem::take(&mut self.touched_nodes);
        let mut zero = Vec::new();
        for &x in &nodes {
            self.charge(1)?;
            if self.is_blossom(x) {
                if !self.blossom(x)?.alive {
                    continue;
                }
                self.zsettle(x, 0)?;
                if self.blossom(x)?.z == 0 {
                    put(&mut zero, x)?;
                }
            }
            *get_mut(&mut self.label, x)? = Label::Free;
            *get_mut(&mut self.tree, x)? = NO_LINK;
        }
        while let Some(b) = zero.pop() {
            self.charge(1)?;
            let bl = self.blossom(b)?;
            if !bl.alive || bl.z != 0 || get(&self.parent, b)? != NONE {
                continue;
            }
            self.counts[EXPANDED_AT_END] += 1;
            let (children, _) = self.unpack(b)?;
            for c in children {
                if self.is_blossom(c) && self.blossom(c)?.z == 0 {
                    put(&mut zero, c)?;
                }
            }
        }
        self.queue.clear();
        Ok(())
    }

    // ---- The result and its certificate ----------------------------------------------------

    /// The matched edges, ascending; the scan is charged to the work budget.
    pub(super) fn matched_edges(&mut self) -> Result<Vec<usize>> {
        self.charge(self.ends.len() as u64)?;
        let mut out = Vec::new();
        for (k, &[a, b]) in self.ends.iter().enumerate() {
            let k32 = k as u32;
            if get(&self.mate, a)? == k32 && get(&self.mate, b)? == k32 {
                put(&mut out, k)?;
            }
        }
        Ok(out)
    }

    /// Check the linear programme's optimality conditions: a matching, feasible duals, tight
    /// matched edges, zero duals on exposed vertices, odd blossoms, and full blossoms wherever `Z`
    /// is positive. By LP duality the matching is then of maximum weight.
    pub(super) fn certify(&mut self) -> Result<()> {
        let fail = |what: &str| Err(Error::Failed(format!("maximum-weight matching: the certificate fails: {what}")));
        let n = self.n;
        let nodes = self.parent.len();
        self.charge((n as u64).saturating_add(self.ends.len() as u64).saturating_add(nodes as u64))?;
        for v in 0..n as u32 {
            let d = get(&self.dual, v)?;
            if d < 0 || get(&self.rate, v)? != 0 {
                return fail("a vertex dual is negative or still moving");
            }
            let e = get(&self.mate, v)?;
            if e == NONE {
                if d != 0 {
                    return fail("an exposed vertex has a positive dual");
                }
            } else if get(&self.mate, self.other(e, v)?)? != e {
                return fail("a vertex is matched to one that is not matched back");
            }
        }
        // Per node: depth, and the sum of Z over itself and every blossom above it.
        let mut depth = filled(nodes, 0u32)?;
        let mut zsum = filled(nodes, 0i128)?;
        let mut size = filled(nodes, 0u64)?;
        let mut order = Vec::new();
        let mut live = 0usize;
        for x in 0..nodes as u32 {
            if self.is_blossom(x) && !self.blossom(x)?.alive {
                continue;
            }
            live += 1;
            if self.is_blossom(x) {
                let bl = self.blossom(x)?;
                if bl.z < 0 || bl.zrate != 0 {
                    return fail("a blossom dual is negative or still moving");
                }
            }
            if get(&self.parent, x)? == NONE {
                put(&mut order, x)?;
            }
        }
        // Top-down from the top-level nodes. The sizes below count a blossom's children and the
        // duals above follow parent links, so the two must describe one forest: every child
        // names its blossom as parent, and every live node is reached exactly once.
        let mut reached = filled(nodes, false)?;
        let mut i = 0;
        while let Some(&x) = order.get(i) {
            self.charge(1)?;
            i += 1;
            let r = get_mut(&mut reached, x)?;
            if *r {
                return fail("a node lies in two blossoms");
            }
            *r = true;
            let p = get(&self.parent, x)?;
            let (d, above) = if p == NONE { (0, 0) } else { (get(&depth, p)? + 1, get(&zsum, p)?) };
            let own = if self.is_blossom(x) { i128::from(self.blossom(x)?.z) } else { 0 };
            *get_mut(&mut depth, x)? = d;
            *get_mut(&mut zsum, x)? = above + own;
            if self.is_blossom(x) {
                let k = self.blossom(x)?.children.len();
                self.charge(k as u64)?;
                for j in 0..k {
                    let c = *self.blossom(x)?.children.get(j).ok_or_else(|| bug("child index"))?;
                    if get(&self.parent, c)? != x || (self.is_blossom(c) && !self.blossom(c)?.alive) {
                        return fail("a blossom's child does not belong to it");
                    }
                    put(&mut order, c)?;
                }
            } else {
                *get_mut(&mut size, x)? = 1;
            }
        }
        if order.len() != live {
            return fail("a node is in no blossom tree");
        }
        let mut inside = filled(nodes, 0u64)?;
        for k in 0..self.ends.len() as u32 {
            let [a, b] = get(&self.ends, k)?;
            let (mut x, mut y) = (a, b);
            while x != y {
                self.charge(1)?;
                let (dx, dy) = (get(&depth, x)?, get(&depth, y)?);
                if dx >= dy {
                    x = get(&self.parent, x)?;
                } else {
                    y = get(&self.parent, y)?;
                }
                if x == NONE || y == NONE {
                    break;
                }
            }
            let shared = if x == y && x != NONE { get(&zsum, x)? } else { 0 };
            let slack = i128::from(get(&self.dual, a)?) + i128::from(get(&self.dual, b)?) + shared - i128::from(get(&self.weight, k)?);
            let matched = get(&self.mate, a)? == k;
            if slack < 0 {
                return fail("an edge is infeasible");
            }
            if matched && slack != 0 {
                return fail("a matched edge is not tight");
            }
            if matched && x == y && x != NONE {
                *get_mut(&mut inside, x)? += 1;
            }
        }
        // Bottom-up: sizes and matched edges inside, then odd and full.
        for &x in order.iter().rev() {
            self.charge(1)?;
            let p = get(&self.parent, x)?;
            if p != NONE {
                let (s, m) = (get(&size, x)?, get(&inside, x)?);
                *get_mut(&mut size, p)? += s;
                *get_mut(&mut inside, p)? += m;
            }
        }
        for &x in &order {
            if !self.is_blossom(x) {
                continue;
            }
            let s = get(&size, x)?;
            if s % 2 == 0 || s < 3 {
                return fail("a blossom is not an odd set");
            }
            if self.blossom(x)?.z > 0 && get(&inside, x)? != (s - 1) / 2 {
                return fail("a blossom with a positive dual is not full");
            }
        }
        Ok(())
    }
}
