//! Fewer triangles after pairing (#1486): the triangles a pairing leaves are paired along
//! augmenting paths, and two left side by side get their diagonal flipped first.
//!
//! **Method.** Pairing triangles into quadrilaterals is a matching in the graph whose nodes are
//! the triangles and whose edges join two triangles that make a good quadrilateral. A matching is
//! as large as it can be exactly when no *augmenting path* is left: a path that starts and ends at
//! a triangle left over and alternates between edges not in the matching and edges in it.
//! Swapping the two kinds along such a path pairs both ends and keeps every pair inside it
//! (C. Berge, *Two theorems in graph theory*, PNAS 43(9):842–844, 1957, DOI
//! [10.1073/pnas.43.9.842](https://doi.org/10.1073/pnas.43.9.842)). Greedy pairing leaves such
//! paths: a triangle whose best partner was taken, next to a quadrilateral whose other triangle
//! has a free neighbour. The search here is short and bounded: paths through at most
//! [`MAX_PATH_QUADS`] quadrilaterals, at most [`MAX_TRIES`] pairs tried from one triangle, and
//! [`MAX_ROUNDS`] rounds over the triangles left (the report says when the last round still
//! paired some).
//!
//! Two triangles left side by side make a quadrilateral the pairing turned down. Flipping the
//! diagonal between them (C. L. Lawson, *Software for C¹ surface interpolation*, Mathematical
//! Software III, Academic Press, 1977, pp. 161–194) gives two triangles with other neighbours,
//! from which a path may start; the flip is kept only with the path it opens, and only when both
//! new triangles face their face, decided exactly.
//!
//! Every new quadrilateral passes the same exact corner check as the pairing's, and its smallest
//! corner scaled Jacobian is no lower than that of the worst quadrilateral the pairing made (and
//! than [`super::lattice::MIN_QUAD_QUALITY`]), so the mesh's worst corner does not drop. The
//! triangles are taken in ascending order and their neighbours too, so the result is the same on
//! every run.
//!
//! **Moving a node so two triangles pair** (#1498). Two triangles still side by side after that
//! make a quadrilateral below the pairing's floor, or one with a corner turned over: round a
//! singularity of the fields their shared node has too many or too few elements round it for the
//! lattice's place to suit them all. [`Work::pair_by_moving`] moves one corner of their
//! quadrilateral that lies inside the face (never a node on a curve or a corner), by the compass
//! search of the shell's other smoothing on the max–min objective of optimization-based smoothing
//! (L. A. Freitag, C. Ollivier-Gooch, *Tetrahedral mesh improvement using swapping and smoothing*,
//! IJNME 40(21):3979–4002, 1997; L. A. Freitag, P. Plassmann, *Local optimization-based
//! simplicial mesh untangling and improvement*, IJNME 49(1–2):109–125, 2000): the smallest corner
//! scaled Jacobian of each element round the node, the new quadrilateral counted with them, over
//! what the move must leave it (below), so the search climbs towards a move it may keep (P. M.
//! Knupp, *Algebraic mesh quality metrics*, SIAM J. Sci. Comput. 23(1):193–218, 2001; a
//! triangle's divided by its value on the equilateral triangle, sin 60°, as in C. J. Stimpson et
//! al., *The Verdict Geometric Quality Library*, SAND2007-1751, 2007). The move is kept only when
//! the new quadrilateral passes the pairing's own floor and exact corner check, every element
//! round the node still faces its face, exactly, and none drops below that floor or below where
//! it was. It runs after the paths above, so it moves nodes only where they left triangles side by
//! side, at most [`MAX_MOVE_TRIES`] pairs, each corner by one bounded search ([`Work::compass_search`]).

use std::collections::BTreeSet;
use std::ops::Range;

use super::{P, Place, Rows, Work};
use crate::predicates::Sign;
use crate::vec3::{cross, dot, norm, sub};
use crate::{Error, Result};

const NONE: u32 = u32::MAX;
/// The most quadrilaterals one augmenting path re-pairs. A path through k of them touches
/// 2k + 2 triangles; two reach the triangles a lattice row's end leaves a cell or two apart.
pub const MAX_PATH_QUADS: usize = 2;
/// The most pairs tried from one triangle in one search.
pub const MAX_TRIES: usize = 64;
/// Rounds over the triangles left: a path found in one round can open another in the next.
pub const MAX_ROUNDS: usize = 4;

/// The most pairs of triangles left side by side [`Work::pair_by_moving`] tries to join.
pub const MAX_MOVE_TRIES: usize = 1 << 16;

/// A new pair: its triangles and their quadrilateral.
type Pair = (u32, u32, [u32; 4]);

/// Whether a new pair's quadrilateral is taken, besides its quality: the matched method refuses the corners its
/// matching does ([`Work::flat_ear`]).
pub(super) type Takes<'a> = &'a dyn Fn(&Work<'_>, [u32; 4]) -> bool;

/// A pairing of the triangles: each triangle's partner (or [`NONE`]), and each pair's
/// quadrilateral, kept at its first triangle.
pub(super) struct Pairing {
    partner: Vec<u32>,
    quad: Vec<Option<[u32; 4]>>,
}

/// What the repair did: pairs added (two triangles fewer each) and diagonal flips kept, and
/// whether its last round still paired some, so [`MAX_ROUNDS`] stopped it with work maybe left.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Repaired {
    pub pairs: usize,
    pub flips: usize,
    pub stopped: bool,
}

impl Pairing {
    /// The pairing `pairs` make of `n` triangles; those `skip` accepts stand as paired with
    /// themselves, so nothing pairs them.
    pub(super) fn of(n: usize, pairs: impl Iterator<Item = (u32, u32, [u32; 4])>, skip: impl Fn(u32) -> bool) -> Pairing {
        let mut pairing = Pairing { partner: (0..n as u32).map(|t| if skip(t) { t } else { NONE }).collect(), quad: vec![None; n] };
        for p in pairs {
            pairing.set(p);
        }
        pairing
    }

    fn set(&mut self, (t1, t2, quad): Pair) {
        for (t, u) in [(t1, t2), (t2, t1)] {
            if let Some(s) = self.partner.get_mut(t as usize) {
                *s = u;
            }
        }
        if let Some(s) = self.quad.get_mut(t1.min(t2) as usize) {
            *s = Some(quad);
        }
    }

    /// Take triangle `t` out of its pair, if it has one.
    fn unpair(&mut self, t: u32) {
        let u = self.partner(t);
        if u == NONE {
            return;
        }
        for x in [t, u] {
            if let Some(s) = self.partner.get_mut(x as usize) {
                *s = NONE;
            }
        }
        if let Some(s) = self.quad.get_mut(t.min(u) as usize) {
            *s = None;
        }
    }

    fn partner(&self, t: u32) -> u32 {
        self.partner.get(t as usize).copied().unwrap_or(NONE)
    }

    fn free(&self, t: u32) -> bool {
        self.partner(t) == NONE
    }

    /// The pairs, in the order of their first triangle.
    pub fn pairs(&self) -> Vec<Pair> {
        (0..self.quad.len())
            .filter_map(|t| {
                let quad = self.quad.get(t).copied().flatten()?;
                Some((t as u32, self.partner(t as u32), quad))
            })
            .collect()
    }

    /// Whether each triangle is in a pair.
    pub fn used(&self) -> Vec<bool> {
        self.partner.iter().map(|&p| p != NONE).collect()
    }
}

/// The mesh's edges: those of the triangles at the start (sorted `(low, high, triangle)`, as
/// [`super::edge_list`] gives them), less those flips took away, and those flips made.
struct Edges<'a> {
    start: &'a [(u32, u32, u32)],
    removed: BTreeSet<(u32, u32)>,
    added: BTreeSet<(u32, u32)>,
}

impl Edges<'_> {
    fn has(&self, a: u32, b: u32) -> bool {
        let e = (a.min(b), a.max(b));
        let i = self.start.partition_point(|&(x, y, _)| (x, y) < e);
        let at_start = self.start.get(i).is_some_and(|&(x, y, _)| (x, y) == e);
        self.added.contains(&e) || (at_start && !self.removed.contains(&e))
    }

    /// Edge `a b` is gone and `c d` is there.
    fn flipped(&mut self, (a, b): (u32, u32), (c, d): (u32, u32)) {
        let (gone, new) = ((a.min(b), a.max(b)), (c.min(d), c.max(d)));
        if !self.added.remove(&gone) {
            self.removed.insert(gone);
        }
        if !self.removed.remove(&new) {
            self.added.insert(new);
        }
    }
}

impl Work<'_> {
    /// The greedy pairing of [`Work::pair_triangles`] at `min_quality` over the triangles' `edges`
    /// and their `groups`, and the floor a repair keeps to: the quality of its worst pair, or
    /// `min_quality` without any.
    pub(super) fn greedy_pairing(&self, edges: &[(u32, u32, u32)], groups: &[(u32, u32, Range<usize>)], min_quality: f64) -> Result<(Pairing, f64)> {
        let (pairs, _) = self.pair_triangles(edges, groups, |q| q >= min_quality)?;
        let n = self.tris.len();
        let mut pairing = Pairing { partner: vec![NONE; n], quad: vec![None; n] };
        let mut floor: Option<f64> = None;
        for &(t1, t2, quad, q) in &pairs {
            pairing.set((t1, t2, quad));
            floor = Some(floor.map_or(q, |f| f.min(q)));
        }
        Ok((pairing, floor.map_or(min_quality, |f| f.max(min_quality))))
    }

    /// The triangle across each edge of each triangle (edge k joins corners k and k + 1), where the
    /// two may pair: an edge of exactly two triangles of one face, on no curve.
    fn neighbours(&self, edges: &[(u32, u32, u32)], groups: &[(u32, u32, Range<usize>)]) -> Result<Vec<[u32; 3]>> {
        let mut nbr = vec![[NONE; 3]; self.tris.len()];
        for (i, (a, b, r)) in groups.iter().enumerate() {
            if i.is_multiple_of(super::GRAIN) {
                fieldcraft_model::progress::check()?;
            }
            let Some(group) = edges.get(r.clone()) else { continue };
            let [(_, _, t1), (_, _, t2)] = group else { continue };
            if self.is_curve_edge(group) {
                continue;
            }
            for (t, u) in [(*t1, *t2), (*t2, *t1)] {
                let Some(tri) = self.tris.get(t as usize) else { continue };
                let on = |k: usize| (tri[k].min(tri[(k + 1) % 3]), tri[k].max(tri[(k + 1) % 3])) == (*a, *b);
                if let Some(k) = (0..3).find(|&k| on(k))
                    && let Some(slot) = nbr.get_mut(t as usize)
                {
                    slot[k] = u;
                }
            }
        }
        Ok(nbr)
    }

    /// Pair the triangles `pairing` leaves along augmenting paths, flipping the diagonal between
    /// two left side by side where that opens one, every new pair of quality `floor` at least
    /// and one `takes` accepts (the module's method). What it did, and each triangle's neighbours as they end up (none
    /// when no triangle was left).
    pub(super) fn repair_pairing(
        &mut self,
        pairing: &mut Pairing,
        edges: &[(u32, u32, u32)],
        groups: &[(u32, u32, Range<usize>)],
        floor: f64,
        takes: Takes<'_>,
    ) -> Result<(Repaired, Vec<[u32; 3]>)> {
        let mut done = Repaired::default();
        if !pairing.partner.contains(&NONE) {
            return Ok((done, Vec::new()));
        }
        let mut nbr = self.neighbours(edges, groups)?;
        let mut made = Edges { start: edges, removed: BTreeSet::new(), added: BTreeSet::new() };
        for round in 0..MAX_ROUNDS {
            let before = done;
            for s in 0..self.tris.len() as u32 {
                if s.is_multiple_of(super::GRAIN as u32) {
                    fieldcraft_model::progress::check()?;
                }
                if !pairing.free(s) {
                    continue;
                }
                if let Some(path) = self.augmenting_path(s, pairing, &nbr, floor, takes)? {
                    apply(pairing, &path);
                    done.pairs += 1;
                    continue;
                }
                // A neighbour left too: flip the diagonal between them and look again.
                for k in 0..3 {
                    let u = nbr.get(s as usize).map_or(NONE, |n| n[k]);
                    if u == NONE || !pairing.free(u) {
                        continue;
                    }
                    let Some(undo) = self.flip_diagonal(s, k, &mut nbr, &made)? else { continue };
                    let path = match self.augmenting_path(s, pairing, &nbr, floor, takes)? {
                        Some(p) => Some(p),
                        None => self.augmenting_path(u, pairing, &nbr, floor, takes)?,
                    };
                    match path {
                        Some(p) => {
                            apply(pairing, &p);
                            made.flipped(undo.gone, undo.made);
                            done.pairs += 1;
                            done.flips += 1;
                            break;
                        }
                        None => undo.restore(self, &mut nbr),
                    }
                }
            }
            if done == before {
                break;
            }
            done.stopped = round + 1 == MAX_ROUNDS;
        }
        Ok((done, nbr))
    }

    /// A shortest-first augmenting path from the free triangle `s`, at most [`MAX_TRIES`] pairs
    /// tried: its new pairs (`s`–`a1`, `b1`–`a2`, …, `bk`–`f`, each `ai` paired with `bi` now and
    /// `f` free), every one a good quadrilateral.
    fn augmenting_path(&self, s: u32, pairing: &Pairing, nbr: &[[u32; 3]], floor: f64, takes: Takes<'_>) -> Result<Option<Vec<Pair>>> {
        let mut tries = MAX_TRIES;
        let mut path = Vec::with_capacity(2 * MAX_PATH_QUADS + 2);
        let mut pairs = Vec::with_capacity(MAX_PATH_QUADS + 1);
        // Iterative deepening: a path through fewer quadrilaterals first.
        for depth in 0..=MAX_PATH_QUADS {
            path.clear();
            path.push(s);
            pairs.clear();
            if self.extend(&mut path, &mut pairs, depth, pairing, nbr, floor, takes, &mut tries)? {
                return Ok(Some(pairs));
            }
            if tries == 0 {
                break;
            }
        }
        Ok(None)
    }

    /// Extend the alternating path ending at the free end `path.last()` by a new pair, to a free
    /// triangle or, with `depth` left, through a pair to re-pair.
    fn extend(
        &self,
        path: &mut Vec<u32>,
        pairs: &mut Vec<Pair>,
        depth: usize,
        pairing: &Pairing,
        nbr: &[[u32; 3]],
        floor: f64,
        takes: Takes<'_>,
        tries: &mut usize,
    ) -> Result<bool> {
        let Some(&x) = path.last() else { return Ok(false) };
        let (Some(tri), Some(&around)) = (self.tris.get(x as usize).copied(), nbr.get(x as usize)) else { return Ok(false) };
        let mut order = [(around[0], 0), (around[1], 1), (around[2], 2)];
        order.sort_unstable();
        for (y, k) in order {
            // At depth 0 the path ends at a free triangle; deeper, it goes on through a pair
            // (the shorter paths were tried first).
            let z = pairing.partner(y);
            if y == NONE || *tries == 0 || path.contains(&y) || (z == NONE) != (depth == 0) || (z != NONE && path.contains(&z)) {
                continue;
            }
            *tries -= 1;
            let Some((_, quad)) = self.quad_of(x, y, tri[k], tri[(k + 1) % 3], &|q| q >= floor)? else { continue };
            if !takes(self, quad) {
                continue;
            }
            pairs.push((x, y, quad));
            if z == NONE {
                return Ok(true);
            }
            path.extend([y, z]);
            if self.extend(path, pairs, depth - 1, pairing, nbr, floor, takes, tries)? {
                return Ok(true);
            }
            pairs.pop();
            path.truncate(path.len() - 2);
        }
        Ok(false)
    }

    /// Flip the diagonal between triangle `x` and its neighbour across edge `k`: `a b c` and
    /// `b a d` become `a d c` and `d b c`, kept in the same slots. `None`, with nothing changed,
    /// when the edge `c d` is there already, a new triangle would not face its face (exactly), or
    /// one would have a corner below [`super::POOR_ANGLE`] and below every corner of the two it
    /// replaces: three nodes of a straight edge make a triangle that faces its face by rounding
    /// alone.
    fn flip_diagonal(&mut self, x: u32, k: usize, nbr: &mut [[u32; 3]], edges: &Edges) -> Result<Option<Undo>> {
        let (Some(&tx), Some(&nx)) = (self.tris.get(x as usize), nbr.get(x as usize)) else { return Ok(None) };
        let y = nx[k];
        let (Some(&ty), Some(&ny)) = (self.tris.get(y as usize), nbr.get(y as usize)) else { return Ok(None) };
        let (a, b, c) = (tx[k], tx[(k + 1) % 3], tx[(k + 2) % 3]);
        let Some(j) = (0..3).find(|&j| ty[j] == b && ty[(j + 1) % 3] == a) else { return Ok(None) };
        let d = ty[(j + 2) % 3];
        // The neighbours outside: across b c and c a of x, across a d and d b of y.
        let (x_bc, x_ca) = (nx[(k + 1) % 3], nx[(k + 2) % 3]);
        let (y_ad, y_db) = (ny[(j + 1) % 3], ny[(j + 2) % 3]);
        if c == d || edges.has(c, d) {
            return Ok(None);
        }
        let (new_x, new_y) = ([a, d, c], [d, b, c]);
        let face = self.face.get(x as usize).copied().unwrap_or(0);
        let faces = |t: [u32; 3]| -> bool {
            let p: [P; 3] = t.map(|v| self.pt(v));
            self.facing_face(p, face) == Some(Sign::Positive)
        };
        if !faces(new_x) || !faces(new_y) {
            return Ok(None);
        }
        let least = |s: [u32; 3], t: [u32; 3]| Self::least_corner(s.map(|v| self.pt(v))).min(Self::least_corner(t.map(|v| self.pt(v))));
        if least(new_x, new_y) < least(tx, ty).min(super::POOR_ANGLE) {
            return Ok(None);
        }
        let undo = Undo::of(self, nbr, [x, y, y_ad, x_bc], (a, b), (c, d));
        for (t, v) in [(x, new_x), (y, new_y)] {
            *self.tris.get_mut(t as usize).ok_or_else(|| Error::Failed("a triangle out of range".into()))? = v;
        }
        // a d c: across a d, d c, c a; d b c: across d b, b c, c d.
        if let Some(s) = nbr.get_mut(x as usize) {
            *s = [y_ad, y, x_ca];
        }
        if let Some(s) = nbr.get_mut(y as usize) {
            *s = [y_db, x_bc, x];
        }
        relink(nbr, y_ad, y, x);
        relink(nbr, x_bc, x, y);
        Ok(Some(undo))
    }
}

/// An element round a node, with its face: a quadrilateral of the pairing or a triangle left.
#[derive(Debug, Clone, Copy)]
enum Element {
    Quad([u32; 4], u32),
    Tri([u32; 3], u32),
}

/// Whether no element's score drops below `floor`, or below where it was when that was lower:
/// each of `after` at least the lesser of `floor` and its own in `before` (the same elements in
/// the same order).
pub(super) fn none_drops(before: &[f64], after: &[f64], floor: f64) -> bool {
    before.len() == after.len() && after.iter().zip(before).all(|(a, b)| *a >= b.min(floor))
}

impl Element {
    fn corners(&self) -> &[u32] {
        match self {
            Element::Quad(q, _) => q.as_slice(),
            Element::Tri(t, _) => t.as_slice(),
        }
    }
}

impl Work<'_> {
    /// Join two triangles `pairing` leaves side by side, inside one face, by moving a corner of
    /// their quadrilateral so it scores `min_quality` and passes the exact corner check (the
    /// module's method); `nbr` is each triangle's neighbours as [`Work::repair_pairing`] gives
    /// them. At most `tries` pairs are tried ([`MAX_MOVE_TRIES`]). The pairs it made, and whether
    /// it stopped at that cap with another pair still to try.
    pub(super) fn pair_by_moving(&mut self, pairing: &mut Pairing, nbr: &[[u32; 3]], min_quality: f64, mut tries: usize) -> Result<(usize, bool)> {
        if nbr.is_empty() || !pairing.partner.contains(&NONE) {
            return Ok((0, false));
        }
        let around = self.vertex_tris();
        let mut made = 0;
        for s in 0..self.tris.len() as u32 {
            if s.is_multiple_of(super::GRAIN as u32) {
                fieldcraft_model::progress::check()?;
            }
            let Some(&ns) = nbr.get(s as usize) else { continue };
            for (k, &u) in ns.iter().enumerate() {
                // A pair is tried once, from its lower triangle.
                if u == NONE || u < s || !pairing.free(s) || !pairing.free(u) {
                    continue;
                }
                if tries == 0 {
                    return Ok((made, true));
                }
                tries -= 1;
                let Some(tri) = self.tris.get(s as usize).copied() else { continue };
                if let Some(quad) = self.move_to_pair(s, u, (tri[k], tri[(k + 1) % 3]), &around, pairing, min_quality)? {
                    pairing.set((s, u, quad));
                    made += 1;
                }
            }
        }
        Ok((made, false))
    }

    /// Move one corner of the quadrilateral of triangles `s` and `u` across `edge`, in its
    /// order, to where the elements round it, that quadrilateral counted, best clear the scores
    /// they must keep ([`Work::search_node`]); keep the
    /// first move that lets them pair (the module's conditions) and give their quadrilateral.
    /// `None`, with no node moved, when no corner does.
    fn move_to_pair(&mut self, s: u32, u: u32, (a, b): (u32, u32), around: &Rows, pairing: &Pairing, min_quality: f64) -> Result<Option<[u32; 4]>> {
        let Some(corners) = self.pair_corners(s, u, a, b) else { return Ok(None) };
        let face = self.face.get(s as usize).copied().unwrap_or(0);
        let joined = Element::Quad(corners, face);
        for v in corners {
            if self.place_of(v) != Place::Face(face) || self.fixed.contains(&v) {
                continue;
            }
            let others = self.elements_round(v, (s, u), around, pairing);
            let Some(before) = self.scores(&others) else { continue };
            let Some(at) = self.search_node(v, face, &others, &before, joined, min_quality)? else { continue };
            let Some(slot) = self.points.get_mut(v as usize) else { continue };
            let old = std::mem::replace(slot, at);
            if self.scores(&others).is_some_and(|after| none_drops(&before, &after, min_quality))
                && self.all_face(&others)?
                && let Some((_, quad)) = self.quad_of(s, u, a, b, &|q| q >= min_quality)?
            {
                return Ok(Some(quad));
            }
            if let Some(slot) = self.points.get_mut(v as usize) {
                *slot = old;
            }
        }
        Ok(None)
    }

    /// The elements round node `v` but the two triangles `skip`: each quadrilateral of `pairing`
    /// once, and each triangle it leaves.
    fn elements_round(&self, v: u32, skip: (u32, u32), around: &Rows, pairing: &Pairing) -> Vec<Element> {
        let mut out = Vec::new();
        let mut seen: Vec<u32> = Vec::new();
        for &t in around.of(v) {
            if t == skip.0 || t == skip.1 {
                continue;
            }
            let f = self.face.get(t as usize).copied().unwrap_or(0);
            let p = pairing.partner(t);
            if p == NONE {
                if let Some(&tri) = self.tris.get(t as usize) {
                    out.push(Element::Tri(tri, f));
                }
            } else if !seen.contains(&t.min(p)) {
                seen.push(t.min(p));
                if let Some(q) = pairing.quad.get(t.min(p) as usize).copied().flatten() {
                    out.push(Element::Quad(q, f));
                }
            }
        }
        out
    }

    /// An element's smallest corner scaled Jacobian about its face's normal at each corner
    /// (negative where a corner turns over), a triangle's divided by sin 60° so the equilateral
    /// one scores 1 as the square does. `None` without a normal.
    fn score(&self, e: Element) -> Option<f64> {
        match e {
            Element::Quad(q, f) => Some(self.quad_quality(q, self.quad_normal(q, f)?)),
            Element::Tri(t, f) => {
                let c = t.map(|v| self.pt(v));
                let mut least = f64::INFINITY;
                for (i, &p) in c.iter().enumerate() {
                    let n = self.face_normal_at(f, p)?;
                    let (x, y) = (sub(c[(i + 1) % 3], p), sub(c[(i + 2) % 3], p));
                    least = least.min(dot(cross(x, y), n) / (norm(x) * norm(y)).max(f64::MIN_POSITIVE));
                }
                Some(least / 0.75f64.sqrt())
            }
        }
    }

    /// Each of `elements`' scores, in order, `None` when one has no normal.
    fn scores(&self, elements: &[Element]) -> Option<Vec<f64>> {
        elements.iter().map(|&e| self.score(e)).collect()
    }

    /// Whether every corner of every element turns left about its face, decided exactly.
    fn all_face(&self, elements: &[Element]) -> Result<bool> {
        for &e in elements {
            let ok = match e {
                Element::Quad(q, f) => match self.quad_normal(q, f) {
                    Some(n) => self.quad_valid(q, n)?,
                    None => false,
                },
                Element::Tri(t, f) => self.facing_face(t.map(|v| self.pt(v)), f) == Some(Sign::Positive),
            };
            if !ok {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Where node `v` on face `face` leaves the most room above the scores the move must keep:
    /// `floor` for `joined`, and for each of `others` the lesser of `floor` and its score `before`,
    /// so the room is not negative exactly where [`none_drops`] and the floor allow the move. The
    /// least room over the elements is made largest, by compass
    /// search ([`Work::compass_search`]) along the face's eight directions ([`Work::compass`]).
    /// `None` when no trial is better. The node is left where it was.
    fn search_node(&mut self, v: u32, face: u32, others: &[Element], before: &[f64], joined: Element, floor: f64) -> Result<Option<P>> {
        let objective = |w: &Self| -> Option<f64> {
            others.iter().zip(before).try_fold(w.score(joined)? - floor, |least, (&e, b)| Some(least.min(w.score(e)? - b.min(floor))))
        };
        let old = self.pt(v);
        let (Some(start), Some(directions)) = (objective(&*self), self.compass(face, old)) else { return Ok(None) };
        let reach = others.iter().chain([&joined]).flat_map(|e| e.corners()).map(|&c| norm(sub(self.pt(c), old))).fold(0.0, f64::max);
        let at = self.compass_search(v, Place::Face(face), &directions, reach, start, |w| Ok(objective(w)), |a, b| a > b)?;
        fieldcraft_model::progress::check()?;
        Ok(at)
    }
}

/// Swap the pairs along an augmenting path: the pairs its triangles were in go, its own come.
fn apply(pairing: &mut Pairing, pairs: &[Pair]) {
    for &(x, y, _) in pairs {
        pairing.unpair(x);
        pairing.unpair(y);
    }
    for &p in pairs {
        pairing.set(p);
    }
}

/// In triangle `t`'s neighbours, `from` becomes `to`.
fn relink(nbr: &mut [[u32; 3]], t: u32, from: u32, to: u32) {
    if let Some(s) = nbr.get_mut(t as usize) {
        for n in s.iter_mut().filter(|n| **n == from) {
            *n = to;
        }
    }
}

/// What a flip changed: two triangles, the neighbours of four, and the edge it took away and
/// the one it made.
struct Undo {
    tris: [(u32, [u32; 3]); 2],
    nbr: Vec<(u32, [u32; 3])>,
    gone: (u32, u32),
    made: (u32, u32),
}

impl Undo {
    fn of(w: &Work, nbr: &[[u32; 3]], touched: [u32; 4], gone: (u32, u32), made: (u32, u32)) -> Undo {
        let tri = |t: u32| (t, w.tris.get(t as usize).copied().unwrap_or([0; 3]));
        let nbr = touched.iter().filter_map(|&t| Some((t, *nbr.get(t as usize)?))).collect();
        Undo { tris: [tri(touched[0]), tri(touched[1])], nbr, gone, made }
    }

    fn restore(self, w: &mut Work, nbr: &mut [[u32; 3]]) {
        for (t, v) in self.tris {
            if let Some(s) = w.tris.get_mut(t as usize) {
                *s = v;
            }
        }
        for (t, v) in self.nbr {
            if let Some(s) = nbr.get_mut(t as usize) {
                *s = v;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Tessellation, tests::work};
    use super::*;

    /// Two triangles on three nodes of a straight slanted edge and one inside: turning their
    /// diagonal would leave a triangle on the edge's three nodes, which faces its face by the
    /// rounding of their coordinates alone.
    #[test]
    fn a_flip_leaves_no_triangle_along_a_straight_edge() {
        let points = vec![
            [0.0, 29.171572875253815, 22.828427124746202],
            [0.0, 28.573941802315996, 23.426058197684014],
            [0.0, 27.976310729378177, 24.023689270621833],
            [0.0, 29.2, 24.1],
        ];
        let tris = vec![[1, 3, 0], [3, 1, 2]];
        let target = Tessellation::of_faces(points.clone(), tris.clone(), vec![0, 0], vec![None]);
        let mut w = work(points, tris.clone(), &target, 4.0);
        let none = u32::MAX;
        let mut nbr = vec![[1, none, none], [0, none, none]];
        let edges = Edges { start: &[], removed: BTreeSet::new(), added: BTreeSet::new() };
        assert!(w.flip_diagonal(0, 0, &mut nbr, &edges).unwrap().is_none());
        assert_eq!((w.tris, nbr), (tris, vec![[1, none, none], [0, none, none]]));
    }
}
