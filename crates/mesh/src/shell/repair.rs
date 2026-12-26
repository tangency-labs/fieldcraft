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

use std::collections::BTreeSet;
use std::ops::Range;

use super::{P, Work};
use crate::predicates::Sign;
use crate::{Error, Result};

const NONE: u32 = u32::MAX;
/// The most quadrilaterals one augmenting path re-pairs. A path through k of them touches
/// 2k + 2 triangles; two reach the triangles a lattice row's end leaves a cell or two apart.
pub const MAX_PATH_QUADS: usize = 2;
/// The most pairs tried from one triangle in one search.
pub const MAX_TRIES: usize = 64;
/// Rounds over the triangles left: a path found in one round can open another in the next.
pub const MAX_ROUNDS: usize = 4;

/// A new pair: its triangles and their quadrilateral.
type Pair = (u32, u32, [u32; 4]);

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
    /// (the module's method). What it did, and each triangle's neighbours as they end up (none
    /// when no triangle was left).
    pub(super) fn repair_pairing(
        &mut self,
        pairing: &mut Pairing,
        edges: &[(u32, u32, u32)],
        groups: &[(u32, u32, Range<usize>)],
        floor: f64,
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
                if let Some(path) = self.augmenting_path(s, pairing, &nbr, floor)? {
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
                    let path = match self.augmenting_path(s, pairing, &nbr, floor)? {
                        Some(p) => Some(p),
                        None => self.augmenting_path(u, pairing, &nbr, floor)?,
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
    fn augmenting_path(&self, s: u32, pairing: &Pairing, nbr: &[[u32; 3]], floor: f64) -> Result<Option<Vec<Pair>>> {
        let mut tries = MAX_TRIES;
        let mut path = Vec::with_capacity(2 * MAX_PATH_QUADS + 2);
        let mut pairs = Vec::with_capacity(MAX_PATH_QUADS + 1);
        // Iterative deepening: a path through fewer quadrilaterals first.
        for depth in 0..=MAX_PATH_QUADS {
            path.clear();
            path.push(s);
            pairs.clear();
            if self.extend(&mut path, &mut pairs, depth, pairing, nbr, floor, &mut tries)? {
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
            pairs.push((x, y, quad));
            if z == NONE {
                return Ok(true);
            }
            path.extend([y, z]);
            if self.extend(path, pairs, depth - 1, pairing, nbr, floor, tries)? {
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
