//! The planar arrangement of the curves a multi-level sweep projects into its cross-section
//! plane: points merged within a tolerance, segments split where a point lies on them or where
//! two cross, then the faces of the planar graph (regions with their holes) and the curves
//! between curve ends.
//!
//! This is the imprinting step of many-to-many sweeping (Lai, Benzley, White, *Automated
//! hexahedral mesh generation by generalized multiple source to multiple target sweeping*,
//! IJNME 49(1–2):261–275, 2000): projecting every level's boundary into one plane splits the
//! cross-section into regions whose columns are each a one-to-one sweep. Crossing and side tests
//! use the exact `orient2d` predicate on the merged coordinates; the merge itself is a tolerance
//! (the projected copies of one point differ by rounding).

use std::collections::{BTreeMap, BTreeSet, HashMap};

use crate::predicates::{Point2, Sign, orient2d, snap_to_domain};
use crate::{Error, Result};

pub(crate) type Q = [f64; 2];

/// The tag of a block cut ([`super::section::block_cuts`]): no wall lies behind it.
pub(crate) const CUT: usize = usize::MAX;

/// The most segments one arrangement may hold.
pub(crate) const MAX_SEGMENTS: usize = 2_000_000;
/// The most rounds of splitting (each round settles every T-junction and crossing found).
const MAX_ROUNDS: usize = 16;

/// A curve of the arrangement: a chain of points between curve ends (or a closed chain).
#[derive(Debug, Clone)]
pub(crate) struct Curve {
    /// Point ids in order; closed curves repeat the first at the end.
    pub points: Vec<usize>,
    /// The tags of the input polylines it came from (sorted, unique).
    pub tags: Vec<usize>,
}

/// A bounded face of the arrangement.
#[derive(Debug, Clone)]
pub(crate) struct Region {
    /// Loops of oriented curves `(curve, forward)`: the outer loop first (counter-clockwise), then
    /// the holes (clockwise).
    pub loops: Vec<Vec<(usize, bool)>>,
}

#[derive(Debug, Clone)]
pub(crate) struct Arrangement {
    pub points: Vec<Q>,
    pub curves: Vec<Curve>,
    pub regions: Vec<Region>,
}

pub(super) fn d2(a: Q, b: Q) -> f64 {
    (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)
}

/// Squared distance from `p` to segment `ab`, and the parameter of the closest point.
pub(super) fn seg_dist2(p: Q, a: Q, b: Q) -> (f64, f64) {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let len2 = dx * dx + dy * dy;
    if !(len2 > 0.0) {
        return (d2(p, a), 0.0);
    }
    let t = (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / len2).clamp(0.0, 1.0);
    (d2(p, [a[0] + t * dx, a[1] + t * dy]), t)
}

pub(super) fn sign(a: Q, b: Q, c: Q) -> Result<Sign> {
    Ok(orient2d(&Point2::new(a[0], a[1])?, &Point2::new(b[0], b[1])?, &Point2::new(c[0], c[1])?))
}

/// Points merged within a tolerance through a uniform grid; the first point of a cluster is its
/// representative, so the result follows insertion order.
struct Snapper {
    tol: f64,
    cell: f64,
    grid: HashMap<(i64, i64), Vec<usize>>,
    points: Vec<Q>,
}

impl Snapper {
    fn new(tol: f64) -> Self {
        Snapper { tol, cell: tol * 4.0, grid: HashMap::new(), points: Vec::new() }
    }

    fn key(&self, p: Q) -> (i64, i64) {
        ((p[0] / self.cell).floor() as i64, (p[1] / self.cell).floor() as i64)
    }

    fn add(&mut self, p: Q) -> Result<usize> {
        let p = [snap_to_domain(p[0]), snap_to_domain(p[1])];
        Point2::new(p[0], p[1])?;
        let (i, j) = self.key(p);
        let mut best: Option<(f64, usize)> = None;
        for di in -1..=1 {
            for dj in -1..=1 {
                for &k in self.grid.get(&(i + di, j + dj)).map(Vec::as_slice).unwrap_or(&[]) {
                    let d = d2(p, self.points.get(k).copied().unwrap_or([f64::INFINITY; 2]));
                    if d <= self.tol * self.tol && best.is_none_or(|(bd, bk)| d < bd || (d == bd && k < bk)) {
                        best = Some((d, k));
                    }
                }
            }
        }
        if let Some((_, k)) = best {
            return Ok(k);
        }
        self.points.push(p);
        let id = self.points.len() - 1;
        self.grid.entry((i, j)).or_default().push(id);
        Ok(id)
    }
}

/// A grid over boxes, for candidate queries.
struct BoxGrid {
    cell: f64,
    cells: HashMap<(i64, i64), Vec<usize>>,
}

/// The most grid cells one box may cover before the grid is judged too fine.
const MAX_CELLS_PER_BOX: i64 = 1 << 16;

impl BoxGrid {
    fn range(&self, lo: Q, hi: Q) -> Option<(i64, i64, i64, i64)> {
        let (i0, j0) = ((lo[0] / self.cell).floor() as i64, (lo[1] / self.cell).floor() as i64);
        let (i1, j1) = ((hi[0] / self.cell).floor() as i64, (hi[1] / self.cell).floor() as i64);
        ((i1 - i0 + 1).saturating_mul(j1 - j0 + 1) <= MAX_CELLS_PER_BOX).then_some((i0, j0, i1, j1))
    }

    fn insert(&mut self, id: usize, lo: Q, hi: Q) -> Result<()> {
        let (i0, j0, i1, j1) = self.range(lo, hi).ok_or_else(|| Error::Limit("a segment covers too many grid cells".into()))?;
        for i in i0..=i1 {
            for j in j0..=j1 {
                self.cells.entry((i, j)).or_default().push(id);
            }
        }
        Ok(())
    }

    /// Ids in the cells the box covers (sorted, unique).
    fn query(&self, lo: Q, hi: Q) -> Result<Vec<usize>> {
        let (i0, j0, i1, j1) = self.range(lo, hi).ok_or_else(|| Error::Limit("a query covers too many grid cells".into()))?;
        let mut out = Vec::new();
        for i in i0..=i1 {
            for j in j0..=j1 {
                out.extend(self.cells.get(&(i, j)).map(Vec::as_slice).unwrap_or(&[]));
            }
        }
        out.sort_unstable();
        out.dedup();
        Ok(out)
    }
}

fn bbox(a: Q, b: Q, pad: f64) -> (Q, Q) {
    ([a[0].min(b[0]) - pad, a[1].min(b[1]) - pad], [a[0].max(b[0]) + pad, a[1].max(b[1]) + pad])
}

/// Build the arrangement of `polylines` (each with a tag), with `vertices` (curve ends that must
/// stay ends) merged into it. Points closer than `tol` are one point. Two input polylines with
/// the same end points that stay within `coincide` of each other are one curve (the copies of a
/// wall's outline at different levels).
pub(crate) fn build(vertices: &[Q], polylines: &[(Vec<Q>, usize)], tol: f64, coincide: f64) -> Result<Arrangement> {
    if !(tol > 0.0 && tol.is_finite() && coincide >= 0.0 && coincide.is_finite()) {
        return Err(Error::Invalid("arrangement tolerances must be positive and finite".into()));
    }
    let mut snap = Snapper::new(tol);
    let mut is_end = Vec::new();
    for &v in vertices {
        let id = snap.add(v)?;
        if is_end.len() <= id {
            is_end.resize(id + 1, false);
        }
        if let Some(x) = is_end.get_mut(id) {
            *x = true;
        }
    }
    // Polylines as point ids, dropping repeats, each with its tag and the input it came from.
    let mut chains: Vec<(Vec<usize>, usize, usize)> = Vec::with_capacity(polylines.len());
    for (source, (pl, tag)) in polylines.iter().enumerate() {
        let mut ids: Vec<usize> = Vec::with_capacity(pl.len());
        for &p in pl {
            let id = snap.add(p)?;
            if ids.last() != Some(&id) {
                ids.push(id);
            }
        }
        if ids.len() >= 2 {
            chains.push((ids, *tag, source));
        }
    }
    // Each polyline is cut at the curve ends that lie on it within `coincide`, so that a wall's
    // outline from a level where a curve ends part way along it (a keyway's corner on a shaft's
    // circle) has the same pieces as the outline from a level where it does not.
    let ends: Vec<usize> = is_end.iter().enumerate().filter_map(|(i, &e)| e.then_some(i)).collect();
    if coincide > tol && !ends.is_empty() {
        chains = cut_at_ends(chains, &ends, &is_end, &snap.points, tol, coincide)?;
    }
    // Then coincident duplicates: copies from different inputs. Two pieces of one input (a thin
    // outline cut at both its ends) are not copies of each other, however close they lie.
    let mut lines: Vec<(Vec<usize>, Vec<usize>, BTreeSet<usize>)> = Vec::new();
    let mut by_ends: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for (ids, tag, source) in &chains {
        let (a, b) = (ids.first().copied().unwrap_or(0), ids.last().copied().unwrap_or(0));
        let key = (a.min(b), a.max(b));
        let pts = &snap.points;
        let at = |i: usize| pts.get(i).copied().unwrap_or([0.0; 2]);
        let near = |p: Q, other: &[usize]| other.windows(2).any(|w| seg_dist2(p, at(w[0]), at(w[1])).0 <= coincide * coincide);
        let same = by_ends.get(&key).and_then(|cands| {
            cands.iter().copied().find(|&k| {
                lines.get(k).is_some_and(|(other, _, sources)| {
                    !sources.contains(source) && ids.iter().all(|&i| near(at(i), other)) && other.iter().all(|&i| near(at(i), ids))
                })
            })
        });
        match same {
            Some(k) => {
                if let Some(l) = lines.get_mut(k) {
                    l.1.push(*tag);
                    l.2.insert(*source);
                }
            }
            None => {
                by_ends.entry(key).or_default().push(lines.len());
                lines.push((ids.clone(), vec![*tag], BTreeSet::from([*source])));
            }
        }
    }
    // Segments, unique by end points.
    let mut segs: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for (ids, tags, _) in &lines {
        for w in ids.windows(2) {
            let key = (w[0].min(w[1]), w[0].max(w[1]));
            segs.entry(key).or_default().extend(tags);
            if segs.len() > MAX_SEGMENTS {
                return Err(Error::Limit(format!("the arrangement exceeds {MAX_SEGMENTS} segments")));
            }
        }
    }
    let mut segs: Vec<((usize, usize), Vec<usize>)> = segs.into_iter().collect();
    // Split at points on segments and at crossings until nothing changes.
    let mut settled = false;
    for _ in 0..MAX_ROUNDS {
        let pts = snap.points.clone();
        let at = |i: usize| pts.get(i).copied().unwrap_or([0.0; 2]);
        let total: f64 = segs.iter().map(|((a, b), _)| d2(at(*a), at(*b)).sqrt()).sum();
        let cell = (total / segs.len().max(1) as f64).max(tol * 16.0);
        let mut seg_grid = BoxGrid { cell, cells: HashMap::new() };
        for (k, ((a, b), _)) in segs.iter().enumerate() {
            let (lo, hi) = bbox(at(*a), at(*b), tol);
            seg_grid.insert(k, lo, hi)?;
        }
        // Crossings add points.
        let mut added = false;
        for (k, ((a, b), _)) in segs.iter().enumerate() {
            let (lo, hi) = bbox(at(*a), at(*b), tol);
            for other in seg_grid.query(lo, hi)? {
                if other <= k {
                    continue;
                }
                let Some(((c, d), _)) = segs.get(other) else { continue };
                if a == c || a == d || b == c || b == d {
                    continue;
                }
                let (pa, pb, pc, pd) = (at(*a), at(*b), at(*c), at(*d));
                let (o1, o2) = (sign(pa, pb, pc)?, sign(pa, pb, pd)?);
                let (o3, o4) = (sign(pc, pd, pa)?, sign(pc, pd, pb)?);
                let opposite = |x: Sign, y: Sign| matches!((x, y), (Sign::Positive, Sign::Negative) | (Sign::Negative, Sign::Positive));
                if opposite(o1, o2) && opposite(o3, o4) {
                    let den = (pb[0] - pa[0]) * (pd[1] - pc[1]) - (pb[1] - pa[1]) * (pd[0] - pc[0]);
                    let t = ((pc[0] - pa[0]) * (pd[1] - pc[1]) - (pc[1] - pa[1]) * (pd[0] - pc[0])) / den;
                    if t.is_finite() {
                        let before = snap.points.len();
                        snap.add([pa[0] + t * (pb[0] - pa[0]), pa[1] + t * (pb[1] - pa[1])])?;
                        added |= snap.points.len() > before;
                    }
                }
            }
        }
        // Points on segments split them.
        let pts = snap.points.clone();
        let at = |i: usize| pts.get(i).copied().unwrap_or([0.0; 2]);
        let mut pt_grid = BoxGrid { cell, cells: HashMap::new() };
        for (i, p) in pts.iter().enumerate() {
            pt_grid.insert(i, *p, *p)?;
        }
        let mut split = false;
        let mut next: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
        for ((a, b), tags) in &segs {
            let (pa, pb) = (at(*a), at(*b));
            let (lo, hi) = bbox(pa, pb, tol);
            let mut on: Vec<(f64, usize)> = Vec::new();
            for p in pt_grid.query(lo, hi)? {
                if p == *a || p == *b {
                    continue;
                }
                let (dd, t) = seg_dist2(at(p), pa, pb);
                if dd <= tol * tol && t > 0.0 && t < 1.0 {
                    on.push((t, p));
                }
            }
            on.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
            split |= !on.is_empty();
            let chain: Vec<usize> = std::iter::once(*a).chain(on.into_iter().map(|x| x.1)).chain(std::iter::once(*b)).collect();
            for w in chain.windows(2) {
                if w[0] != w[1] {
                    next.entry((w[0].min(w[1]), w[0].max(w[1]))).or_default().extend(tags);
                }
            }
            if next.len() > MAX_SEGMENTS {
                return Err(Error::Limit(format!("the arrangement exceeds {MAX_SEGMENTS} segments")));
            }
        }
        segs = next.into_iter().collect();
        if !split && !added {
            settled = true;
            break;
        }
    }
    if !settled {
        return Err(Error::Failed("the projected curves did not settle into a planar arrangement".into()));
    }
    for (_, tags) in segs.iter_mut() {
        tags.sort_unstable();
        tags.dedup();
    }
    faces(snap.points, is_end, segs)
}

/// The turn above which a chain's vertex is a corner of the outline, not a point of a curve's
/// polygon: the chords of a curve tessellated within any sane chordal tolerance turn by far less.
const CURVE_TURN: f64 = std::f64::consts::FRAC_PI_4;

/// Cut each chain at the curve ends (`ends`, point ids) that lie on it as a curve's end lies on
/// another copy of that curve: within the bulge the chain's own polygon allows there, so a point
/// on the true curve that its chords cut across (a keyway's corner on a shaft's circle, #2072),
/// and never past `coincide`. A chain of straight segments has no bulge, so only an end within
/// `tol` cuts it, as the splitting that follows would anyway: a gap between two outlines that
/// are not one curve stays. The end is put into the chain where it lies, a neighbouring point of
/// the chain within `coincide` of it gives way to it, and the chain is split there, as it is at
/// a curve end it already passes through. A closed chain is a loop: its pieces run from cut to
/// cut whichever point it started at. Ends within `coincide` of an open chain's own first or
/// last point are left alone (two curve ends that close are not this chain's business).
fn cut_at_ends(
    chains: Vec<(Vec<usize>, usize, usize)>,
    ends: &[usize],
    is_end: &[bool],
    pts: &[Q],
    tol: f64,
    coincide: f64,
) -> Result<Vec<(Vec<usize>, usize, usize)>> {
    let at = |i: usize| pts.get(i).copied().unwrap_or([0.0; 2]);
    // Cells at the segments' mean length, so a short segment looks at the ends near it only; a
    // segment whose box covers too many cells (a long one among many short) scans the ends
    // instead, which are no more than the curves' ends.
    let (mut total, mut count) = (0.0, 0usize);
    for (ids, _, _) in &chains {
        for w in ids.windows(2) {
            total += d2(at(w[0]), at(w[1])).sqrt();
            count += 1;
        }
    }
    let cell = (total / count.max(1) as f64).max(coincide * 16.0).max(tol * 16.0);
    let mut grid = BoxGrid { cell, cells: HashMap::new() };
    for &e in ends {
        grid.insert(e, at(e), at(e))?;
    }
    let c2 = coincide * coincide;
    let mut out = Vec::with_capacity(chains.len());
    for (ids, tag, source) in chains {
        let n = ids.len();
        let closed = n > 3 && ids.first() == ids.last();
        let (first, last) = (ids.first().copied().unwrap_or(0), ids.last().copied().unwrap_or(0));
        let near_own_end = |e: usize| !closed && (d2(at(e), at(first)) <= c2 || d2(at(e), at(last)) <= c2);
        // The turn of the chain at its point `k` (0 at an open chain's ends and at a corner).
        let turn = |k: usize| -> f64 {
            let prev = if k > 0 {
                ids.get(k - 1)
            } else if closed {
                ids.get(n - 2)
            } else {
                None
            };
            let next = if k + 1 < n {
                ids.get(k + 1)
            } else if closed {
                ids.get(1)
            } else {
                None
            };
            let (Some(&p), Some(&q), Some(&v)) = (prev, next, ids.get(k)) else { return 0.0 };
            let (u, w) = ([at(v)[0] - at(p)[0], at(v)[1] - at(p)[1]], [at(q)[0] - at(v)[0], at(q)[1] - at(v)[1]]);
            let (lu, lw) = ((u[0] * u[0] + u[1] * u[1]).sqrt(), (w[0] * w[0] + w[1] * w[1]).sqrt());
            if !(lu > 0.0 && lw > 0.0) {
                return 0.0;
            }
            // From the cross and dot products: exactly 0 on a straight run (acos near 1 is not).
            let a = libm::atan2((u[0] * w[1] - u[1] * w[0]).abs(), u[0] * w[0] + u[1] * w[1]);
            if a < CURVE_TURN { a } else { 0.0 }
        };
        // The chain with the ends put in, as (point, is a cut); `put` holds the ends put in.
        let mut with: Vec<(usize, bool)> = Vec::with_capacity(n);
        let mut put: Vec<usize> = Vec::new();
        // What `with` and `put` hold, so membership is not a scan of them.
        let (mut in_with, mut in_put) = (BTreeSet::new(), BTreeSet::new());
        let mut changed = false;
        for (k, w) in ids.windows(2).enumerate() {
            let (a, b) = (w[0], w[1]);
            if k == 0 {
                with.push((a, false));
                in_with.insert(a);
            }
            // A circle's chord of length L between vertices turning by φ bulges L φ / 8 from
            // the arc; twice that, for unequal neighbours, and never past `coincide`.
            let length = d2(at(a), at(b)).sqrt();
            let bulge = (tol + 0.25 * length * turn(k).max(turn(k + 1))).min(coincide);
            let (lo, hi) = bbox(at(a), at(b), bulge);
            let mut on: Vec<(f64, usize)> = Vec::new();
            let near: Vec<usize> = match grid.query(lo, hi) {
                Ok(near) => near,
                Err(_) => ends.iter().copied().filter(|&e| (0..2).all(|k| at(e)[k] >= lo[k] && at(e)[k] <= hi[k])).collect(),
            };
            for e in near {
                if e == a || e == b || near_own_end(e) {
                    continue;
                }
                let (dd, t) = seg_dist2(at(e), at(a), at(b));
                // Only an end whose foot is inside the segment: one past an end of it belongs to
                // the segment beyond, or to none.
                if dd <= bulge * bulge && t > 0.0 && t < 1.0 {
                    on.push((t, e));
                }
            }
            on.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
            for (_, e) in on {
                if !in_with.insert(e) {
                    continue;
                }
                with.push((e, true));
                put.push(e);
                in_put.insert(e);
                changed = true;
            }
            let inner_end = (closed || k + 2 < n) && is_end.get(b).copied().unwrap_or(false);
            changed |= inner_end;
            with.push((b, inner_end));
            in_with.insert(b);
        }
        if !changed {
            out.push((ids, tag, source));
            continue;
        }
        // A loop starts at its first cut, so its pieces do not depend on where it started.
        if closed && let Some((_, seam_cut)) = with.pop() {
            if let Some(start) = with.first_mut() {
                start.1 |= seam_cut;
            }
            if let Some(c) = with.iter().position(|x| x.1) {
                with.rotate_left(c);
            }
            if let Some(&start) = with.first() {
                with.push(start);
            }
        }
        // A point next to an end put in and within `coincide` of it gives way to it (no sliver of
        // a segment beside the cut); curve ends, and an open chain's own ends, stay.
        let m = with.len();
        let keep = |i: usize| -> bool {
            let Some(&(p, cut)) = with.get(i) else { return false };
            if cut || i == 0 || i + 1 == m || is_end.get(p).copied().unwrap_or(false) {
                return true;
            }
            let beside = |j: Option<usize>| j.and_then(|j| with.get(j)).is_some_and(|&(e, _)| in_put.contains(&e) && d2(at(e), at(p)) <= c2);
            !(beside(i.checked_sub(1)) || beside(Some(i + 1)))
        };
        let kept: Vec<(usize, bool)> = (0..m).filter(|&i| keep(i)).filter_map(|i| with.get(i).copied()).collect();
        let mut piece: Vec<usize> = Vec::new();
        for (p, cut) in kept {
            if piece.last() != Some(&p) {
                piece.push(p);
            }
            if cut && piece.len() >= 2 {
                out.push((std::mem::take(&mut piece), tag, source));
                piece.push(p);
            }
        }
        if piece.len() >= 2 {
            out.push((piece, tag, source));
        }
    }
    Ok(out)
}

/// The planar graph's curves and bounded faces.
fn faces(points: Vec<Q>, mut is_end: Vec<bool>, segs: Vec<((usize, usize), Vec<usize>)>) -> Result<Arrangement> {
    let n = points.len();
    is_end.resize(n, false);
    let at = |i: usize| points.get(i).copied().unwrap_or([0.0; 2]);
    // Outgoing half-edges per point, counter-clockwise. Half-edge 2s goes a → b, 2s+1 b → a.
    let head = |h: usize| segs.get(h / 2).map_or(0, |((a, b), _)| if h.is_multiple_of(2) { *b } else { *a });
    let tail = |h: usize| segs.get(h / 2).map_or(0, |((a, b), _)| if h.is_multiple_of(2) { *a } else { *b });
    let mut out: Vec<Vec<usize>> = vec![Vec::new(); n];
    for h in 0..segs.len() * 2 {
        out.get_mut(tail(h)).ok_or_else(|| Error::Failed("arrangement point".into()))?.push(h);
    }
    for (p, list) in out.iter_mut().enumerate() {
        let o = at(p);
        let half = |h: usize| {
            let q = at(head(h));
            let (dx, dy) = (q[0] - o[0], q[1] - o[1]);
            if dy > 0.0 || (dy == 0.0 && dx > 0.0) { 0 } else { 1 }
        };
        let mut err = None;
        list.sort_by(|&x, &y| {
            half(x).cmp(&half(y)).then_with(|| match sign(o, at(head(x)), at(head(y))) {
                Ok(Sign::Positive) => std::cmp::Ordering::Less,
                Ok(Sign::Negative) => std::cmp::Ordering::Greater,
                Ok(Sign::Zero) => x.cmp(&y),
                Err(e) => {
                    err = Some(e);
                    x.cmp(&y)
                }
            })
        });
        if let Some(e) = err {
            return Err(e);
        }
    }
    let pos: Vec<usize> = {
        let mut pos = vec![0; segs.len() * 2];
        for list in &out {
            for (k, &h) in list.iter().enumerate() {
                if let Some(x) = pos.get_mut(h) {
                    *x = k;
                }
            }
        }
        pos
    };
    let next = |h: usize| -> usize {
        let b = head(h);
        let twin = h ^ 1;
        let list = out.get(b).map(Vec::as_slice).unwrap_or(&[]);
        let k = pos.get(twin).copied().unwrap_or(0);
        list.get((k + list.len() - 1) % list.len().max(1)).copied().unwrap_or(twin)
    };
    // Curves: chains between ends (degree ≠ 2 or marked).
    let degree = |p: usize| out.get(p).map_or(0, Vec::len);
    let end = |p: usize| degree(p) != 2 || is_end.get(p).copied().unwrap_or(false);
    let mut curve_of: Vec<(usize, usize, bool)> = vec![(usize::MAX, 0, true); segs.len() * 2];
    let mut curves: Vec<Curve> = Vec::new();
    let mut seen = vec![false; segs.len()];
    let walk = |start: usize, curves: &mut Vec<Curve>, curve_of: &mut Vec<(usize, usize, bool)>, seen: &mut Vec<bool>| {
        let id = curves.len();
        let mut pts = vec![tail(start)];
        let mut tags: Vec<usize> = Vec::new();
        let mut h = start;
        for k in 0..=segs.len() {
            if let Some(s) = seen.get_mut(h / 2) {
                *s = true;
            }
            if let Some(x) = curve_of.get_mut(h) {
                *x = (id, k, true);
            }
            if let Some(x) = curve_of.get_mut(h ^ 1) {
                *x = (id, k, false);
            }
            tags.extend(segs.get(h / 2).map(|s| s.1.as_slice()).unwrap_or(&[]));
            let b = head(h);
            pts.push(b);
            if end(b) || b == tail(start) {
                break;
            }
            // Continue through the other half-edge leaving b.
            match out.get(b).and_then(|l| l.iter().copied().find(|&o| o / 2 != h / 2)) {
                Some(o) if !seen.get(o / 2).copied().unwrap_or(true) => h = o,
                _ => break,
            }
        }
        tags.sort_unstable();
        tags.dedup();
        curves.push(Curve { points: pts, tags });
    };
    for p in 0..n {
        if !end(p) {
            continue;
        }
        for &h in out.get(p).map(Vec::as_slice).unwrap_or(&[]) {
            if !seen.get(h / 2).copied().unwrap_or(true) {
                walk(h, &mut curves, &mut curve_of, &mut seen);
            }
        }
    }
    for s in 0..segs.len() {
        if !seen.get(s).copied().unwrap_or(true) {
            walk(2 * s, &mut curves, &mut curve_of, &mut seen);
        }
    }
    // Face cycles.
    let mut cycle_of = vec![usize::MAX; segs.len() * 2];
    let mut cycles: Vec<Vec<usize>> = Vec::new();
    for h0 in 0..segs.len() * 2 {
        if cycle_of.get(h0).copied() != Some(usize::MAX) {
            continue;
        }
        let id = cycles.len();
        let mut cyc = Vec::new();
        let mut h = h0;
        for _ in 0..=segs.len() * 2 {
            if let Some(c) = cycle_of.get_mut(h) {
                *c = id;
            }
            cyc.push(h);
            h = next(h);
            if h == h0 {
                break;
            }
        }
        if h != h0 {
            return Err(Error::Failed("an arrangement face cycle does not close".into()));
        }
        cycles.push(cyc);
    }
    let area = |cyc: &[usize]| -> f64 {
        0.5 * cyc
            .iter()
            .map(|&h| {
                let (a, b) = (at(tail(h)), at(head(h)));
                a[0] * b[1] - a[1] * b[0]
            })
            .sum::<f64>()
    };
    // Connected components (union-find over points).
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(parent: &mut [usize], mut x: usize) -> usize {
        for _ in 0..parent.len() {
            let p = parent.get(x).copied().unwrap_or(x);
            if p == x {
                break;
            }
            let gp = parent.get(p).copied().unwrap_or(p);
            if let Some(slot) = parent.get_mut(x) {
                *slot = gp;
            }
            x = gp;
        }
        x
    }
    for ((a, b), _) in &segs {
        let (ra, rb) = (find(&mut parent, *a), find(&mut parent, *b));
        if ra != rb
            && let Some(slot) = parent.get_mut(ra.max(rb))
        {
            *slot = ra.min(rb);
        }
    }
    let comp: Vec<usize> = (0..n).map(|p| find(&mut parent, p)).collect();
    let areas: Vec<f64> = cycles.iter().map(|c| area(c)).collect();
    // Is point p inside the polygon of cycle c (crossing number with exact side tests)?
    let inside = |p: Q, cyc: &[usize]| -> Result<bool> {
        let mut wn = 0i64;
        for &h in cyc {
            let (a, b) = (at(tail(h)), at(head(h)));
            if a[1] <= p[1] {
                if b[1] > p[1] && sign(a, b, p)? == Sign::Positive {
                    wn += 1;
                }
            } else if b[1] <= p[1] && sign(a, b, p)? == Sign::Negative {
                wn -= 1;
            }
        }
        Ok(wn != 0)
    };
    let mut holes: Vec<Vec<usize>> = vec![Vec::new(); cycles.len()];
    for (c, cyc) in cycles.iter().enumerate() {
        if areas.get(c).copied().unwrap_or(0.0) >= 0.0 {
            continue;
        }
        let Some(&h) = cyc.first() else { continue };
        let p = tail(h);
        let mut best: Option<(f64, usize)> = None;
        for (o, other) in cycles.iter().enumerate() {
            let a = areas.get(o).copied().unwrap_or(0.0);
            let same = other.first().is_some_and(|&x| comp.get(tail(x)) == comp.get(p));
            if a <= 0.0 || same || best.is_some_and(|(ba, _)| a >= ba) {
                continue;
            }
            if inside(at(p), other)? {
                best = Some((a, o));
            }
        }
        if let Some((_, o)) = best
            && let Some(hs) = holes.get_mut(o)
        {
            hs.push(c);
        }
    }
    // Cycles as loops of curves: one entry per curve use, in cycle order. A use starts at the
    // curve's first segment going forwards, or at its last going backwards.
    let starts_use = |h: usize| match curve_of.get(h) {
        Some(&(c, k, true)) => k == 0 && c != usize::MAX,
        Some(&(c, k, false)) => curves.get(c).is_some_and(|cv| k + 2 == cv.points.len()),
        None => false,
    };
    let as_loop = |cyc: &[usize]| -> Vec<(usize, bool)> {
        let start = cyc.iter().position(|&h| starts_use(h)).unwrap_or(0);
        (0..cyc.len())
            .filter_map(|k| cyc.get((start + k) % cyc.len()).copied())
            .filter(|&h| starts_use(h))
            .filter_map(|h| curve_of.get(h).map(|&(c, _, fwd)| (c, fwd)))
            .collect()
    };
    let mut regions = Vec::new();
    for (c, cyc) in cycles.iter().enumerate() {
        let a = areas.get(c).copied().unwrap_or(0.0);
        if a <= 0.0 {
            continue;
        }
        let mut loops = vec![as_loop(cyc)];
        for &h in holes.get(c).map(Vec::as_slice).unwrap_or(&[]) {
            loops.push(as_loop(cycles.get(h).map(Vec::as_slice).unwrap_or(&[])));
        }
        regions.push(Region { loops });
    }
    Ok(Arrangement { points, curves, regions })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A region's area: its loops' signed areas summed (holes run clockwise).
    fn area(a: &Arrangement, r: &Region) -> f64 {
        r.loops
            .iter()
            .map(|lp| {
                let pts: Vec<Q> = lp
                    .iter()
                    .flat_map(|&(c, fwd)| {
                        let mut v: Vec<usize> = a.curves[c].points.clone();
                        if !fwd {
                            v.reverse();
                        }
                        v.pop();
                        v
                    })
                    .map(|p| a.points[p])
                    .collect();
                0.5 * (0..pts.len()).map(|k| pts[k][0] * pts[(k + 1) % pts.len()][1] - pts[(k + 1) % pts.len()][0] * pts[k][1]).sum::<f64>()
            })
            .sum()
    }

    fn square(x0: f64, y0: f64, s: f64) -> Vec<Q> {
        vec![[x0, y0], [x0 + s, y0], [x0 + s, y0 + s], [x0, y0 + s], [x0, y0]]
    }

    #[test]
    fn square_with_a_hole() {
        let polys = vec![(square(0.0, 0.0, 10.0), 0), (square(4.0, 4.0, 2.0), 1)];
        let verts: Vec<Q> = square(0.0, 0.0, 10.0).into_iter().chain(square(4.0, 4.0, 2.0)).collect();
        let a = build(&verts, &polys, 1e-9, 0.0).unwrap();
        assert_eq!(a.points.len(), 8);
        assert_eq!(a.curves.len(), 8);
        assert_eq!(a.regions.len(), 2);
        let ring = a.regions.iter().find(|r| r.loops.len() == 2).unwrap();
        assert!((area(&a, ring) - 96.0).abs() < 1e-9, "{}", area(&a, ring));
        assert_eq!(ring.loops[0].len(), 4);
        assert_eq!(ring.loops[1].len(), 4);
        let inner = a.regions.iter().find(|r| r.loops.len() == 1).unwrap();
        assert!((area(&a, inner) - 4.0).abs() < 1e-9);
    }

    #[test]
    fn t_junctions_and_crossings_split() {
        // A square cut by a line from the middle of the bottom to the middle of the top, and a
        // line crossing it.
        let polys = vec![(square(0.0, 0.0, 10.0), 0), (vec![[5.0, 0.0], [5.0, 10.0]], 1), (vec![[0.0, 5.0], [10.0, 5.0]], 2)];
        let a = build(&[], &polys, 1e-9, 0.0).unwrap();
        assert_eq!(a.regions.len(), 4);
        for r in &a.regions {
            assert!((area(&a, r) - 25.0).abs() < 1e-9);
            assert_eq!(r.loops.len(), 1);
        }
    }

    #[test]
    fn coincident_copies_merge_and_tags_join() {
        let mut copy = square(0.0, 0.0, 10.0);
        copy[1][1] += 1e-12;
        let polys = vec![(square(0.0, 0.0, 10.0), 0), (copy, 1)];
        let a = build(&[[0.0, 0.0]], &polys, 1e-9, 1e-6).unwrap();
        assert_eq!(a.regions.len(), 1);
        assert_eq!(a.curves.len(), 1);
        assert_eq!(a.curves[0].tags, vec![0, 1]);
    }

    /// A shaft's circle seen from levels with and without a keyway (#2072): the notched outline
    /// ends at the keyway's corners, which lie on the circle but up to its sagitta off the full
    /// circle's chords. The full circle is cut at the corners, so the two copies merge: the
    /// section is the shaft less the keyway and the keyway, with no sliver between the copies.
    #[test]
    fn a_curve_end_on_a_coarser_copy_cuts_it() {
        let r = 15.0_f64;
        let on = |deg: f64| [r * deg.to_radians().cos(), r * deg.to_radians().sin()];
        let circle: Vec<Q> = (0..=24).map(|k| on(15.0 * k as f64)).collect();
        let (a, b) = ((2.5_f64 / r).acos().to_degrees(), 180.0 - (2.5_f64 / r).acos().to_degrees());
        // The notched outline: from corner a down through 0 degrees round to corner b, then the
        // keyway's three sides.
        let mut notched: Vec<Q> = vec![on(a)];
        notched.extend((1..).map(|k| a - 12.0 * k as f64).take_while(|&d| d > b - 360.0).map(on));
        notched.extend([on(b), [-2.5, 11.0], [2.5, 11.0], on(a)]);
        let verts = vec![on(0.0), on(a), on(b), [-2.5, 11.0], [2.5, 11.0]];
        let polys = vec![(circle, 0), (notched, 1)];
        let arr = build(&verts, &polys, 1e-9, 0.3).unwrap();
        let mut areas: Vec<f64> = arr.regions.iter().map(|g| area(&arr, g).abs()).collect();
        areas.sort_by(f64::total_cmp);
        assert_eq!(areas.len(), 2, "{areas:?}");
        // The keyway: the 5 x 3.79 box below the corners and, above it, part of the circular
        // segment over the corners (0.69, less what the chords cut off).
        let box_area = 5.0 * ((r * r - 6.25).sqrt() - 11.0);
        assert!(areas[0] > box_area && areas[0] < box_area + 0.69, "{areas:?}");
    }

    /// A genuine gap thinner than `coincide` stays: a hole's corner 0.25 above a square's straight
    /// edge does not cut it (straight chains bulge by nothing), so the hole is still a hole.
    #[test]
    fn a_gap_beside_a_straight_edge_stays() {
        let hole = vec![[4.0, 0.25], [6.0, 0.25], [6.0, 2.25], [4.0, 2.25], [4.0, 0.25]];
        let verts: Vec<Q> = square(0.0, 0.0, 10.0).into_iter().chain(hole.iter().copied()).collect();
        let arr = build(&verts, &[(square(0.0, 0.0, 10.0), 0), (hole, 1)], 1e-9, 0.3).unwrap();
        let mut areas: Vec<f64> = arr.regions.iter().map(|g| area(&arr, g).abs()).collect();
        areas.sort_by(f64::total_cmp);
        assert_eq!(areas.len(), 2, "{areas:?}");
        assert!((areas[0] - 4.0).abs() < 1e-9 && (areas[1] - 96.0).abs() < 1e-9, "{areas:?}");
    }

    /// A cut takes only the points beside it: an end on one segment leaves a nearby corner of
    /// another branch of the chain where it is.
    #[test]
    fn a_cut_keeps_the_corners_of_other_branches() {
        let chain = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 3.0], [5.0, 3.0], [5.0, 0.2], [0.0, 0.2], [0.0, 0.0]];
        let verts = vec![[0.0, 0.0], [5.0, 0.0]];
        let arr = build(&verts, &[(chain, 0)], 1e-9, 0.3).unwrap();
        let total: f64 = arr.regions.iter().map(|g| area(&arr, g).abs()).sum();
        assert!((total - (30.0 - 5.0 * 2.8)).abs() < 1e-9, "{total}");
    }

    /// Two copies of a closed rim that start at different points give the same pieces: one region.
    #[test]
    fn a_closed_rims_pieces_do_not_depend_on_its_start() {
        let r = 15.0_f64;
        let on = |deg: f64| [r * deg.to_radians().cos(), r * deg.to_radians().sin()];
        let mut angles: Vec<f64> = (0..24).map(|k| 15.0 * k as f64).collect();
        angles.insert(1, 0.5);
        let starting = |from: usize| -> Vec<Q> {
            let mut a: Vec<Q> = (0..angles.len()).map(|k| on(angles[(from + k) % angles.len()])).collect();
            a.push(a[0]);
            a
        };
        let polys = vec![(starting(1), 0), (starting(12), 1)];
        let arr = build(&[on(0.0)], &polys, 1e-9, 0.3).unwrap();
        assert_eq!(arr.regions.len(), 1, "{:?}", arr.regions.iter().map(|g| area(&arr, g)).collect::<Vec<_>>());
    }

    /// A curve end just past a vertex is put in on the segment whose inside it projects to, not
    /// on the one before it at its clamped end: two identical rims starting at different
    /// vertices stay one region.
    #[test]
    fn an_end_past_a_vertex_goes_on_the_segment_beyond() {
        let r = 15.0_f64;
        let on = |deg: f64| [r * deg.to_radians().cos(), r * deg.to_radians().sin()];
        let rim = |from: f64| -> Vec<Q> { (0..=24).map(|k| on(from + 15.0 * f64::from(k % 24))).collect() };
        let polys = vec![(rim(15.0), 0), (rim(0.0), 1)];
        let arr = build(&[on(0.0), on(0.1)], &polys, 1e-9, 0.3).unwrap();
        assert_eq!(arr.regions.len(), 1, "{:?}", arr.regions.iter().map(|g| area(&arr, g)).collect::<Vec<_>>());
    }

    /// Many short copies of a rim do not shrink the search for curve ends on a long segment until
    /// its box covers too many cells: a triangle's long diagonal and twenty copies of a small
    /// closed rim build.
    #[test]
    fn many_copies_of_a_short_rim_leave_a_long_segment_searchable() {
        let rim: Vec<Q> = (0..=64)
            .map(|k| {
                let a = std::f64::consts::TAU * f64::from(k % 64) / 64.0;
                [100.0 + a.cos(), 800.0 + a.sin()]
            })
            .collect();
        let mut polys = vec![(vec![[0.0, 0.0], [1000.0, 1000.0], [0.0, 1000.0], [0.0, 0.0]], 0)];
        polys.extend((0..20).map(|k| (rim.clone(), k + 1)));
        let arr = build(&[[0.0, 0.0], [1000.0, 1000.0], [0.0, 1000.0], rim[0]], &polys, 0.003, 0.012).unwrap();
        assert_eq!(arr.regions.len(), 2);
    }

    /// Two pieces of one outline are not copies of each other: a thin closed outline cut at two
    /// curve ends into pieces with the same ends, a tenth apart, stays a region.
    #[test]
    fn pieces_of_one_outline_do_not_merge_with_each_other() {
        let chain = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 0.1], [0.0, 0.1], [0.0, 0.0]];
        let arr = build(&[[0.0, 0.0], [10.0, 0.1]], &[(chain, 0)], 1e-9, 0.3).unwrap();
        assert_eq!(arr.regions.len(), 1);
        assert!((area(&arr, &arr.regions[0]).abs() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn hostile_input_is_an_error() {
        assert!(build(&[[f64::NAN, 0.0]], &[], 1e-9, 0.0).is_err());
        assert!(build(&[], &[], 0.0, 0.0).is_err());
        assert!(build(&[], &[(vec![[0.0, 0.0], [1e300, 0.0]], 0)], 1e-9, 0.0).is_err());
    }
}
