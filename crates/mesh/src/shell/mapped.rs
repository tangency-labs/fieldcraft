//! Mapped and submapped quadrilaterals on the faces of an all-quad shell mesh that admit them.
//!
//! **Mapped.** A face whose triangles form a disk bounded by one loop that turns at exactly four
//! corners (vertices where the boundary turns by more than [`super::ShellOptions::corner_angle`],
//! as [`Work::classify`] finds corners) has four sides. Opposite sides must have equal counts:
//! the counts start from the remeshed triangles' (about the length over twice the size) and the
//! shorter side of a pair takes the larger count, its longest edges split, the splits carried to
//! every face on those edges, until no pair differs (at most [`MAX_SUBPASSES`] rounds; a face
//! still unequal then keeps the triangles' method). The face is then the transfinite (Coons) grid
//! of its four sides (W. J. Gordon, C. A. Hall, *Construction of curvilinear co-ordinate systems
//! and applications to mesh generation*, IJNME 7(4):461–477, 1973;
//! [`crate::quad::transfinite_grid`]), its interior nodes on the face (its exact surface when
//! known).
//!
//! **Submapped.** A planar face bounded by one loop whose corners all turn by right angles in
//! one frame (an L, T, C or U in plan, six corners or more) is cut by the lines through its
//! corners into rectangles, each mapped, as submapping does (M. Whiteley, D. White, S. Benzley,
//! T. Blacker, *Two and three-quarter dimensional meshing facilitators*, Engineering with
//! Computers 12:144–154, 1996: corners classed by their angle, the sides running in the i and j
//! directions, virtual edges where the face is cut): a node is put where each line meets the
//! boundary (a virtual vertex, held like a corner), and every boundary segment between such
//! points that spans one interval of the lines takes the largest count of the segments spanning
//! the same interval, as the mapped sides do. The face is then the lattice of the lines and those
//! counts inside its loop: a tensor grid, structured across the whole face.
//!
//! Every curve along a mapped or submapped face's sides has its nodes spaced evenly by arc length
//! between the corners and virtual vertices on it (a move that would fold a triangle is not made).
//! Either grid is built on the side nodes the split gives every face (each triangle edge and its
//! midpoint), so it conforms with its neighbours whichever method they use; a grid whose boundary
//! nodes are not its lattice's, or with a corner that does not turn left about the face normal, is
//! not used, and the face keeps the triangles' method.

use std::collections::{BTreeMap, BTreeSet};

use super::{MAX_SUBPASSES, Place, Work, edge_groups, edge_list, index};
use crate::Result;
use crate::predicates::{Sign, corner_turn_sign};
use crate::quad::transfinite_grid;
use crate::tet::geometry::{AnalyticSurface, closest_on_segment};
use crate::vec3::{add, cross, dist, dot, norm, scale, sub};

type P = [f64; 3];

/// A boundary node is on a lattice line of a submapped face within this fraction of the element
/// size: far below the half spacing at which two lattice lines would be confused, far above the
/// rounding of nodes spaced along a straight side.
const LATTICE_MATCH: f64 = 1e-6; // unit-factors: a fraction of the element size

/// A four-sided face: each side runs from one corner to the next with the face on its left
/// (the order of the face's triangles), the first side from the loop's first corner.
pub(super) struct Sided {
    pub face: u32,
    pub sides: [Vec<u32>; 4],
}

impl Sided {
    /// Whether opposite sides have the same number of edges.
    fn balanced(&self) -> bool {
        self.sides[0].len() == self.sides[2].len() && self.sides[1].len() == self.sides[3].len()
    }
}

/// A planar face bounded by one loop whose sides run along two directions at right angles: its
/// loop, frame and lattice lines.
pub(super) struct Rectilinear {
    pub face: u32,
    /// The boundary loop with the face on its left, from its first corner.
    cycle: Vec<u32>,
    origin: P,
    eu: P,
    ev: P,
    /// The face normal on the triangles' side.
    n: P,
    /// The corners' coordinates (u, v), in the loop's order.
    corners: Vec<(f64, f64)>,
    /// The lattice lines: the corners' u and v coordinates, ascending, each once.
    us: Vec<f64>,
    vs: Vec<f64>,
    tol: f64,
}

impl Rectilinear {
    fn uv(&self, p: P) -> (f64, f64) {
        let d = sub(p, self.origin);
        (dot(d, self.eu), dot(d, self.ev))
    }

    fn at(&self, u: f64, v: f64) -> P {
        add(self.origin, add(scale(self.eu, u), scale(self.ev, v)))
    }

    /// Whether (u, v) is inside the loop's polygon (even–odd; never asked on a line).
    fn inside(&self, u: f64, v: f64) -> bool {
        let n = self.corners.len();
        let mut inside = false;
        for i in 0..n {
            let ((u0, v0), (u1, v1)) = (self.corners[i], self.corners[(i + 1) % n]);
            if (v0 > v) != (v1 > v) && u < u0 + (v - v0) * (u1 - u0) / (v1 - v0) {
                inside = !inside;
            }
        }
        inside
    }
}

/// The values of `xs` sorted, those within `tol` of the one before left out.
fn lines(mut xs: Vec<f64>, tol: f64) -> Vec<f64> {
    xs.sort_by(f64::total_cmp);
    let mut out: Vec<f64> = Vec::with_capacity(xs.len());
    for x in xs {
        if out.last().is_none_or(|&l| x - l > tol) {
            out.push(x);
        }
    }
    out
}

/// The index of the line of `ls` within `tol` of `x`.
fn line_of(ls: &[f64], x: f64, tol: f64) -> Option<usize> {
    let i = ls.partition_point(|&l| l < x - tol);
    ls.get(i).filter(|&&l| (l - x).abs() <= tol).map(|_| i)
}

/// A mapped grid's quadrilaterals, each with the curve of its element edges 1–4 on the face's
/// boundary (`None` inside the face or on no known curve).
pub(super) type Grid = Vec<([u32; 4], [Option<u32>; 4])>;

impl Work<'_> {
    /// The triangles of each face (of `only`, when given), by face number.
    fn face_triangles(&self, only: Option<&BTreeSet<u32>>) -> BTreeMap<u32, Vec<usize>> {
        let mut by_face: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for (t, &f) in self.face.iter().enumerate() {
            if only.is_none_or(|o| o.contains(&f)) {
                by_face.entry(f).or_default().push(t);
            }
        }
        by_face
    }

    /// The four-sided faces (of `only`, when given), by face number.
    fn four_sided(&self, cos_corner: f64, only: Option<&BTreeSet<u32>>) -> Vec<Sided> {
        self.face_triangles(only).into_iter().filter_map(|(f, tris)| self.sided(f, &tris, cos_corner)).collect()
    }

    /// The boundary loop of the triangles `tris` of one face, with the face on its left, when
    /// they form a disk.
    fn boundary_cycle(&self, tris: &[usize]) -> Option<Vec<u32>> {
        // Each edge of the face's triangles: its uses and its direction in the last one.
        let mut uses: BTreeMap<(u32, u32), (usize, (u32, u32))> = BTreeMap::new();
        let mut vertices: BTreeSet<u32> = BTreeSet::new();
        for &t in tris {
            let tri = self.tris.get(t)?;
            for k in 0..3 {
                let (u, v) = (tri[k], tri[(k + 1) % 3]);
                vertices.insert(u);
                let e = uses.entry((u.min(v), u.max(v))).or_insert((0, (u, v)));
                e.0 += 1;
                e.1 = (u, v);
            }
        }
        // A disk: one boundary loop and Euler characteristic 1.
        if vertices.len() + tris.len() != uses.len() + 1 || uses.values().any(|e| e.0 > 2) {
            return None;
        }
        let mut next: BTreeMap<u32, u32> = BTreeMap::new();
        for &(n, (u, v)) in uses.values() {
            if n == 1 && next.insert(u, v).is_some() {
                return None;
            }
        }
        let (&start, _) = next.iter().next()?;
        let mut cycle = vec![start];
        let mut v = start;
        for _ in 0..next.len() {
            v = *next.get(&v)?;
            if v == start {
                break;
            }
            cycle.push(v);
        }
        (v == start && cycle.len() == next.len()).then_some(cycle)
    }

    /// The positions in `cycle` of its corners: corner vertices where the loop turns by more
    /// than the corner angle (its cosine `cos_corner`).
    fn turning(&self, cycle: &[u32], cos_corner: f64) -> Vec<usize> {
        let n = cycle.len();
        (0..n)
            .filter(|&i| {
                let (a, p, b) = (cycle[(i + n - 1) % n], cycle[i], cycle[(i + 1) % n]);
                let (d1, d2) = (sub(self.pt(p), self.pt(a)), sub(self.pt(b), self.pt(p)));
                let l = norm(d1) * norm(d2);
                self.place_of(p) == Place::Corner && !(l > 0.0 && dot(d1, d2) >= cos_corner * l)
            })
            .collect()
    }

    /// Face `f` (its triangles `tris`) as a [`Sided`], when it is a disk with four corners.
    fn sided(&self, f: u32, tris: &[usize], cos_corner: f64) -> Option<Sided> {
        let cycle = self.boundary_cycle(tris)?;
        let n = cycle.len();
        let corners = self.turning(&cycle, cos_corner);
        let [c0, c1, c2, c3] = corners.as_slice() else { return None };
        let side = |from: usize, to: usize| -> Vec<u32> {
            let len = (to + n - from) % n;
            (0..=len).map(|k| cycle[(from + k) % n]).collect()
        };
        Some(Sided { face: f, sides: [side(*c0, *c1), side(*c1, *c2), side(*c2, *c3), side(*c3, *c0)] })
    }

    /// Face `f` (its triangles `tris`) as a [`Rectilinear`], when it is a planar disk with six
    /// corners or more whose sides run along two directions at right angles.
    fn rectilinear(&self, f: u32, tris: &[usize], cos_corner: f64) -> Option<Rectilinear> {
        if !matches!(self.target.analytic(f), Some(AnalyticSurface::Plane { .. })) {
            return None;
        }
        let cycle = self.boundary_cycle(tris)?;
        let turning = self.turning(&cycle, cos_corner);
        if turning.len() < 6 {
            return None;
        }
        let normal = tris.iter().filter_map(|&t| self.tris.get(t)).fold([0.0; 3], |s, t| add(s, self.tri_normal(t)));
        let (&first, &second) = (turning.first()?, turning.get(1)?);
        let origin = self.pt(*cycle.get(first)?);
        let along = sub(self.pt(*cycle.get(second)?), origin);
        let (ln, la) = (norm(normal), norm(along));
        if !(ln > 0.0 && la > 0.0) {
            return None;
        }
        let n = scale(normal, 1.0 / ln);
        let eu = scale(along, 1.0 / la);
        let ev = cross(n, eu);
        let tol = LATTICE_MATCH * self.size;
        let mut r = Rectilinear { face: f, cycle: Vec::new(), origin, eu, ev, n, corners: Vec::new(), us: Vec::new(), vs: Vec::new(), tol };
        r.corners = turning.iter().filter_map(|&i| cycle.get(i)).map(|&v| r.uv(self.pt(v))).collect();
        // Each side runs along u or along v, and every node of it lies on that line.
        let k = turning.len();
        for s in 0..k {
            let ((u0, v0), (u1, v1)) = (r.corners[s], r.corners[(s + 1) % k]);
            let along_u = (v1 - v0).abs() <= tol;
            if along_u == ((u1 - u0).abs() <= tol) {
                return None;
            }
            let (from, to) = (turning[s], turning[(s + 1) % k]);
            let len = (to + cycle.len() - from) % cycle.len();
            for j in 0..=len {
                let (u, v) = r.uv(self.pt(*cycle.get((from + j) % cycle.len())?));
                if (along_u && (v - v0).abs() > tol) || (!along_u && (u - u0).abs() > tol) {
                    return None;
                }
            }
        }
        r.us = lines(r.corners.iter().map(|c| c.0).collect(), tol);
        r.vs = lines(r.corners.iter().map(|c| c.1).collect(), tol);
        r.cycle = cycle.get(first..).into_iter().flatten().chain(cycle.get(..first).into_iter().flatten()).copied().collect();
        Some(r)
    }

    /// The rectilinear faces of `only` (else of every face but `not`).
    fn rectilinear_faces(&self, cos_corner: f64, only: Option<&BTreeSet<u32>>, not: &BTreeSet<u32>) -> Vec<Rectilinear> {
        self.face_triangles(only)
            .into_iter()
            .filter(|(f, _)| !not.contains(f))
            .filter_map(|(f, tris)| self.rectilinear(f, &tris, cos_corner))
            .collect()
    }

    /// The boundary segments of `r`: the runs of its loop between corners and nodes on a lattice
    /// line across their side, each with whether it runs along u and the interval it spans;
    /// `None` when one spans other than one interval.
    fn segments(&self, r: &Rectilinear) -> Option<Vec<(bool, usize, Vec<u32>)>> {
        // Breaks: the corners, and the nodes on a lattice line across the side they are on.
        let n = r.cycle.len();
        let mut out = Vec::new();
        let mut run: Vec<u32> = Vec::new();
        let mut axis: Option<bool> = None;
        for i in 0..=n {
            let v = *r.cycle.get(i % n)?;
            let (pu, pv) = r.uv(self.pt(v));
            if let Some(&last) = run.last() {
                let (_, lv) = r.uv(self.pt(last));
                let along_u = (pv - lv).abs() <= r.tol;
                if axis.is_some_and(|a| a != along_u) {
                    return None;
                }
                axis = Some(along_u);
                run.push(v);
                let on_line = if along_u { line_of(&r.us, pu, r.tol) } else { line_of(&r.vs, pv, r.tol) };
                if on_line.is_some() {
                    // The interval the run spans: between two consecutive lines.
                    let (Some(&a), Some(&b)) = (run.first(), run.last()) else { return None };
                    let (a, b) = (r.uv(self.pt(a)), r.uv(self.pt(b)));
                    let (x0, x1, ls) = if along_u { (a.0, b.0, &r.us) } else { (a.1, b.1, &r.vs) };
                    let (lo, hi) = (line_of(ls, x0.min(x1), r.tol)?, line_of(ls, x0.max(x1), r.tol)?);
                    if hi != lo + 1 {
                        return None;
                    }
                    out.push((along_u, lo, std::mem::take(&mut run)));
                    run.push(v);
                    axis = None;
                }
            } else {
                run.push(v);
            }
        }
        Some(out)
    }

    /// Put a held node where each lattice line of `r` crosses a side of it: an existing node
    /// there, else the side's edge split at that point. `false` where a split would fold a
    /// triangle.
    fn add_virtual(&mut self, r: &Rectilinear) -> Result<bool> {
        let n = r.cycle.len();
        for i in 0..n {
            let (Some(&a), Some(&b)) = (r.cycle.get(i), r.cycle.get((i + 1) % n)) else { continue };
            let (pa, pb) = (self.pt(a), self.pt(b));
            let ((ua, va), (ub, vb)) = (r.uv(pa), r.uv(pb));
            let along_u = (vb - va).abs() <= r.tol;
            let (x0, x1, ls) = if along_u { (ua, ub, &r.us) } else { (va, vb, &r.vs) };
            // The lines crossing the edge, from `a` on, each split off in turn.
            let mut ts: Vec<f64> = ls.iter().filter(|&&l| l > x0.min(x1) + r.tol && l < x0.max(x1) - r.tol).map(|&l| (l - x0) / (x1 - x0)).collect();
            ts.sort_by(f64::total_cmp);
            let mut from = a;
            for t in ts {
                match self.split_at(from, b, add(pa, scale(sub(pb, pa), t)))? {
                    Some(mv) => from = mv,
                    None => return Ok(false),
                }
            }
            for v in [a, b] {
                let (u, w) = r.uv(self.pt(v));
                let x = if along_u { u } else { w };
                if line_of(ls, x, r.tol).is_some() {
                    self.hold(v);
                }
            }
        }
        Ok(true)
    }

    /// Hold curve node `v` like a corner, ending its curve's runs there.
    fn hold(&mut self, v: u32) {
        if let Place::Curve(c) = self.place_of(v) {
            if let Some(p) = self.place.get_mut(v as usize) {
                *p = Place::Corner;
            }
            let list = self.corner_curves.entry(v).or_default();
            if !list.contains(&c) {
                list.push(c);
                list.sort_unstable();
            }
        }
    }

    /// Split the triangles on edge `a`–`b` at `p` (on the edge) through a new held node, which
    /// it returns; `None` when a half would fold or lose its area.
    fn split_at(&mut self, a: u32, b: u32, p: P) -> Result<Option<u32>> {
        let on: Vec<usize> = self.tris.iter().enumerate().filter(|(_, t)| t.contains(&a) && t.contains(&b)).map(|(t, _)| t).collect();
        if on.is_empty() || !on.iter().all(|&t| self.tris.get(t).is_some_and(|tri| self.splits_cleanly(tri, a, b, p))) {
            return Ok(None);
        }
        if self.tris.len() + on.len() > self.max_elements {
            return Err(crate::Error::Limit(format!("refining reached the {} elements allowed: mesh coarser or allow more", self.max_elements)));
        }
        let curve = self.edge_curve(a, b);
        let mv = index(self.points.len())?;
        self.points.push(p);
        self.place.push(curve.map_or(Place::Corner, Place::Curve));
        self.hold(mv);
        for t in on {
            let Some(tri) = self.tris.get(t).copied() else { continue };
            let Some(k) = (0..3).find(|&k| {
                let (u, v) = (tri[k], tri[(k + 1) % 3]);
                (u == a && v == b) || (u == b && v == a)
            }) else {
                continue;
            };
            let (u, v, x) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
            let f = self.face.get(t).copied().unwrap_or(0);
            if let Some(slot) = self.tris.get_mut(t) {
                *slot = [u, mv, x];
            }
            self.tris.push([mv, v, x]);
            self.face.push(f);
        }
        self.report.splits += 1;
        Ok(Some(mv))
    }

    /// The faces to map and to submap, their sides' counts made equal and their curves' nodes
    /// spaced evenly.
    pub(super) fn plan_faces(&mut self, corner_angle: f64) -> Result<(Vec<Sided>, Vec<Rectilinear>)> {
        let cos_corner = libm::cos(corner_angle.to_radians());
        let mut sided = self.four_sided(cos_corner, None);
        let mapped: BTreeSet<u32> = sided.iter().map(|s| s.face).collect();
        // Virtual vertices where the lattice lines meet the boundary, one face at a time.
        let mut submapped: BTreeSet<u32> = BTreeSet::new();
        for r in self.rectilinear_faces(cos_corner, None, &mapped) {
            let Some(r) = self.face_triangles(Some(&BTreeSet::from([r.face]))).remove(&r.face).and_then(|t| self.rectilinear(r.face, &t, cos_corner))
            else {
                continue;
            };
            if self.add_virtual(&r)? {
                submapped.insert(r.face);
            }
        }
        if !submapped.is_empty() {
            sided = self.four_sided(cos_corner, Some(&mapped));
        }
        let mut rects = self.rectilinear_faces(cos_corner, Some(&submapped), &mapped);
        for _ in 0..MAX_SUBPASSES {
            // The shorter of each unequal pair of sides, and of the segments spanning one
            // interval: its longest edges, as many as it lacks.
            let mut short: Vec<(&[u32], usize)> = Vec::new();
            for s in &sided {
                for k in 0..2 {
                    let (a, b) = (&s.sides[k], &s.sides[k + 2]);
                    short.push((if a.len() < b.len() { a } else { b }, a.len().abs_diff(b.len())));
                }
            }
            let groups: Vec<Vec<Vec<u32>>> = rects.iter().filter_map(|r| self.interval_groups(r)).flatten().collect();
            for g in &groups {
                let most = g.iter().map(Vec::len).max().unwrap_or(0);
                short.extend(g.iter().map(|seg| (seg.as_slice(), most - seg.len())));
            }
            let mut wanted: BTreeSet<(u32, u32)> = BTreeSet::new();
            for (chain, lack) in short {
                let mut edges: Vec<(f64, u32, u32)> =
                    chain.windows(2).map(|w| (dist(self.pt(w[0]), self.pt(w[1])), w[0].min(w[1]), w[0].max(w[1]))).collect();
                edges.sort_by(|x, y| y.0.total_cmp(&x.0).then((x.1, x.2).cmp(&(y.1, y.2))));
                wanted.extend(edges.into_iter().take(lack).map(|e| (e.1, e.2)));
            }
            if wanted.is_empty() {
                break;
            }
            let edges = edge_list(&self.tris);
            let picked: Vec<(u32, u32, std::ops::Range<usize>)> =
                edge_groups(&edges).into_iter().filter(|(a, b, _)| wanted.contains(&(*a, *b))).collect();
            self.split_apart(&edges, picked.into_iter())?;
            sided = self.four_sided(cos_corner, Some(&mapped));
            rects = self.rectilinear_faces(cos_corner, Some(&submapped), &mapped);
        }
        sided.retain(Sided::balanced);
        // Every interval's segments of the same count.
        rects.retain(|r| {
            self.interval_groups(r).is_some_and(|groups| groups.iter().all(|g| g.iter().all(|seg| seg.len() == g.first().map_or(0, Vec::len))))
        });
        let mut chains: Vec<Vec<u32>> = sided.iter().flat_map(|s| s.sides.iter().cloned()).collect();
        chains.extend(rects.iter().filter_map(|r| self.segments(r)).flatten().map(|(_, _, seg)| seg));
        self.space_curves(&chains);
        Ok((sided, rects))
    }

    /// The boundary segments of `r` grouped by the interval they span (along u, then along v),
    /// or `None` when a segment spans other than one interval.
    fn interval_groups(&self, r: &Rectilinear) -> Option<Vec<Vec<Vec<u32>>>> {
        let mut groups: BTreeMap<(bool, usize), Vec<Vec<u32>>> = BTreeMap::new();
        for (axis, i, seg) in self.segments(r)? {
            groups.entry((axis, i)).or_default().push(seg);
        }
        Some(groups.into_values().collect())
    }

    /// Space evenly, by arc length, the nodes of every curve along `chains` between the corners
    /// (and held nodes) on it.
    fn space_curves(&mut self, chains: &[Vec<u32>]) {
        let around = self.vertex_tris();
        let mut done: BTreeSet<(u32, u32)> = BTreeSet::new();
        for side in chains {
            let mut i = 0;
            while i + 1 < side.len() {
                let c = self.edge_curve(side[i], side[i + 1]);
                let mut j = i + 1;
                while j + 1 < side.len() && self.place_of(side[j]) != Place::Corner && self.edge_curve(side[j], side[j + 1]) == c {
                    j += 1;
                }
                if let (Some(c), Some(run)) = (c, side.get(i..=j))
                    && done.insert((side[i].min(side[j]), side[i].max(side[j])))
                {
                    self.space_run(c, run, &around);
                }
                i = j;
            }
        }
    }

    /// Move the nodes inside `run` (nodes of curve `c` between two held ones) to even
    /// arc-length steps along the curve between its ends, each where its triangles (`around`)
    /// keep their facing and area.
    fn space_run(&mut self, c: u32, run: &[u32], around: &super::Rows) {
        let (Some(&first), Some(&last)) = (run.first(), run.last()) else { return };
        if self.place_of(first) != Place::Corner || self.place_of(last) != Place::Corner {
            return;
        }
        let Some(curve) = self.curves.get(c as usize) else { return };
        if curve.closed || curve.points.len() < 2 {
            return;
        }
        let poly = curve.points.clone();
        let mut along = vec![0.0];
        for w in poly.windows(2) {
            along.push(along.last().copied().unwrap_or(0.0) + dist(w[0], w[1]));
        }
        // A point's arc length: at its foot on the nearest segment.
        let arc = |p: P| -> f64 {
            let mut best = (f64::INFINITY, 0.0);
            for (k, w) in poly.windows(2).enumerate() {
                let q = closest_on_segment(p, w[0], w[1]);
                let d = dist(p, q);
                if d < best.0 {
                    best = (d, along.get(k).copied().unwrap_or(0.0) + dist(w[0], q));
                }
            }
            best.1
        };
        let (s0, s1) = (arc(self.pt(first)), arc(self.pt(last)));
        let m = run.len().saturating_sub(1);
        if m < 2 || s0 == s1 {
            return;
        }
        for (i, &v) in run.iter().enumerate().take(m).skip(1) {
            if self.place_of(v) != Place::Curve(c) {
                continue;
            }
            let s = s0 + (s1 - s0) * i as f64 / m as f64;
            let k = along.partition_point(|&x| x <= s).clamp(1, poly.len() - 1);
            let (Some(&a), Some(&b), Some(&la), Some(&lb)) = (poly.get(k - 1), poly.get(k), along.get(k - 1), along.get(k)) else { continue };
            let t = if lb > la { ((s - la) / (lb - la)).clamp(0.0, 1.0) } else { 0.0 };
            let p = add(a, scale(sub(b, a), t));
            if self.keeps_triangles(v, p, around.of(v), &[])
                && let Some(x) = self.points.get_mut(v as usize)
            {
                *x = p;
            }
        }
    }

    /// The submapped grid of `r`: the lattice of its lines and counts inside its loop, on its
    /// boundary nodes and their midpoints (made in `mids`, as the split makes them), or `None`
    /// when the boundary nodes are not the lattice's or a corner would not turn left.
    pub(super) fn submapped_grid(
        &mut self,
        r: &Rectilinear,
        curve_of: &BTreeMap<(u32, u32), Option<u32>>,
        mids: &mut BTreeMap<(u32, u32), u32>,
    ) -> Result<Option<Grid>> {
        let f = r.face;
        let n = r.cycle.len();
        // The boundary nodes with the midpoints, and the curve of each boundary half edge.
        let mut nodes: Vec<u32> = Vec::with_capacity(2 * n);
        let mut halves: BTreeMap<(u32, u32), Option<u32>> = BTreeMap::new();
        for i in 0..n {
            let (Some(&a), Some(&b)) = (r.cycle.get(i), r.cycle.get((i + 1) % n)) else { return Ok(None) };
            let m = self.midpoint(a, b, f, curve_of, mids)?;
            let c = curve_of.get(&(a.min(b), a.max(b))).copied().flatten();
            nodes.extend([a, m]);
            halves.insert((a.min(m), a.max(m)), c);
            halves.insert((m.min(b), m.max(b)), c);
        }
        // The lattice: every boundary node's coordinates are lines of it.
        let uv: Vec<(f64, f64)> = nodes.iter().map(|&v| r.uv(self.pt(v))).collect();
        let ul = lines(uv.iter().map(|x| x.0).collect(), r.tol);
        let vl = lines(uv.iter().map(|x| x.1).collect(), r.tol);
        let (nu, nv) = (ul.len().saturating_sub(1), vl.len().saturating_sub(1));
        if nu == 0 || nv == 0 || (nu + 1).saturating_mul(nv + 1) > crate::quad::MAX_GRID_NODES {
            return Ok(None);
        }
        let mut on_boundary: BTreeMap<(usize, usize), u32> = BTreeMap::new();
        for (&v, &(u, w)) in nodes.iter().zip(&uv) {
            let (Some(i), Some(j)) = (line_of(&ul, u, r.tol), line_of(&vl, w, r.tol)) else { return Ok(None) };
            if on_boundary.insert((i, j), v).is_some_and(|w| w != v) {
                return Ok(None);
            }
        }
        let cell_inside: Vec<bool> = (0..nv)
            .flat_map(|j| (0..nu).map(move |i| (i, j)))
            .map(|(i, j)| match (ul.get(i), ul.get(i + 1), vl.get(j), vl.get(j + 1)) {
                (Some(&u0), Some(&u1), Some(&v0), Some(&v1)) => r.inside(0.5 * (u0 + u1), 0.5 * (v0 + v1)),
                _ => false,
            })
            .collect();
        let inside = |i: isize, j: isize| -> bool {
            i >= 0 && j >= 0 && (i as usize) < nu && (j as usize) < nv && cell_inside.get(j as usize * nu + i as usize).copied().unwrap_or(false)
        };
        // Each lattice point an inside cell uses: on the boundary exactly where a cell around it
        // is outside, and then one of the boundary nodes.
        let mut ids: BTreeMap<(usize, usize), u32> = BTreeMap::new();
        let mut fresh: BTreeMap<(usize, usize), P> = BTreeMap::new();
        let mut boundary_points = 0usize;
        for j in 0..=nv {
            for i in 0..=nu {
                let (si, sj) = (i as isize, j as isize);
                let around = [inside(si - 1, sj - 1), inside(si, sj - 1), inside(si - 1, sj), inside(si, sj)];
                if !around.iter().any(|&x| x) {
                    continue;
                }
                let edge = !around.iter().all(|&x| x);
                match (edge, on_boundary.get(&(i, j))) {
                    (true, Some(&v)) => {
                        boundary_points += 1;
                        ids.insert((i, j), v);
                    }
                    (false, None) => {
                        let (Some(&u), Some(&w)) = (ul.get(i), vl.get(j)) else { return Ok(None) };
                        fresh.insert((i, j), r.at(u, w));
                    }
                    _ => return Ok(None),
                }
            }
        }
        if boundary_points != on_boundary.len() {
            return Ok(None);
        }
        let pos = |k: (usize, usize), ids: &BTreeMap<(usize, usize), u32>| -> Option<P> {
            ids.get(&k).map(|&v| self.pt(v)).or_else(|| fresh.get(&k).copied())
        };
        let cell = |i: usize, j: usize| [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)];
        for j in 0..nv {
            for i in 0..nu {
                if !inside(i as isize, j as isize) {
                    continue;
                }
                let Some(c) = cell(i, j).into_iter().map(|k| pos(k, &ids)).collect::<Option<Vec<P>>>() else { return Ok(None) };
                for k in 0..4 {
                    if corner_turn_sign(c[(k + 3) % 4], c[k], c[(k + 1) % 4], r.n)? != Sign::Positive {
                        return Ok(None);
                    }
                }
            }
        }
        for (k, p) in fresh {
            let v = index(self.points.len())?;
            self.points.push(p);
            self.place.push(Place::Face(f));
            ids.insert(k, v);
        }
        let mut out = Grid::new();
        for j in 0..nv {
            for i in 0..nu {
                if !inside(i as isize, j as isize) {
                    continue;
                }
                let Some(q) = cell(i, j).into_iter().map(|k| ids.get(&k).copied()).collect::<Option<Vec<u32>>>() else { return Ok(None) };
                let [a, b, c, d] = q.as_slice() else { return Ok(None) };
                let q = [*a, *b, *c, *d];
                let on = |x: u32, y: u32| halves.get(&(x.min(y), x.max(y))).copied().flatten();
                out.push((q, [on(q[0], q[1]), on(q[1], q[2]), on(q[2], q[3]), on(q[3], q[0])]));
            }
        }
        Ok(Some(out))
    }

    /// The mapped grid of `s` on its side nodes and their midpoints (made in `mids`, as the split
    /// makes them), or `None` when a corner of it would not turn left about the face normal.
    pub(super) fn mapped_grid(
        &mut self,
        s: &Sided,
        curve_of: &BTreeMap<(u32, u32), Option<u32>>,
        mids: &mut BTreeMap<(u32, u32), u32>,
    ) -> Result<Option<Grid>> {
        let f = s.face;
        // Each side's nodes with the midpoints, and the curve of each half edge.
        let mut nodes: [Vec<u32>; 4] = Default::default();
        let mut halves: [Vec<Option<u32>>; 4] = Default::default();
        for k in 0..4 {
            for w in s.sides[k].windows(2) {
                let (a, b) = (w[0], w[1]);
                let m = self.midpoint(a, b, f, curve_of, mids)?;
                let c = curve_of.get(&(a.min(b), a.max(b))).copied().flatten();
                nodes[k].extend([a, m]);
                halves[k].extend([c, c]);
            }
            if let Some(&last) = s.sides[k].last() {
                nodes[k].push(last);
            }
        }
        let [bottom, right, mut top, mut left] = nodes;
        let [hb, hr, mut ht, mut hl] = halves;
        top.reverse();
        left.reverse();
        ht.reverse();
        hl.reverse();
        if bottom.len() != top.len() || left.len() != right.len() || bottom.len() < 2 || left.len() < 2 {
            return Ok(None);
        }
        let (nu, nv) = (bottom.len() - 1, left.len() - 1);
        let at = |ids: &[u32]| ids.iter().map(|&v| self.pt(v)).collect::<Vec<P>>();
        let grid = transfinite_grid(&at(&bottom), &at(&right), &at(&top), &at(&left))?;
        // The side nodes keep their ids; the interior ones go onto the face.
        let side_id = |i: usize, j: usize| -> Option<u32> {
            match (i, j) {
                (_, 0) => bottom.get(i).copied(),
                (_, _) if j == nv => top.get(i).copied(),
                (0, _) => left.get(j).copied(),
                (_, _) if i == nu => right.get(j).copied(),
                _ => None,
            }
        };
        let mut pos: Vec<P> = Vec::with_capacity(grid.len());
        for j in 0..=nv {
            for i in 0..=nu {
                pos.push(match side_id(i, j) {
                    Some(v) => self.pt(v),
                    None => self.on_geometry(Place::Face(f), grid.get(j * (nu + 1) + i).copied().unwrap_or([0.0; 3])),
                });
            }
        }
        let corner = |i: usize, j: usize| [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)].map(|(a, b)| b * (nu + 1) + a);
        for j in 0..nv {
            for i in 0..nu {
                let c = corner(i, j).map(|k| pos.get(k).copied().unwrap_or([0.0; 3]));
                for k in 0..4 {
                    let Some(n) = self.face_normal_at(f, c[k]) else { return Ok(None) };
                    if corner_turn_sign(c[(k + 3) % 4], c[k], c[(k + 1) % 4], n)? != Sign::Positive {
                        return Ok(None);
                    }
                }
            }
        }
        let mut ids: Vec<u32> = Vec::with_capacity(pos.len());
        for j in 0..=nv {
            for i in 0..=nu {
                ids.push(match side_id(i, j) {
                    Some(v) => v,
                    None => {
                        let v = index(self.points.len())?;
                        self.points.push(pos.get(j * (nu + 1) + i).copied().unwrap_or([0.0; 3]));
                        self.place.push(Place::Face(f));
                        v
                    }
                });
            }
        }
        let mut out = Grid::with_capacity(nu * nv);
        for j in 0..nv {
            for i in 0..nu {
                let q = corner(i, j).map(|k| ids.get(k).copied().unwrap_or(0));
                let on = |h: &[Option<u32>], k: usize, edge: bool| if edge { h.get(k).copied().flatten() } else { None };
                out.push((q, [on(&hb, i, j == 0), on(&hr, j, i + 1 == nu), on(&ht, i, j + 1 == nv), on(&hl, j, i == 0)]));
            }
        }
        Ok(Some(out))
    }
}
