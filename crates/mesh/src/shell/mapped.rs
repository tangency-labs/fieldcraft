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
//! **Submapped.** A planar face whose loops' corners all turn by right angles in one frame (an L,
//! T, C or U in plan, six corners or more, or an outline with right-angled holes) is cut by the
//! lines through its
//! corners into rectangles, each mapped, as submapping does (M. Whiteley, D. White, S. Benzley,
//! T. Blacker, *Two and three-quarter dimensional meshing facilitators*, Engineering with
//! Computers 12:144–154, 1996: corners classed by their angle, the sides running in the i and j
//! directions, virtual edges where the face is cut): a node is put where each line meets the
//! boundary (a virtual vertex, held like a corner), and every boundary segment between such
//! points that spans one interval of the lines takes the largest count of the segments spanning
//! the same interval, as the mapped sides do. The face is then the lattice of the lines and those
//! counts inside its loop: a tensor grid, structured across the whole face.
//!
//! **O-grid.** A planar face with four corners round one hole without corners (a plate with a
//! round hole) is cut from each corner towards the hole's centre into four four-sided blocks,
//! each between a side, the arc of the hole facing it and two cuts: the cuts from convex corners
//! of medial-axis subdivision (Tam and Armstrong, *2D finite element mesh generation by medial
//! axis subdivision*, Advances in Engineering Software 13(5–6):313–324, 1991), as the hex
//! cross-section decomposition cuts round a hole ([`crate::hex`]). A held node goes where each
//! cut meets the hole, each arc takes its side's count (the larger of the two), every cut the
//! count of its mean length at the element size, and each block is a transfinite grid.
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

/// A planar face whose loops' sides all run along two directions at right angles: its loops,
/// frame and lattice lines.
pub(super) struct Rectilinear {
    pub face: u32,
    /// The boundary loops (the outline and any holes) with the face on their left, each from its
    /// first corner.
    cycles: Vec<Vec<u32>>,
    origin: P,
    eu: P,
    ev: P,
    /// The face normal on the triangles' side.
    n: P,
    /// Per loop, its corners' coordinates (u, v), in the loop's order.
    corners: Vec<Vec<(f64, f64)>>,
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

    /// Whether (u, v) is inside the face: inside its outline and out of its holes (even–odd over
    /// every loop's polygon; never asked on a line).
    fn inside(&self, u: f64, v: f64) -> bool {
        let mut inside = false;
        for corners in &self.corners {
            let n = corners.len();
            for i in 0..n {
                let ((u0, v0), (u1, v1)) = (corners[i], corners[(i + 1) % n]);
                if (v0 > v) != (v1 > v) && u < u0 + (v - v0) * (u1 - u0) / (v1 - v0) {
                    inside = !inside;
                }
            }
        }
        inside
    }
}

/// A planar face with four corners round one smooth hole: an O-grid of four mapped blocks, each
/// between a side, the arc of the hole facing it and the two cuts from the side's corners
/// towards the hole's centre.
pub(super) struct Ringed {
    pub face: u32,
    /// The outline's sides, each from its corner to the next (in the loop's order).
    sides: [Vec<u32>; 4],
    /// The hole's arcs: arc `k` (facing side `k`) from the held node on the cut of corner
    /// `k + 1` to that on the cut of corner `k`, in the hole loop's order.
    arcs: [Vec<u32>; 4],
}

/// The faces [`Work::plan_faces`] meshes as grids.
pub(super) struct Plans {
    pub sided: Vec<Sided>,
    pub rects: Vec<Rectilinear>,
    pub rings: Vec<Ringed>,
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

    /// The boundary loops of the triangles `tris` of one face, with the face on their left, when
    /// they form a disk with holes (one loop per hole besides the outline) and no curve runs
    /// inside them.
    fn boundary_loops(&self, tris: &[usize]) -> Option<Vec<Vec<u32>>> {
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
        if uses.values().any(|e| e.0 > 2) {
            return None;
        }
        let mut next: BTreeMap<u32, u32> = BTreeMap::new();
        for &(n, (u, v)) in uses.values() {
            if n == 1 && next.insert(u, v).is_some() {
                return None;
            }
        }
        // The loops, each from its smallest vertex.
        let mut loops: Vec<Vec<u32>> = Vec::new();
        let mut seen: BTreeSet<u32> = BTreeSet::new();
        for &start in next.keys() {
            if seen.contains(&start) {
                continue;
            }
            let mut cycle = vec![start];
            seen.insert(start);
            let mut v = start;
            for _ in 0..next.len() {
                v = *next.get(&v)?;
                if v == start {
                    break;
                }
                if !seen.insert(v) {
                    return None;
                }
                cycle.push(v);
            }
            if v != start {
                return None;
            }
            loops.push(cycle);
        }
        // A curve inside the face (a free edge imprinted on it, which another face stands on)
        // has its nodes on no loop: a grid over the loops would drop it.
        let on_loops: BTreeSet<u32> = loops.iter().flatten().copied().collect();
        if vertices.iter().any(|v| !matches!(self.place_of(*v), Place::Face(_)) && !on_loops.contains(v)) {
            return None;
        }
        // A disk with a hole per loop past the first: Euler characteristic 2 − loops.
        (vertices.len() + tris.len() + loops.len() == uses.len() + 2).then_some(loops)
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
        let loops = self.boundary_loops(tris)?;
        let [cycle] = loops.as_slice() else { return None };
        let n = cycle.len();
        let corners = self.turning(cycle, cos_corner);
        let [c0, c1, c2, c3] = corners.as_slice() else { return None };
        let side = |from: usize, to: usize| -> Vec<u32> {
            let len = (to + n - from) % n;
            (0..=len).map(|k| cycle[(from + k) % n]).collect()
        };
        Some(Sided { face: f, sides: [side(*c0, *c1), side(*c1, *c2), side(*c2, *c3), side(*c3, *c0)] })
    }

    /// Face `f` (its triangles `tris`) as a [`Rectilinear`], when it is planar and every loop
    /// of it (four corners or more each) has its sides along two directions at right angles:
    /// one loop of six corners or more, or an outline with holes.
    pub(super) fn rectilinear(&self, f: u32, tris: &[usize], cos_corner: f64) -> Option<Rectilinear> {
        if !matches!(self.target.analytic(f), Some(AnalyticSurface::Plane { .. })) {
            return None;
        }
        let loops = self.boundary_loops(tris)?;
        let turning: Vec<Vec<usize>> = loops.iter().map(|c| self.turning(c, cos_corner)).collect();
        if turning.iter().any(|t| t.len() < 4) || (loops.len() == 1 && turning.iter().all(|t| t.len() < 6)) {
            return None;
        }
        let normal = tris.iter().filter_map(|&t| self.tris.get(t)).fold([0.0; 3], |s, t| add(s, self.tri_normal(t)));
        let (first_loop, first_turns) = (loops.first()?, turning.first()?);
        let origin = self.pt(*first_loop.get(*first_turns.first()?)?);
        let along = sub(self.pt(*first_loop.get(*first_turns.get(1)?)?), origin);
        let (ln, la) = (norm(normal), norm(along));
        if !(ln > 0.0 && la > 0.0) {
            return None;
        }
        let n = scale(normal, 1.0 / ln);
        let eu = scale(along, 1.0 / la);
        let ev = cross(n, eu);
        let tol = LATTICE_MATCH * self.size;
        let mut r = Rectilinear { face: f, cycles: Vec::new(), origin, eu, ev, n, corners: Vec::new(), us: Vec::new(), vs: Vec::new(), tol };
        for (cycle, turns) in loops.iter().zip(&turning) {
            let corners: Vec<(f64, f64)> = turns.iter().filter_map(|&i| cycle.get(i)).map(|&v| r.uv(self.pt(v))).collect();
            // Each side runs along u or along v, and every node of it lies on that line.
            let k = turns.len();
            for s in 0..k {
                let ((u0, v0), (u1, v1)) = (*corners.get(s)?, *corners.get((s + 1) % k)?);
                let along_u = (v1 - v0).abs() <= tol;
                if along_u == ((u1 - u0).abs() <= tol) {
                    return None;
                }
                let (from, to) = (*turns.get(s)?, *turns.get((s + 1) % k)?);
                let len = (to + cycle.len() - from) % cycle.len();
                for j in 0..=len {
                    let (u, v) = r.uv(self.pt(*cycle.get((from + j) % cycle.len())?));
                    if (along_u && (v - v0).abs() > tol) || (!along_u && (u - u0).abs() > tol) {
                        return None;
                    }
                }
            }
            let first = *turns.first()?;
            r.cycles.push(cycle.get(first..).into_iter().flatten().chain(cycle.get(..first).into_iter().flatten()).copied().collect());
            r.corners.push(corners);
        }
        // Lattice lines through the corners, and through every other node held on the loops
        // (where a curve of a neighbouring face meets a side: the end of a cut that splits the
        // face beside it), which submapping takes as a vertex of its side.
        let held: Vec<(f64, f64)> = r.cycles.iter().flatten().filter(|&&v| self.place_of(v) == Place::Corner).map(|&v| r.uv(self.pt(v))).collect();
        r.us = lines(r.corners.iter().flatten().chain(&held).map(|c| c.0).collect(), tol);
        r.vs = lines(r.corners.iter().flatten().chain(&held).map(|c| c.1).collect(), tol);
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
        let mut out = Vec::new();
        for cycle in &r.cycles {
            let n = cycle.len();
            let mut run: Vec<u32> = Vec::new();
            let mut axis: Option<bool> = None;
            for i in 0..=n {
                let v = *cycle.get(i % n)?;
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
        }
        Some(out)
    }

    /// Put a held node where each lattice line of `r` crosses a side of it: an existing node
    /// there, else the side's edge split at that point. `false` where a split would fold a
    /// triangle.
    fn add_virtual(&mut self, r: &Rectilinear) -> Result<bool> {
        for cycle in &r.cycles {
            let n = cycle.len();
            for i in 0..n {
                let (Some(&a), Some(&b)) = (cycle.get(i), cycle.get((i + 1) % n)) else { continue };
                let (pa, pb) = (self.pt(a), self.pt(b));
                let ((ua, va), (ub, vb)) = (r.uv(pa), r.uv(pb));
                let along_u = (vb - va).abs() <= r.tol;
                let (x0, x1, ls) = if along_u { (ua, ub, &r.us) } else { (va, vb, &r.vs) };
                // The lines crossing the edge, from `a` on, each split off in turn.
                let mut ts: Vec<f64> =
                    ls.iter().filter(|&&l| l > x0.min(x1) + r.tol && l < x0.max(x1) - r.tol).map(|&l| (l - x0) / (x1 - x0)).collect();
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
        if self.held.contains_key(&(a.min(b), a.max(b))) {
            return Ok(None);
        }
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
    ///
    /// The counts are assigned first ([`Work::assign_counts`]), then the runs split to them.
    pub(super) fn plan_faces(&mut self, corner_angle: f64) -> Result<Plans> {
        let cos_corner = libm::cos(corner_angle.to_radians());
        let mut sided = self.four_sided(cos_corner, None);
        let mapped: BTreeSet<u32> = sided.iter().map(|s| s.face).collect();
        // Virtual vertices where the lattice lines meet the boundary, one face at a time. A node
        // held for one face's lattice on a side it shares draws a line across the face beside it
        // too, so the faces are taken again until none holds a new node.
        let mut submapped: BTreeSet<u32> = BTreeSet::new();
        let mut failed: BTreeSet<u32> = BTreeSet::new();
        let held = |w: &Self| w.place.iter().filter(|p| **p == Place::Corner).count();
        for _ in 0..MAX_SUBPASSES {
            let before = held(self);
            for r in self.rectilinear_faces(cos_corner, None, &mapped) {
                if failed.contains(&r.face) {
                    continue;
                }
                let Some(r) =
                    self.face_triangles(Some(&BTreeSet::from([r.face]))).remove(&r.face).and_then(|t| self.rectilinear(r.face, &t, cos_corner))
                else {
                    continue;
                };
                if self.add_virtual(&r)? {
                    submapped.insert(r.face);
                } else {
                    submapped.remove(&r.face);
                    failed.insert(r.face);
                }
            }
            if held(self) == before {
                break;
            }
        }
        // Held nodes where the cuts of an O-grid meet its hole.
        let mut ringed: BTreeSet<u32> = BTreeSet::new();
        for (f, tris) in self.face_triangles(None) {
            if mapped.contains(&f) || submapped.contains(&f) || self.hole_parts(f, &tris, cos_corner).is_none() {
                continue;
            }
            if self.ring_virtual(f, cos_corner)? {
                ringed.insert(f);
            }
        }
        if !submapped.is_empty() || !ringed.is_empty() {
            sided = self.four_sided(cos_corner, Some(&mapped));
        }
        let mut rects = self.rectilinear_faces(cos_corner, Some(&submapped), &mapped);
        let mut rings = self.ringed_faces(cos_corner, &ringed);
        let (dropped, targets) = self.assign_counts(&sided, &rects, &rings);
        sided.retain(|s| !dropped.contains(&s.face));
        rects.retain(|r| !dropped.contains(&r.face));
        rings.retain(|r| !dropped.contains(&r.face));
        // Split each run to its count: its longest edges first, as many as it lacks.
        for _ in 0..MAX_SUBPASSES {
            let mut wanted: BTreeSet<(u32, u32)> = BTreeSet::new();
            for (key, nodes) in self.runs_of(&self.grid_chains(&sided, &rects, &rings)) {
                let lack = targets.get(&key).map_or(0, |&t| t.saturating_sub(nodes.len().saturating_sub(1)));
                let mut edges: Vec<(f64, u32, u32)> =
                    nodes.windows(2).map(|w| (dist(self.pt(w[0]), self.pt(w[1])), w[0].min(w[1]), w[0].max(w[1]))).collect();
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
            rings = self.ringed_faces(cos_corner, &ringed);
            sided.retain(|s| !dropped.contains(&s.face));
            rects.retain(|r| !dropped.contains(&r.face));
            rings.retain(|r| !dropped.contains(&r.face));
        }
        rings.retain(|r| r.sides.iter().zip(&r.arcs).all(|(a, b)| a.len() == b.len()));
        sided.retain(Sided::balanced);
        // Every interval's segments of the same count.
        rects.retain(|r| {
            self.interval_groups(r).is_some_and(|groups| groups.iter().all(|g| g.iter().all(|seg| seg.len() == g.first().map_or(0, Vec::len))))
        });
        let chains = self.grid_chains(&sided, &rects, &rings);
        self.space_curves(&chains);
        Ok(Plans { sided, rects, rings })
    }

    /// Every chain the grids balance: the sides of the four-sided faces, the segments of the
    /// submapped ones and the sides and arcs of the O-grids.
    fn grid_chains(&self, sided: &[Sided], rects: &[Rectilinear], rings: &[Ringed]) -> Vec<Vec<u32>> {
        let mut chains: Vec<Vec<u32>> = sided.iter().flat_map(|s| s.sides.iter().cloned()).collect();
        chains.extend(rects.iter().filter_map(|r| self.segments(r)).flatten().map(|(_, _, seg)| seg));
        chains.extend(rings.iter().flat_map(|r| r.sides.iter().chain(&r.arcs).cloned()));
        chains
    }

    /// The runs of `chains`: the stretches of one curve between nodes held fixed (corners), by
    /// their ends and curve, each with its nodes. Splitting adds no corner, so a run keeps its
    /// key while it is split.
    fn runs_of(&self, chains: &[Vec<u32>]) -> BTreeMap<(u32, u32, u32), Vec<u32>> {
        let mut out = BTreeMap::new();
        for chain in chains {
            for (key, nodes) in self.chain_runs(chain) {
                out.entry(key).or_insert(nodes);
            }
        }
        out
    }

    /// The runs of `chain` in its order; a stretch on no known curve is left out.
    fn chain_runs(&self, chain: &[u32]) -> Vec<((u32, u32, u32), Vec<u32>)> {
        let mut out = Vec::new();
        let mut i = 0;
        while i + 1 < chain.len() {
            let c = self.edge_curve(chain[i], chain[i + 1]);
            let mut j = i + 1;
            while j + 1 < chain.len() && self.place_of(chain[j]) != Place::Corner && self.edge_curve(chain[j], chain[j + 1]) == c {
                j += 1;
            }
            let (a, b) = (chain[i], chain[j]);
            if let (Some(c), Some(run)) = (c, chain.get(i..=j)) {
                let nodes = if a <= b { run.to_vec() } else { run.iter().rev().copied().collect() };
                out.push(((a.min(b), a.max(b), c), nodes));
            }
            i = j;
        }
        out
    }

    /// Interval assignment on the grids' runs (Mitchell, *High fidelity interval assignment*,
    /// 6th IMR, 1997, increments only): each constraint (a four-sided face's opposite sides, a
    /// submapped face's segments across one interval, an O-grid's side and the arc facing it)
    /// raises its shorter chains' runs to the longest's count, one edge at a time to the run
    /// with the longest edges. A run beside a face meshed freely may rise only to the most edges
    /// its length field allows before the remesher would collapse them
    /// ([`super::COLLAPSE_BELOW`]), or its count as it is when that is more: the face whose
    /// constraint asks for more is not a grid, and the assignment starts over without it, so a
    /// fine count never runs on through grids into a coarse free mesh. A run between grids is
    /// not bounded: the grid on its other side takes the count. Returns the faces left out and
    /// each run's count.
    fn assign_counts(&self, sided: &[Sided], rects: &[Rectilinear], rings: &[Ringed]) -> (BTreeSet<u32>, BTreeMap<(u32, u32, u32), usize>) {
        // Each constraint: its face and the chains (as run keys) whose counts must be equal.
        let mut constraints: Vec<(u32, Vec<Vec<(u32, u32, u32)>>)> = Vec::new();
        let keys = |chain: &[u32]| self.chain_runs(chain).into_iter().map(|(k, _)| k).collect::<Vec<_>>();
        for s in sided {
            for k in 0..2 {
                constraints.push((s.face, vec![keys(s.sides[k].as_slice()), keys(s.sides[k + 2].as_slice())]));
            }
        }
        for r in rects {
            for g in self.interval_groups(r).into_iter().flatten() {
                constraints.push((r.face, g.iter().map(|seg| keys(seg.as_slice())).collect()));
            }
        }
        for r in rings {
            for (a, b) in r.sides.iter().zip(&r.arcs) {
                constraints.push((r.face, vec![keys(a.as_slice()), keys(b.as_slice())]));
            }
        }
        let runs = self.runs_of(&self.grid_chains(sided, rects, rings));
        // Per run: its length, its count, and its bound when a face beside it is meshed freely.
        let length = |nodes: &[u32]| nodes.windows(2).map(|w| dist(self.pt(w[0]), self.pt(w[1]))).sum::<f64>();
        let first: BTreeMap<(u32, u32, u32), usize> = runs.iter().map(|(k, n)| (*k, n.len().saturating_sub(1))).collect();
        let lengths: BTreeMap<(u32, u32, u32), f64> = runs.iter().map(|(k, n)| (*k, length(n))).collect();
        // A run of held edges keeps its count, whatever lies beside it.
        let held: BTreeSet<(u32, u32, u32)> =
            runs.iter().filter(|(_, n)| n.windows(2).any(|w| self.held.contains_key(&(w[0].min(w[1]), w[0].max(w[1]))))).map(|(k, _)| *k).collect();
        let most: BTreeMap<(u32, u32, u32), usize> = runs
            .iter()
            .map(|(k, n)| {
                let now = n.len().saturating_sub(1);
                (*k, if held.contains(k) { now } else { self.most_edges(n).max(now) })
            })
            .collect();
        let mut dropped: BTreeSet<u32> = BTreeSet::new();
        let mut count = first.clone();
        // Each start over leaves out one face or more.
        'start: for _ in 0..=constraints.len() {
            let grids: BTreeSet<u32> = constraints.iter().map(|c| c.0).filter(|f| !dropped.contains(f)).collect();
            let bounded =
                |k: &(u32, u32, u32)| held.contains(k) || self.curves.get(k.2 as usize).is_some_and(|c| c.faces.iter().any(|f| !grids.contains(f)));
            count = first.clone();
            for _ in 0..MAX_SUBPASSES {
                let mut changed = false;
                for (face, chains) in constraints.iter().filter(|c| !dropped.contains(&c.0)) {
                    let sum = |chain: &[(u32, u32, u32)], count: &BTreeMap<(u32, u32, u32), usize>| {
                        chain.iter().map(|k| count.get(k).copied().unwrap_or(0)).sum::<usize>()
                    };
                    let top = chains.iter().map(|c| sum(c, &count)).max().unwrap_or(0);
                    for chain in chains {
                        for _ in sum(chain, &count)..top {
                            // The run with the longest edges takes the next one.
                            let Some(k) = chain
                                .iter()
                                .max_by(|x, y| {
                                    let per = |k: &(u32, u32, u32)| {
                                        lengths.get(k).copied().unwrap_or(0.0) / count.get(k).copied().unwrap_or(1).max(1) as f64
                                    };
                                    per(x).total_cmp(&per(y)).then(y.cmp(x))
                                })
                                .copied()
                            else {
                                break;
                            };
                            let n = count.entry(k).or_insert(0);
                            *n += 1;
                            changed = true;
                            if bounded(&k) && *n > most.get(&k).copied().unwrap_or(0) {
                                dropped.insert(*face);
                                continue 'start;
                            }
                        }
                    }
                }
                if !changed {
                    break;
                }
            }
            break;
        }
        (dropped, count)
    }

    /// Face `f`'s outline (from its first corner) with its four corners' positions in it, its
    /// hole loop, the hole's centre and the face normal, when `f` is planar with an outline of
    /// four corners round one hole with none.
    fn hole_parts(&self, f: u32, tris: &[usize], cos_corner: f64) -> Option<(Vec<u32>, [usize; 4], Vec<u32>, P, P)> {
        if !matches!(self.target.analytic(f), Some(AnalyticSurface::Plane { .. })) {
            return None;
        }
        let loops = self.boundary_loops(tris)?;
        let [a, b] = loops.as_slice() else { return None };
        let (outer, hole) = match (self.round(f, a, cos_corner), self.round(f, b, cos_corner)) {
            (false, true) => (a, b),
            (true, false) => (b, a),
            _ => return None,
        };
        let turns: [usize; 4] = self.turning(outer, cos_corner).try_into().ok()?;
        let normal = tris.iter().filter_map(|&t| self.tris.get(t)).fold([0.0; 3], |s, t| add(s, self.tri_normal(t)));
        let ln = norm(normal);
        // The middle of the hole's box: a circle's centre whatever its polygon's nodes (their
        // mean leans to where they crowd).
        let (lo, hi) = hole.iter().map(|&v| self.pt(v)).fold(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]), |(lo, hi), p| {
            ([0, 1, 2].map(|k| lo[k].min(p[k])), [0, 1, 2].map(|k| hi[k].max(p[k])))
        });
        let centre = scale(add(lo, hi), 0.5);
        (ln > 0.0).then(|| (outer.clone(), turns, hole.clone(), centre, scale(normal, 1.0 / ln)))
    }

    /// Whether `cycle`, a boundary loop of face `f`, is a round hole: curves that meet smoothly
    /// (a circle split by the neighbouring faces' edges, such as its wall's quarters), its only
    /// corners nodes held on a closed curve (an O-grid's cuts) or where two of `f`'s curves meet
    /// turning by less than the corner angle (its cosine `cos_corner`), measured on the curves'
    /// own fine polylines. Other curves ending there (the seams between the wall's quarters) lie
    /// off `f`. The turn of its polygon at a node says nothing of that: a coarse circle turns by
    /// more than the corner angle at every node.
    fn round(&self, f: u32, cycle: &[u32], cos_corner: f64) -> bool {
        // From `v` towards the next point of curve `c` along it, from whichever end is at `v`.
        let leaving = |c: u32, v: P| -> Option<P> {
            let pts = &self.curves.get(c as usize)?.points;
            let (first, last) = (*pts.first()?, *pts.last()?);
            let next = if dist(first, v) <= dist(last, v) { *pts.get(1)? } else { *pts.get(pts.len().checked_sub(2)?)? };
            let d = sub(next, v);
            let l = norm(d);
            (l > 0.0).then(|| scale(d, 1.0 / l))
        };
        !cycle.is_empty()
            && cycle.iter().all(|&v| match self.place_of(v) {
                Place::Curve(_) => true,
                Place::Corner => match self
                    .corner_curves
                    .get(&v)
                    .into_iter()
                    .flatten()
                    .copied()
                    .filter(|&c| self.curves.get(c as usize).is_some_and(|k| k.faces.contains(&f)))
                    .collect::<Vec<_>>()
                    .as_slice()
                {
                    &[c] => self.curves.get(c as usize).is_some_and(|k| k.closed),
                    &[a, b] => {
                        let p = self.pt(v);
                        leaving(a, p).zip(leaving(b, p)).is_some_and(|(x, y)| dot(x, y) <= -cos_corner)
                    }
                    _ => false,
                },
                _ => false,
            })
    }

    /// Hold a node of face `f`'s hole on each cut from a corner of its outline to the hole's
    /// centre: the hole's node there, else its edge split there. A hole whose curves already
    /// meet at four points (its wall split on the frame's diagonals) has its cut ends: those.
    /// `false` where a cut meets no edge of the hole, a split would fold a triangle, or the hole
    /// meets its neighbours at other than none or four points.
    fn ring_virtual(&mut self, f: u32, cos_corner: f64) -> Result<bool> {
        let Some(tris) = self.face_triangles(Some(&BTreeSet::from([f]))).remove(&f) else { return Ok(false) };
        let Some((_, _, hole, _, _)) = self.hole_parts(f, &tris, cos_corner) else { return Ok(false) };
        match hole.iter().filter(|&&v| self.place_of(v) == Place::Corner).count() {
            0 => {}
            4 => return Ok(true),
            _ => return Ok(false),
        }
        for k in 0..4 {
            let Some(tris) = self.face_triangles(Some(&BTreeSet::from([f]))).remove(&f) else { return Ok(false) };
            let Some((outer, turns, hole, centre, n)) = self.hole_parts(f, &tris, cos_corner) else { return Ok(false) };
            let Some(c) = outer.get(turns[k]).map(|&v| self.pt(v)) else { return Ok(false) };
            // The hole's edge the cut crosses, in the face's plane.
            let e1 = sub(c, centre);
            let e2 = cross(n, e1);
            let flat = |p: P| (dot(sub(p, centre), e1), dot(sub(p, centre), e2));
            let mut hit: Option<(u32, u32, f64)> = None;
            for i in 0..hole.len() {
                let (Some(&a), Some(&b)) = (hole.get(i), hole.get((i + 1) % hole.len())) else { continue };
                let ((xa, ya), (xb, yb)) = (flat(self.pt(a)), flat(self.pt(b)));
                // The cut runs along +e1 from the centre: crossing where y changes sign at x > 0.
                if (ya > 0.0) != (yb > 0.0) {
                    let t = ya / (ya - yb);
                    if xa + t * (xb - xa) > 0.0 {
                        hit = Some((a, b, t));
                    }
                }
            }
            let Some((a, b, t)) = hit else { return Ok(false) };
            let (pa, pb) = (self.pt(a), self.pt(b));
            let p = add(pa, scale(sub(pb, pa), t));
            let near = LATTICE_MATCH * self.size;
            if dist(p, pa) <= near {
                self.hold(a);
            } else if dist(p, pb) <= near {
                self.hold(b);
            } else if self.split_at(a, b, p)?.is_none() {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The O-grid faces of `faces`: their outline sides and the hole arcs facing them.
    fn ringed_faces(&self, cos_corner: f64, faces: &BTreeSet<u32>) -> Vec<Ringed> {
        self.face_triangles(Some(faces)).into_iter().filter_map(|(f, tris)| self.ringed(f, &tris, cos_corner)).collect()
    }

    /// Face `f` as a [`Ringed`]: its hole holds one node on each corner's cut.
    fn ringed(&self, f: u32, tris: &[usize], cos_corner: f64) -> Option<Ringed> {
        let (outer, turns, hole, centre, _) = self.hole_parts(f, tris, cos_corner)?;
        let held: Vec<usize> = (0..hole.len()).filter(|&i| hole.get(i).is_some_and(|&v| self.place_of(v) == Place::Corner)).collect();
        if held.len() != 4 {
            return None;
        }
        // Each corner's held node: the one nearest its cut.
        let mut at = [0usize; 4];
        for k in 0..4 {
            let c = self.pt(*outer.get(turns[k])?);
            at[k] = *held.iter().min_by(|&&x, &&y| {
                let d = |i: usize| hole.get(i).map_or(f64::INFINITY, |&v| dist(self.pt(v), closest_on_segment(self.pt(v), c, centre)));
                d(x).total_cmp(&d(y)).then(x.cmp(&y))
            })?;
        }
        if at.iter().collect::<BTreeSet<_>>().len() != 4 {
            return None;
        }
        let chain = |cycle: &[u32], from: usize, to: usize| -> Vec<u32> {
            let n = cycle.len();
            (0..=(to + n - from) % n).filter_map(|j| cycle.get((from + j) % n).copied()).collect()
        };
        let sides = [0, 1, 2, 3].map(|k| chain(&outer, turns[k], turns[(k + 1) % 4]));
        let arcs = [0, 1, 2, 3].map(|k| chain(&hole, at[(k + 1) % 4], at[k]));
        // An arc holds no other cut's node.
        if arcs.iter().any(|a| a.iter().skip(1).take(a.len().saturating_sub(2)).any(|&v| self.place_of(v) == Place::Corner)) {
            return None;
        }
        Some(Ringed { face: f, sides, arcs })
    }

    /// The nodes a grid puts along `chain` on face `f`, with the curve of each element edge: the
    /// chain's nodes, and each edge's midpoint between them when the elements split
    /// ([`Work::halve`]).
    fn grid_chain(
        &mut self,
        chain: &[u32],
        f: u32,
        curve_of: &BTreeMap<(u32, u32), Option<u32>>,
        mids: &mut BTreeMap<(u32, u32), u32>,
    ) -> Result<(Vec<u32>, Vec<Option<u32>>)> {
        let (mut nodes, mut halves) = (Vec::new(), Vec::new());
        for w in chain.windows(2) {
            let (a, b) = (w[0], w[1]);
            let c = curve_of.get(&(a.min(b), a.max(b))).copied().flatten();
            if self.halve {
                let m = self.midpoint(a, b, f, curve_of, mids)?;
                nodes.extend([a, m]);
                halves.extend([c, c]);
            } else {
                nodes.push(a);
                halves.push(c);
            }
        }
        if let Some(&last) = chain.last() {
            nodes.push(last);
        }
        Ok((nodes, halves))
    }

    /// Element edges per remesh edge: two where every element is split.
    pub(super) fn per_edge(&self) -> usize {
        if self.halve { 2 } else { 1 }
    }

    /// The O-grid of `r`: four transfinite blocks on its sides, its hole's arcs and the cuts
    /// between, on the side nodes and their midpoints (made in `mids`, as the split makes them),
    /// or `None` when a corner of it would not turn left about the face normal.
    pub(super) fn ring_grid(
        &mut self,
        r: &Ringed,
        curve_of: &BTreeMap<(u32, u32), Option<u32>>,
        mids: &mut BTreeMap<(u32, u32), u32>,
    ) -> Result<Option<Grid>> {
        let f = r.face;
        let mut finals: Vec<(Vec<u32>, Vec<Option<u32>>)> = Vec::with_capacity(8);
        for chain in r.sides.iter().chain(&r.arcs) {
            finals.push(self.grid_chain(chain, f, curve_of, mids)?);
        }
        let (sides, arcs) = finals.split_at(4);
        if sides.iter().zip(arcs).any(|(s, a)| s.0.len() != a.0.len() || s.0.len() < 2) {
            return Ok(None);
        }
        // The cuts: corner k (side k's start) to the held node at arc k's end, all with one count.
        let corner = |k: usize| sides.get(k).and_then(|s| s.0.first().copied());
        let held = |k: usize| arcs.get(k).and_then(|a| a.0.last().copied());
        let mut ends = Vec::with_capacity(4);
        for k in 0..4 {
            let (Some(c), Some(h)) = (corner(k), held(k)) else { return Ok(None) };
            ends.push((c, h));
        }
        let mean = ends.iter().map(|&(c, h)| dist(self.pt(c), self.pt(h))).sum::<f64>() / 4.0;
        // The remesh runs at twice the elements' size.
        let count = ((self.per_edge() as f64 * mean / self.size).round() as usize).max(1);
        // Cut positions; their inner nodes made once the grid is known to be valid.
        let cut_pos: Vec<Vec<P>> = ends
            .iter()
            .map(|&(c, h)| (0..=count).map(|j| add(self.pt(c), scale(sub(self.pt(h), self.pt(c)), j as f64 / count as f64))).collect())
            .collect();
        // Each block: bottom side k, right cut k + 1, top arc k reversed, left cut k.
        let mut blocks: Vec<(Vec<P>, usize)> = Vec::with_capacity(4);
        for k in 0..4 {
            let (Some(side), Some(arc), Some(left), Some(right)) = (sides.get(k), arcs.get(k), cut_pos.get(k), cut_pos.get((k + 1) % 4)) else {
                return Ok(None);
            };
            let bottom: Vec<P> = side.0.iter().map(|&v| self.pt(v)).collect();
            let top: Vec<P> = arc.0.iter().rev().map(|&v| self.pt(v)).collect();
            let grid = transfinite_grid(&bottom, right, &top, left)?;
            let nu = bottom.len() - 1;
            let mut pos = grid;
            for j in 1..count {
                for i in 1..nu {
                    if let Some(p) = pos.get_mut(j * (nu + 1) + i) {
                        *p = self.on_geometry(Place::Face(f), *p);
                    }
                }
            }
            for j in 0..count {
                for i in 0..nu {
                    let c =
                        [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)].map(|(a, b)| pos.get(b * (nu + 1) + a).copied().unwrap_or([f64::NAN; 3]));
                    for q in 0..4 {
                        let Some(n) = self.face_normal_at(f, c[q]) else { return Ok(None) };
                        if corner_turn_sign(c[(q + 3) % 4], c[q], c[(q + 1) % 4], n)? != Sign::Positive {
                            return Ok(None);
                        }
                    }
                }
            }
            blocks.push((pos, nu));
        }
        // The cuts' inner nodes, shared by the blocks on either side.
        let mut cuts: Vec<Vec<u32>> = Vec::with_capacity(4);
        for (k, &(c, h)) in ends.iter().enumerate() {
            let mut ids = vec![c];
            for j in 1..count {
                let v = index(self.points.len())?;
                self.points.push(cut_pos.get(k).and_then(|p| p.get(j)).copied().unwrap_or([f64::NAN; 3]));
                self.place.push(Place::Face(f));
                ids.push(v);
            }
            ids.push(h);
            cuts.push(ids);
        }
        let mut out = Grid::new();
        for (k, (pos, nu)) in blocks.into_iter().enumerate() {
            let (Some(side), Some(arc), Some(left), Some(right)) = (sides.get(k), arcs.get(k), cuts.get(k), cuts.get((k + 1) % 4)) else {
                return Ok(None);
            };
            let top: Vec<u32> = arc.0.iter().rev().copied().collect();
            let top_halves: Vec<Option<u32>> = arc.1.iter().rev().copied().collect();
            let mut ids = Vec::with_capacity(pos.len());
            for j in 0..=count {
                for i in 0..=nu {
                    let id = match (i, j) {
                        (_, 0) => side.0.get(i).copied(),
                        (_, _) if j == count => top.get(i).copied(),
                        (0, _) => left.get(j).copied(),
                        (_, _) if i == nu => right.get(j).copied(),
                        _ => None,
                    };
                    ids.push(match id {
                        Some(v) => v,
                        None => {
                            let v = index(self.points.len())?;
                            self.points.push(pos.get(j * (nu + 1) + i).copied().unwrap_or([f64::NAN; 3]));
                            self.place.push(Place::Face(f));
                            v
                        }
                    });
                }
            }
            for j in 0..count {
                for i in 0..nu {
                    let q = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)].map(|(a, b)| ids.get(b * (nu + 1) + a).copied().unwrap_or(0));
                    let bottom = if j == 0 { side.1.get(i).copied().flatten() } else { None };
                    let upper = if j + 1 == count { top_halves.get(i).copied().flatten() } else { None };
                    out.push((q, [bottom, None, upper, None]));
                }
            }
        }
        Ok(Some(out))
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
        if curve.points.len() < 2 {
            return;
        }
        let closed = curve.closed;
        let mut poly = curve.points.clone();
        if closed && let Some(&p0) = poly.first() {
            poly.push(p0);
        }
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
        let (s0, mut s1) = (arc(self.pt(first)), arc(self.pt(last)));
        let m = run.len().saturating_sub(1);
        let total = along.last().copied().unwrap_or(0.0);
        if closed {
            // Round a closed curve the way the run goes: past its second node.
            let next = run.get(1).map_or(s0, |&v| arc(self.pt(v)));
            let ahead = (next - s0).rem_euclid(total) < 0.5 * total;
            let span = if ahead { (s1 - s0).rem_euclid(total) } else { -(s0 - s1).rem_euclid(total) };
            s1 = s0 + span;
        }
        if m < 2 || s0 == s1 || !(total > 0.0) {
            return;
        }
        for (i, &v) in run.iter().enumerate().take(m).skip(1) {
            if self.place_of(v) != Place::Curve(c) {
                continue;
            }
            let mut s = s0 + (s1 - s0) * i as f64 / m as f64;
            if closed {
                s = s.rem_euclid(total);
            }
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
    /// when the boundary's counts are not the lattice's or a corner would not turn left.
    ///
    /// The lattice is one of indices (Whiteley et al. 1996): each interval between two of `r`'s
    /// lines takes the count of the boundary segments across it, and each boundary node its
    /// place in its segment. A point inside takes each coordinate from its own family of lattice
    /// lines, blended by index between the boundary nodes the line ends on (transfinite
    /// interpolation along it, Gordon and Hall 1973), so nodes facing each other across the face
    /// need not lie level: a line between them leans.
    pub(super) fn submapped_grid(
        &mut self,
        r: &Rectilinear,
        curve_of: &BTreeMap<(u32, u32), Option<u32>>,
        mids: &mut BTreeMap<(u32, u32), u32>,
    ) -> Result<Option<Grid>> {
        let f = r.face;
        // Each loop's nodes with the midpoints, and the curve of each boundary half edge.
        let mut loops: Vec<Vec<u32>> = Vec::with_capacity(r.cycles.len());
        let mut halves: BTreeMap<(u32, u32), Option<u32>> = BTreeMap::new();
        for cycle in &r.cycles {
            let n = cycle.len();
            let mut nodes = Vec::with_capacity(2 * n);
            for i in 0..n {
                let (Some(&a), Some(&b)) = (cycle.get(i), cycle.get((i + 1) % n)) else { return Ok(None) };
                let c = curve_of.get(&(a.min(b), a.max(b))).copied().flatten();
                if self.halve {
                    let m = self.midpoint(a, b, f, curve_of, mids)?;
                    nodes.extend([a, m]);
                    halves.insert((a.min(m), a.max(m)), c);
                    halves.insert((m.min(b), m.max(b)), c);
                } else {
                    nodes.push(a);
                    halves.insert((a.min(b), a.max(b)), c);
                }
            }
            loops.push(nodes);
        }
        let (us, vs) = (&r.us, &r.vs);
        // Per interval between two lines, the edges of the boundary segments across it.
        let mut counts: [Vec<Option<usize>>; 2] = [vec![None; us.len().saturating_sub(1)], vec![None; vs.len().saturating_sub(1)]];
        // Each loop as runs: (along u, the line it lies on, the lines at its ends, its nodes).
        let mut runs: Vec<(bool, usize, usize, usize, Vec<u32>)> = Vec::new();
        for nodes in &loops {
            let n = nodes.len();
            // Start at a node on a line of each family (a corner).
            let Some(start) = (0..n).find(|&i| {
                nodes.get(i).is_some_and(|&v| {
                    let (u, w) = r.uv(self.pt(v));
                    line_of(us, u, r.tol).is_some() && line_of(vs, w, r.tol).is_some()
                })
            }) else {
                return Ok(None);
            };
            let mut run: Vec<u32> = Vec::new();
            for k in 0..=n {
                let Some(&v) = nodes.get((start + k) % n) else { return Ok(None) };
                run.push(v);
                if run.len() < 2 {
                    continue;
                }
                let (Some(&a), Some(&b)) = (run.first(), run.get(1)) else { return Ok(None) };
                let ((ua, va), (_, vb)) = (r.uv(self.pt(a)), r.uv(self.pt(b)));
                let along_u = (vb - va).abs() <= r.tol;
                let (ls, across) = if along_u { (us, vs) } else { (vs, us) };
                let (u, w) = r.uv(self.pt(v));
                let x = if along_u { u } else { w };
                let Some(at) = line_of(ls, x, r.tol) else { continue };
                // A break: the run ends on a line of its own family.
                let (x0, y0) = if along_u { (ua, va) } else { (va, ua) };
                let (Some(from), Some(on)) = (line_of(ls, x0, r.tol), line_of(across, y0, r.tol)) else { return Ok(None) };
                if from.abs_diff(at) != 1 {
                    return Ok(None);
                }
                let edges = run.len() - 1;
                let slot = counts[usize::from(!along_u)].get_mut(from.min(at));
                match slot {
                    Some(Some(c)) if *c != edges => return Ok(None),
                    Some(c) => *c = Some(edges),
                    None => return Ok(None),
                }
                runs.push((along_u, on, from, at, std::mem::take(&mut run)));
                run.push(v);
            }
        }
        // Each line's index in the lattice of the face.
        let offsets = |c: &[Option<usize>]| -> Option<Vec<usize>> {
            let mut at = vec![0usize];
            for x in c {
                at.push(at.last().copied().unwrap_or(0) + (*x)?);
            }
            Some(at)
        };
        let (Some(iu), Some(iv)) = (offsets(&counts[0]), offsets(&counts[1])) else { return Ok(None) };
        let (nu, nv) = (iu.last().copied().unwrap_or(0), iv.last().copied().unwrap_or(0));
        if nu == 0 || nv == 0 || (nu + 1).saturating_mul(nv + 1) > crate::quad::MAX_GRID_NODES {
            return Ok(None);
        }
        let mut on_boundary: BTreeMap<(usize, usize), u32> = BTreeMap::new();
        for (along_u, on, from, at, nodes) in &runs {
            let (Some(&k0), Some(&k1)) = (if *along_u { (iu.get(*from), iu.get(*at)) } else { (iv.get(*from), iv.get(*at)) }) else {
                return Ok(None);
            };
            let Some(&fixed) = (if *along_u { iv.get(*on) } else { iu.get(*on) }) else { return Ok(None) };
            for (k, &v) in nodes.iter().enumerate() {
                let moving = if k1 >= k0 { k0 + k } else { k0 - k };
                let key = if *along_u { (moving, fixed) } else { (fixed, moving) };
                if on_boundary.insert(key, v).is_some_and(|w| w != v) {
                    return Ok(None);
                }
            }
        }
        // Each coarse cell (between two lines each way) inside the face or not.
        let interval = |ix: &[usize], i: usize| ix.partition_point(|&x| x <= i).saturating_sub(1);
        let cell_inside = |i: usize, j: usize| -> bool {
            let (a, b) = (interval(&iu, i), interval(&iv, j));
            match (us.get(a), us.get(a + 1), vs.get(b), vs.get(b + 1)) {
                (Some(&u0), Some(&u1), Some(&v0), Some(&v1)) => r.inside(0.5 * (u0 + u1), 0.5 * (v0 + v1)),
                _ => false,
            }
        };
        let inside =
            |i: isize, j: isize| -> bool { i >= 0 && j >= 0 && (i as usize) < nu && (j as usize) < nv && cell_inside(i as usize, j as usize) };
        // The boundary nodes on each column and each row, by index along it.
        let mut columns: BTreeMap<usize, Vec<(usize, f64)>> = BTreeMap::new();
        let mut rows: BTreeMap<usize, Vec<(usize, f64)>> = BTreeMap::new();
        for (&(i, j), &v) in &on_boundary {
            let (u, w) = r.uv(self.pt(v));
            columns.entry(i).or_default().push((j, u));
            rows.entry(j).or_default().push((i, w));
        }
        // A coordinate along a line at index `k`, blended between the boundary nodes on either
        // side of it.
        let blend = |hits: Option<&Vec<(usize, f64)>>, k: usize| -> Option<f64> {
            let hits = hits?;
            let lo = hits.iter().filter(|h| h.0 < k).max_by_key(|h| h.0)?;
            let hi = hits.iter().filter(|h| h.0 > k).min_by_key(|h| h.0)?;
            let t = (k - lo.0) as f64 / (hi.0 - lo.0) as f64;
            Some(lo.1 + t * (hi.1 - lo.1))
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
                        let (Some(u), Some(w)) = (blend(columns.get(&i), j), blend(rows.get(&j), i)) else { return Ok(None) };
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
            (nodes[k], halves[k]) = self.grid_chain(&s.sides[k], f, curve_of, mids)?;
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
