//! All-quadrilateral shell meshes (#1267): the triangle mesh remeshed at twice the size, its
//! triangles recombined into quadrilaterals and every element split once, as the planar free
//! mesher does ([`crate::quad`]): greedy recombination of adjacent triangles of one face, best
//! first by the smaller corner scaled Jacobian about the face normal (Lee and Lo, *A new scheme
//! for the generation of a graded quadrilateral mesh*, Computers & Structures 52(5):847–857,
//! 1994), then every quadrilateral split into four and every leftover triangle into three through
//! its edge midpoints and centre (the Catmull–Clark topology, Catmull and Clark, CAD 10(6),
//! 1978). The split makes the mesh all-quad whatever the recombination found, and halves the
//! edges back to the size.
//!
//! Conformity is that of the triangle mesh: a midpoint belongs to its edge, so the faces and
//! bodies on both sides of an edge (or the three or more at a junction) share it; a midpoint of a
//! curve edge goes onto the curve, any other onto its face, and a centre, where the element's
//! quadratic map through its corners and placed midpoints takes its parent's centre, onto its
//! face. Smoothing
//! moves a face node to the mean of its neighbours and a curve node to the mean of its neighbours
//! along the curve, back on the geometry, and keeps a move only when no corner around the node
//! turns over and the smallest scaled Jacobian around it does not drop (Freitag, *On combining
//! Laplacian and optimization-based mesh smoothing techniques*, AMD 220, ASME 1997). The mean of
//! the neighbours does not aim at the worst corner, so every node still next to a corner outside
//! 30°–150° is then moved, on its face or along its curve, to where the smallest corner scaled
//! Jacobian around it is largest (the max–min objective of Freitag 1997; a patch with a corner
//! turned over is untangled first by its smallest corner area, Freitag and Plassmann, *Local
//! optimization-based simplicial mesh untangling and improvement*, IJNME 49:109–125, 2000). Every
//! corner of the result is checked to turn left about its face's normal, exactly.

use std::collections::{BTreeMap, BTreeSet};

use super::{Place, Rows, ShellMesh, Work, edge_groups, edge_list, index};
use crate::predicates::{Sign, corner_turn_sign};
use crate::vec3::{add, cross, dot, norm, scale, sub, unit};
use crate::{Error, Result};

type P = [f64; 3];

/// A quadrilateral whose smallest corner scaled Jacobian is below this is poor, and the nodes
/// around it are optimized: `sin 30° = 1/2`, on a flat quadrilateral a corner outside 30°–150° (one
/// tilted against its face's normal scores a little lower), the floor proposed on
/// #1353 (question 2) for a quadrilateral worth keeping.
const POOR_QUAD: f64 = 0.5;
/// Compass-search steps per node (the planar mesher's).
const SEARCH_STEPS: usize = 48;

/// The state of the quadrilaterals around a node ([`Work::patch`]): whether they are all valid,
/// and their worst score (a scaled Jacobian when they are, a corner area when not).
type Patch = (bool, f64);

/// Whether patch `a` is better than `b`: valid beats invalid, then the higher worst score.
fn better(a: Patch, b: Patch) -> bool {
    (a.0 && !b.0) || (a.0 == b.0 && a.1 > b.1)
}
/// The weights of the corners' and the edge midpoints' sums at an element's centre under its
/// quadratic map: the six-node triangle's shape functions at (1/3, 1/3) give −1/9 and 4/9, the
/// eight-node serendipity quadrilateral's at (0, 0) −1/4 and 1/2 (Zienkiewicz, Taylor and Zhu,
/// *The Finite Element Method: Its Basis and Fundamentals*, 7th ed., 2013, §6.4–6.5). With the
/// midpoints on the chords both give the corners' mean.
pub(super) fn centre_weights(n: usize) -> Option<(f64, f64)> {
    match n {
        3 => Some((-1.0 / 9.0, 4.0 / 9.0)),
        4 => Some((-0.25, 0.5)),
        _ => None,
    }
}

/// One element before the split: its corners (counterclockwise seen from its face's side) and
/// its face.
struct Element {
    corners: Vec<u32>,
    face: u32,
}

impl Work<'_> {
    /// The face normal at `p` on face `f`, from the input tessellation or the exact surface.
    pub(super) fn face_normal_at(&self, f: u32, p: P) -> Option<P> {
        self.target.face_normal(f, p)
    }

    /// The smallest corner scaled Jacobian of a quadrilateral, each corner about the face
    /// normal there, `n[i]` (negative when a corner turns over).
    fn quad_quality(&self, q: [u32; 4], n: [P; 4]) -> f64 {
        let c = q.map(|v| self.pt(v));
        (0..4)
            .map(|i| {
                let (a, b) = (sub(c[(i + 1) % 4], c[i]), sub(c[(i + 3) % 4], c[i]));
                dot(cross(a, b), n[i]) / (norm(a) * norm(b)).max(f64::MIN_POSITIVE)
            })
            .fold(f64::INFINITY, f64::min)
    }

    /// Whether every corner of `q` turns left about the face normal there, `n[i]`, decided
    /// exactly.
    fn quad_valid(&self, q: [u32; 4], n: [P; 4]) -> Result<bool> {
        let c = q.map(|v| self.pt(v));
        for i in 0..4 {
            let (prev, cur, next) = (c[(i + 3) % 4], c[i], c[(i + 1) % 4]);
            if corner_turn_sign(prev, cur, next, n[i])? != Sign::Positive {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The normal of face `f` at each corner of `q` (on a curved face the normal turns across
    /// the element, so each corner is checked against its own).
    fn quad_normal(&self, q: [u32; 4], f: u32) -> Option<[P; 4]> {
        let [a, b, c, d] = q.map(|v| self.face_normal_at(f, self.pt(v)));
        Some([a?, b?, c?, d?])
    }

    /// The midpoint node of edge `a`–`b` of an element on face `face`, made once per edge (in
    /// `mids`): a curve edge's goes onto its curve; a curve edge whose curve is not known (a
    /// crease between corners no one curve joins) keeps its midpoint on the chord, fixed like a
    /// corner, so smoothing cannot pull it off the crease onto one face; any other onto the face.
    pub(super) fn midpoint(
        &mut self,
        a: u32,
        b: u32,
        face: u32,
        curve_of: &BTreeMap<(u32, u32), Option<u32>>,
        mids: &mut BTreeMap<(u32, u32), u32>,
    ) -> Result<u32> {
        let key = (a.min(b), a.max(b));
        if let Some(&id) = mids.get(&key) {
            return Ok(id);
        }
        // A held edge's given midpoint, fixed like its ends.
        if let Some(Some(m)) = self.held.get(&key) {
            let id = index(self.points.len())?;
            self.points.push(*m);
            self.place.push(Place::Corner);
            mids.insert(key, id);
            return Ok(id);
        }
        let place = match curve_of.get(&key) {
            Some(Some(c)) => Place::Curve(*c),
            Some(None) => Place::Corner,
            None => Place::Face(face),
        };
        let p = self.on_geometry(place, scale(add(self.pt(a), self.pt(b)), 0.5));
        let id = index(self.points.len())?;
        self.points.push(p);
        self.place.push(place);
        mids.insert(key, id);
        Ok(id)
    }

    /// Map the four-sided faces, recombine and split the rest, smooth and check: the all-quad
    /// shell mesh.
    pub(super) fn quadrangulate(mut self, sweeps: usize, corner_angle: f64) -> Result<ShellMesh> {
        fieldcraft_model::progress::stage("shell: quadrilaterals", None, "");
        fieldcraft_model::progress::check()?;
        self.compact()?;
        let plans = self.plan_faces(corner_angle)?;
        let edges = edge_list(&self.tris);
        let groups = edge_groups(&edges);

        // Which triangle edges are curve edges, and on which curve.
        let mut curve_of: BTreeMap<(u32, u32), Option<u32>> = BTreeMap::new();
        for (a, b, r) in &groups {
            let Some(group) = edges.get(r.clone()) else { continue };
            if self.is_curve_edge(group) {
                curve_of.insert((*a, *b), self.edge_curve(*a, *b));
            }
        }

        // The mapped grids first: a face whose grid would turn a corner over keeps the
        // triangles' method.
        let mut mids: BTreeMap<(u32, u32), u32> = BTreeMap::new();
        let mut grids: Vec<(u32, super::mapped::Grid)> = Vec::new();
        for s in &plans.sided {
            if let Some(g) = self.mapped_grid(s, &curve_of, &mut mids)? {
                grids.push((s.face, g));
            }
        }
        let four_sided = grids.len();
        for r in &plans.rects {
            if let Some(g) = self.submapped_grid(r, &curve_of, &mut mids)? {
                grids.push((r.face, g));
            }
        }
        let submapped = grids.len() - four_sided;
        for r in &plans.rings {
            if let Some(g) = self.ring_grid(r, &curve_of, &mut mids)? {
                grids.push((r.face, g));
            }
        }
        let o_grids = grids.len() - four_sided - submapped;
        let mapped: BTreeSet<u32> = grids.iter().map(|g| g.0).collect();

        // Recombination candidates: an edge inside a face with its two triangles.
        let mut candidates: Vec<(f64, u32, u32, u32, u32, [u32; 4])> = Vec::new();
        for (a, b, r) in &groups {
            let Some(group) = edges.get(r.clone()) else { continue };
            if self.is_curve_edge(group) {
                continue;
            }
            let (Some(&(_, _, t1)), Some(&(_, _, t2))) = (group.first(), group.get(1)) else { continue };
            if self.face.get(t1 as usize).is_some_and(|f| mapped.contains(f)) {
                continue;
            }
            let (Some(x), Some(y)) = (self.tris.get(t1 as usize), self.tris.get(t2 as usize)) else { continue };
            // Turn the first triangle to run u → v → c1 along the shared edge; the second runs
            // v → u → c2, and the quadrilateral u, c2, v, c1 keeps both orientations.
            let Some(k) = (0..3).find(|&k| (x[k] == *a && x[(k + 1) % 3] == *b) || (x[k] == *b && x[(k + 1) % 3] == *a)) else { continue };
            let (u, v, c1) = (x[k], x[(k + 1) % 3], x[(k + 2) % 3]);
            let Some(c2) = y.iter().copied().find(|&w| w != u && w != v) else { continue };
            let quad = [u, c2, v, c1];
            let f = self.face.get(t1 as usize).copied().unwrap_or(0);
            let Some(n) = self.quad_normal(quad, f) else { continue };
            let q = self.quad_quality(quad, n);
            // Kept as two triangles where they shape better: a quadrilateral with a poor corner.
            let good = self.halve || q >= super::POOR_ANGLE.to_radians().sin();
            if q > 0.0 && good && self.quad_valid(quad, n)? {
                candidates.push((q, *a, *b, t1, t2, quad));
            }
        }
        candidates.sort_by(|x, y| y.0.total_cmp(&x.0).then((x.1, x.2).cmp(&(y.1, y.2))));
        let mut used = vec![false; self.tris.len()];
        let mut elements: Vec<Element> = Vec::with_capacity(self.tris.len());
        let mut recombined = 0usize;
        for &(_, _, _, t1, t2, quad) in &candidates {
            let (i, j) = (t1 as usize, t2 as usize);
            if used.get(i).copied().unwrap_or(true) || used.get(j).copied().unwrap_or(true) {
                continue;
            }
            used[i] = true;
            used[j] = true;
            elements.push(Element { corners: quad.to_vec(), face: self.face.get(i).copied().unwrap_or(0) });
            recombined += 1;
        }
        for (t, tri) in self.tris.iter().enumerate() {
            if !used[t] && !self.face.get(t).is_some_and(|f| mapped.contains(f)) {
                elements.push(Element { corners: tri.to_vec(), face: self.face.get(t).copied().unwrap_or(0) });
            }
        }
        let count = elements.iter().map(|e| e.corners.len()).sum::<usize>() + grids.iter().map(|g| g.1.len()).sum::<usize>();
        if count > self.max_elements {
            return Err(Error::Limit(format!(
                "the split would make {count} quadrilaterals, more than the {} elements allowed: mesh coarser or allow more",
                self.max_elements
            )));
        }

        fieldcraft_model::progress::check()?;
        // The split: one midpoint per edge, one centre per element.
        let mut quads: Vec<[u32; 4]> = Vec::with_capacity(count);
        let mut quad_face: Vec<u32> = Vec::with_capacity(count);
        let mut curve_edges: Vec<(u32, u8, u32)> = Vec::new();
        let (mut triangles, mut tri_face): (Vec<[u32; 3]>, Vec<u32>) = (Vec::new(), Vec::new());
        for e in &elements {
            let n = e.corners.len();
            // Not split: the recombined quadrilaterals and the triangles left as they are.
            if !self.halve {
                let edge_curve = |i: usize| {
                    let (a, b) = (e.corners.get(i).copied().unwrap_or(0), e.corners.get((i + 1) % n).copied().unwrap_or(0));
                    curve_of.get(&(a.min(b), a.max(b))).copied().flatten()
                };
                match *e.corners.as_slice() {
                    [a, b, c, d] => {
                        let q = index(quads.len())?;
                        quads.push([a, b, c, d]);
                        quad_face.push(e.face);
                        for k in 0..4 {
                            if let Some(c) = edge_curve(k) {
                                curve_edges.push((q, k as u8 + 1, c));
                            }
                        }
                    }
                    [a, b, c] => {
                        triangles.push([a, b, c]);
                        tri_face.push(e.face);
                    }
                    _ => {}
                }
                continue;
            }
            let mut m = Vec::with_capacity(n);
            for k in 0..n {
                m.push(self.midpoint(e.corners[k], e.corners[(k + 1) % n], e.face, &curve_of, &mut mids)?);
            }
            // The image of the parent element's centre under its quadratic map through the
            // corners and the placed midpoints: a midpoint pushed onto a curved edge carries the
            // centre with it (4/9 of its offset in a triangle, 1/2 in a quadrilateral), so the
            // inner quadrilaterals keep their order across the bulge.
            let corners = e.corners.iter().fold([0.0; 3], |s, &v| add(s, self.pt(v)));
            let middles = m.iter().fold([0.0; 3], |s, &v| add(s, self.pt(v)));
            let Some((wc, wm)) = centre_weights(n) else {
                return Err(Error::Invalid(format!("an element of {n} corners to split")));
            };
            let centre = add(scale(corners, wc), scale(middles, wm));
            let z = index(self.points.len())?;
            self.points.push(self.on_geometry(Place::Face(e.face), centre));
            self.place.push(Place::Face(e.face));
            for k in 0..n {
                let q = index(quads.len())?;
                quads.push([e.corners[k], m[k], z, m[(k + n - 1) % n]]);
                quad_face.push(e.face);
                // Edge 1 (corner to the next midpoint) and edge 4 (the previous midpoint back to
                // the corner) halve the element's edges k and k − 1.
                let edge_curve = |i: usize| {
                    let (a, b) = (e.corners[i], e.corners[(i + 1) % n]);
                    curve_of.get(&(a.min(b), a.max(b))).copied().flatten()
                };
                if let Some(c) = edge_curve(k) {
                    curve_edges.push((q, 1, c));
                }
                if let Some(c) = edge_curve((k + n - 1) % n) {
                    curve_edges.push((q, 4, c));
                }
            }
        }
        for (face, grid) in grids {
            for (q, on) in grid {
                let id = index(quads.len())?;
                quads.push(q);
                quad_face.push(face);
                for (k, c) in on.into_iter().enumerate() {
                    if let Some(c) = c {
                        curve_edges.push((id, k as u8 + 1, c));
                    }
                }
            }
        }
        curve_edges.sort_unstable();
        // The triangles' nodes stay where the remesh put them, so no triangle turns over.
        let mut still = vec![false; self.points.len()];
        for v in triangles.iter().flatten() {
            if let Some(x) = still.get_mut(*v as usize) {
                *x = true;
            }
        }
        self.smooth_quads(&quads, &quad_face, &still, sweeps)?;

        // Every corner turns left about its face's normal, or the mesh is refused.
        for (q, &f) in quads.iter().zip(&quad_face) {
            let ok = match self.quad_normal(*q, f) {
                Some(n) => self.quad_valid(*q, n)?,
                None => false,
            };
            if !ok {
                let at = self.pt(q[0]);
                return Err(Error::failed(crate::message![
                    "a quadrilateral shell element turned over against its face at ",
                    crate::message::point(at),
                    "; mesh with another size or tolerance"
                ]));
            }
        }

        for (t, &f) in triangles.iter().zip(&tri_face) {
            let c = t.map(|v| self.pt(v));
            for k in 0..3 {
                let n = self.face_normal_at(f, c[k]).unwrap_or([0.0; 3]);
                if corner_turn_sign(c[(k + 2) % 3], c[k], c[(k + 1) % 3], n)? != Sign::Positive {
                    return Err(Error::failed(crate::message![
                        "a triangular shell element turned over against its face at ",
                        crate::message::point(c[0]),
                        "; mesh with another size or tolerance"
                    ]));
                }
            }
        }

        // Quality and edge counts on the final mesh. Corner angles are quality's (a reflex corner
        // reads over 180°), so the report agrees with the reply's spread and with mesh.quality.
        let (mut lo, mut hi, mut poor) = (360.0f64, 0.0f64, 0usize);
        for q in &quads {
            let mut least = 360.0f64;
            for a in crate::quality::shape::quad_corner_angles(q.map(|v| self.pt(v))) {
                least = least.min(a);
                lo = lo.min(a);
                hi = hi.max(a);
            }
            if least < super::POOR_ANGLE {
                poor += 1;
            }
        }
        let mut uses: std::collections::BTreeMap<(u32, u32), usize> = std::collections::BTreeMap::new();
        for q in &quads {
            for k in 0..4 {
                let (a, b) = (q[k], q[(k + 1) % 4]);
                *uses.entry((a.min(b), a.max(b))).or_default() += 1;
            }
        }
        for t in &triangles {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                *uses.entry((a.min(b), a.max(b))).or_default() += 1;
            }
        }
        self.report.free_edges = uses.values().filter(|&&n| n == 1).count();
        self.report.junction_edges = uses.values().filter(|&&n| n > 2).count();
        self.report.min_angle = lo;
        self.report.max_angle = hi;
        self.report.poor = poor;
        self.report.recombined = recombined;
        self.report.mapped = four_sided;
        self.report.submapped = submapped;
        self.report.o_grids = o_grids;
        // The triangles' vertices inside mapped faces are no element's.
        let points = used_points(self.points, &mut quads, &mut triangles)?;
        Ok(ShellMesh { points, triangles, tri_face, quads, quad_face, curves: self.curves, curve_edges, report: self.report })
    }

    /// Constrained Laplacian smoothing of the split mesh, `sweeps` times, in node order.
    /// Nodes marked `still` stay.
    fn smooth_quads(&mut self, quads: &[[u32; 4]], quad_face: &[u32], still: &[bool], sweeps: usize) -> Result<()> {
        let n = self.points.len();
        let mut pairs: Vec<(u32, u32, bool)> = Vec::with_capacity(4 * quads.len());
        for q in quads {
            for k in 0..4 {
                let (a, b) = (q[k], q[(k + 1) % 4]);
                pairs.push((a.min(b), a.max(b), false));
            }
        }
        pairs.sort_unstable();
        pairs.dedup();
        // An edge is along a curve when both its ends are on that curve or one is a corner.
        let on_curve = |a: u32, b: u32| match (self.place_of(a), self.place_of(b)) {
            (Place::Curve(x), Place::Curve(y)) => x == y,
            (Place::Curve(_), Place::Corner) | (Place::Corner, Place::Curve(_)) => true,
            _ => false,
        };
        for p in pairs.iter_mut() {
            p.2 = on_curve(p.0, p.1);
        }
        let nbr = Rows::build(n, || pairs.iter().flat_map(|&(a, b, _)| [(a, b), (b, a)]));
        let along = Rows::build(n, || pairs.iter().filter(|p| p.2).flat_map(|&(a, b, _)| [(a, b), (b, a)]));
        let around = Rows::build(n, || quads.iter().enumerate().flat_map(|(e, q)| q.map(|v| (v, e as u32))));
        for _ in 0..sweeps {
            for v in 0..n as u32 {
                if (v as usize).is_multiple_of(super::GRAIN) {
                    fieldcraft_model::progress::check()?;
                }
                if still.get(v as usize) == Some(&true) {
                    continue;
                }
                let place = self.place_of(v);
                let list = match place {
                    Place::Corner => continue,
                    Place::Face(_) => nbr.of(v),
                    Place::Curve(_) => along.of(v),
                };
                if list.is_empty() {
                    continue;
                }
                let avg = scale(list.iter().fold([0.0; 3], |s, &u| add(s, self.pt(u))), 1.0 / list.len() as f64);
                let target = self.on_geometry(place, avg);
                let incident = around.of(v);
                let before = self.patch(quads, quad_face, incident)?;
                let old = self.pt(v);
                if let Some(x) = self.points.get_mut(v as usize) {
                    *x = target;
                }
                let keep = match (before, self.patch(quads, quad_face, incident)?) {
                    (Some((true, b)), Some((true, a))) => a >= b,
                    (_, Some((true, _))) => true,
                    _ => false,
                };
                if !keep && let Some(x) = self.points.get_mut(v as usize) {
                    *x = old;
                }
            }
        }
        self.improve_worst(quads, quad_face, &nbr, &along, &around, sweeps, POOR_QUAD)
    }

    /// The quadrilaterals `incident` to a node, each corner against its face's normal there, where
    /// it is now (a curved face's normal moves with it): whether every corner turns left, exactly,
    /// and then their smallest corner scaled Jacobian, else their smallest corner area (the cross
    /// product about that normal). `None` when a corner has no normal.
    fn patch(&self, quads: &[[u32; 4]], quad_face: &[u32], incident: &[u32]) -> Result<Option<Patch>> {
        let (mut valid, mut scaled, mut area) = (true, f64::INFINITY, f64::INFINITY);
        for &e in incident {
            let (Some(&q), Some(&f)) = (quads.get(e as usize), quad_face.get(e as usize)) else { return Ok(None) };
            let Some(n) = self.quad_normal(q, f) else { return Ok(None) };
            valid = valid && self.quad_valid(q, n)?;
            scaled = scaled.min(self.quad_quality(q, n));
            let c = q.map(|v| self.pt(v));
            for i in 0..4 {
                area = area.min(dot(cross(sub(c[(i + 1) % 4], c[i]), sub(c[(i + 3) % 4], c[i])), n[i]));
            }
        }
        Ok(Some((valid, if valid { scaled } else { area })))
    }

    /// Optimization-based smoothing of the nodes whose worst corner scores below `floor`, at most
    /// `sweeps` sweeps in node order: each by [`Work::best_place`]. The report counts the moves
    /// and says when the cap came before a sweep with none.
    pub(super) fn improve_worst(
        &mut self,
        quads: &[[u32; 4]],
        quad_face: &[u32],
        nbr: &Rows,
        along: &Rows,
        around: &Rows,
        sweeps: usize,
        floor: f64,
    ) -> Result<()> {
        let n = index(self.points.len())?;
        self.report.stopped.quality = false;
        for _ in 0..sweeps {
            let mut moves = 0;
            for v in 0..n {
                if (v as usize).is_multiple_of(super::GRAIN) {
                    fieldcraft_model::progress::check()?;
                }
                if let Some(p) = self.best_place(v, quads, quad_face, nbr.of(v), along.of(v), around.of(v), floor)?
                    && let Some(x) = self.points.get_mut(v as usize)
                {
                    *x = p;
                    moves += 1;
                }
            }
            self.report.optimized += moves;
            self.report.stopped.quality = moves > 0;
            if moves == 0 {
                break;
            }
        }
        Ok(())
    }

    /// Where node `v` makes the worst corner around it best, by the compass search of the planar
    /// mesher ([`crate::quad`]'s smoothing) on the surface: eight directions in the face's tangent
    /// plane at the node, or the two along its curve, each trial put back on the geometry; the
    /// step halves where none is better. A patch with a corner turned over is untangled first
    /// (its smallest corner area grows until it is valid); a valid one stays so. `None` when the
    /// node may not move, already scores `floor`, or no trial is better. The node is left where it
    /// was.
    fn best_place(
        &mut self,
        v: u32,
        quads: &[[u32; 4]],
        quad_face: &[u32],
        nbr: &[u32],
        along: &[u32],
        incident: &[u32],
        floor: f64,
    ) -> Result<Option<P>> {
        let place = self.place_of(v);
        if place == Place::Corner || incident.is_empty() {
            return Ok(None);
        }
        let Some(start) = self.patch(quads, quad_face, incident)? else { return Ok(None) };
        if start.0 && start.1 >= floor {
            return Ok(None);
        }
        let old = self.pt(v);
        let directions: Vec<P> = match place {
            Place::Corner => Vec::new(),
            Place::Curve(_) => along.iter().filter_map(|&u| unit(sub(self.pt(u), old))).collect(),
            Place::Face(f) => {
                let Some(n) = self.face_normal_at(f, old) else { return Ok(None) };
                // Two unit tangents: the axis furthest from the normal, across it, and the third.
                let k = (0..3).fold(0, |k, i| if n[i].abs() < n[k].abs() { i } else { k });
                let mut axis = [0.0; 3];
                axis[k] = 1.0;
                let Some(s) = unit(cross(n, axis)) else { return Ok(None) };
                let t = cross(n, s);
                const D: f64 = std::f64::consts::FRAC_1_SQRT_2;
                [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [D, D], [-D, D], [-D, -D], [D, -D]]
                    .map(|[a, b]| add(scale(s, a), scale(t, b)))
                    .to_vec()
            }
        };
        let reach = nbr.iter().map(|&u| norm(sub(self.pt(u), old))).fold(0.0, f64::max);
        let (mut at, mut best) = (old, start);
        let mut step = 0.25 * reach;
        let least = 1e-4 * step;
        for _ in 0..SEARCH_STEPS {
            if !(step > least) {
                break;
            }
            let mut moved = false;
            for d in &directions {
                let trial = self.on_geometry(place, add(at, scale(*d, step)));
                if !trial.iter().all(|x| x.is_finite()) {
                    continue;
                }
                if let Some(x) = self.points.get_mut(v as usize) {
                    *x = trial;
                }
                let Some(here) = self.patch(quads, quad_face, incident)? else { continue };
                if better(here, best) {
                    (at, best) = (trial, here);
                    moved = true;
                    break;
                }
            }
            if !moved {
                step *= 0.5;
            }
        }
        if let Some(x) = self.points.get_mut(v as usize) {
            *x = old;
        }
        Ok(better(best, start).then_some(at))
    }
}

/// The points `quads` and `triangles` use, in their order, with both renumbered to them.
fn used_points(points: Vec<P>, quads: &mut [[u32; 4]], triangles: &mut [[u32; 3]]) -> Result<Vec<P>> {
    let mut used = vec![false; points.len()];
    for v in quads.iter().flatten().chain(triangles.iter().flatten()) {
        if let Some(x) = used.get_mut(*v as usize) {
            *x = true;
        }
    }
    let mut new = vec![u32::MAX; points.len()];
    let mut out = Vec::with_capacity(points.len());
    for ((p, x), u) in points.into_iter().zip(new.iter_mut()).zip(used) {
        if u {
            *x = index(out.len())?;
            out.push(p);
        }
    }
    for q in quads.iter_mut() {
        *q = q.map(|v| new.get(v as usize).copied().unwrap_or(v));
    }
    for t in triangles.iter_mut() {
        *t = t.map(|v| new.get(v as usize).copied().unwrap_or(v));
    }
    Ok(out)
}
