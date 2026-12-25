//! All-quadrilateral shell meshes (#1267): the triangle mesh remeshed at twice the size, its
//! triangles recombined into quadrilaterals and every element split once: adjacent triangles of
//! one face paired by a maximum-cardinality minimum-cost matching, the cost of a pair 1 − η of its
//! quadrilateral (Remacle, Lambrechts, Seny, Marchandise, Johnen and Geuzaine, *Blossom-Quad: a
//! non-uniform quadrilateral mesh generator using a minimum-cost perfect-matching algorithm*,
//! IJNME 89(9):1102–1119, 2012, §4.2, eq. 3–4; [`crate::matching`]), as in Lee and Lo's
//! recombine-and-split (*A new scheme for the generation of a graded quadrilateral mesh*,
//! Computers & Structures 52(5):847–857, 1994), then every quadrilateral split into four and every
//! leftover triangle into three through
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

/// The curve edges of a triangle mesh, keyed `(low, high)`: each with its curve where one is known
/// ([`Work::curve_edge_map`]).
pub(super) type CurveOf = BTreeMap<(u32, u32), Option<u32>>;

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

/// A quadrilateral whose smallest corner scaled Jacobian is below this is poor, and the nodes
/// around it are optimized: `sin 30° = 1/2`, on a flat quadrilateral a corner outside 30°–150° (one
/// tilted against its face's normal scores a little lower), the floor proposed on
/// #1353 (question 2) for a quadrilateral worth keeping.
const POOR_QUAD: f64 = 0.5;
/// Compass-search steps per node ([`Work::compass_search`]; the planar mesher's).
const SEARCH_STEPS: usize = 48;
/// The compass search's first step over the distance to the farthest node round the one moved (the
/// planar mesher's): a trial stays well inside the elements round it.
const SEARCH_START: f64 = 0.25;
/// The step, over the first one, below which the compass search stops (the planar mesher's): a
/// move that small changes no score that matters.
const SEARCH_STOP: f64 = 1e-4;

/// The state of the quadrilaterals around a node ([`Work::patch`]): whether they are all valid,
/// and their worst score (a scaled Jacobian when they are, a corner area when not).
type Patch = (bool, f64);

/// Whether patch `a` is better than `b`: valid beats invalid, then the higher worst score.
fn better(a: Patch, b: Patch) -> bool {
    (a.0 && !b.0) || (a.0 == b.0 && a.1 > b.1)
}

/// One element before the split: its corners (counterclockwise seen from its face's side) and
/// its face.
pub(super) struct Element {
    pub(super) corners: Vec<u32>,
    pub(super) face: u32,
}

/// The matching's weight of a pair is its quadrilateral's η in units of 2⁻²⁰: integer weights
/// keep the matching's duals exact, and two pairings whose qualities differ by less are equal.
const QUALITY_UNITS: f64 = (1u32 << 20) as f64;

impl Work<'_> {
    /// The face normal at `p` on face `f`, from the input tessellation or the exact surface.
    pub(super) fn face_normal_at(&self, f: u32, p: P) -> Option<P> {
        self.target.face_normal(f, p)
    }

    /// The smallest corner scaled Jacobian of a quadrilateral, each corner about the face
    /// normal there, `n[i]` (negative when a corner turns over).
    pub(super) fn quad_quality(&self, q: [u32; 4], n: [P; 4]) -> f64 {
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
    pub(super) fn quad_valid(&self, q: [u32; 4], n: [P; 4]) -> Result<bool> {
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
    pub(super) fn quad_normal(&self, q: [u32; 4], f: u32) -> Option<[P; 4]> {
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
        let (p, place) = self.split_point(a, b, face, curve_of);
        let id = index(self.points.len())?;
        self.points.push(p);
        self.place.push(place);
        mids.insert(key, id);
        Ok(id)
    }

    /// Where the split puts the midpoint of edge `a`–`b` of an element on face `face`, and its
    /// place ([`Self::midpoint`]): a held edge's given midpoint, fixed like a corner; else the
    /// chord's midpoint onto the edge's curve, kept on the chord when the curve is not known, or
    /// onto the face.
    pub(super) fn split_point(&self, a: u32, b: u32, face: u32, curve_of: &BTreeMap<(u32, u32), Option<u32>>) -> (P, Place) {
        let key = (a.min(b), a.max(b));
        if let Some(Some(m)) = self.held.get(&key) {
            return (*m, Place::Corner);
        }
        let place = match curve_of.get(&key) {
            Some(Some(c)) => Place::Curve(*c),
            Some(None) => Place::Corner,
            None => Place::Face(face),
        };
        (self.on_geometry(place, scale(add(self.pt(a), self.pt(b)), 0.5)), place)
    }

    /// The centre the split puts in an element on face `face` with corners `corners` and placed
    /// edge midpoints `mids`: the image of its parent's centre under the element's quadratic map,
    /// on the face ([`centre_weights`]); `None` for other than three or four corners.
    pub(super) fn split_centre(&self, corners: &[P], mids: &[P], face: u32) -> Option<P> {
        let (wc, wm) = centre_weights(corners.len())?;
        let c = corners.iter().fold([0.0; 3], |s, &p| add(s, p));
        let m = mids.iter().fold([0.0; 3], |s, &p| add(s, p));
        Some(self.on_geometry(Place::Face(face), add(scale(c, wc), scale(m, wm))))
    }

    /// Which triangle edges (`edges` in `groups`, [`super::edge_list`]) are curve edges, and on
    /// which curve.
    pub(super) fn curve_edge_map(
        &self,
        edges: &[(u32, u32, u32)],
        groups: &[(u32, u32, std::ops::Range<usize>)],
    ) -> BTreeMap<(u32, u32), Option<u32>> {
        let mut curve_of: BTreeMap<(u32, u32), Option<u32>> = BTreeMap::new();
        for (a, b, r) in groups {
            let Some(group) = edges.get(r.clone()) else { continue };
            if self.is_curve_edge(group) {
                curve_of.insert((*a, *b), self.edge_curve(*a, *b));
            }
        }
        curve_of
    }

    /// Whether every corner of the element with `corners` on `face` turns left about the face
    /// normal there, as it stays (unsplit) or as the split makes its quadrilaterals (midpoints and
    /// centre placed as the split places them), decided exactly.
    pub(super) fn element_valid(&self, corners: &[u32], face: u32, curve_of: &BTreeMap<(u32, u32), Option<u32>>) -> Result<bool> {
        let n = corners.len();
        let c: Vec<P> = corners.iter().map(|&v| self.pt(v)).collect();
        let pieces: Vec<Vec<P>> = if self.halve {
            let m: Vec<P> = (0..n).map(|k| self.split_point(corners[k], corners[(k + 1) % n], face, curve_of).0).collect();
            let Some(z) = self.split_centre(&c, &m, face) else { return Ok(false) };
            (0..n).map(|k| vec![c[k], m[k], z, m[(k + n - 1) % n]]).collect()
        } else {
            vec![c]
        };
        for q in &pieces {
            let k = q.len();
            for i in 0..k {
                let Some(nrm) = self.face_normal_at(face, q[i]) else { return Ok(false) };
                if corner_turn_sign(q[(i + k - 1) % k], q[i], q[(i + 1) % k], nrm)? != Sign::Positive {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Whether the element with `corners` on `face` breaks the 20° rule ([`super::POOR_ANGLE`]):
    /// split, a quadrilateral the split makes of it with η under 2·POOR_ANGLE/180°; unsplit, a
    /// corner under POOR_ANGLE.
    pub(super) fn element_poor(&self, corners: &[u32], face: u32, curve_of: &BTreeMap<(u32, u32), Option<u32>>) -> bool {
        if self.halve {
            return self.split_eta(corners, face, curve_of) < 2.0 * super::POOR_ANGLE / 180.0;
        }
        let n = corners.len();
        (0..n).any(|k| {
            let (p, a, b) = (self.pt(corners[k]), self.pt(corners[(k + 1) % n]), self.pt(corners[(k + n - 1) % n]));
            crate::vec3::angle_deg(sub(a, p), sub(b, p)) < super::POOR_ANGLE
        })
    }

    /// The smallest η of the quadrilaterals the split makes of an element with `corners` on
    /// `face`, its midpoints and centre placed as the split places them (a midpoint pushed onto a
    /// convex curve opens the corner beside it); 0 for other than three or four corners.
    fn split_eta(&self, corners: &[u32], face: u32, curve_of: &BTreeMap<(u32, u32), Option<u32>>) -> f64 {
        let n = corners.len();
        let c: Vec<P> = corners.iter().map(|&v| self.pt(v)).collect();
        let m: Vec<P> = (0..n).map(|k| self.split_point(corners[k], corners[(k + 1) % n], face, curve_of).0).collect();
        let Some(z) = self.split_centre(&c, &m, face) else { return 0.0 };
        (0..n).map(|k| crate::quality::shape::quad_eta([c[k], m[k], z, m[(k + n - 1) % n]])).fold(f64::INFINITY, f64::min)
    }

    /// The triangles outside the `mapped` faces recombined in pairs, with the pairs that make
    /// quadrilaterals as many as possible and of the most total quality η (Blossom-Quad, eq. 4:
    /// the least total 1 − η) among those: the maximum-cardinality maximum-weight matching of the
    /// graph whose vertices are the triangles and whose edges join two triangles of one face that
    /// make a valid quadrilateral ([`crate::matching`]) with no corner within [`super::POOR_ANGLE`]
    /// of nothing or of a straight angle, η ≥ 2·POOR_ANGLE/180°. For the all-quad split the η
    /// of a pair is the smallest of the four quadrilaterals the split makes of it, and a pair is
    /// worth that less the same of the two triangles' own splits, so the matching also chooses
    /// which triangles stay unpaired. No pair makes a quadrilateral with a corner on two
    /// boundary edges where the boundary does not turn ([`Work::flat_ear`]). The unmatched
    /// triangles stay triangles. Returns
    /// the elements (quadrilaterals, then the triangles in order) and the number recombined.
    pub(super) fn recombine(
        &self,
        edges: &[(u32, u32, u32)],
        groups: &[(u32, u32, std::ops::Range<usize>)],
        mapped: &BTreeSet<u32>,
        curve_of: &BTreeMap<(u32, u32), Option<u32>>,
    ) -> Result<(Vec<Element>, usize)> {
        let poor = 2.0 * super::POOR_ANGLE / 180.0;
        let mut pairs: Vec<(u32, u32, [u32; 4])> = Vec::new();
        let mut graph: Vec<(usize, usize, i64)> = Vec::new();
        for (a, b, r) in groups {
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
            // A second triangle wound the same way along the edge (an input oriented against
            // its neighbour) would be reversed by the quadrilateral: it stays a triangle pair.
            if !(0..3).any(|k| y[k] == v && y[(k + 1) % 3] == u) {
                continue;
            }
            let Some(c2) = y.iter().copied().find(|&w| w != u && w != v) else { continue };
            let quad = [u, c2, v, c1];
            if (0..4).any(|k| self.flat_ear(quad[(k + 3) % 4], quad[k], quad[(k + 1) % 4], curve_of)) {
                continue;
            }
            let f = self.face.get(t1 as usize).copied().unwrap_or(0);
            let Some(n) = self.quad_normal(quad, f) else { continue };
            if self.quad_quality(quad, n) <= 0.0 || !self.quad_valid(quad, n)? {
                continue;
            }
            let eta = if self.halve { self.split_eta(&quad, f, curve_of) } else { crate::quality::shape::quad_eta(quad.map(|v| self.pt(v))) };
            // Kept as two triangles where they shape better: a quadrilateral with a poor corner.
            if eta < poor {
                continue;
            }
            let mut weight = eta;
            if self.halve {
                for (t, tri) in [(t1, x), (t2, y)] {
                    weight -= self.split_eta(tri, self.face.get(t as usize).copied().unwrap_or(f), curve_of);
                }
            }
            graph.push((t1 as usize, t2 as usize, (weight * QUALITY_UNITS).round() as i64));
            pairs.push((t1, t2, quad));
        }
        let matched = crate::matching::max_weight_matching(self.tris.len(), &graph, true)?;
        let mut used = vec![false; self.tris.len()];
        let mut elements: Vec<Element> = Vec::with_capacity(self.tris.len());
        for k in matched {
            let Some(&(t1, t2, quad)) = pairs.get(k) else { continue };
            for t in [t1, t2] {
                if let Some(x) = used.get_mut(t as usize) {
                    *x = true;
                }
            }
            elements.push(Element { corners: quad.to_vec(), face: self.face.get(t1 as usize).copied().unwrap_or(0) });
        }
        let recombined = elements.len();
        for (t, tri) in self.tris.iter().enumerate() {
            if !used.get(t).copied().unwrap_or(false) && !self.face.get(t).is_some_and(|f| mapped.contains(f)) {
                elements.push(Element { corners: tri.to_vec(), face: self.face.get(t).copied().unwrap_or(0) });
            }
        }
        Ok((elements, recombined))
    }

    /// A triangle with two boundary edges at a vertex where the boundary does not turn
    /// ([`Work::flat_ear`]) has its third edge split, up to [`super::MAX_SUBPASSES`] rounds (the
    /// splits skip edges sharing a triangle with another). A triangle whose three edges are all
    /// curve edges is left.
    fn open_ears(&mut self) -> Result<()> {
        for _ in 0..super::MAX_SUBPASSES {
            let edges = edge_list(&self.tris);
            let groups = edge_groups(&edges);
            let curve_of = self.curve_edge_map(&edges, &groups);
            let mut wanted: BTreeSet<(u32, u32)> = BTreeSet::new();
            for t in &self.tris {
                for k in 0..3 {
                    let (prev, v, next) = (t[(k + 2) % 3], t[k], t[(k + 1) % 3]);
                    let key = (prev.min(next), prev.max(next));
                    if !curve_of.contains_key(&key) && self.flat_ear(prev, v, next, &curve_of) {
                        wanted.insert(key);
                    }
                }
            }
            if wanted.is_empty() {
                return Ok(());
            }
            let picked: Vec<(u32, u32, std::ops::Range<usize>)> = groups.into_iter().filter(|(a, b, _)| wanted.contains(&(*a, *b))).collect();
            self.split_apart(&edges, picked.into_iter())?;
        }
        Ok(())
    }

    /// Map the four-sided faces, recombine and split the rest, smooth and check: the all-quad
    /// shell mesh.
    pub(super) fn quadrangulate(mut self, sweeps: usize, corner_angle: f64) -> Result<ShellMesh> {
        fieldcraft_model::progress::stage("shell: quadrilaterals", None, "");
        fieldcraft_model::progress::check()?;
        self.compact()?;
        // Quad-dominant meshes keep the triangles the pairing leaves: none with a corner under
        // the 20° rule.
        if !self.halve {
            self.unsliver();
        }
        self.open_ears()?;
        let plans = self.plan_faces(corner_angle)?;
        if self.round_faces.lays_fields() && !self.round.is_empty() {
            // The rims keep the nodes the grids beside them were given; the rows inside are laid anew.
            self.report.field_faces = self.lay_field(&self.round.clone())?;
            self.open_ears()?;
        }
        let edges = edge_list(&self.tris);
        let groups = edge_groups(&edges);

        let curve_of = self.curve_edge_map(&edges, &groups);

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
        for d in &plans.disks {
            if let Some(g) = self.disk_grid(d, &curve_of, &mut mids)? {
                grids.push((d.face, g));
            }
        }
        let o_grids = grids.len() - four_sided - submapped;
        let mapped: BTreeSet<u32> = grids.iter().map(|g| g.0).collect();

        let (elements, recombined) = self.recombine(&edges, &groups, &mapped, &curve_of)?;
        self.report.free_elements = elements.len();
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
        // Curve edges by quadrilateral, and by triangle: numbered after the quadrilaterals once
        // both are known ([`ShellMesh::curve_edges`]).
        let mut curve_edges: Vec<(u32, u8, u32)> = Vec::new();
        let mut tri_curve_edges: Vec<(u32, u8, u32)> = Vec::new();
        let (mut triangles, mut tri_face): (Vec<[u32; 3]>, Vec<u32>) = (Vec::new(), Vec::new());
        // Each split element: its first quadrilateral, corners, midpoints and centre.
        let mut splits: Vec<(usize, Vec<u32>, Vec<u32>, u32)> = Vec::new();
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
                        let t = index(triangles.len())?;
                        triangles.push([a, b, c]);
                        tri_face.push(e.face);
                        for k in 0..3 {
                            if let Some(c) = edge_curve(k) {
                                tri_curve_edges.push((t, k as u8 + 1, c));
                            }
                        }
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
            let corners: Vec<P> = e.corners.iter().map(|&v| self.pt(v)).collect();
            let middles: Vec<P> = m.iter().map(|&v| self.pt(v)).collect();
            let Some(centre) = self.split_centre(&corners, &middles, e.face) else {
                return Err(Error::Invalid(format!("an element of {n} corners to split")));
            };
            let z = index(self.points.len())?;
            self.points.push(centre);
            self.place.push(Place::Face(e.face));
            splits.push((quads.len(), e.corners.clone(), m.clone(), z));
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
        // The elements are numbered quadrilaterals first, then triangles.
        let after = index(quads.len())?;
        for e in &mut tri_curve_edges {
            e.0 = e.0.checked_add(after).ok_or_else(|| Error::Limit("too many shell elements to number".into()))?;
        }
        curve_edges.extend(tri_curve_edges);
        curve_edges.sort_unstable();
        // The triangles' nodes stay where the remesh put them, so no triangle turns over.
        let mut still = vec![false; self.points.len()];
        for v in triangles.iter().flatten() {
            if let Some(x) = still.get_mut(*v as usize) {
                *x = true;
            }
        }
        self.straighten_splits(&splits, &quads, &quad_face)?;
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
        let (lo, hi, poor) = super::corner_angles(&self.points, quads.iter().map(|q| &q[..]));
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
        // A cancel during the checks and measures above still stops the mesh.
        fieldcraft_model::progress::check()?;
        Ok(ShellMesh {
            points,
            triangles,
            tri_face,
            quads,
            quad_face,
            curves: self.curves,
            curve_edges,
            tri_mids: Vec::new(),
            quad_mids: Vec::new(),
            report: self.report,
        })
    }

    /// An element whose split turned a corner over gets straight halves: its midpoints on the
    /// chords and its centre at their mean, which keep any valid element's quadrilaterals valid.
    /// Beside a curve shorter than the bodies were stitched within, its corners lie as far off the
    /// face as from each other, and the points put on the face fold. Midpoints are shared, so the
    /// elements are taken again until none changes.
    fn straighten_splits(&mut self, splits: &[(usize, Vec<u32>, Vec<u32>, u32)], quads: &[[u32; 4]], quad_face: &[u32]) -> Result<()> {
        let mut straight = vec![false; splits.len()];
        for _ in 0..super::MAX_SUBPASSES {
            let mut changed = false;
            for ((first, corners, mids, centre), done) in splits.iter().zip(&mut straight) {
                if *done {
                    continue;
                }
                let mut valid = true;
                for (q, &f) in quads.iter().zip(quad_face).skip(*first).take(corners.len()) {
                    valid &= match self.quad_normal(*q, f) {
                        Some(n) => self.quad_valid(*q, n)?,
                        None => false,
                    };
                }
                if valid {
                    continue;
                }
                let mut sum = [0.0; 3];
                for (k, &m) in mids.iter().enumerate() {
                    let (a, b) = (self.pt(corners[k]), self.pt(corners[(k + 1) % corners.len()]));
                    sum = add(sum, a);
                    if self.place_of(m) != Place::Corner
                        && let Some(p) = self.points.get_mut(m as usize)
                    {
                        *p = scale(add(a, b), 0.5);
                    }
                }
                if let Some(p) = self.points.get_mut(*centre as usize) {
                    *p = scale(sum, 1.0 / corners.len() as f64);
                }
                (*done, changed) = (true, true);
            }
            if !changed {
                break;
            }
        }
        Ok(())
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
                if still.get(v as usize) == Some(&true) || self.fixed.contains(&v) {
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
        self.improve_worst(quads, quad_face, still, &nbr, &along, &around, sweeps, POOR_QUAD)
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
    /// `sweeps` sweeps in node order: each by [`Work::best_place`]. Nodes marked `still` (a
    /// triangle's, in a quad-dominant mesh) and held nodes stay. The report counts the moves and
    /// says when the cap came before a sweep with none.
    pub(super) fn improve_worst(
        &mut self,
        quads: &[[u32; 4]],
        quad_face: &[u32],
        still: &[bool],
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
                if still.get(v as usize) == Some(&true) || self.fixed.contains(&v) {
                    continue;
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

    /// The eight directions of a compass search on face `f` at `p`, in its tangent plane there:
    /// along two unit tangents (the axis furthest from the normal, across it, and the third),
    /// back, and between. `None` without a normal.
    pub(super) fn compass(&self, f: u32, p: P) -> Option<[P; 8]> {
        let n = self.face_normal_at(f, p)?;
        let k = (0..3).fold(0, |k, i| if n[i].abs() < n[k].abs() { i } else { k });
        let mut axis = [0.0; 3];
        axis[k] = 1.0;
        let s = unit(cross(n, axis))?;
        let t = cross(n, s);
        const D: f64 = std::f64::consts::FRAC_1_SQRT_2;
        Some([[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [D, D], [-D, D], [-D, -D], [D, -D]].map(|[a, b]| add(scale(s, a), scale(t, b))))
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
                let Some(d) = self.compass(f, old) else { return Ok(None) };
                d.to_vec()
            }
        };
        let reach = nbr.iter().map(|&u| norm(sub(self.pt(u), old))).fold(0.0, f64::max);
        self.compass_search(v, place, &directions, reach, start, |w| w.patch(quads, quad_face, incident), better)
    }

    /// Where node `v` at `place` measures best, by compass search: a trial along each of
    /// `directions` in turn, put back on the geometry, the first `better` one taken; the step
    /// starts at [`SEARCH_START`] of `reach` (the distance to the farthest node round `v`), halves
    /// where none is better, and ends below [`SEARCH_STOP`] of its start or after [`SEARCH_STEPS`].
    /// `start` is the measure where the node is; a trial `measure` gives `None` for is passed
    /// over. `None` when no trial is better. The node is left where it was.
    pub(super) fn compass_search<M: Copy>(
        &mut self,
        v: u32,
        place: Place,
        directions: &[P],
        reach: f64,
        start: M,
        measure: impl Fn(&Self) -> Result<Option<M>>,
        better: impl Fn(M, M) -> bool,
    ) -> Result<Option<P>> {
        let old = self.pt(v);
        let (mut at, mut best) = (old, start);
        let mut step = SEARCH_START * reach;
        let least = SEARCH_STOP * step;
        for _ in 0..SEARCH_STEPS {
            if !(step > least) {
                break;
            }
            let mut moved = false;
            for d in directions {
                let trial = self.on_geometry(place, add(at, scale(*d, step)));
                if !trial.iter().all(|x| x.is_finite()) {
                    continue;
                }
                if let Some(x) = self.points.get_mut(v as usize) {
                    *x = trial;
                }
                let Some(here) = measure(&*self)? else { continue };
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
pub(super) fn used_points(points: Vec<P>, quads: &mut [[u32; 4]], triangles: &mut [[u32; 3]]) -> Result<Vec<P>> {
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
