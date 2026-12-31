//! Field-aligned, quad-dominant shell meshes: option D of #1353 (#1401), `"method": "field"`.
//!
//! **Method.** Instant Meshes' fields, then our own exact triangulation and pairing:
//! 1. The triangle mesh at the size, then every curve divided into the whole number of equal
//!    segments nearest the size (the remesher leaves them anywhere from 4/5 to 4/3 of it, which
//!    rows of the lattice cannot meet one to one); their nodes are kept.
//! 2. The orientation and position fields over the whole shell ([`super::field::cross_field`],
//!    [`super::field::position`]: W. Jakob, M. Tarini, D. Panozzo, O. Sorkine-Hornung, *Instant field-aligned
//!    meshes*, ACM TOG 34(6), 2015, §3.2–3.3), every curve a hard isoline and every corner and curve
//!    node a lattice point, so the lattice's rows run along the curves and on across fillets and blends.
//! 3. **Lattice points per face.** In each triangle the field does not turn around, its corners'
//!    lattice coordinates ([`Fields::triangle_coordinates`]) span a triangle of the plane; the
//!    integer points in it are lattice points, placed in 3D and in the face's chart by their
//!    barycentric coordinates there. A point nearer the face's boundary than [`CLEARANCE`] of the
//!    size is dropped (the boundary's own row is its curve nodes, which stay where they are).
//!    Points within the clearance of each other are one lattice point, put at their mean: in the
//!    triangles' order, each joins the nearest group (ties to the first made), so the copies the
//!    triangles around an edge or a vertex give of a point become one, and so do two points the
//!    field puts too close, where keeping the first would leave the cell beside it distorted
//!    (#1486). The paper's own extraction (§3.8) is not used: by its authors' account it can be
//!    non-manifold, its boundaries are soft and it is not deterministic.
//! 4. **Per face, in its chart:** the face's triangles flattened by the least squares conformal
//!    map of [`crate::quad::curved`] (Lévy, Petitjean, Ray, Maillot, SIGGRAPH 2002), the exact
//!    constrained Delaunay triangulation of its boundary nodes ([`crate::quad::cdt`]: Shewchuk's
//!    predicates) with the lattice points inserted, gaps where the lattice has none (around a
//!    singularity) filled by Delaunay refinement (Ruppert 1995) only where a triangle is wider
//!    than half a cell ([`Cdt::fill_gaps`]), each new node lifted onto the face. A gap gets its
//!    missing lattice point, the position field rounded there through the size's triangle under
//!    it, where that point lies in the gap and clears its neighbours and the boundary; the
//!    circumcentre only where none does, then the centroid, and the report counts each.
//!
//! **Triangles left.** Around a round hole or an edge the rows follow, each ring of the lattice is
//! longer than the one inside it, and a lattice of one spacing ends rows to keep up: each end is
//! a triangle (the position field's singularities, Jakob et al. §3.3). A larger size, or a size
//! that varies, has fewer.
//! 5. **Pairing** of the triangles into quadrilaterals inside each face: greedy, best first by
//!    the smallest corner scaled Jacobian about the face normal (Lee and Lo 1994). The default
//!    method's Blossom-Quad matching ([`Work::recombine`]) stays its own: triangles cut from a
//!    near-square lattice have an obvious partner. A pair whose worst corner
//!    is further from square than [`MIN_QUAD_QUALITY`] stays two triangles (quad-dominant). Then
//!    the triangles left are paired along short augmenting paths, a diagonal between two of them
//!    flipped where that opens one, then two still side by side by moving a corner of their
//!    quadrilateral inside the face ([`super::repair`]), and each one left is counted by its
//!    cause ([`Leftover`]).
//! 6. **Exact checks.** Every corner of every quadrilateral turns left about its face's normal,
//!    and every triangle faces its face, decided exactly; a face whose triangulation fails that,
//!    that cannot be flattened (a closed tube), that shares a node inside it with another face
//!    (faces welded at a point) or that would go past the element limit keeps its own triangles
//!    of step 1, paired the same way, and the report counts it.
//!
//! The boundary nodes of every face are the curve nodes of step 1 and the triangulation never
//! splits a boundary segment, so faces and bodies sharing an edge share its nodes. Every step
//! runs in a fixed order (faces ascending) with no hashing, and the CPU's fields are
//! deterministic, so the mesh is the same on every run, thread count and platform. On fields
//! smoothed by a device ([`super::field::FieldBackend::Device`], a GPU in single precision) it is
//! the same on every run of that device, and can differ from one device to another.

use std::collections::BTreeMap;

use super::field::device::FieldDevice;
use super::field::position::{Fields, fields_on};
use super::field::{FieldInput, FieldOptions};
use super::quad::CurveOf;
use super::{Place, ShellMesh, Work, edge_groups, edge_list, exact, index};
use crate::predicates::{Sign, orient2d_finite};
use crate::quad::cdt::{Cdt, Fill};
use crate::quad::curved::locate::barycentric;
use crate::quad::curved::{Chart, CurvedFace};
use crate::quad::domain;
use crate::tet::geometry::closest_on_segment;
use crate::vec3::{add, cross, dist, norm, scale, sub};
use crate::{Error, Kind, Result};

type P = [f64; 3];

/// A lattice point nearer the face's boundary than this fraction of the size is dropped, and so
/// is one nearer a point already kept: a node there would make an element under half the size,
/// while the boundary's own row of the lattice (on a curve, at distance 0) goes and the next
/// row (at the size) stays.
pub const CLEARANCE: f64 = 0.5;
/// Of the distance two kept points have in the chart, how near a vertex one may still go in: they
/// are [`CLEARANCE`] apart on the face already, so this refuses only a point where the chart's
/// distortion has crowded them to a quarter of that.
const CROWDED: f64 = 0.25;
/// The smallest corner scaled Jacobian of a quadrilateral made of two triangles: `sin 30° = 1/2`,
/// corners between 30° and 150°, the floor proposed on #1353 (question 2). A worse pair is
/// better left as two triangles in a quad-dominant mesh.
pub const MIN_QUAD_QUALITY: f64 = 0.5;
/// The most integer points a triangle's lattice coordinates may span (its bounding box, in
/// lattice cells): a triangle of the mesh is about one cell, so one spanning more has a field that
/// tears inside it and gives none.
const MAX_CELLS_PER_TRIANGLE: i64 = 64;
/// The lattice coordinates' triangle must have between half and twice the area the 3D triangle
/// has in cells: a lattice torn across the triangle (a whole step between two corners) gives a
/// triangle far from that, folded or doubled, and no points.
const AREA_RATIO: f64 = 2.0;
/// Barycentric coordinates down to this below zero count as inside a triangle, so a lattice point
/// on an edge is found by both triangles (the copies are merged).
const INSIDE: f64 = 1e-9; // unit-factors: a barycentric coordinate, not a conversion

/// What the field method did.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct LatticeReport {
    /// Nodes from the lattice, and those refinement added where it left gaps.
    pub lattice_points: usize,
    pub steiner_points: usize,
    /// Lattice points the position field put within [`CLEARANCE`] of each other from triangles
    /// with no vertex in common, merged into one at their mean (the copies one lattice point
    /// gets from the triangles around a vertex or an edge are not counted), and those dropped:
    /// within the clearance of the boundary but of none of its nodes, or refused by the
    /// triangulation as crowded.
    pub merged_points: usize,
    pub dropped_points: usize,
    /// Of the Steiner points, those that are a gap's missing lattice point, and the others: at
    /// a circumcentre because no lattice point fitted, or at a centroid because neither did.
    pub filled_points: usize,
    pub circumcentres: usize,
    pub centroids: usize,
    /// After the pairing, triangle pairs paired along an augmenting path (two triangles fewer
    /// each), and the diagonal flips kept for them ([`super::repair`]); `repair_stopped` when its
    /// round cap was reached while the last round still paired some.
    pub repaired: usize,
    pub flips: usize,
    pub repair_stopped: bool,
    /// Then, triangle pairs left side by side joined by moving a corner of their quadrilateral
    /// inside the face (two triangles fewer each; [`super::repair`]); `move_stopped` when its cap
    /// on the pairs tried was reached with another still to try.
    pub moved: usize,
    pub move_stopped: bool,
    /// The triangles left, by cause.
    pub leftover: Leftover,
    /// Faces meshed from the lattice, and faces whose triangles of the size were paired instead
    /// (they cannot be flattened, they share a node inside them with another face, their lattice
    /// triangulation did not pass the exact checks, or it would have passed the element limit).
    pub faces: usize,
    pub fallback_faces: usize,
    /// Triangles of the size's mesh the orientation field turns around (singularities).
    pub singular_triangles: usize,
    /// The fields' Gauss–Seidel sweeps, and the levels that reached the sweep cap first
    /// (orientation and position together).
    pub sweeps: usize,
    pub stopped: usize,
    /// The field device that ran sweeps (`backend: "gpu"`), by its name, and the levels it swept
    /// (orientation and position together). Smaller levels stay on the CPU; when all did, no
    /// device is named.
    pub device: Option<String>,
    pub device_levels: usize,
}

/// The triangles left in a field-aligned mesh, each counted once, under the first cause in this
/// order that it has. The first three are the steps that can leave one (#1486); the fourth is a
/// pair the pairing turned down.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Leftover {
    /// In or next to a singularity of the orientation or position field: within [`NEXT_TO`] of
    /// the size a triangle of the size's mesh the orientation field turns around, round which the
    /// position field's whole steps do not close, or whose lattice coordinates fold or tear.
    pub singular: usize,
    /// With a corner on a Steiner point (a gap's lattice point, circumcentre or centroid).
    pub steiner: usize,
    /// With a corner on a merged lattice point, or next to a dropped one.
    pub merged: usize,
    /// Sharing an edge with another triangle left.
    pub adjacent: usize,
    /// None of these.
    pub other: usize,
}

/// Leftover triangles next to a place: their centroid within this many sizes of it. Neighbours of
/// a cell of a square lattice, by an edge or a corner, have their centres 1 and √2 sizes from
/// its centre; this takes both, with room for a cell the field distorts.
pub const NEXT_TO: f64 = 1.5;

/// Where a node of the field method's mesh came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Origin {
    /// A node of the size's mesh: a boundary node, or one of a face that kept its triangles.
    Size,
    /// A lattice point: one triangle's, or the copies the triangles around a vertex or an edge
    /// gave of it.
    Lattice,
    /// Lattice points from triangles with no vertex in common, merged.
    Merged,
    /// A point refinement put in a gap: its missing lattice point, its circumcentre or its centroid.
    Steiner,
}

/// What the classification of the triangles left needs: every node's origin, and the places of
/// the fields' singularities and of the dropped lattice points.
pub(super) struct Causes {
    pub origin: Vec<Origin>,
    pub singular: Vec<P>,
    pub dropped: Vec<P>,
}

/// One face's lattice triangulation: its new nodes (on the face) and their origins, its
/// triangles, whose corners number the shell's nodes, then the new nodes from `base` on, and
/// what happened to its lattice points.
struct FaceMesh {
    nodes: Vec<P>,
    origin: Vec<Origin>,
    triangles: Vec<[u32; 3]>,
    lattice_points: usize,
    merged_points: usize,
    /// The gaps' points, by kind ([`Fill`]).
    filled_points: usize,
    circumcentres: usize,
    centroids: usize,
    /// Places of the lattice points dropped, and centroids of the size's triangles whose lattice
    /// coordinates fold or tear (the position field's singularities).
    dropped: Vec<P>,
    torn: Vec<P>,
}

/// The fields a face's lattice is read from, on the points they were made on: the shell's own, or
/// numbered by `local` from the shell's.
struct FaceFields<'a> {
    fields: &'a Fields,
    points: &'a [P],
    local: Option<&'a BTreeMap<u32, u32>>,
}

impl FaceFields<'_> {
    /// The lattice coordinates of the shell's triangle `tri` ([`Fields::triangle_coordinates`]).
    fn triangle_coordinates(&self, tri: [u32; 3]) -> Option<[[f64; 2]; 3]> {
        let tri = match self.local {
            None => tri,
            Some(l) => {
                let [Some(&a), Some(&b), Some(&c)] = tri.map(|v| l.get(&v)) else { return None };
                [a, b, c]
            }
        };
        self.fields.triangle_coordinates(self.points, tri)
    }
}

/// A lattice point candidate: its place on the face and in the chart, and the size's triangle
/// that gave it.
struct Candidate {
    p: P,
    uv: [f64; 2],
    from: [u32; 3],
}

/// Candidates within [`CLEARANCE`] of each other, one lattice point: the sums of their places,
/// their count, and which vertices of the first one's triangle all their triangles have.
struct Cluster {
    p: P,
    uv: [f64; 2],
    count: usize,
    first: [u32; 3],
    common: u8,
}

impl Cluster {
    fn mean(&self) -> P {
        scale(self.p, 1.0 / self.count as f64)
    }

    fn mean_uv(&self) -> [f64; 2] {
        let n = self.count as f64;
        [self.uv[0] / n, self.uv[1] / n]
    }

    /// Members from triangles with no vertex in common: two lattice points, not copies of one.
    fn merged(&self) -> bool {
        self.count > 1 && self.common == 0
    }
}

impl Work<'_> {
    /// Fields, lattice points, a triangulation per face, pairing and checks: the quad-dominant,
    /// field-aligned mesh.
    pub(super) fn lattice_quads(mut self, device: Option<Box<dyn FieldDevice>>) -> Result<ShellMesh> {
        fieldcraft_model::progress::stage("shell: field-aligned quadrilaterals", None, "");
        fieldcraft_model::progress::check()?;
        self.compact()?;
        let h = self.size;
        let edges = edge_list(&self.tris);
        let groups = edge_groups(&edges);
        // The curve edges, each a hard isoline of the fields. A crease no one curve joins runs
        // between two corners, which the fields pin as points, so its curve number is moot.
        let curve_of = self.curve_edge_map(&edges, &groups);
        let field_curves: Vec<(u32, u32, u32)> = curve_of.iter().map(|(&(a, b), c)| (a, b, c.unwrap_or(u32::MAX))).collect();
        let corners: Vec<u32> = (0..index(self.points.len())?).filter(|&v| self.place_of(v) == Place::Corner).collect();
        // The curves are divided into segments of about the size, so each of their nodes is a lattice
        // point: the rows that leave a curve start at its nodes.
        let nodes: Vec<u32> = (0..index(self.points.len())?).filter(|&v| matches!(self.place_of(v), Place::Curve(_))).collect();
        // The fields count vertices against their cap: the mesh at hand is within the shell's limits
        // already, so its own vertex count is allowed too.
        let options = FieldOptions { max_elements: self.max_elements.max(self.points.len()), ..FieldOptions::default() };
        let input = FieldInput { points: &self.points, triangles: &self.tris, curve_edges: &field_curves, corners: &corners, nodes: &nodes };
        let f = fields_on(&input, &options, h, || Ok(device))?;
        let mut singular: Vec<bool> = Vec::with_capacity(self.tris.len());
        for (i, &t) in self.tris.iter().enumerate() {
            if i.is_multiple_of(super::GRAIN) {
                fieldcraft_model::progress::check()?;
            }
            singular.push(f.cross.quarter_turns(t) != 0);
        }
        let device_levels = f.cross.report.device_levels + f.position.report.device_levels;
        let mut report = LatticeReport {
            singular_triangles: singular.iter().filter(|s| **s).count(),
            sweeps: f.cross.report.sweeps + f.position.report.sweeps,
            stopped: f.cross.report.stopped + f.position.report.stopped,
            device: f.cross.report.device.clone().filter(|_| device_levels > 0),
            device_levels,
            ..LatticeReport::default()
        };
        // The fields' singularities: where the orientation field turns around a triangle, or the
        // position field's whole steps do not close round it.
        let mut causes = Causes { origin: vec![Origin::Size; self.points.len()], singular: Vec::new(), dropped: Vec::new() };
        for (i, (&tri, &s)) in self.tris.iter().zip(&singular).enumerate() {
            if i.is_multiple_of(super::GRAIN) {
                fieldcraft_model::progress::check()?;
            }
            if s || f.position_singular(&self.points, tri) {
                causes.singular.push(exact::centroid(tri.map(|v| self.pt(v))));
            }
        }

        let fields_points = self.points.clone();
        let fields = FaceFields { fields: &f, points: &fields_points, local: None };
        // Each face's triangles, faces ascending.
        let mut by_face: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for (t, &face) in self.face.iter().enumerate() {
            by_face.entry(face).or_default().push(t);
        }
        let (mut tris, mut tri_face): (Vec<[u32; 3]>, Vec<u32>) = (Vec::with_capacity(self.tris.len()), Vec::with_capacity(self.tris.len()));
        // The triangles of the faces not meshed yet: room for them stays free, so a face can
        // always keep its own.
        let mut waiting = self.tris.len();
        for (&face, list) in &by_face {
            fieldcraft_model::progress::check()?;
            waiting = waiting.saturating_sub(list.len());
            let budget = self.max_elements.saturating_sub(tris.len().saturating_add(waiting));
            match self.lattice_face(face, list, &fields, &singular, &curve_of, budget)? {
                Some(m) => {
                    report.faces += 1;
                    report.lattice_points += m.lattice_points;
                    report.steiner_points += m.nodes.len().saturating_sub(m.lattice_points);
                    report.merged_points += m.merged_points;
                    report.filled_points += m.filled_points;
                    report.circumcentres += m.circumcentres;
                    report.centroids += m.centroids;
                    report.dropped_points += m.dropped.len();
                    causes.dropped.extend(m.dropped);
                    causes.singular.extend(m.torn);
                    for (p, o) in m.nodes.into_iter().zip(m.origin) {
                        self.points.push(p);
                        self.place.push(Place::Face(face));
                        causes.origin.push(o);
                    }
                    tri_face.extend(std::iter::repeat_n(face, m.triangles.len()));
                    tris.extend(m.triangles);
                }
                None => {
                    report.fallback_faces += 1;
                    for &t in list {
                        if let Some(&tri) = self.tris.get(t) {
                            tris.push(tri);
                            tri_face.push(face);
                        }
                    }
                }
            }
            if tris.len() > self.max_elements {
                return Err(Error::Limit(format!(
                    "the lattice makes more than the {} elements allowed: mesh coarser or allow more",
                    self.max_elements
                )));
            }
        }
        self.tris = tris;
        self.face = tri_face;
        self.pair_and_finish(&curve_of, report, &causes)
    }

    /// Lay the elements of `faces` along the fields, on the curve nodes they have (the fast method's
    /// round faces, [`super::RoundFaces::Field`]): each face's triangles become its lattice
    /// triangulation's, for the matching to pair. How many faces were; a face the lattice does not
    /// take keeps its triangles.
    pub(super) fn lay_field(&mut self, faces: &std::collections::BTreeSet<u32>) -> Result<usize> {
        fieldcraft_model::progress::stage("shell: field-aligned faces", None, "");
        let h = self.size;
        let edges = edge_list(&self.tris);
        let curve_of = self.curve_edge_map(&edges, &edge_groups(&edges));
        // The fields of these faces alone: every curve round them is a hard isoline, so nothing
        // beyond it reaches them.
        let list: Vec<usize> = (0..self.tris.len()).filter(|&t| self.face.get(t).is_some_and(|f| faces.contains(f))).collect();
        let mut local: BTreeMap<u32, u32> = BTreeMap::new();
        let mut verts: Vec<u32> = list.iter().filter_map(|&t| self.tris.get(t)).flatten().copied().collect();
        verts.sort_unstable();
        verts.dedup();
        for (i, &v) in verts.iter().enumerate() {
            local.insert(v, index(i)?);
        }
        let at = |v: u32| local.get(&v).copied().unwrap_or(0);
        let points: Vec<P> = verts.iter().map(|&v| self.pt(v)).collect();
        let tris: Vec<[u32; 3]> = list.iter().filter_map(|&t| self.tris.get(t)).map(|t| t.map(at)).collect();
        // A curve's nodes are lattice points only where they stand about a size apart: rows meet
        // the others where they come.
        let mut spaced: BTreeMap<u32, bool> = BTreeMap::new();
        let mut field_curves: Vec<(u32, u32, u32)> = Vec::new();
        for (&(a, b), c) in curve_of.iter().filter(|((a, b), _)| local.contains_key(a) && local.contains_key(b)) {
            let l = dist(self.pt(a), self.pt(b)) / h;
            for v in [a, b] {
                *spaced.entry(at(v)).or_insert(true) &= (super::COLLAPSE_BELOW..=super::SPLIT_ABOVE).contains(&l);
            }
            field_curves.push((at(a).min(at(b)), at(a).max(at(b)), c.unwrap_or(u32::MAX)));
        }
        field_curves.sort_unstable();
        let corners: Vec<u32> = Vec::new();
        let nodes: Vec<u32> = spaced.into_iter().filter(|(_, s)| *s).map(|(v, _)| v).collect();
        let options = FieldOptions { max_elements: self.max_elements.max(points.len()), ..FieldOptions::default() };
        let input = FieldInput { points: &points, triangles: &tris, curve_edges: &field_curves, corners: &corners, nodes: &nodes };
        let f = fields_on(&input, &options, h, || Ok(None))?;
        let mut laid: BTreeMap<u32, FaceMesh> = BTreeMap::new();
        // The mesh's triangles with the faces laid so far: each budget is what the others leave.
        let mut total = self.tris.len();
        // One face at a time: its new nodes are numbered from the points there are.
        for &face in faces {
            fieldcraft_model::progress::check()?;
            let own: Vec<usize> = (0..self.tris.len()).filter(|&t| self.face.get(t) == Some(&face)).collect();
            let singular: Vec<bool> = {
                let mut s = vec![false; self.tris.len()];
                for &t in &own {
                    if let (Some(x), Some(tri)) = (s.get_mut(t), self.tris.get(t)) {
                        *x = f.cross.quarter_turns(tri.map(at)) != 0;
                    }
                }
                s
            };
            let fields = FaceFields { fields: &f, points: &points, local: Some(&local) };
            let others = total.saturating_sub(own.len());
            let budget = self.max_elements.saturating_sub(others);
            if let Some(m) = self.lattice_face(face, &own, &fields, &singular, &curve_of, budget)? {
                total = others + m.triangles.len();
                for &p in &m.nodes {
                    self.points.push(p);
                    self.place.push(Place::Face(face));
                }
                laid.insert(face, m);
            }
        }
        let (tris, tags) = (std::mem::take(&mut self.tris), std::mem::take(&mut self.face));
        for (tri, face) in tris.into_iter().zip(tags) {
            if !laid.contains_key(&face) {
                self.tris.push(tri);
                self.face.push(face);
            }
        }
        for (face, m) in &laid {
            self.face.extend(std::iter::repeat_n(*face, m.triangles.len()));
            self.tris.extend(&m.triangles);
        }
        Ok(laid.len())
    }

    /// One face's lattice triangulation, or `None` when the face keeps its own triangles (it
    /// cannot be flattened, its boundary is not loops the chart takes, its triangulation fails or
    /// would take more than `budget` triangles, or an element of it fails the exact check;
    /// [`soft`], [`within_budget`]).
    fn lattice_face(
        &self,
        face: u32,
        list: &[usize],
        f: &FaceFields,
        singular: &[bool],
        curve_of: &CurveOf,
        budget: usize,
    ) -> Result<Option<FaceMesh>> {
        let h = self.size;
        let base = index(self.points.len())?;
        // The face's own numbering: its vertices ascending.
        let mut verts: Vec<u32> = list.iter().filter_map(|&t| self.tris.get(t)).flatten().copied().collect();
        verts.sort_unstable();
        verts.dedup();
        let local = |v: u32| verts.binary_search(&v).ok().and_then(|i| u32::try_from(i).ok());
        let points: Vec<P> = verts.iter().map(|&v| self.pt(v)).collect();
        let mut triangles = Vec::with_capacity(list.len());
        for &t in list {
            let Some(tri) = self.tris.get(t) else { continue };
            let (Some(a), Some(b), Some(c)) = (local(tri[0]), local(tri[1]), local(tri[2])) else { continue };
            triangles.push([a, b, c]);
        }
        // A face the chart cannot flatten (a whole tube), or too large for it, keeps its triangles.
        let curved = CurvedFace { points: &points, triangles: &triangles, surface: None };
        let Some(chart) = within_budget(Chart::new(&curved))? else { return Ok(None) };
        let is_curve = |a: u32, b: u32| match (verts.get(a as usize), verts.get(b as usize)) {
            (Some(&ga), Some(&gb)) => curve_of.contains_key(&(ga.min(gb), ga.max(gb))),
            _ => false,
        };
        let Some(loops) = boundary_loops(&triangles, verts.len(), is_curve) else { return Ok(None) };
        // A node inside the face that another face holds too (the two touch there, with no curve
        // between them) must stay: a triangulation of the boundary and the lattice would drop it
        // and take the faces apart.
        let mut on_loop = vec![false; verts.len()];
        for &v in loops.iter().flatten() {
            if let Some(on) = on_loop.get_mut(v as usize) {
                *on = true;
            }
        }
        if verts.iter().zip(&on_loop).any(|(&v, on)| !on && self.place_of(v) != Place::Face(face)) {
            return Ok(None);
        }
        let uv_loops: Vec<Vec<[f64; 2]>> = loops
            .iter()
            .map(|l| l.iter().map(|&v| chart.vertex(v).ok_or_else(|| Error::Failed("a boundary node has no place in the chart".into()))).collect())
            .collect::<Result<_>>()?;
        // Loops the planar domain refuses (they cross in the chart, or are past its limits) keep
        // the face's triangles.
        let Some(region) = within_budget(domain::region(&uv_loops))? else { return Ok(None) };
        // Region point k is the k-th boundary node of the loops in the order given.
        let boundary: Vec<u32> = loops.concat().iter().filter_map(|&v| verts.get(v as usize).copied()).collect();
        if boundary.len() != region.pts.len() {
            return Err(Error::Failed("the face's boundary lost a node".into()));
        }

        // Lattice points, in the triangles' order, each with its place in the chart; per triangle
        // its lattice coordinates where they map it (for a gap's lattice point), and the places of
        // those that fold.
        let mut candidates: Vec<Candidate> = Vec::new();
        let mut coordinates: Vec<Option<[[f64; 2]; 3]>> = vec![None; triangles.len()];
        let mut torn: Vec<P> = Vec::new();
        for (i, (&t, local_tri)) in list.iter().zip(&triangles).enumerate() {
            if i.is_multiple_of(super::GRAIN) {
                fieldcraft_model::progress::check()?;
            }
            if singular.get(t).copied().unwrap_or(true) {
                continue;
            }
            let Some(&tri) = self.tris.get(t) else { continue };
            let Some(lc) = f.triangle_coordinates(tri) else { continue };
            let x = tri.map(|v| self.pt(v));
            let [Some(qa), Some(qb), Some(qc)] = local_tri.map(|v| chart.vertex(v)) else {
                return Err(Error::Failed("a node of the face has no place in the chart".into()));
            };
            let uv = [qa, qb, qc];
            if lattice_points(lc, x, uv, h, tri, &mut candidates) {
                if let Some(slot) = coordinates.get_mut(i) {
                    *slot = Some(lc);
                }
            } else {
                torn.push(exact::centroid(x));
            }
        }

        // The boundary, for the clearance from it.
        let mut segments: Grid = Grid::new(h);
        let segs: Vec<(P, P)> = loops
            .iter()
            .flat_map(|l| (0..l.len()).map(move |i| (l[i], l[(i + 1) % l.len()])))
            .filter_map(|(a, b)| Some((*points.get(a as usize)?, *points.get(b as usize)?)))
            .collect();
        // A boundary more steps long than elements are allowed is not one to mesh at this size.
        let mut room = self.max_elements.saturating_add(segs.len());
        for (k, &(a, b)) in segs.iter().enumerate() {
            if !segments.insert_segment(a, b, k, &mut room)? {
                return Ok(None);
            }
        }
        let gap = CLEARANCE * h;
        // Whether `p` is within the clearance of the boundary, and of one of its nodes: that
        // node's own lattice point (the boundary's row, which the curve nodes are), nearer it than
        // halfway to the next.
        let near_boundary = |p: P| {
            let (mut near, mut on_node) = (false, false);
            for (a, b) in segments.near(p).filter_map(|k| segs.get(k)) {
                near |= dist(p, closest_on_segment(p, *a, *b)) < gap;
                on_node |= dist(p, *a) < gap || dist(p, *b) < gap;
            }
            (near, on_node)
        };

        // Candidates within the clearance of each other are one lattice point, at their mean
        // (Jakob et al. 2015: the extraction merges the points the position field puts at one
        // lattice point), each joining the cluster whose mean is nearest, ties to the first made.
        // A cluster is indexed at every cube its mean has been in, so the cubes around a candidate
        // (within the size of it) reach every cluster whose mean is within the clearance.
        let mut dropped: Vec<P> = Vec::new();
        let mut cluster_grid = Grid::new(h);
        let mut clusters: Vec<Cluster> = Vec::new();
        for (i, c) in candidates.into_iter().enumerate() {
            if i.is_multiple_of(super::GRAIN) {
                fieldcraft_model::progress::check()?;
            }
            match near_boundary(c.p) {
                (true, false) => {
                    dropped.push(c.p);
                    continue;
                }
                (true, true) => continue,
                _ => {}
            }
            let mut best: Option<(f64, usize)> = None;
            for k in cluster_grid.near(c.p) {
                let Some(cl) = clusters.get(k) else { continue };
                let d = dist(c.p, cl.mean());
                if d < gap && best.is_none_or(|(e, j)| d < e || (d == e && k < j)) {
                    best = Some((d, k));
                }
            }
            match best.and_then(|(_, k)| Some(k).zip(clusters.get_mut(k))) {
                Some((k, cl)) => {
                    let before = cluster_grid.key(cl.mean());
                    cl.p = add(cl.p, c.p);
                    cl.uv = [cl.uv[0] + c.uv[0], cl.uv[1] + c.uv[1]];
                    cl.count += 1;
                    for (j, v) in cl.first.iter().enumerate() {
                        if !c.from.contains(v) {
                            cl.common &= !(1 << j);
                        }
                    }
                    // The mean moved into another cube: the cluster is found from there too.
                    let mean = cl.mean();
                    if cluster_grid.key(mean) != before {
                        cluster_grid.insert_box(mean, mean, k);
                    }
                }
                None => {
                    cluster_grid.insert_box(c.p, c.p, clusters.len());
                    clusters.push(Cluster { p: c.p, uv: c.uv, count: 1, first: c.from, common: 0b111 });
                }
            }
        }

        // The exact triangulation in the chart: boundary nodes, lattice points, then gaps refined.
        // Its triangles inside the face stay within the budget; those outside it, between the
        // boundary and the super-triangle, are storage: the boundary's triangulation has the
        // super-triangle and two more per node, inside and outside together.
        let storage = region.pts.len().saturating_mul(2).saturating_add(1).saturating_add(budget);
        // A triangulation that fails (a chart too distorted for it) keeps the face's triangles.
        let Some(mut cdt) = within_budget(Cdt::build(&region, storage))? else { return Ok(None) };
        cdt.limit_inside(budget);
        // The origin of each point that went in, in order.
        let mut inserted: Vec<Origin> = Vec::new();
        for (i, cl) in clusters.iter().enumerate() {
            if i.is_multiple_of(super::GRAIN) {
                fieldcraft_model::progress::check()?;
            }
            let p = cl.mean();
            // The mean of points that each clear the boundary may not.
            if cl.count > 1 && near_boundary(p).0 {
                dropped.push(p);
                continue;
            }
            let uv = cl.mean_uv();
            // The chart's scale turns the kept points' distance on the face into its lengths.
            let Some((_, s)) = soft(chart.to_face(uv))? else { return Ok(None) };
            match within_budget(cdt.insert_point(uv, CROWDED * CLEARANCE * h * s))? {
                Some(true) => inserted.push(if cl.merged() { Origin::Merged } else { Origin::Lattice }),
                Some(false) => dropped.push(p),
                None => return Ok(None),
            }
        }
        let lattice_points = inserted.len();
        let merged_points = inserted.iter().filter(|o| **o == Origin::Merged).count();

        // A gap's lattice point: the position field rounded where the gap is, through the size's
        // triangle there (the one the gap's place is least outside of), its lattice coordinates
        // extended linearly by the cell or so to the point. None in a triangle whose lattice folds.
        let lattice_point_at = |c: [f64; 2]| -> Option<[f64; 2]> {
            let (t, l) = chart.locate(c).ok()?;
            let lc = coordinates.get(t).copied().flatten()?;
            let [Some(a), Some(b), Some(d)] = triangles.get(t)?.map(|v| chart.vertex(v)) else { return None };
            let at = combine(lc, l);
            let q = combine([a, b, d], barycentric(lc, [at[0].round(), at[1].round()])?);
            (q[0].is_finite() && q[1].is_finite()).then_some(q)
        };
        let failure: std::cell::RefCell<Option<Error>> = std::cell::RefCell::new(None);
        // The size where refinement asks; a cancel or a point off the chart stops it (NaN) and
        // is reported after.
        let size = |q: [f64; 3]| -> f64 {
            if let Err(e) = fieldcraft_model::progress::check() {
                failure.borrow_mut().get_or_insert(e.into());
                return f64::NAN;
            }
            match chart.to_face([q[0], q[1]]) {
                Ok((_, s)) => h * s,
                Err(e) => {
                    failure.borrow_mut().get_or_insert(e);
                    f64::NAN
                }
            }
        };
        // A gap's point keeps the clearance from the boundary that the lattice's points keep.
        let clear = |p: &crate::predicates::Point2, _: f64| chart.to_face(p.coords()).is_ok_and(|(q, _)| !near_boundary(q).0);
        let refined = cdt.fill_gaps(&size, &clear, &lattice_point_at);
        if let Some(e) = failure.into_inner() {
            soft::<()>(Err(e))?;
            return Ok(None);
        }
        let Some(filled) = within_budget(refined)? else { return Ok(None) };
        let tri = cdt.into_triangulation();

        // Region points are the boundary nodes; the points after them are new nodes, numbered
        // from `base` in the order the triangles meet them. The k-th point inserted is a lattice
        // point, then the gaps' points.
        let n = region.pts.len();
        let origin_of = |v: usize| -> Origin {
            let k = tri.inserted.get(v).copied().flatten().map_or(usize::MAX, |k| k as usize);
            inserted.get(k).copied().unwrap_or(Origin::Steiner)
        };
        let mut new_id: Vec<u32> = vec![u32::MAX; tri.pts.len().saturating_sub(n)];
        let mut nodes: Vec<P> = Vec::new();
        let mut origin: Vec<Origin> = Vec::new();
        let mut out = Vec::with_capacity(tri.tris.len());
        for (i, t) in tri.tris.iter().enumerate() {
            if i.is_multiple_of(super::GRAIN) {
                fieldcraft_model::progress::check()?;
            }
            let mut g = [0u32; 3];
            for (slot, &v) in g.iter_mut().zip(t) {
                *slot = if (v as usize) < n {
                    *boundary.get(v as usize).ok_or_else(|| Error::Failed("a boundary node out of range".into()))?
                } else {
                    let slot = new_id.get_mut(v as usize - n).ok_or_else(|| Error::Failed("a node out of range".into()))?;
                    if *slot == u32::MAX {
                        let q = tri.pts.get(v as usize).copied().ok_or_else(|| Error::Failed("a node out of range".into()))?;
                        let (p, _) = chart.to_face(q)?;
                        *slot = base.checked_add(index(nodes.len())?).ok_or_else(|| Error::Limit("too many nodes".into()))?;
                        nodes.push(self.on_geometry(Place::Face(face), p));
                        origin.push(origin_of(v as usize));
                    }
                    *slot
                };
            }
            out.push(g);
        }
        let count = |kind: Fill| filled.iter().filter(|f| **f == kind).count();
        let (filled_points, circumcentres, centroids) = (count(Fill::Lattice), count(Fill::Circumcentre), count(Fill::Centroid));
        // Every triangle faces its face, exactly; else the face keeps its own triangles.
        let pt = |v: u32| -> P { if v < base { self.pt(v) } else { nodes.get((v - base) as usize).copied().unwrap_or([0.0; 3]) } };
        for (i, t) in out.iter().enumerate() {
            if i.is_multiple_of(super::GRAIN) {
                fieldcraft_model::progress::check()?;
            }
            if self.facing_face(t.map(pt), face) != Some(Sign::Positive) {
                return Ok(None);
            }
        }
        Ok(Some(FaceMesh { nodes, origin, triangles: out, lattice_points, merged_points, filled_points, circumcentres, centroids, dropped, torn }))
    }

    /// Pair the triangles into quadrilaterals inside each face, repair the pairing where
    /// triangles are left ([`super::repair`]), sort those left by cause, then check, measure and
    /// number the mesh: quadrilaterals first, then the triangles left.
    fn pair_and_finish(mut self, curve_of: &CurveOf, mut report: LatticeReport, causes: &Causes) -> Result<ShellMesh> {
        fieldcraft_model::progress::check()?;
        let edges = edge_list(&self.tris);
        let groups = edge_groups(&edges);
        let (mut pairing, floor) = self.greedy_pairing(&edges, &groups, MIN_QUAD_QUALITY)?;
        let (repaired, nbr) = self.repair_pairing(&mut pairing, &edges, &groups, floor)?;
        (report.repaired, report.flips, report.repair_stopped) = (repaired.pairs, repaired.flips, repaired.stopped);
        (report.moved, report.move_stopped) = self.pair_by_moving(&mut pairing, &nbr, MIN_QUAD_QUALITY, super::repair::MAX_MOVE_TRIES)?;
        let (pairs, used) = (pairing.pairs(), pairing.used());
        report.leftover = self.classify_leftovers(&used, &nbr, causes)?;
        fieldcraft_model::progress::check()?;
        // Quadrilaterals in the order of their first triangle, then the triangles left in theirs.
        let mut chosen: Vec<(u32, [u32; 4])> = pairs.iter().map(|&(t1, t2, quad)| (t1.min(t2), quad)).collect();
        chosen.sort_unstable_by_key(|c| c.0);
        let quad_face: Vec<u32> = chosen.iter().map(|&(t, _)| self.face.get(t as usize).copied().unwrap_or(0)).collect();
        let quads: Vec<[u32; 4]> = chosen.iter().map(|c| c.1).collect();
        let (mut tris, mut tri_face) = (Vec::new(), Vec::new());
        for (t, tri) in self.tris.iter().enumerate() {
            if !used.get(t).copied().unwrap_or(false) {
                tris.push(*tri);
                tri_face.push(self.face.get(t).copied().unwrap_or(0));
            }
        }
        self.tris = tris;
        self.face = tri_face;
        // The triangles left face their faces, exactly (those of the lattice were checked per
        // face; those of a face that kept its own were not).
        self.check_facing()?;
        fieldcraft_model::progress::check()?;

        // Element edges on curves: element k counts the quadrilaterals first.
        let tris = std::mem::take(&mut self.tris);
        let elements = || quads.iter().map(|q| q.as_slice()).chain(tris.iter().map(|t| t.as_slice()));
        let mut curve_edges: Vec<(u32, u8, u32)> = Vec::new();
        for (e, corners) in elements().enumerate() {
            if e.is_multiple_of(super::GRAIN) {
                fieldcraft_model::progress::check()?;
            }
            let n = corners.len();
            for k in 0..n {
                let (a, b) = (corners[k], corners[(k + 1) % n]);
                if let Some(Some(c)) = curve_of.get(&(a.min(b), a.max(b))) {
                    curve_edges.push((index(e)?, k as u8 + 1, *c));
                }
            }
        }
        curve_edges.sort_unstable();
        self.measure(elements())?;
        self.tris = tris;
        self.report.recombined = quads.len();
        self.report.lattice = Some(report);

        // Drop the nodes no element uses (the size's interior nodes of faces the lattice meshed).
        let mut used_node = vec![false; self.points.len()];
        for &v in quads.iter().flatten().chain(self.tris.iter().flatten()) {
            if let Some(u) = used_node.get_mut(v as usize) {
                *u = true;
            }
        }
        let mut new = vec![u32::MAX; self.points.len()];
        let mut points = Vec::new();
        for (v, &u) in used_node.iter().enumerate() {
            if u {
                if let Some(slot) = new.get_mut(v) {
                    *slot = index(points.len())?;
                }
                points.push(self.pt(v as u32));
            }
        }
        let renumber = |v: u32| new.get(v as usize).copied().unwrap_or(v);
        let triangles: Vec<[u32; 3]> = self.tris.iter().map(|t| t.map(renumber)).collect();
        let quads: Vec<[u32; 4]> = quads.iter().map(|q| q.map(renumber)).collect();
        // A cancel during any step above, the renumbering included, still stops the mesh.
        fieldcraft_model::progress::check()?;
        Ok(ShellMesh {
            points,
            triangles,
            tri_face: self.face,
            quads,
            quad_face,
            curves: self.curves,
            curve_edges,
            tri_mids: Vec::new(),
            quad_mids: Vec::new(),
            report: self.report,
        })
    }
}

impl Work<'_> {
    /// The triangles `used` leaves, counted by cause ([`Leftover`]); `nbr` gives the triangles
    /// they may pair with, across each edge.
    fn classify_leftovers(&self, used: &[bool], nbr: &[[u32; 3]], causes: &Causes) -> Result<Leftover> {
        let reach = NEXT_TO * self.size;
        let grid_of = |places: &[P]| {
            let mut g = Grid::new(reach);
            for (k, &p) in places.iter().enumerate() {
                g.insert_box(p, p, k);
            }
            g
        };
        let (singular, dropped) = (grid_of(&causes.singular), grid_of(&causes.dropped));
        // The grid's cubes are `reach` wide, so the 27 around a point hold all within it.
        let near = |g: &Grid, places: &[P], c: P| g.near(c).any(|k| places.get(k).is_some_and(|&p| dist(p, c) <= reach));
        let left = |u: u32| u != u32::MAX && !used.get(u as usize).copied().unwrap_or(true);
        let origin = |v: u32| causes.origin.get(v as usize).copied().unwrap_or(Origin::Size);
        let mut out = Leftover::default();
        for (i, (t, &u)) in self.tris.iter().zip(used).enumerate() {
            if i.is_multiple_of(super::GRAIN) {
                fieldcraft_model::progress::check()?;
            }
            if u {
                continue;
            }
            let c = exact::centroid(t.map(|v| self.pt(v)));
            if near(&singular, &causes.singular, c) {
                out.singular += 1;
            } else if t.iter().any(|&v| origin(v) == Origin::Steiner) {
                out.steiner += 1;
            } else if t.iter().any(|&v| origin(v) == Origin::Merged) || near(&dropped, &causes.dropped, c) {
                out.merged += 1;
            } else if nbr.get(i).is_some_and(|n| n.iter().any(|&u| left(u))) {
                out.adjacent += 1;
            } else {
                out.other += 1;
            }
        }
        Ok(out)
    }
}

/// A step whose failure means only that this face keeps its own triangles: `None` for the
/// errors of geometry the method cannot take (a face that cannot be flattened, loops that cross,
/// a triangulation that fails); limits, cancelling and every other error stop the mesh.
fn soft<T>(r: Result<T>) -> Result<Option<T>> {
    match r {
        Ok(x) => Ok(Some(x)),
        Err(e) if matches!(e.kind(), Some(Kind::Failed | Kind::Unsupported | Kind::Invalid)) => Ok(None),
        Err(e) => Err(e),
    }
}

/// The field method's pairing and measures.
impl Work<'_> {
    /// The quadrilateral of triangles `t1` and `t2` across their edge `a`–`b` and its quality
    /// (the smallest corner scaled Jacobian), when `keep` accepts that and every corner turns left
    /// exactly. Two triangles wound the same way along the edge are no pair: the quadrilateral
    /// would turn the second over.
    pub(super) fn quad_of(&self, t1: u32, t2: u32, a: u32, b: u32, keep: &impl Fn(f64) -> bool) -> Result<Option<(f64, [u32; 4])>> {
        let Some(quad) = self.pair_corners(t1, t2, a, b) else { return Ok(None) };
        let f = self.face.get(t1 as usize).copied().unwrap_or(0);
        let Some(n) = self.quad_normal(quad, f) else { return Ok(None) };
        let q = self.quad_quality(quad, n);
        Ok((keep(q) && self.quad_valid(quad, n)?).then_some((q, quad)))
    }

    /// The corners of the quadrilateral of triangles `t1` and `t2` across their edge `a`–`b`, in
    /// their turning order, whatever its shape; `None` when they do not share that edge wound
    /// opposite ways (the quadrilateral would turn the second over).
    pub(super) fn pair_corners(&self, t1: u32, t2: u32, a: u32, b: u32) -> Option<[u32; 4]> {
        let (x, y) = (self.tris.get(t1 as usize)?, self.tris.get(t2 as usize)?);
        // Turn the first triangle to run u → v → c1 along the shared edge; the second runs
        // v → u → c2, and the quadrilateral u, c2, v, c1 keeps both orientations.
        let k = (0..3).find(|&k| (x[k] == a && x[(k + 1) % 3] == b) || (x[k] == b && x[(k + 1) % 3] == a))?;
        let (u, v, c1) = (x[k], x[(k + 1) % 3], x[(k + 2) % 3]);
        let c2 = (0..3).find(|&k| y[k] == v && y[(k + 1) % 3] == u).map(|k| y[(k + 2) % 3])?;
        Some([u, c2, v, c1])
    }

    /// Greedy recombination: every edge inside a face whose two triangles make a quadrilateral
    /// of quality `keep` accepts and whose corners all turn left exactly, best first (ties by
    /// edge), each triangle used once (the default method pairs by Blossom-Quad's matching,
    /// [`Work::recombine`]). The pairs `(t1, t2, quad, quality)` in the order taken, and which
    /// triangles they use.
    pub(super) fn pair_triangles(
        &self,
        edges: &[(u32, u32, u32)],
        groups: &[(u32, u32, std::ops::Range<usize>)],
        keep: impl Fn(f64) -> bool,
    ) -> Result<(Vec<(u32, u32, [u32; 4], f64)>, Vec<bool>)> {
        let mut candidates: Vec<(f64, u32, u32, u32, u32, [u32; 4])> = Vec::new();
        for (i, (a, b, r)) in groups.iter().enumerate() {
            if i.is_multiple_of(super::GRAIN) {
                fieldcraft_model::progress::check()?;
            }
            let Some(group) = edges.get(r.clone()) else { continue };
            if self.is_curve_edge(group) {
                continue;
            }
            let (Some(&(_, _, t1)), Some(&(_, _, t2))) = (group.first(), group.get(1)) else { continue };
            if let Some((q, quad)) = self.quad_of(t1, t2, *a, *b, &keep)? {
                candidates.push((q, *a, *b, t1, t2, quad));
            }
        }
        candidates.sort_by(|x, y| y.0.total_cmp(&x.0).then((x.1, x.2).cmp(&(y.1, y.2))));
        let mut used = vec![false; self.tris.len()];
        let mut pairs = Vec::new();
        for &(q, _, _, t1, t2, quad) in &candidates {
            let (i, j) = (t1 as usize, t2 as usize);
            if used.get(i).copied().unwrap_or(true) || used.get(j).copied().unwrap_or(true) {
                continue;
            }
            used[i] = true;
            used[j] = true;
            pairs.push((t1, t2, quad, q));
        }
        Ok((pairs, used))
    }

    /// The report's angles (smallest and largest corner angle, elements with one below
    /// [`super::POOR_ANGLE`]) and edge counts (free, junction) over elements of any corner count.
    /// A quadrilateral's angles are quality's (a reflex corner reads over 180°), so the report
    /// agrees with the reply's spread and with mesh.quality.
    pub(super) fn measure<'a>(&mut self, elements: impl Iterator<Item = &'a [u32]>) -> Result<()> {
        let (mut lo, mut hi, mut poor) = (360.0f64, 0.0f64, 0usize);
        let mut keys: Vec<(u32, u32)> = Vec::new();
        for (e, corners) in elements.enumerate() {
            if e.is_multiple_of(super::GRAIN) {
                fieldcraft_model::progress::check()?;
            }
            let n = corners.len();
            let mut x = [[0.0; 3]; 4];
            for (slot, &v) in x.iter_mut().zip(corners) {
                *slot = self.pt(v);
            }
            let quad = (n == 4).then(|| crate::quality::shape::quad_corner_angles(x));
            let mut least = 360.0f64;
            for k in 0..n.min(4) {
                let (a, b) = (corners[k], corners[(k + 1) % n]);
                keys.push((a.min(b), a.max(b)));
                let angle = match quad {
                    Some(angles) => angles[k],
                    None => crate::vec3::angle_deg(sub(x[(k + 1) % n], x[k]), sub(x[(k + n - 1) % n], x[k])),
                };
                least = least.min(angle);
                lo = lo.min(angle);
                hi = hi.max(angle);
            }
            if least < super::POOR_ANGLE {
                poor += 1;
            }
        }
        keys.sort_unstable();
        let (mut free, mut junction) = (0usize, 0usize);
        for run in keys.chunk_by(|x, y| x == y) {
            match run.len() {
                1 => free += 1,
                n if n > 2 => junction += 1,
                _ => {}
            }
        }
        self.report.free_edges = free;
        self.report.junction_edges = junction;
        self.report.min_angle = lo;
        self.report.max_angle = hi;
        self.report.poor = poor;
        // The last long step of the field method: a cancel during it still stops the mesh.
        fieldcraft_model::progress::check()?;
        Ok(())
    }
}

/// [`soft`] for a step with a limit of its own on the one face (the chart's points and
/// iterations, the boundary's checks, the triangles the budget leaves): past it too the face
/// keeps its own triangles, which fit. Cancelling still stops the mesh.
fn within_budget<T>(r: Result<T>) -> Result<Option<T>> {
    match r {
        Err(e) if e.kind() == Some(Kind::Limit) => Ok(None),
        r => soft(r),
    }
}

/// The boundary of a face's `triangles` (on vertices `0..n`): its edges whose reverse no triangle
/// has, chained into loops, each started at its smallest vertex. `None` when the boundary
/// touches itself or does not close, or when an edge inside the face is a curve edge
/// (`is_curve`: a curve inside the face, an imprint).
fn boundary_loops(triangles: &[[u32; 3]], n: usize, is_curve: impl Fn(u32, u32) -> bool) -> Option<Vec<Vec<u32>>> {
    const NONE: u32 = u32::MAX;
    let mut directed: Vec<(u32, u32)> = triangles.iter().flat_map(|t| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])]).collect();
    directed.sort_unstable();
    let mut next = vec![NONE; n];
    let mut count = 0usize;
    for &(a, b) in &directed {
        if directed.binary_search(&(b, a)).is_err() {
            let slot = next.get_mut(a as usize)?;
            if *slot != NONE {
                return None;
            }
            *slot = b;
            count += 1;
        } else if is_curve(a, b) {
            return None;
        }
    }
    let mut loops: Vec<Vec<u32>> = Vec::new();
    let mut seen = vec![false; n];
    for start in 0..n {
        if next.get(start).copied() == Some(NONE) || seen.get(start).copied().unwrap_or(true) {
            continue;
        }
        let start = u32::try_from(start).ok()?;
        let mut l = vec![start];
        *seen.get_mut(start as usize)? = true;
        let mut v = start;
        for _ in 0..count {
            let w = next.get(v as usize).copied().filter(|&w| w != NONE)?;
            if w == start {
                break;
            }
            let s = seen.get_mut(w as usize)?;
            if *s {
                return None;
            }
            *s = true;
            l.push(w);
            v = w;
        }
        if next.get(v as usize).copied() != Some(start) {
            return None;
        }
        loops.push(l);
    }
    (!loops.is_empty()).then_some(loops)
}

/// The point of triangle `w` with barycentric coordinates `l`.
fn combine(w: [[f64; 2]; 3], l: [f64; 3]) -> [f64; 2] {
    [l[0] * w[0][0] + l[1] * w[1][0] + l[2] * w[2][0], l[0] * w[0][1] + l[1] * w[1][1] + l[2] * w[2][1]]
}

/// The lattice points in one triangle `from` of the size's mesh: its corners' lattice coordinates
/// `lc`, its points `x` and its places in the chart `uv`; each integer point inside, by its
/// barycentric coordinates there, pushed in row order. False, with none, for a triangle whose
/// coordinates fold or whose area in cells is far from its 3D area's (the lattice tears inside
/// it: a singularity of the position field).
fn lattice_points(lc: [[f64; 2]; 3], x: [P; 3], uv: [[f64; 2]; 3], h: f64, from: [u32; 3], out: &mut Vec<Candidate>) -> bool {
    let [a, b, c] = lc;
    let det = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    let area = 0.5 * norm(cross(sub(x[1], x[0]), sub(x[2], x[0]))) / (h * h);
    // Folded or flat, exactly; the rounded determinant only measures the area.
    if !matches!(orient2d_finite(a, b, c), Ok(Sign::Positive)) || !(det > 0.0 && 0.5 * det <= AREA_RATIO * area && AREA_RATIO * 0.5 * det >= area) {
        return false;
    }
    let lo = [a[0].min(b[0]).min(c[0]).ceil(), a[1].min(b[1]).min(c[1]).ceil()];
    let hi = [a[0].max(b[0]).max(c[0]).floor(), a[1].max(b[1]).max(c[1]).floor()];
    if !(lo[0].is_finite() && lo[1].is_finite() && hi[0].is_finite() && hi[1].is_finite()) {
        return false;
    }
    let (i0, i1, j0, j1) = (lo[0] as i64, hi[0] as i64, lo[1] as i64, hi[1] as i64);
    // No whole column or row: no points, however many of the other it spans (the cap below
    // would count none).
    if i0 > i1 || j0 > j1 {
        return true;
    }
    let count = |lo: i64, hi: i64| hi.saturating_sub(lo).saturating_add(1);
    if count(i0, i1).saturating_mul(count(j0, j1)) > MAX_CELLS_PER_TRIANGLE {
        return false;
    }
    for j in j0..=j1 {
        for i in i0..=i1 {
            let Some([l0, l1, l2]) = barycentric(lc, [i as f64, j as f64]) else { continue };
            if l0 < -INSIDE || l1 < -INSIDE || l2 < -INSIDE {
                continue;
            }
            let p = add(add(scale(x[0], l0), scale(x[1], l1)), scale(x[2], l2));
            out.push(Candidate { p, uv: combine(uv, [l0, l1, l2]), from });
        }
    }
    true
}

/// Items in cubes of a fixed size (sorted, so a query visits them in a fixed order).
pub(super) struct Grid {
    cell: f64,
    items: BTreeMap<[i64; 3], Vec<usize>>,
}

impl Grid {
    pub(super) fn new(cell: f64) -> Grid {
        Grid { cell, items: BTreeMap::new() }
    }

    fn key(&self, p: P) -> [i64; 3] {
        p.map(|x| (x / self.cell).floor() as i64)
    }

    /// Put item `k` in every cube its box from `a` to `b` touches; false when that is more than
    /// a few cubes (an item far larger than the cell).
    pub(super) fn insert_box(&mut self, a: P, b: P, k: usize) -> bool {
        let (lo, hi) = (self.key(std::array::from_fn(|i| a[i].min(b[i]))), self.key(std::array::from_fn(|i| a[i].max(b[i]))));
        let span: i64 = (0..3).map(|i| hi[i].saturating_sub(lo[i]).saturating_add(1)).fold(1i64, |s, x| s.saturating_mul(x));
        if !(1..=64).contains(&span) {
            return false;
        }
        for x in lo[0]..=hi[0] {
            for y in lo[1]..=hi[1] {
                for z in lo[2]..=hi[2] {
                    self.items.entry([x, y, z]).or_default().push(k);
                }
            }
        }
        true
    }

    /// Put item `k` in the cubes along the segment from `a` to `b`, in pieces no longer than a
    /// cube, each taken from `room`; false when it has fewer left.
    pub(super) fn insert_segment(&mut self, a: P, b: P, k: usize, room: &mut usize) -> Result<bool> {
        let pieces = (dist(a, b) / self.cell).ceil().max(1.0);
        if pieces > *room as f64 {
            return Ok(false);
        }
        let n = pieces as usize;
        *room = room.saturating_sub(n);
        let at = |i: usize| add(a, scale(sub(b, a), i as f64 / pieces));
        for i in 0..n {
            if i.is_multiple_of(super::GRAIN) {
                fieldcraft_model::progress::check()?;
            }
            if !self.insert_box(at(i), at(i + 1), k) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The items in the 27 cubes around `p` (each once per cube it is in; a cube at the end of
    /// the index range, where far points saturate, may come up more than once).
    pub(super) fn near(&self, p: P) -> impl Iterator<Item = usize> + '_ {
        let c = self.key(p);
        let at = move |k: usize, d: i64| c[k].saturating_add(d);
        (-1i64..=1)
            .flat_map(move |dx| (-1i64..=1).flat_map(move |dy| (-1i64..=1).map(move |dz| [at(0, dx), at(1, dy), at(2, dz)])))
            .flat_map(move |k| self.items.get(&k).into_iter().flatten().copied())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_face_past_a_limit_of_its_own_falls_back_and_a_cancel_does_not() {
        assert!(matches!(within_budget(Ok(1)), Ok(Some(1))));
        assert!(matches!(within_budget::<()>(Err(Error::Limit("a face of too many points".into()))), Ok(None)));
        assert!(matches!(within_budget::<()>(Err(Error::Failed("a face that folds".into()))), Ok(None)));
        let cancelled = within_budget::<()>(Err(Error::Model(fieldcraft_model::Error::Cancelled)));
        assert!(matches!(cancelled, Err(Error::Model(fieldcraft_model::Error::Cancelled))), "{cancelled:?}");
    }
}
