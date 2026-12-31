//! What a model looks like on screen.
//!
//! Finite elements: the faces nobody shares (the skin of the solid elements, and every shell),
//! the element edges on those faces, line elements and nodes. Faces shared by two solid elements
//! are inside the mesh and are left out, so a model of a million elements draws its surface, not
//! its interior. Higher-order elements (tet10, hex20, tri6, quad8) draw through all their nodes:
//! a face is cut into triangles whose vertices are its corners and mid-side nodes, and each
//! edge is drawn as its two halves through its mid-side node, so the faces, the edges, the
//! feature lines and a highlight all share the same vertices and meet exactly at any zoom.
//! Every element primitive keeps its node labels, so results (displacements, contours) can be
//! drawn on it ([`DisplayMesh::displaced`]).
//!
//! Geometry: triangulated boundary surfaces (tessellated bodies, imported surfaces) added with
//! [`DisplayMesh::add_surface`], drawn with the edges between their faces.
//!
//! The output is deterministic: elements come out in label order, edges sorted.

use fieldcraft_model::{ElementKind, Model};

use crate::pick::{Hit, first_hit, first_hit_of};
use crate::{Aabb3, Vec3};

/// One drawn triangle of an element face.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DisplayTri {
    pub p: [Vec3; 3],
    /// The node labels at the corners.
    pub nodes: [u32; 3],
    /// The face's unit normal, pointing out of its element (a shell's own orientation).
    pub normal: Vec3,
    pub kind: ElementKind,
    /// The element it is a face of, and the face's number (from 1, as
    /// [`ElementKind::faces`] numbers them; a shell's is 1, its top side).
    pub element: u32,
    pub face: u8,
    /// A face of a body drawn as wireframe ([`DisplayMesh::from_model_view`]): the model's view
    /// neither draws nor picks it; a results plot colours it as any other.
    pub wire: bool,
}

impl DisplayTri {
    /// The element face seen looking along `dir`: a shell's top side (1) from in front and its
    /// bottom side (2) from behind; a solid's face as it is.
    pub fn seen_face(&self, dir: Vec3) -> u8 {
        if self.kind.dimension() == 2 && self.normal.dot(dir) > 0.0 { 2 } else { self.face }
    }
}

/// A drawn segment of an element edge: the whole edge of a linear element, a half (corner to
/// mid-side node) of a quadratic one, so edges bend with the faces they bound.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DisplayEdge {
    pub p: [Vec3; 2],
    pub nodes: [u32; 2],
    /// The corner nodes of the element edge it is (part of), lower first.
    pub corners: [u32; 2],
    /// The element edge lies on a geometry edge: a feature line of the mesh.
    pub feature: bool,
    /// An edge of a body drawn as wireframe ([`DisplayMesh::from_model_view`]): its faces are not
    /// drawn, its edges are in every style.
    pub wire: bool,
    /// A wire edge that a shaded body's face also lies along: it is kept once, as the wire
    /// body's, and drawn with the shaded body's edges where those are drawn.
    pub shared: bool,
}

/// A line element.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DisplayLine {
    pub a: Vec3,
    pub b: Vec3,
    pub nodes: [u32; 2],
    pub kind: ElementKind,
    pub element: u32,
}

/// An edge of a beam's extruded section: the nodes whose motion each end follows.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BeamEdge {
    pub p: [Vec3; 2],
    pub nodes: [u32; 2],
}

/// A node.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DisplayNode {
    pub label: u32,
    pub p: Vec3,
}

/// A triangle of a geometry surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfaceTri {
    pub p: [Vec3; 3],
    pub normal: Vec3,
    /// The surface's normal at each corner, for smooth shading of a curved face; `None` shades
    /// it flat with [`SurfaceTri::normal`].
    pub normals: Option<[Vec3; 3]>,
    /// Which surface (body) it belongs to: the order [`DisplayMesh::add_surface`] got them in.
    pub body: u32,
    /// The face of that surface it lies on (its `tri_face` tag; `u32::MAX` when it has none).
    pub face: u32,
}

/// A segment of a geometry surface's B-rep edge (a named design edge), for picking and marking.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfaceCurve {
    pub a: Vec3,
    pub b: Vec3,
    /// The surface (body) it belongs to, as [`SurfaceTri::body`].
    pub body: u32,
    /// The edge's index in that body's tessellation.
    pub edge: u32,
}

/// Display data for a model and its geometry.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct DisplayMesh {
    /// Visible element faces as triangles (quads are split in two).
    pub tris: Vec<DisplayTri>,
    /// Element edges on the visible faces, each once.
    pub edges: Vec<DisplayEdge>,
    /// Line elements (rods, beams).
    pub lines: Vec<DisplayLine>,
    /// Extruded 3D triangles of beam sections along beam elements.
    pub beam_tris: Vec<DisplayTri>,
    /// Extruded 3D edges of beam sections along beam elements.
    pub beam_edges: Vec<BeamEdge>,
    /// Every node, in label order.
    pub nodes: Vec<DisplayNode>,
    /// Geometry surface triangles.
    pub surface_tris: Vec<SurfaceTri>,
    /// Geometry edges: where two faces meet, and open boundaries.
    pub surface_edges: Vec<[Vec3; 2]>,
    /// The surface (body) each of [`DisplayMesh::surface_edges`] belongs to.
    pub surface_edge_bodies: Vec<u32>,
    /// The B-rep edges of the geometry surfaces that have them, segment by segment.
    pub curves: Vec<SurfaceCurve>,
    /// Geometry surfaces (bodies) added.
    pub bodies: u32,
    /// By surface: whether the body has elements. A body without them is drawn as geometry beside
    /// the mesh (the rest of an assembly around the part analysed), and kept in a deformed or
    /// contoured picture. Empty: every surface counts as meshed once there are element faces.
    pub meshed: Vec<bool>,
    /// By surface: the body's own colour (its design's appearance), used when it is drawn beside
    /// the mesh.
    pub colors: Vec<Option<[u8; 3]>>,
    /// Element faces were taken away ([`DisplayMesh::without_elements`]): the geometry they covered stays undrawn.
    pub opened: bool,
    pub bounds: Aabb3,
    /// Bounds of each kind of drawable geometry, cached as the display is built.
    pub mesh_bounds: Aabb3,
    pub node_bounds: Aabb3,
    pub surface_bounds: Vec<Aabb3>,
}

/// The faces drawn of an element, as positions in its node list ([`ElementKind::faces`]: the
/// corners counter-clockwise seen from outside, then the mid-side nodes of quadratic kinds): a
/// solid's faces in their numbering, a shell's top side (face 1).
fn drawn_faces(kind: ElementKind) -> &'static [&'static [usize]] {
    let all = kind.faces();
    if kind.dimension() == 2 { all.get(..1).unwrap_or(&[]) } else { all }
}

/// The straight segments a line element is drawn with, as positions in its node list: end to
/// end, or through the middle node of a quadratic one (ends first, then the middle).
fn line_segments(kind: ElementKind) -> &'static [[usize; 2]] {
    if kind.is_quadratic() { &[[0, 2], [2, 1]] } else { &[[0, 1]] }
}

/// The corners of a face listed with `n` nodes: a quadratic face (tri6, quad8) has as many
/// mid-side nodes as corners.
fn face_corner_count(n: usize) -> usize {
    if n >= 6 { n / 2 } else { n }
}

/// Triangles (positions in the face's boundary ring) that fill a face whose boundary ring has
/// `n` points. A quadratic face's ring alternates corner and mid-side node, and every triangle's
/// vertices are nodes: one triangle cut off at each corner, and the polygon of the mid-side
/// nodes fanned, so the drawn face passes through every node and its sides are the drawn edges.
fn face_triangles(n: usize, quadratic: bool) -> Vec<[usize; 3]> {
    if !quadratic {
        return (1..n.saturating_sub(1)).map(|k| [0, k, k + 1]).collect();
    }
    let mut out: Vec<[usize; 3]> = (0..n).step_by(2).map(|c| [c, c + 1, (c + n - 1) % n]).collect();
    let mids: Vec<usize> = (1..n).step_by(2).collect();
    for k in 1..mids.len().saturating_sub(1) {
        if let (Some(&a), Some(&b), Some(&c)) = (mids.first(), mids.get(k), mids.get(k + 1)) {
            out.push([a, b, c]);
        }
    }
    out
}

/// A face's identity regardless of winding and starting corner: its sorted corner labels, a
/// triangle padded with `u32::MAX`.
fn face_key(e: &[u32], face: &[usize]) -> Option<[u32; 4]> {
    let mut k = [u32::MAX; 4];
    for (slot, &i) in k.iter_mut().zip(face.iter().take(face_corner_count(face.len()))) {
        *slot = *e.get(i)?;
    }
    k.sort_unstable();
    Some(k)
}

type IndexedFace = [u32; 8];
const DISPLAY_LIMIT: &str = "external grid exceeds the display memory budget";

fn reserve_display<T>(output: &mut Vec<T>, n: usize, budget: &mut usize) -> Result<(), &'static str> {
    let bytes = n.checked_mul(size_of::<T>()).ok_or(DISPLAY_LIMIT)?;
    *budget = budget.checked_sub(bytes).ok_or(DISPLAY_LIMIT)?;
    output.try_reserve_exact(n).map_err(|_| DISPLAY_LIMIT)
}

/// Start at the smallest corner ID and walk toward its smaller neighbor, retaining every
/// mid-edge sample in its edge position. Return which direction this face was walked.
fn indexed_face(nodes: &[u32], face: &[usize], canonical: &[u32]) -> Option<(IndexedFace, bool)> {
    let n = face_corner_count(face.len());
    if !matches!((n, face.len()), (3, 3 | 6) | (4, 4 | 8)) {
        return None;
    }
    let id = |i: usize| canonical.get(*nodes.get(*face.get(i)?)? as usize).copied();
    let mut corners = [u32::MAX; 4];
    for (i, slot) in corners.iter_mut().take(n).enumerate() {
        *slot = id(i)?;
    }
    let corners = corners.get(..n)?;
    let (start, _) = corners.iter().enumerate().min_by_key(|(_, id)| *id)?;
    let reversed = corners.get((start + n - 1) % n)? < corners.get((start + 1) % n)?;
    let mut key = [u32::MAX; 8];
    for i in 0..n {
        let current = if reversed { (start + n - i) % n } else { (start + i) % n };
        *key.get_mut(i)? = *corners.get(current)?;
        if face.len() != n {
            let edge = if reversed { (current + n - 1) % n } else { current };
            *key.get_mut(n + i)? = id(n + edge)?;
        }
    }
    Some((key, reversed))
}

/// Classify the deformed cell against the same triangle planes for both copies of an
/// interface. A collapsed or folded cell with corners on both sides leaves the face visible.
fn indexed_face_side(key: &IndexedFace, face: &[usize], corners: &[u32], positions: &[[f64; 3]]) -> Option<bool> {
    let n = face_corner_count(face.len());
    let pos = |id: u32| positions.get(id as usize).copied().map(Vec3::from);
    let a = pos(*key.first()?)?;
    let mut side = None;
    for i in 1..n - 1 {
        let normal = (pos(*key.get(i)?)? - a).cross(pos(*key.get(i + 1)?)? - a);
        for (_, &corner) in corners.iter().enumerate().filter(|(local, _)| !face.contains(local)) {
            let distance = normal.dot(pos(corner)? - a);
            if distance == 0.0 || !distance.is_finite() || side.is_some_and(|s| s != (distance > 0.0)) {
                return None;
            }
            side = Some(distance > 0.0);
        }
    }
    side
}

/// Newell's normal of a polygon (robust for non-planar quads); `None` when degenerate.
pub(crate) fn polygon_normal(p: &[Vec3]) -> Option<Vec3> {
    let mut n = Vec3::ZERO;
    for (i, a) in p.iter().enumerate() {
        let b = p.get((i + 1) % p.len()).copied().unwrap_or(*a);
        n = n + Vec3::new((a.y - b.y) * (a.z + b.z), (a.z - b.z) * (a.x + b.x), (a.x - b.x) * (a.y + b.y));
    }
    n.normalized()
}

pub(crate) fn centre(p: &[Vec3]) -> Vec3 {
    p.iter().fold(Vec3::ZERO, |s, q| s + *q) * (1.0 / p.len().max(1) as f64)
}

/// Everything [`DisplayMesh::from_model_view`] reads of a model and its view, and nothing
/// else: [`DisplayMesh::from_view`] draws from these alone, so two equal inputs draw the same
/// mesh, and [`ViewInputs::key`] (a hash of them all) says when a mesh drawn before is still
/// the one these would draw.
pub struct ViewInputs<'a> {
    nodes: &'a std::collections::BTreeMap<u32, fieldcraft_model::Node>,
    elements: &'a std::collections::BTreeMap<u32, fieldcraft_model::Element>,
    classification: &'a fieldcraft_model::Classification,
    /// Each beam section's profile, orientation and the elements its set resolves to, in the
    /// order of the sections.
    beams: Vec<(fieldcraft_model::BeamProfile, [f64; 3], Vec<u32>)>,
    hidden: &'a std::collections::BTreeSet<u32>,
    wire: &'a std::collections::BTreeSet<u32>,
}

impl<'a> ViewInputs<'a> {
    /// What drawing `model` with the `hidden` and `wire` elements reads.
    pub fn of(model: &'a Model, hidden: &'a std::collections::BTreeSet<u32>, wire: &'a std::collections::BTreeSet<u32>) -> ViewInputs<'a> {
        let beams = model
            .sections()
            .values()
            .filter_map(|section| match section.kind {
                fieldcraft_model::SectionKind::Beam { profile, orientation } => {
                    model.resolve_set(&section.set).ok().map(|r| (profile, orientation, r.elements))
                }
                _ => None,
            })
            .collect();
        ViewInputs { nodes: model.nodes(), elements: model.elements(), classification: model.classification(), beams, hidden, wire }
    }

    /// A hash of every input: the nodes and their coordinates, the elements (kind, nodes, own
    /// beam orientation), the geometry tags (entities, and each element's and node's), the beam
    /// sections as resolved, and the hidden and wire elements. Equal keys are taken to mean the
    /// same mesh; any change of an input changes the key but for a 64-bit hash collision.
    pub fn key(&self) -> u64 {
        use std::hash::{Hash, Hasher};
        let mut h = std::hash::DefaultHasher::new();
        let bits = |x: &[f64; 3]| x.map(f64::to_bits);
        self.nodes.len().hash(&mut h);
        for (l, n) in self.nodes {
            (l, bits(&n.xyz)).hash(&mut h);
        }
        self.elements.len().hash(&mut h);
        for (l, e) in self.elements {
            (l, e.kind, &e.nodes, e.beam_orientation.as_ref().map(bits)).hash(&mut h);
        }
        let c = self.classification;
        c.entities().hash(&mut h);
        c.elements().len().hash(&mut h);
        for (l, t) in c.elements() {
            (l, t.region, &t.faces, &t.edges).hash(&mut h);
        }
        c.nodes().hash(&mut h);
        self.beams.len().hash(&mut h);
        for (profile, orientation, elements) in &self.beams {
            // A profile's numbers in full (Debug writes every f64 so it reads back the same).
            (format!("{profile:?}"), bits(orientation), elements).hash(&mut h);
        }
        (self.hidden, self.wire).hash(&mut h);
        h.finish()
    }
}

impl DisplayMesh {
    /// Visible mesh, geometry and nodes. A node-only model can still be framed with nodes off.
    pub fn visible_bounds(&self, mesh: bool, geometry: bool, nodes: bool) -> Aabb3 {
        let mut bounds = if mesh { self.mesh_bounds } else { Aabb3::EMPTY };
        if geometry {
            let mesh_faces = mesh && !self.tris.is_empty();
            for (body, &surface) in (0..).zip(&self.surface_bounds) {
                if !mesh_faces || self.is_context(body) {
                    bounds.union(surface);
                }
            }
        }
        if nodes || self.mesh_bounds.is_empty() && self.surface_bounds.iter().all(Aabb3::is_empty) {
            bounds.union(self.node_bounds);
        }
        bounds
    }

    /// Recompute the mesh extent after moving or filtering drawing primitives.
    pub fn update_mesh_bounds(&mut self) {
        self.mesh_bounds = Aabb3::EMPTY;
        for p in self.tris.iter().flat_map(|t| t.p).chain(self.edges.iter().flat_map(|e| e.p)).chain(self.lines.iter().flat_map(|l| [l.a, l.b])) {
            self.mesh_bounds.add(p);
        }
    }

    pub fn from_model(model: &Model) -> DisplayMesh {
        DisplayMesh::from_model_hiding(model, &std::collections::BTreeSet::new())
    }

    /// [`DisplayMesh::from_model`] without the `hidden` elements (a hidden body's): their faces
    /// are not drawn, a face they share with a shown element is drawn as its boundary, and nodes
    /// only they use are left out (so nothing picks or frames them).
    pub fn from_model_hiding(model: &Model, hidden: &std::collections::BTreeSet<u32>) -> DisplayMesh {
        DisplayMesh::from_model_view(model, hidden, &std::collections::BTreeSet::new())
    }

    /// Whether elements are drawn: their faces, or the edges of a body drawn as wireframe. While
    /// they are, the geometry they mesh is drawn as its edges along them, not as faces.
    pub fn draws_mesh(&self) -> bool {
        !self.tris.is_empty() || self.edges.iter().any(|e| e.wire)
    }

    /// [`DisplayMesh::from_model_hiding`] with the `wire` elements (a body drawn as wireframe)
    /// drawn as the edges of their own outer faces only ([`DisplayEdge::wire`]): their faces are
    /// kept for a results plot to colour but marked [`DisplayTri::wire`], which the model's view
    /// neither draws nor picks, and a face they share with another shown element is drawn as that
    /// element's boundary, so what lies behind them is seen and nothing beside them has a hole.
    /// Their nodes stay, so they are picked and framed.
    pub fn from_model_view(model: &Model, hidden: &std::collections::BTreeSet<u32>, wire: &std::collections::BTreeSet<u32>) -> DisplayMesh {
        DisplayMesh::from_view(&ViewInputs::of(model, hidden, wire))
    }

    /// [`DisplayMesh::from_model_view`] of what it reads of the model ([`ViewInputs`]): it reads
    /// nothing else, so equal inputs draw an equal mesh and [`ViewInputs::key`] tells when a
    /// drawn mesh can be kept.
    pub fn from_view(v: &ViewInputs) -> DisplayMesh {
        let (hidden, wire) = (v.hidden, v.wire);
        let mut out = DisplayMesh::default();
        let pos = |label: u32| v.nodes.get(&label).map(|n| Vec3::from(n.xyz));
        let shown = |label: &u32| !hidden.contains(label);
        // With elements hidden, the nodes only they use go too.
        let hidden_nodes: std::collections::BTreeSet<u32> = if hidden.is_empty() {
            Default::default()
        } else {
            let used: std::collections::BTreeSet<u32> =
                v.elements.iter().filter(|(l, _)| shown(l)).flat_map(|(_, e)| e.nodes.iter().copied()).collect();
            hidden.iter().filter_map(|l| v.elements.get(l)).flat_map(|e| e.nodes.iter().copied()).filter(|n| !used.contains(n)).collect()
        };
        for (&label, n) in v.nodes.iter().filter(|(l, _)| !hidden_nodes.contains(l)) {
            let p = Vec3::from(n.xyz);
            out.nodes.push(DisplayNode { label, p });
            out.bounds.add(p);
            out.node_bounds.add(p);
        }
        // Element edges on geometry edges (by their corner nodes): the mesh's feature lines.
        let classification = v.classification;
        let mut features: Vec<(u32, u32)> = Vec::new();
        for (&element, tags) in classification.elements().iter().filter(|(l, _)| shown(l)) {
            let Some(e) = v.elements.get(&element) else { continue };
            for (&edge, &tag) in &tags.edges {
                if classification.entity(tag).is_some_and(|g| g.entity.dimension() == 1)
                    && let Some(local) = e.kind.edges().get(usize::from(edge).wrapping_sub(1))
                    && let (Some(&a), Some(&b)) = (local.first().and_then(|&i| e.nodes.get(i)), local.get(1).and_then(|&i| e.nodes.get(i)))
                {
                    features.push((a.min(b), a.max(b)));
                }
            }
        }
        features.sort_unstable();
        features.dedup();
        // The shaded elements, then the wire ones, each with the faces they share among
        // themselves inside: the native mesh shares node IDs across adjacent elements.
        for drawn_wire in [false, true] {
            if drawn_wire && wire.is_empty() {
                break;
            }
            let elements =
                v.elements.iter().filter(|(l, _)| shown(l) && wire.contains(l) == drawn_wire).map(|(&label, e)| (label, e.kind, e.nodes.as_slice()));
            let mut keys: Vec<[u32; 4]> = elements
                .clone()
                .filter(|(_, kind, _)| kind.dimension() == 3)
                .flat_map(|(_, kind, nodes)| drawn_faces(kind).iter().filter_map(move |f| face_key(nodes, f)))
                .collect();
            keys.sort_unstable();
            let mut inner: Vec<_> = keys.windows(2).filter(|w| w.first() == w.get(1)).filter_map(|w| w.first().copied()).collect();
            inner.dedup();
            drop(keys);
            let (tris, edges) = (out.tris.len(), out.edges.len());
            out.add_elements(elements, pos, &features, |nodes, f| face_key(nodes, f).is_some_and(|k| inner.binary_search(&k).is_ok()), Vec::new());
            if drawn_wire {
                for t in out.tris.get_mut(tris..).unwrap_or_default() {
                    t.wire = true;
                }
                // An edge the wire body shares with a shaded one is kept once: the shaded body's
                // copy, marked wire so it is drawn in every style as the wire body's other edges.
                let mine: std::collections::BTreeSet<[u32; 2]> = out.edges.get(edges..).unwrap_or_default().iter().map(|e| sorted(e.nodes)).collect();
                let mut shared = std::collections::BTreeSet::new();
                for e in out.edges.get_mut(..edges).unwrap_or_default() {
                    if mine.contains(&sorted(e.nodes)) {
                        e.wire = true;
                        e.shared = true;
                        shared.insert(sorted(e.nodes));
                    }
                }
                let mut k = 0usize;
                out.edges.retain(|e| {
                    k += 1;
                    k <= edges || !shared.contains(&sorted(e.nodes))
                });
                for e in out.edges.get_mut(edges..).unwrap_or_default() {
                    e.wire = true;
                }
            }
        }
        out.add_beam_profiles(v);
        out
    }

    /// Construct drawable elements from a zero-based visualization grid. Separate IDs may
    /// coincide across a solid interface. Only face visibility uses that coincidence; every
    /// triangle keeps the source cell and point indices used for coloring and deformation.
    pub fn from_indexed<'a>(
        positions: &[[f64; 3]],
        elements: impl Iterator<Item = (u32, ElementKind, &'a [u32])> + Clone,
        max_bytes: usize,
    ) -> Result<Self, &'static str> {
        let mut budget = max_bytes;
        let mut out = Self::default();
        reserve_display(&mut out.nodes, positions.len(), &mut budget)?;
        for (index, &xyz) in positions.iter().enumerate() {
            let label = u32::try_from(index).map_err(|_| DISPLAY_LIMIT)?;
            let p = Vec3::from(xyz);
            out.nodes.push(DisplayNode { label, p });
            out.bounds.add(p);
            out.node_bounds.add(p);
        }

        let face_count =
            elements.clone().filter(|(_, kind, _)| kind.dimension() == 3).fold(0usize, |n, (_, kind, _)| n.saturating_add(drawn_faces(kind).len()));
        let mut canonical = Vec::new();
        let mut inner = Vec::new();
        if face_count > 0 {
            // Scratch allocations die before drawable triangles and edges are built. Retain
            // the canonical IDs and paired face keys as the visibility lookup.
            reserve_display(&mut canonical, positions.len(), &mut budget)?;
            canonical.extend(0..u32::try_from(positions.len()).map_err(|_| DISPLAY_LIMIT)?);
            let mut scratch_budget = budget;
            let mut order = Vec::new();
            reserve_display(&mut order, positions.len(), &mut scratch_budget)?;
            order.extend_from_slice(&canonical);
            let key = |i: &u32| positions.get(*i as usize).map(|xyz| xyz.map(|x| if x == 0.0 { 0 } else { x.to_bits() }));
            order.sort_unstable_by_key(key);
            for group in order.chunk_by(|a, b| key(a) == key(b)) {
                if let Some(&id) = group.iter().min() {
                    for &i in group {
                        if let Some(slot) = canonical.get_mut(i as usize) {
                            *slot = id;
                        }
                    }
                }
            }
            drop(order);

            let mut keys = Vec::new();
            scratch_budget = budget;
            reserve_display(&mut keys, face_count, &mut scratch_budget)?;
            for (_, kind, nodes) in elements.clone().filter(|(_, kind, _)| kind.dimension() == 3) {
                keys.extend(drawn_faces(kind).iter().filter_map(|face| {
                    let (key, reversed) = indexed_face(nodes, face, &canonical)?;
                    let side = indexed_face_side(&key, face, nodes.get(..kind.corner_count())?, positions);
                    Some((key, reversed, side))
                }));
            }
            keys.sort_unstable();
            // Two oppositely wound faces cancel only if the deformed cells still lie on
            // opposite sides. Exaggerated displacements can invert a cell across its neighbor.
            let opposite =
                |group: &[(IndexedFace, bool, Option<bool>)]| matches!(group, [a,b] if a.1 != b.1 && a.2.zip(b.2).is_some_and(|(s,t)| s != t));
            let count = keys.chunk_by(|a, b| a.0 == b.0).filter(|g| opposite(g)).count();
            reserve_display(&mut inner, count, &mut scratch_budget)?;
            budget -= count * size_of::<IndexedFace>();
            for group in keys.chunk_by(|a, b| a.0 == b.0).filter(|g| opposite(g)) {
                if let Some(&(face, _, _)) = group.first() {
                    inner.push(face);
                }
            }
        }
        let hidden = |nodes: &[u32], face: &[usize]| {
            !inner.is_empty() && indexed_face(nodes, face, &canonical).is_some_and(|(k, _)| inner.binary_search(&k).is_ok())
        };
        let mut triangles = 0usize;
        let mut sides = 0usize;
        let mut lines = 0usize;
        for (_, kind, nodes) in elements.clone() {
            if kind.dimension() == 1 {
                lines = lines.saturating_add(line_segments(kind).len());
            } else {
                for f in drawn_faces(kind) {
                    if kind.dimension() != 3 || !hidden(nodes, f) {
                        triangles = triangles.saturating_add(f.len().saturating_sub(2));
                        sides = sides.saturating_add(f.len());
                    }
                }
            }
        }
        let mut edges = Vec::new();
        reserve_display(&mut edges, sides, &mut budget)?;
        reserve_display(&mut out.edges, sides, &mut budget)?;
        reserve_display(&mut out.tris, triangles, &mut budget)?;
        reserve_display(&mut out.lines, lines, &mut budget)?;
        out.add_elements(elements, |id| positions.get(id as usize).copied().map(Vec3::from), &[], hidden, edges);
        Ok(out)
    }

    fn add_elements<'a>(
        &mut self,
        elements: impl Iterator<Item = (u32, ElementKind, &'a [u32])>,
        pos: impl Fn(u32) -> Option<Vec3>,
        features: &[(u32, u32)],
        hidden: impl Fn(&[u32], &[usize]) -> bool,
        mut edges: Vec<((u32, u32), (u32, u32))>,
    ) {
        for (label, kind, nodes) in elements {
            if kind.dimension() == 1 {
                for [i, j] in line_segments(kind) {
                    if let (Some(&na), Some(&nb)) = (nodes.get(*i), nodes.get(*j))
                        && let (Some(a), Some(b)) = (pos(na), pos(nb))
                    {
                        self.lines.push(DisplayLine { a, b, nodes: [na, nb], kind, element: label });
                    }
                }
                continue;
            }
            let Some(at) = nodes.iter().map(|&n| pos(n)).collect::<Option<Vec<Vec3>>>() else { continue };
            if at.len() != kind.node_count() {
                continue;
            }
            let solid = kind.dimension() == 3;
            let element_centre = centre(at.get(..kind.corner_count()).unwrap_or(&at));
            for (number, f) in drawn_faces(kind).iter().enumerate() {
                let face = u8::try_from(number + 1).unwrap_or(u8::MAX);
                if solid && hidden(nodes, f) {
                    continue;
                }
                // The face's boundary: corner, mid-side node, corner, … (corners only when linear).
                let corners = face_corner_count(f.len());
                let ring: Vec<usize> = (0..corners).flat_map(|j| std::iter::once(j).chain((f.len() > corners).then_some(corners + j))).collect();
                let Some(ring) =
                    ring.iter().map(|&k| f.get(k).and_then(|&i| Some((*at.get(i)?, *nodes.get(i)?)))).collect::<Option<Vec<(Vec3, u32)>>>()
                else {
                    continue;
                };
                let p: Vec<Vec3> = ring.iter().map(|r| r.0).collect();
                let Some(mut normal) = polygon_normal(&p) else { continue };
                if solid && normal.dot(centre(&p) - element_centre) < 0.0 {
                    normal = -normal;
                }
                for [a, b, c] in face_triangles(ring.len(), corners < ring.len()) {
                    if let (Some(&(pa, la)), Some(&(pb, lb)), Some(&(pc, lc))) = (ring.get(a), ring.get(b), ring.get(c)) {
                        self.tris.push(DisplayTri { p: [pa, pb, pc], nodes: [la, lb, lc], normal, kind, element: label, face, wire: false });
                    }
                }
                let step = ring.len() / corners.max(1);
                for (k, &(_, a)) in ring.iter().enumerate() {
                    let b = ring.get((k + 1) % ring.len()).map_or(a, |r| r.1);
                    let (c0, c1) = (ring.get(k - k % step).map_or(a, |r| r.1), ring.get((k - k % step + step) % ring.len()).map_or(b, |r| r.1));
                    edges.push(((a.min(b), a.max(b)), (c0.min(c1), c0.max(c1))));
                }
            }
        }
        edges.sort_unstable();
        edges.dedup();
        self.edges.extend(edges.into_iter().filter_map(|((a, b), corners)| {
            let feature = features.binary_search(&corners).is_ok();
            Some(DisplayEdge { p: [pos(a)?, pos(b)?], nodes: [a, b], corners: [corners.0, corners.1], feature, wire: false, shared: false })
        }));
        self.update_mesh_bounds();
    }

    fn add_beam_profiles(&mut self, v: &ViewInputs) {
        for (profile, orientation, elements) in &v.beams {
            let (profile, orientation) = (*profile, *orientation);
            for &elem_label in elements {
                if v.hidden.contains(&elem_label) {
                    continue;
                }
                let Some(el) = v.elements.get(&elem_label) else { continue };
                if !el.kind.is_beam() {
                    continue;
                }
                let orientation = el.beam_orientation.unwrap_or(orientation);
                for [i, j] in line_segments(el.kind) {
                    let (Some(&na), Some(&nb)) = (el.nodes.get(*i), el.nodes.get(*j)) else { continue };
                    let (Some(a_node), Some(b_node)) = (v.nodes.get(&na), v.nodes.get(&nb)) else { continue };
                    let a = Vec3::from(a_node.xyz);
                    let b = Vec3::from(b_node.xyz);
                    extrude_beam_profile(a, b, orientation, &profile, elem_label, el.kind, [na, nb], &mut self.beam_tris, &mut self.beam_edges);
                }
            }
        }
    }

    /// Add a triangulated geometry surface: `positions`, counter-clockwise `triangles` seen from
    /// outside, and the face each triangle lies on. Edges are drawn where triangles of different
    /// faces meet and along open boundaries; degenerate triangles and out-of-range indices are
    /// skipped.
    pub fn add_surface(&mut self, positions: &[[f64; 3]], triangles: &[[u32; 3]], tri_face: &[u32]) {
        self.add_shaded_surface(positions, &[], triangles, tri_face);
    }

    /// [`DisplayMesh::add_surface`] with the surface's unit normal at each position (`normals`,
    /// one per position; any other count, or a normal that is not finite, shades that triangle
    /// flat), so curved faces are drawn smooth.
    pub fn add_shaded_surface(&mut self, positions: &[[f64; 3]], normals: &[[f64; 3]], triangles: &[[u32; 3]], tri_face: &[u32]) {
        let normal_at =
            |i: u32| (normals.len() == positions.len()).then(|| normals.get(i as usize).map(|n| Vec3::from(*n))).flatten().and_then(Vec3::normalized);
        let pos = |i: u32| positions.get(i as usize).map(|p| Vec3::from(*p)).filter(|p| p.is_finite());
        // Tessellations may repeat a point for each triangle or face: copies with identical
        // coordinates are one vertex (the lowest index of the copies).
        let mut order: Vec<u32> = (0..u32::try_from(positions.len()).unwrap_or(u32::MAX)).collect();
        let coords = |i: &u32| positions.get(*i as usize).copied().unwrap_or([f64::NAN; 3]);
        order.sort_by(|a, b| {
            let (p, q) = (coords(a), coords(b));
            p[0].total_cmp(&q[0]).then(p[1].total_cmp(&q[1])).then(p[2].total_cmp(&q[2])).then(a.cmp(b))
        });
        let mut vertex: Vec<u32> = (0..order.len()).map(|i| i as u32).collect();
        for run in order.chunk_by(|a, b| coords(a).map(f64::to_bits) == coords(b).map(f64::to_bits)) {
            let first = run.first().copied().unwrap_or(0);
            for &i in run {
                if let Some(v) = vertex.get_mut(i as usize) {
                    *v = first;
                }
            }
        }
        let vertex = |i: u32| vertex.get(i as usize).copied().unwrap_or(i);
        // (low vertex, high vertex, face) per triangle side; a side alone, or sides on
        // different faces, make an edge to draw.
        let mut bounds = Aabb3::EMPTY;
        let mut sides: Vec<(u32, u32, u32)> = Vec::with_capacity(triangles.len().saturating_mul(3));
        for (t, &[i0, i1, i2]) in triangles.iter().enumerate() {
            let (Some(a), Some(b), Some(c)) = (pos(i0), pos(i1), pos(i2)) else { continue };
            let Some(normal) = (b - a).cross(c - a).normalized() else { continue };
            for p in [a, b, c] {
                self.bounds.add(p);
                bounds.add(p);
            }
            let face = tri_face.get(t).copied().unwrap_or(u32::MAX);
            let normals = match (normal_at(i0), normal_at(i1), normal_at(i2)) {
                (Some(x), Some(y), Some(z)) => Some([x, y, z]),
                _ => None,
            };
            self.surface_tris.push(SurfaceTri { p: [a, b, c], normal, normals, body: self.bodies, face });
            let [v0, v1, v2] = [vertex(i0), vertex(i1), vertex(i2)];
            for (u, v) in [(v0, v1), (v1, v2), (v2, v0)] {
                sides.push((u.min(v), u.max(v), face));
            }
        }
        sides.sort_unstable();
        for run in sides.chunk_by(|a, b| a.0 == b.0 && a.1 == b.1) {
            let Some(&(u, v, face)) = run.first() else { continue };
            if (run.len() == 1 || run.iter().any(|s| s.2 != face))
                && let (Some(a), Some(b)) = (pos(u), pos(v))
            {
                self.surface_edges.push([a, b]);
                self.surface_edge_bodies.push(self.bodies);
            }
        }
        self.surface_bounds.push(bounds);
        self.bodies = self.bodies.saturating_add(1);
    }

    /// Add the B-rep edges (polylines, by edge index) of the surface [`DisplayMesh::add_surface`]
    /// adds next, so they are picked as that body's edges; non-finite points are skipped.
    pub fn add_curves(&mut self, edges: &[Vec<[f64; 3]>]) {
        let body = self.bodies;
        for (e, points) in edges.iter().enumerate() {
            let Ok(edge) = u32::try_from(e) else { break };
            for w in points.windows(2) {
                let (a, b) = (Vec3::from(w[0]), Vec3::from(w[1]));
                if a.is_finite() && b.is_finite() {
                    self.curves.push(SurfaceCurve { a, b, body, edge });
                }
            }
        }
    }

    /// Whether the element faces stand for the geometry of the meshed bodies: there are some, or there were before
    /// [`DisplayMesh::without_elements`] took them away to show what is inside.
    pub fn covers_geometry(&self) -> bool {
        self.opened || self.draws_mesh()
    }

    /// This display without the faces of the elements `gone` (sorted labels), so what lies inside them shows. An edge
    /// stays while a face left has it, or when it is a feature line: the outline of what was taken away. The nodes stay.
    pub fn without_elements(&self, gone: &[u32]) -> DisplayMesh {
        let mut out = self.clone();
        out.opened = true;
        out.tris.retain(|t| gone.binary_search(&t.element).is_err());
        let side = |a: u32, b: u32| (a.min(b), a.max(b));
        let left: std::collections::BTreeSet<(u32, u32)> = out
            .tris
            .iter()
            .flat_map(|t| {
                let [a, b, c] = t.nodes;
                [side(a, b), side(b, c), side(c, a)]
            })
            .collect();
        out.edges.retain(|e| {
            let [a, b] = e.nodes;
            e.feature || left.contains(&side(a, b))
        });
        // Drawn beam sections go with their elements, and their edges with them.
        out.beam_tris.retain(|t| gone.binary_search(&t.element).is_err());
        let drawn: std::collections::BTreeSet<u32> = out.beam_tris.iter().flat_map(|t| t.nodes).collect();
        out.beam_edges.retain(|e| e.nodes.iter().all(|n| drawn.contains(n)));
        out
    }

    /// Whether surface `body` is drawn beside the mesh: it has no elements and the model has
    /// element faces.
    pub fn is_context(&self, body: u32) -> bool {
        self.covers_geometry() && self.meshed.get(body as usize).is_some_and(|m| !m)
    }

    /// The colour of a body drawn beside the mesh: its own, else `fallback`.
    pub fn context_color(&self, body: u32, fallback: crate::Rgb) -> crate::Rgb {
        self.colors.get(body as usize).copied().flatten().map_or(fallback, |[r, g, b]| crate::Rgb(r, g, b))
    }

    /// The colour of a geometry triangle: `single` when there is one body, else body `k`'s
    /// colour from `palette` (cycling), so the bodies of a design, such as the cells of a
    /// partitioned part, tell apart.
    pub fn body_color<C: Copy>(&self, tri: &SurfaceTri, single: C, palette: &[C]) -> C {
        if self.bodies <= 1 || palette.is_empty() {
            return single;
        }
        palette.get(tri.body as usize % palette.len()).copied().unwrap_or(single)
    }

    /// Where node `label` is drawn, if it is (nodes are kept in label order).
    pub fn node_position(&self, label: u32) -> Option<Vec3> {
        self.nodes.binary_search_by_key(&label, |n| n.label).ok().and_then(|i| self.nodes.get(i)).map(|n| n.p)
    }

    /// The element face triangle ([`DisplayMesh::tris`]) a ray (`origin`, `dir`) hits first
    /// ([`pick::first_hit`]).
    pub fn hit_element_face(&self, origin: Vec3, dir: Vec3) -> Option<Hit> {
        // A wireframe body's faces are not drawn, so a ray passes them; the others keep their index.
        first_hit_of(origin, dir, self.tris.iter().enumerate().filter(|(_, t)| !t.wire).map(|(i, t)| (i, t.p)))
    }

    /// The geometry surface triangle ([`DisplayMesh::surface_tris`]) a ray hits first.
    pub fn hit_surface(&self, origin: Vec3, dir: Vec3) -> Option<Hit> {
        first_hit(origin, dir, self.surface_tris.iter().map(|t| t.p))
    }

    /// The node nearest to where a ray (`origin`, `dir`) first hits an element face ahead of
    /// its origin: the hit face's closest corner, and the hit point. Line elements and geometry
    /// are not hit.
    pub fn pick(&self, origin: Vec3, dir: Vec3) -> Option<(u32, Vec3)> {
        let h = self.hit_element_face(origin, dir)?;
        let t = self.tris.get(h.index)?;
        let hit = origin + dir * h.t;
        let (i, _) = t.p.iter().enumerate().min_by(|a, b| a.1.dist(hit).total_cmp(&b.1.dist(hit)))?;
        Some((*t.nodes.get(i)?, hit))
    }

    /// The elements moved by `offset(label)` (no offset for a node it has none for): faces,
    /// edges, line elements, beam sections and nodes move, face normals follow the deformation.
    /// A beam's section translates with its end nodes (it is not turned by their rotations).
    /// Geometry surfaces are left out (they do not deform).
    pub fn displaced(&self, offset: impl Fn(u32) -> Option<Vec3>) -> DisplayMesh {
        let at = |p: Vec3, label: u32| p + offset(label).filter(|d| d.is_finite()).unwrap_or(Vec3::ZERO);
        let moved = |t: &DisplayTri| {
            let p = [at(t.p[0], t.nodes[0]), at(t.p[1], t.nodes[1]), at(t.p[2], t.nodes[2])];
            // Unmoved, it is as it was (a normal worked out again could differ in its last bit).
            if p == t.p {
                return *t;
            }
            // The triangle's own normal, on the side its face's normal was.
            let before = (t.p[1] - t.p[0]).cross(t.p[2] - t.p[0]);
            let side = if before.dot(t.normal) < 0.0 { -1.0 } else { 1.0 };
            let normal = ((p[1] - p[0]).cross(p[2] - p[0]) * side).normalized().unwrap_or(t.normal);
            DisplayTri { p, normal, ..*t }
        };
        let mut out = DisplayMesh {
            tris: self.tris.iter().map(moved).collect(),
            edges: self.edges.iter().map(|e| DisplayEdge { p: [at(e.p[0], e.nodes[0]), at(e.p[1], e.nodes[1])], ..*e }).collect(),
            lines: self.lines.iter().map(|l| DisplayLine { a: at(l.a, l.nodes[0]), b: at(l.b, l.nodes[1]), ..*l }).collect(),
            beam_tris: self.beam_tris.iter().map(moved).collect(),
            beam_edges: self.beam_edges.iter().map(|e| BeamEdge { p: [at(e.p[0], e.nodes[0]), at(e.p[1], e.nodes[1])], nodes: e.nodes }).collect(),
            nodes: self.nodes.iter().map(|n| DisplayNode { label: n.label, p: at(n.p, n.label) }).collect(),
            ..Default::default()
        };
        for n in &out.nodes {
            out.node_bounds.add(n.p);
        }
        out.bounds = out.node_bounds;
        out.update_mesh_bounds();
        // The bodies drawn beside the mesh stay where they are.
        out.surface_tris = self.surface_tris.iter().filter(|t| self.is_context(t.body)).copied().collect();
        for (e, b) in self.surface_edges.iter().zip(&self.surface_edge_bodies).filter(|(_, b)| self.is_context(**b)) {
            out.surface_edges.push(*e);
            out.surface_edge_bodies.push(*b);
        }
        for t in &out.surface_tris {
            for p in t.p {
                out.bounds.add(p);
            }
        }
        out.surface_bounds = (0..).zip(&self.surface_bounds).map(|(b, &bounds)| if self.is_context(b) { bounds } else { Aabb3::EMPTY }).collect();
        (out.bodies, out.meshed, out.colors) = (self.bodies, self.meshed.clone(), self.colors.clone());
        out
    }
}

fn beam_profile_loops(profile: &fieldcraft_model::BeamProfile) -> Vec<Vec<[f64; 2]>> {
    use fieldcraft_model::BeamProfile;
    const CIRCLE_SEGMENTS: usize = 16;
    let rect = |w: f64, h: f64, ccw: bool| -> Vec<[f64; 2]> {
        let (hw, hh) = (0.5 * w, 0.5 * h);
        let pts = [[-hw, -hh], [hw, -hh], [hw, hh], [-hw, hh]];
        if ccw { pts.to_vec() } else { pts.into_iter().rev().collect() }
    };
    let circle = |r: f64, ccw: bool| -> Vec<[f64; 2]> {
        (0..CIRCLE_SEGMENTS)
            .map(|k| {
                let idx = if ccw { k } else { CIRCLE_SEGMENTS - k };
                let a = std::f64::consts::TAU * (idx as f64 / CIRCLE_SEGMENTS as f64);
                [r * a.cos(), r * a.sin()]
            })
            .collect()
    };
    match *profile {
        BeamProfile::Rectangle { width, height } => vec![rect(width, height, true)],
        BeamProfile::Circle { radius } => vec![circle(radius, true)],
        BeamProfile::Pipe { radius, thickness } => {
            let mut loops = vec![circle(radius, true)];
            if radius > thickness {
                loops.push(circle(radius - thickness, false));
            }
            loops
        }
        BeamProfile::Box { width, height, thickness } => {
            let mut loops = vec![rect(width, height, true)];
            let (iw, ih) = (width - 2.0 * thickness, height - 2.0 * thickness);
            if iw > 0.0 && ih > 0.0 {
                loops.push(rect(iw, ih, false));
            }
            loops
        }
        BeamProfile::I { height, width, web, flange } => {
            let (hw, hh, hweb) = (0.5 * width, 0.5 * height, 0.5 * web);
            let y_in = hh - flange;
            vec![vec![
                [-hw, -hh],
                [hw, -hh],
                [hw, -y_in],
                [hweb, -y_in],
                [hweb, y_in],
                [hw, y_in],
                [hw, hh],
                [-hw, hh],
                [-hw, y_in],
                [-hweb, y_in],
                [-hweb, -y_in],
                [-hw, -y_in],
            ]]
        }
        BeamProfile::General { .. } => Vec::new(),
    }
}

#[allow(clippy::too_many_arguments)]
fn extrude_beam_profile(
    a: Vec3,
    b: Vec3,
    orientation: [f64; 3],
    profile: &fieldcraft_model::BeamProfile,
    element: u32,
    kind: ElementKind,
    nodes: [u32; 2],
    tris: &mut Vec<DisplayTri>,
    edges: &mut Vec<BeamEdge>,
) {
    let Some(axis) = (b - a).normalized() else { return };
    let v = Vec3::from(orientation);
    let Some(local1) = (v - axis * v.dot(axis)).normalized() else { return };
    let local2 = axis.cross(local1);
    for loop_pts in beam_profile_loops(profile) {
        let n = loop_pts.len();
        if n < 3 {
            continue;
        }
        let ring = |origin: Vec3| -> Vec<Vec3> { loop_pts.iter().map(|&[y, z]| origin + local1 * y + local2 * z).collect() };
        let ra = ring(a);
        let rb = ring(b);
        for i in 0..n {
            let next = (i + 1) % n;
            let (a0, a1, b0, b1) = (ra[i], ra[next], rb[i], rb[next]);
            let normal = (a1 - a0).cross(axis).normalized().unwrap_or(local1);
            tris.push(DisplayTri { p: [a0, a1, b1], normal, nodes: [nodes[0], nodes[0], nodes[1]], kind, element, face: 0, wire: false });
            tris.push(DisplayTri { p: [a0, b1, b0], normal, nodes: [nodes[0], nodes[1], nodes[1]], kind, element, face: 0, wire: false });
            edges.push(BeamEdge { p: [a0, a1], nodes: [nodes[0]; 2] });
            edges.push(BeamEdge { p: [b0, b1], nodes: [nodes[1]; 2] });
            edges.push(BeamEdge { p: [a0, b0], nodes });
        }
    }
}

/// The two node labels of an edge, lower first.
fn sorted([a, b]: [u32; 2]) -> [u32; 2] {
    [a.min(b), a.max(b)]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn visible_extent_tracks_mesh_nodes_and_context_surfaces() {
        let mut m = Model::default();
        for (label, xyz) in [(1, [0., 0., 0.]), (2, [1., 0., 0.]), (3, [0., 1., 0.]), (4, [100., 0., 0.])] {
            m.set_node(label, xyz).unwrap();
        }
        m.set_element(1, ElementKind::Tri3, vec![1, 2, 3]).unwrap();
        let mut display = DisplayMesh::from_model(&m);
        for x in [50., 10.] {
            display.add_surface(&[[x, 0., 0.], [x + 1., 0., 0.], [x, 1., 0.]], &[[0, 1, 2]], &[]);
        }
        display.meshed = vec![true, false];
        assert_eq!(display.visible_bounds(true, true, false).max.x, 11.);
        assert_eq!(display.visible_bounds(false, true, false).max.x, 51.);
        assert_eq!(display.visible_bounds(true, false, true).max.x, 100.);
        assert!(display.visible_bounds(false, false, false).is_empty());

        let moved = display.displaced(|_| Some(Vec3::Z));
        let shown = moved.visible_bounds(true, true, false);
        assert_eq!((shown.max.x, shown.min.z, shown.max.z), (11., 0., 1.));
        assert_eq!(moved.visible_bounds(true, false, false).min.z, 1.);
    }

    /// `nx × ny × nz` unit hex8 cells.
    fn block(nx: u32, ny: u32, nz: u32) -> Model {
        let mut m = Model::default();
        let id = |i: u32, j: u32, k: u32| 1 + i + j * (nx + 1) + k * (nx + 1) * (ny + 1);
        for k in 0..=nz {
            for j in 0..=ny {
                for i in 0..=nx {
                    m.set_node(id(i, j, k), [i as f64, j as f64, k as f64]).unwrap();
                }
            }
        }
        let mut label = 1;
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let n = vec![
                        id(i, j, k),
                        id(i + 1, j, k),
                        id(i + 1, j + 1, k),
                        id(i, j + 1, k),
                        id(i, j, k + 1),
                        id(i + 1, j, k + 1),
                        id(i + 1, j + 1, k + 1),
                        id(i, j + 1, k + 1),
                    ];
                    m.set_element(label, ElementKind::Hex8, n).unwrap();
                    label += 1;
                }
            }
        }
        m
    }

    #[test]
    fn a_block_shows_its_skin_only() {
        let d = DisplayMesh::from_model(&block(3, 2, 2));
        // Skin quads: 2·(3·2 + 3·2 + 2·2) = 32, two triangles each.
        assert_eq!(d.tris.len(), 64);
        assert_eq!(d.nodes.len(), 4 * 3 * 3);
        assert_eq!(d.bounds.max, Vec3::new(3.0, 2.0, 2.0));
        // Every normal points out of the block.
        let c = d.bounds.center();
        for t in &d.tris {
            let fc = (t.p[0] + t.p[1] + t.p[2]) * (1.0 / 3.0);
            assert!(t.normal.dot(fc - c) > 0.0, "{t:?}");
        }
        // Euler on the skin: V - E + F = 2 (two nodes are inside).
        let skin_nodes = 4 * 3 * 3 - 2;
        assert_eq!(skin_nodes as i64 - d.edges.len() as i64 + 32, 2);
    }

    #[test]
    fn cell_local_point_ids_keep_their_fields_across_a_hidden_solid_interface() {
        let mut p = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [-0., 0., 0.], [0., 1., 0.], [1., 0., 0.], [0., 0., -1.]];
        let cells = [
            (11, ElementKind::Tet4, [0, 1, 2, 3].as_slice()),
            (12, ElementKind::Tet4, [4, 5, 6, 7].as_slice()),
            (13, ElementKind::Tri3, [4, 5, 6].as_slice()),
        ];
        let view = DisplayMesh::from_indexed(&p, cells.into_iter(), 1 << 20).unwrap();
        assert_eq!(view.tris.len(), 7, "six exterior faces plus the explicit shell");
        assert_eq!(view.nodes.len(), 8);
        assert!(view.tris.iter().filter(|t| t.element == 11).all(|t| t.nodes.iter().all(|n| *n < 4)));
        assert!(view.tris.iter().filter(|t| t.element == 12).all(|t| t.nodes.iter().all(|n| *n >= 4)));
        assert!(view.tris.iter().any(|t| t.element == 13 && t.nodes == [4, 5, 6]));
        assert!(DisplayMesh::from_indexed(&p, cells.into_iter(), 128).is_err());
        p[7][2] = 2.;
        let inverted = DisplayMesh::from_indexed(&p, cells.into_iter(), 1 << 20).unwrap();
        assert_eq!(inverted.tris.len(), 9, "both bases remain exposed when deformation puts the apices on the same side");
        p[7][2] = -1.;
        // A discontinuous displacement opens a gap. Both exposed solid faces return.
        for point in &mut p[4..] {
            point[2] -= 0.125;
        }
        let separated = DisplayMesh::from_indexed(&p, cells.into_iter(), 1 << 20).unwrap();
        assert_eq!(separated.tris.len(), 9);
    }

    #[test]
    fn quadratic_interfaces_require_matching_mid_edge_samples() {
        let mut points = Vec::new();
        for corners in [[[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]], [[0., 0., 0.], [0., 1., 0.], [1., 0., 0.], [0., 0., -1.]]] {
            points.extend(corners);
            for edge in ElementKind::Tet10.edges() {
                points.push(std::array::from_fn(|axis| (corners[edge[0]][axis] + corners[edge[1]][axis]) * 0.5));
            }
        }
        let ids: Vec<_> = (0_u32..20).collect();
        let cells = [(0, ElementKind::Tet10, &ids[..10]), (1, ElementKind::Tet10, &ids[10..])];
        assert_eq!(DisplayMesh::from_indexed(&points, cells.into_iter(), 1 << 20).unwrap().tris.len(), 24);
        points[14][2] -= 0.1;
        assert_eq!(DisplayMesh::from_indexed(&points, cells.into_iter(), 1 << 20).unwrap().tris.len(), 32);
    }

    /// Hidden elements (a hidden body's) are not drawn; the face they shared with a shown one
    /// is its boundary now, and nodes only they used are gone (#365).
    #[test]
    fn hidden_elements_are_left_out() {
        let m = block(2, 1, 1);
        let d = DisplayMesh::from_model_hiding(&m, &[2].into_iter().collect());
        assert_eq!(d.tris.len(), 12, "one cube's six faces");
        assert_eq!(d.nodes.len(), 8);
        assert_eq!(d.bounds.max, Vec3::new(1.0, 1.0, 1.0));
    }

    /// A body drawn as wireframe (#1177): of two cubes side by side, the second's faces are kept
    /// marked wire (a results plot colours them; the model's view neither draws nor picks them)
    /// and its twelve edges are marked wire; the first cube is closed by its own face on the side
    /// they share, so it has no hole; every node stays, for picking and framing.
    #[test]
    fn wire_elements_are_drawn_as_edges_only() {
        let m = block(2, 1, 1);
        let d = DisplayMesh::from_model_view(&m, &Default::default(), &[2].into_iter().collect());
        assert_eq!(d.tris.iter().filter(|t| !t.wire).count(), 12, "one cube's six faces");
        assert!(d.tris.iter().all(|t| (t.element == 2) == t.wire));
        assert_eq!(d.tris.iter().filter(|t| t.wire).count(), 12, "the wire cube's six, kept for results");
        // A ray along the row of cubes passes the wire cube and hits the shaded one.
        let hit = d.hit_element_face(Vec3::new(3.0, 0.5, 0.5), Vec3::new(-1.0, 0.0, 0.0)).unwrap();
        assert!(!d.tris[hit.index].wire && (hit.t - 2.0).abs() < 1e-12, "{hit:?}");
        // The four edges of the shared face are listed once, marked wire with the wire cube's
        // other eight, so every style draws the wire cube's twelve; the shaded cube keeps eight
        // edges of its own.
        let wire: Vec<&DisplayEdge> = d.edges.iter().filter(|e| e.wire).collect();
        assert_eq!(wire.len(), 12, "{wire:?}");
        assert!(wire.iter().all(|e| e.p.iter().all(|p| p.x >= 1.0)));
        assert_eq!(d.edges.iter().filter(|e| !e.wire).count(), 8);
        let mut once: Vec<[u32; 2]> = d.edges.iter().map(|e| sorted(e.nodes)).collect();
        once.sort_unstable();
        once.dedup();
        assert_eq!(once.len(), d.edges.len(), "an edge drawn twice");
        assert_eq!(d.nodes.len(), 12);
        assert_eq!(d.bounds.max, Vec3::new(2.0, 1.0, 1.0));
        // Hidden wins: a hidden wire body is not drawn at all.
        let hidden = DisplayMesh::from_model_view(&m, &[2].into_iter().collect(), &[2].into_iter().collect());
        assert!(hidden.edges.iter().all(|e| !e.wire) && hidden.nodes.len() == 8);
        // No wire elements: the same as hiding nothing.
        assert_eq!(DisplayMesh::from_model_view(&m, &Default::default(), &Default::default()), DisplayMesh::from_model(&m));
    }

    #[test]
    fn shells_lines_and_tets_draw() {
        let mut m = Model::default();
        for (i, p) in [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [1., 1., 0.]].into_iter().enumerate() {
            m.set_node(i as u32 + 1, p).unwrap();
        }
        m.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
        m.set_element(2, ElementKind::Tri3, vec![2, 5, 3]).unwrap();
        m.set_element(3, ElementKind::Beam2, vec![4, 5]).unwrap();
        let d = DisplayMesh::from_model(&m);
        assert_eq!(d.tris.len(), 5);
        assert_eq!(d.lines.len(), 1);
        assert_eq!(d.edges.len(), 6 + 2);
        let tet_normals: Vec<Vec3> = d.tris.iter().filter(|t| t.kind == ElementKind::Tet4).map(|t| t.normal).collect();
        assert!(tet_normals.contains(&Vec3::new(0.0, 0.0, -1.0)));
        assert_eq!(d.lines[0].nodes, [4, 5]);
        assert!(d.tris.iter().all(|t| t.nodes.iter().zip(t.p).all(|(&l, p)| Vec3::from(m.node(l).unwrap().xyz) == p)));
    }

    /// A three-node beam is drawn through its middle node: two segments, end to middle to end.
    #[test]
    fn quadratic_lines_pass_through_their_middle_node() {
        let mut m = Model::default();
        for (i, p) in [[0., 0., 0.], [2., 0., 0.], [1., 0.5, 0.]].into_iter().enumerate() {
            m.set_node(i as u32 + 1, p).unwrap();
        }
        m.set_element(1, ElementKind::Beam3, vec![1, 2, 3]).unwrap();
        let d = DisplayMesh::from_model(&m);
        let segments: Vec<[u32; 2]> = d.lines.iter().map(|l| l.nodes).collect();
        assert_eq!(segments, [[1, 3], [3, 2]]);
        assert_eq!(d.lines[0].b, Vec3::new(1.0, 0.5, 0.0));
    }

    #[test]
    fn surfaces_draw_their_face_boundaries() {
        // A unit square in two faces (one triangle each), plus a degenerate and an out-of-range
        // triangle, which are skipped.
        let p = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]];
        let mut d = DisplayMesh::default();
        // Its B-rep edges: the diagonal (two segments) and a side; a non-finite point is skipped.
        d.add_curves(&[vec![p[0], [0.5, 0.5, 0.0], p[2]], vec![p[0], p[1]], vec![[f64::NAN; 3], p[1]]]);
        d.add_surface(&p, &[[0, 1, 2], [0, 2, 3], [0, 0, 1], [0, 1, 9]], &[0, 1, 1, 1]);
        assert_eq!(d.curves.iter().map(|c| (c.body, c.edge)).collect::<Vec<_>>(), vec![(0, 0), (0, 0), (0, 1)]);
        assert_eq!(d.surface_tris.len(), 2);
        // Four open sides and the diagonal between the two faces.
        assert_eq!(d.surface_edges.len(), 5);
        let mut one_face = DisplayMesh::default();
        one_face.add_surface(&p, &[[0, 1, 2], [0, 2, 3]], &[0, 0]);
        assert_eq!(one_face.surface_edges.len(), 4);
        assert_eq!(one_face.bounds.max, Vec3::new(1.0, 1.0, 0.0));
        // A triangle soup (each triangle with its own copies of the corners) is welded first.
        let soup = [p[0], p[1], p[2], p[0], p[2], p[3]];
        let mut welded = DisplayMesh::default();
        welded.add_surface(&soup, &[[0, 1, 2], [3, 4, 5]], &[0, 0]);
        assert_eq!(welded.surface_edges.len(), 4);
        let mut hostile = DisplayMesh::default();
        let mut two = DisplayMesh::default();
        two.add_surface(&p, &[[0, 1, 2]], &[0]);
        two.add_surface(&p, &[[0, 2, 3]], &[0]);
        assert_eq!(two.bodies, 2);
        let colors: Vec<u8> = two.surface_tris.iter().map(|t| two.body_color(t, 0u8, &[7, 8])).collect();
        assert_eq!(colors, vec![7, 8]);
        assert_eq!(one_face.body_color(&one_face.surface_tris[0], 0u8, &[7, 8]), 0);
        hostile.add_surface(&[[f64::NAN, 0., 0.], [1., 0., 0.], [0., 1., 0.]], &[[0, 1, 2], [u32::MAX, 0, 1]], &[]);
        assert!(hostile.surface_tris.is_empty() && hostile.surface_edges.is_empty());
    }

    #[test]
    fn displacing_moves_elements_by_node_and_keeps_normals_outward() {
        let d = DisplayMesh::from_model(&block(2, 1, 1));
        // Stretch along x by 50 %: node labels carry the offset to every primitive.
        let m = block(2, 1, 1);
        let moved = d.displaced(|label| m.node(label).map(|n| Vec3::new(n.xyz[0] * 0.5, 0.0, 0.0)));
        assert_eq!(moved.tris.len(), d.tris.len());
        assert_eq!(moved.bounds.max, Vec3::new(3.0, 1.0, 1.0));
        assert!(moved.edges.iter().all(|e| e.p[0].x == 1.5 * m.node(e.nodes[0]).unwrap().xyz[0]));
        let c = moved.bounds.center();
        for t in &moved.tris {
            let fc = (t.p[0] + t.p[1] + t.p[2]) * (1.0 / 3.0);
            assert!(t.normal.dot(fc - c) > 0.0, "{t:?}");
        }
        // No offset, or a non-finite one, leaves a node where it is.
        let same = d.displaced(|label| (label == 1).then_some(Vec3::new(f64::NAN, 0.0, 0.0)));
        assert_eq!(same.tris, d.tris);
    }

    #[test]
    fn picking_finds_the_nearest_corner_of_the_face_hit_first() {
        let m = block(2, 1, 1);
        let d = DisplayMesh::from_model(&m);
        // From above, aimed near the corner (2, 1, 1): the top face is hit, not the bottom.
        let (label, hit) = d.pick(Vec3::new(1.9, 0.9, 10.0), Vec3::new(0.0, 0.0, -1.0)).unwrap();
        assert_eq!(m.node(label).unwrap().xyz, [2.0, 1.0, 1.0]);
        assert!((hit.z - 1.0).abs() < 1e-12);
        // From below the bottom face wins.
        let (label, _) = d.pick(Vec3::new(0.1, 0.1, -10.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
        assert_eq!(m.node(label).unwrap().xyz, [0.0, 0.0, 0.0]);
        assert_eq!(d.pick(Vec3::new(5.0, 5.0, 10.0), Vec3::new(0.0, 0.0, -1.0)), None);
        assert_eq!(d.pick(Vec3::new(f64::NAN, 0.0, 0.0), Vec3::new(0.0, 0.0, -1.0)), None);
    }

    /// A solid's drawn faces are numbered as the model numbers them, so a picked triangle names
    /// the element face a set or load refers to.
    #[test]
    fn drawn_faces_carry_the_models_face_numbers() {
        let m = block(2, 1, 1);
        let d = DisplayMesh::from_model(&m);
        for t in &d.tris {
            let face = m.face_nodes(fieldcraft_model::ElementFace { element: t.element, face: t.face }).unwrap();
            assert!(t.nodes.iter().all(|n| face.contains(n)), "{t:?} {face:?}");
        }
        // The ray from +x hits element 2's face 4 (corners 1, 2, 6, 5: x = 2).
        let h = d.hit_element_face(Vec3::new(10.0, 0.3, 0.6), Vec3::new(-1.0, 0.0, 0.0)).unwrap();
        let t = d.tris[h.index];
        assert_eq!((t.element, t.face, h.t), (2, 4, 8.0));
    }

    /// `block(2, 1, 1)` as hex20: a mid-side node on every edge, the ones on the top face
    /// raised by 0.1 (a curved top, as a mesher puts them on a curved surface), and element 1's
    /// edge 5 (corners 5 → 6, along the top) on a geometry edge.
    fn curved_hex20_block() -> Model {
        let linear = block(2, 1, 1);
        let mut m = Model::default();
        for (&l, n) in linear.nodes() {
            m.set_node(l, n.xyz).unwrap();
        }
        let mut mids = std::collections::BTreeMap::new();
        let mut next = 100;
        for (&label, e) in linear.elements() {
            let mut nodes = e.nodes.clone();
            for edge in ElementKind::Hex20.edges() {
                let (a, b) = (e.nodes[edge[0]], e.nodes[edge[1]]);
                let id = *mids.entry((a.min(b), a.max(b))).or_insert_with(|| {
                    let (p, q) = (linear.node(a).unwrap().xyz, linear.node(b).unwrap().xyz);
                    let mut mid = [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), 0.5 * (p[2] + q[2])];
                    if p[2] == 1.0 && q[2] == 1.0 {
                        mid[2] += 0.1;
                    }
                    next += 1;
                    m.set_node(next, mid).unwrap();
                    next
                });
                nodes.push(id);
            }
            m.set_element(label, ElementKind::Hex20, nodes).unwrap();
        }
        let edge = fieldcraft_model::GeometryRef::new("B", fieldcraft_model::Entity::Edge("top".into())).unwrap();
        let tag = m.geometry_tag(&edge).unwrap();
        m.tag_element_edge(1, 5, tag).unwrap();
        m
    }

    /// A curved hex20 face is drawn through its mid-side nodes, and its faces, edges and feature
    /// lines share their vertices exactly (#260: lines met the faces nowhere when zoomed in).
    #[test]
    fn quadratic_faces_and_edges_share_their_vertices() {
        let m = curved_hex20_block();
        let d = DisplayMesh::from_model(&m);
        let at = |l: u32| Vec3::from(m.node(l).unwrap().xyz);
        // Every vertex drawn is a node, exactly where the node is.
        for t in &d.tris {
            assert!(t.nodes.iter().zip(t.p).all(|(&l, p)| at(l) == p), "{t:?}");
        }
        for e in &d.edges {
            assert!(e.nodes.iter().zip(e.p).all(|(&l, p)| at(l) == p), "{e:?}");
        }
        // 10 skin faces, 6 triangles each; the 20 element edges in two halves each.
        assert_eq!(d.tris.len(), 60);
        assert_eq!(d.edges.len(), 40);
        // The drawn edges are exactly the sides of the faces' outlines.
        let mut sides: Vec<((u32, u8), [u32; 2])> = d
            .tris
            .iter()
            .flat_map(|t| {
                [0, 1, 2].map(|k| {
                    ((t.element, t.face), {
                        let mut s = [t.nodes[k], t.nodes[(k + 1) % 3]];
                        s.sort_unstable();
                        s
                    })
                })
            })
            .collect();
        sides.sort_unstable();
        let mut outline: Vec<[u32; 2]> = sides.chunk_by(|a, b| a == b).filter(|r| r.len() == 1).map(|r| r[0].1).collect();
        outline.sort_unstable();
        outline.dedup();
        let mut drawn: Vec<[u32; 2]> = d.edges.iter().map(|e| e.nodes).collect();
        drawn.sort_unstable();
        assert_eq!(outline, drawn);
        // A top edge bows up through its mid-side node.
        assert!(d.edges.iter().any(|e| e.p.iter().any(|p| (p.z - 1.1).abs() < 1e-12)));
        // The edge on the geometry edge is a feature line, both halves; the rest are not.
        let feature: Vec<[u32; 2]> = d.edges.iter().filter(|e| e.feature).map(|e| e.corners).collect();
        let e1 = &m.element(1).unwrap().nodes;
        let top = [e1[4].min(e1[5]), e1[4].max(e1[5])];
        assert_eq!(feature, vec![top, top]);
    }

    /// The view's key follows every input the drawing reads (#2037's edit lag: an app keeps a
    /// drawn mesh while its key holds): each change below changes the key, and each that the
    /// picture shows changes the picture; a change the drawing does not read (a material) keeps
    /// the key.
    #[test]
    fn the_view_key_follows_every_input() {
        use fieldcraft_model::{BeamProfile, Elastic, Formulation, GeometryRef, Material, Section, SectionKind, Set};
        let mut base = block(2, 1, 1);
        base.set_element(10, ElementKind::Beam2, vec![1, 2]).unwrap();
        base.add_set("beams", Set { elements: vec![10], ..Default::default() }).unwrap();
        base.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Default::default() }).unwrap();
        let section = |profile: BeamProfile, orientation: [f64; 3]| Section {
            set: "beams".into(),
            material: "Steel".into(),
            kind: SectionKind::Beam { profile, orientation },
            formulation: Formulation::default(),
            reference_point: None,
        };
        let rect = BeamProfile::Rectangle { width: 0.2, height: 0.4 };
        base.add_section("B", section(rect, [0.0, 1.0, 0.0])).unwrap();
        let body = base.geometry_tag(&GeometryRef::body("Block").unwrap()).unwrap();
        let edge = base.geometry_tag(&GeometryRef::new("Block", fieldcraft_model::Entity::Edge("E1".into())).unwrap()).unwrap();
        let vertex = base.geometry_tag(&GeometryRef::new("Block", fieldcraft_model::Entity::Vertex("V1".into())).unwrap()).unwrap();
        base.tag_element(1, body).unwrap();
        let none = std::collections::BTreeSet::new();
        let picture = |m: &Model, hidden: &std::collections::BTreeSet<u32>, wire: &std::collections::BTreeSet<u32>| {
            let v = ViewInputs::of(m, hidden, wire);
            (v.key(), DisplayMesh::from_view(&v))
        };
        let (key, drawn) = picture(&base, &none, &none);
        assert_eq!(drawn, DisplayMesh::from_model(&base));
        assert_eq!(picture(&base.clone(), &none, &none).0, key, "the same inputs, the same key");
        type Change = Box<dyn Fn(&mut Model)>;
        // (what changes, whether the picture shows it, the change)
        let changes: Vec<(&str, bool, Change)> = vec![
            ("a node moves", true, Box::new(|m| m.set_node(12, [2.0, 1.0, 1.5]).unwrap())),
            ("a node is added", true, Box::new(|m| m.set_node(99, [5.0, 5.0, 5.0]).unwrap())),
            ("an element is added", true, Box::new(|m| m.set_element(11, ElementKind::Beam2, vec![2, 3]).unwrap())),
            ("an element's nodes change", true, Box::new(|m| m.set_element(10, ElementKind::Beam2, vec![1, 4]).unwrap())),
            ("an element goes", true, Box::new(|m| m.remove_element(2).unwrap())),
            ("a beam's own orientation", true, Box::new(|m| m.set_beam_orientation(10, [0.0, 0.0, 1.0]).unwrap())),
            ("an element edge on a geometry edge", true, Box::new(move |m| m.tag_element_edge(1, 1, edge).unwrap())),
            ("an element's region", false, Box::new(move |m| m.tag_element(2, body).unwrap())),
            ("a node on a geometry vertex", false, Box::new(move |m| m.tag_node(5, vertex).unwrap())),
            (
                "a beam section's profile",
                true,
                Box::new(move |m| m.replace_section("B", section(BeamProfile::Rectangle { width: 0.3, height: 0.4 }, [0.0, 1.0, 0.0])).unwrap()),
            ),
            ("a beam section's orientation", true, Box::new(move |m| m.replace_section("B", section(rect, [0.0, 0.0, 1.0])).unwrap())),
            ("a beam section's set", true, Box::new(|m| m.replace_set("beams", Set { elements: vec![1], ..Default::default() }).unwrap())),
        ];
        for (what, shown, change) in &changes {
            let mut m = base.clone();
            change(&mut m);
            let (k, d) = picture(&m, &none, &none);
            assert_ne!(k, key, "{what}: the key holds");
            assert_eq!(d != drawn, *shown, "{what}");
            assert_eq!(d, DisplayMesh::from_model(&m), "{what}");
        }
        // The view's own inputs.
        let two: std::collections::BTreeSet<u32> = [2].into_iter().collect();
        for (what, hidden, wire) in [("hidden", &two, &none), ("wire", &none, &two)] {
            let (k, d) = picture(&base, hidden, wire);
            assert!(k != key && d != drawn, "{what}");
        }
        // What the drawing does not read keeps the key.
        let mut m = base.clone();
        m.add_material("Alu", Material { elastic: Some(Elastic::Isotropic { young: 7e10, poisson: 0.33 }), ..Default::default() }).unwrap();
        assert_eq!(picture(&m, &none, &none).0, key);
    }

    #[test]
    fn empty_and_deterministic() {
        assert_eq!(DisplayMesh::from_model(&Model::default()), DisplayMesh::default());
        let m = block(2, 2, 1);
        assert_eq!(DisplayMesh::from_model(&m), DisplayMesh::from_model(&m.clone()));
    }

    /// Without one of two cells, its faces go with the edges no face left has; the interior face the cells share was
    /// never drawn. The geometry the faces covered stays covered, also when no face is left.
    #[test]
    fn a_display_without_elements_keeps_the_edges_of_the_faces_left() {
        let d = DisplayMesh::from_model(&block(2, 1, 1));
        assert_eq!((d.tris.len(), d.edges.len()), (20, 20));
        let one = d.without_elements(&[2]);
        // The five outer faces of cell 1, and their twelve edges.
        assert_eq!((one.tris.len(), one.edges.len()), (10, 12));
        assert!(one.tris.iter().all(|t| t.element == 1) && one.nodes == d.nodes);
        let none = d.without_elements(&[1, 2]);
        assert!(none.tris.is_empty() && none.edges.is_empty() && none.covers_geometry());
        assert!(!DisplayMesh::default().covers_geometry());
    }

    #[test]
    fn extrudes_beam_section_profiles_into_3d_triangles_and_edges() {
        use fieldcraft_model::{BeamProfile, Elastic, Formulation, Material, Section, SectionKind, Set};
        let mut m = Model::default();
        m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        m.set_node(2, [2.0, 0.0, 0.0]).unwrap();
        m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
        m.add_set("beams", Set { elements: vec![1], ..Default::default() }).unwrap();
        m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Default::default() }).unwrap();
        m.add_section(
            "B",
            Section {
                set: "beams".into(),
                material: "Steel".into(),
                kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.2, height: 0.4 }, orientation: [0.0, 1.0, 0.0] },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        let d = DisplayMesh::from_model(&m);
        // Rectangle: 4 faces -> 8 triangles, 4 longitudinal + 8 end edges = 12 edges.
        assert_eq!(d.beam_tris.len(), 8);
        assert_eq!(d.beam_edges.len(), 12);
        // Width 0.2 along Y ([-0.1, 0.1]), height 0.4 along Z ([-0.2, 0.2]).
        assert!(d.beam_tris.iter().flat_map(|t| t.p).all(|p| p.y.abs() <= 0.1 + 1e-12 && p.z.abs() <= 0.2 + 1e-12));

        // Deformed and results views keep the section, moved with the nodes.
        let lift = Vec3::new(0.0, 0.0, 1.0);
        let moved = d.displaced(|n| (n == 2).then_some(lift));
        assert_eq!((moved.beam_tris.len(), moved.beam_edges.len()), (8, 12));
        for (before, after) in d.beam_edges.iter().zip(&moved.beam_edges) {
            for k in 0..2 {
                let want = if after.nodes[k] == 2 { before.p[k] + lift } else { before.p[k] };
                assert_eq!(after.p[k], want);
            }
        }

        // The element's own orientation turns the section: width along Z, height along Y.
        m.set_beam_orientation(1, [0.0, 0.0, 1.0]).unwrap();
        let turned = DisplayMesh::from_model(&m);
        assert!(turned.beam_tris.iter().flat_map(|t| t.p).all(|p| p.z.abs() <= 0.1 + 1e-12 && p.y.abs() <= 0.2 + 1e-12));
        m.clear_beam_orientation(1);

        // I-beam: 12-vertex outline -> 24 triangles.
        m.replace_section(
            "B",
            Section {
                set: "beams".into(),
                material: "Steel".into(),
                kind: SectionKind::Beam {
                    profile: BeamProfile::I { height: 0.4, width: 0.2, web: 0.02, flange: 0.03 },
                    orientation: [0.0, 1.0, 0.0],
                },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        let d_i = DisplayMesh::from_model(&m);
        assert_eq!(d_i.beam_tris.len(), 24);
    }
}
