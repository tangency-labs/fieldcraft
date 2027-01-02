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
    /// Between two facets of a round section, along the beam: where the drawing bends, not the surface.
    pub facet: bool,
}

/// A point of a beam's axis: where it is undeformed, how it moves and how its section turns there
/// (small rotations, as a vector).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AxisPoint {
    pub at: Vec3,
    pub shift: Vec3,
    pub turn: Vec3,
}

impl AxisPoint {
    /// Where the point `offset` from the axis goes.
    fn carries(&self, offset: Vec3) -> Vec3 {
        self.at + self.shift + offset + self.turn.cross(offset)
    }
}

/// Half the step of the difference a curved axis's direction is read from: as a fraction of the beam, small beside
/// a drawn piece and far above round-off.
const TANGENT: f64 = 1e-4;

/// `v` turned as the shortest turn takes the unit vector `from` onto `to` (Rodrigues); `None` for opposite ones.
fn turn_onto(v: Vec3, from: Vec3, to: Vec3) -> Option<Vec3> {
    let (w, c) = (from.cross(to), from.dot(to));
    (c > -0.5).then(|| v + w.cross(v) + w.cross(w.cross(v)) * (1.0 / (1.0 + c)))
}

/// Two points of a section, from its axis, at the share `u` of the way from `a`, their places at one end of a beam, to
/// `b`, where the turned section at the other end has them: turned by that share of the turn between the ends, as one.
fn between(a: [Vec3; 2], b: [Vec3; 2], u: f64) -> [Vec3; 2] {
    let near = 1e-9 * a[0].len().max(a[1].len()); // unit-factors: a share of the distance
    if a[0].dist(b[0]) <= near && a[1].dist(b[1]) <= near {
        return a;
    }
    let frame = |[p, q]: [Vec3; 2]| {
        let (x, z) = (p.normalized()?, p.cross(q).normalized()?);
        Some([x, z.cross(x), z])
    };
    // The turn that takes one frame to the other: its axis times its sine, and its cosine (Euler's theorem).
    let turn = frame(a).zip(frame(b)).and_then(|(f, g)| {
        let (mut sine, mut trace) = (Vec3::ZERO, 0.0);
        for (f, g) in f.into_iter().zip(g) {
            sine = sine + f.cross(g) * 0.5;
            trace += f.dot(g);
        }
        Some((sine.normalized()?, sine.len().atan2(0.5 * (trace - 1.0))))
    });
    let Some((axis, angle)) = turn else { return [0, 1].map(|k| a[k] * (1.0 - u) + b[k] * u) };
    let (s, c) = (u * angle).sin_cos();
    a.map(|v| v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1.0 - c)))
}

/// How the lines and sections of a [`DisplayMesh`] with bent beams lie along them.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct BentBeams {
    /// Each bent beam's first node and its drawn axis: at fractions from it, the point and how the
    /// section is turned there.
    pub axes: std::collections::BTreeMap<u32, (u32, Vec<(f64, Vec3, Vec3)>)>,
    /// For each of [`DisplayMesh::lines`]: the fractions of its ends.
    pub lines: Vec<[f64; 2]>,
    /// For each of [`DisplayMesh::beam_tris`]: each corner's fraction and its place in the
    /// undeformed section, from the axis.
    pub tris: Vec<[(f64, Vec3); 3]>,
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
    /// Where the parts of bent beams lie on them ([`DisplayMesh::bend`]); `None` while every beam
    /// is drawn straight between its nodes.
    pub bent: Option<BentBeams>,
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
        let mut out = DisplayMesh::default();
        let pos = |label: u32| model.node(label).map(|n| Vec3::from(n.xyz));
        let shown = |label: &u32| !hidden.contains(label);
        // With elements hidden, the nodes only they use go too.
        let hidden_nodes: std::collections::BTreeSet<u32> = if hidden.is_empty() {
            Default::default()
        } else {
            let used: std::collections::BTreeSet<u32> =
                model.elements().iter().filter(|(l, _)| shown(l)).flat_map(|(_, e)| e.nodes.iter().copied()).collect();
            hidden.iter().filter_map(|l| model.element(*l)).flat_map(|e| e.nodes.iter().copied()).filter(|n| !used.contains(n)).collect()
        };
        for (&label, n) in model.nodes().iter().filter(|(l, _)| !hidden_nodes.contains(l)) {
            let p = Vec3::from(n.xyz);
            out.nodes.push(DisplayNode { label, p });
            out.bounds.add(p);
            out.node_bounds.add(p);
        }
        // Element edges on geometry edges (by their corner nodes): the mesh's feature lines.
        let classification = model.classification();
        let mut features: Vec<(u32, u32)> = Vec::new();
        for (&element, tags) in classification.elements().iter().filter(|(l, _)| shown(l)) {
            let Some(e) = model.element(element) else { continue };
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
            let elements = model
                .elements()
                .iter()
                .filter(|(l, _)| shown(l) && wire.contains(l) == drawn_wire)
                .map(|(&label, e)| (label, e.kind, e.nodes.as_slice()));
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
        out.add_beam_profiles(model, hidden);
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

    fn add_beam_profiles(&mut self, model: &Model, hidden: &std::collections::BTreeSet<u32>) {
        use fieldcraft_model::SectionKind;

        let turns = fieldcraft_model::beam_joints::beam_turns(model);
        for (name, section) in model.sections() {
            let SectionKind::Beam { profile, orientation } = section.kind else { continue };
            let loops = match model.section_outline(name) {
                Some(outline) => drawn_outline(&outline.loops),
                None => beam_profile_loops(&profile),
            };
            let round = matches!(profile, fieldcraft_model::BeamProfile::Circle { .. } | fieldcraft_model::BeamProfile::Pipe { .. });
            let Ok(resolved) = model.resolve_set(&section.set) else { continue };
            for &elem_label in &resolved.elements {
                if hidden.contains(&elem_label) {
                    continue;
                }
                let Some(el) = model.element(elem_label) else { continue };
                if !el.kind.is_beam() {
                    continue;
                }
                let orientation = el.beam_orientation.unwrap_or(orientation);
                for [i, j] in line_segments(el.kind) {
                    let (Some(&na), Some(&nb)) = (el.nodes.get(*i), el.nodes.get(*j)) else { continue };
                    let (Some(a_node), Some(b_node)) = (model.node(na), model.node(nb)) else { continue };
                    let a = Vec3::from(a_node.xyz);
                    let b = Vec3::from(b_node.xyz);
                    // Where a curve of straight beams goes on, both stand on the one section across it.
                    let turns = turns.get(&elem_label).copied().unwrap_or_default();
                    extrude_beam_profile(
                        [a, b],
                        orientation,
                        &loops,
                        round,
                        elem_label,
                        el.kind,
                        [na, nb],
                        turns,
                        &mut self.beam_tris,
                        &mut self.beam_edges,
                    );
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
    /// A beam's section translates with its end nodes ([`DisplayMesh::bend`] turns and bends it).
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
            beam_edges: self.beam_edges.iter().map(|e| BeamEdge { p: [at(e.p[0], e.nodes[0]), at(e.p[1], e.nodes[1])], ..*e }).collect(),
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

    /// Draw the beams of these elements, [`DisplayMesh::displaced`] from `base`, bent: `axis` gives
    /// a point of an element's axis at a fraction from its first node (`None`: it stays straight).
    /// Each is drawn in `pieces` pieces, its section turning with it.
    pub fn bend(&mut self, base: &DisplayMesh, pieces: usize, axis: &dyn Fn(u32, f64) -> Option<AxisPoint>) {
        let pieces = pieces.max(2);
        let mut bent = BentBeams::default();
        // A drawn segment's part of its element: a three-node beam is drawn in two halves.
        let mut spans = std::collections::HashMap::new();
        for l in base.lines.iter().filter(|l| l.kind.is_beam()) {
            let halves = l.kind.is_quadratic();
            // The first half starts at the element's end, the second at its middle node.
            let first = axis(l.element, 0.0).zip(axis(l.element, 0.5)).is_none_or(|(end, middle)| end.at.dist(l.a) <= middle.at.dist(l.a));
            spans.insert(
                (l.element, l.nodes),
                if !halves {
                    [0.0, 1.0]
                } else if first {
                    [0.0, 0.5]
                } else {
                    [0.5, 1.0]
                },
            );
        }
        let cuts = |[a, b]: [f64; 2]| {
            let n = ((pieces as f64 * (b - a)).ceil() as usize).max(1);
            (0..=n).map(move |k| a + (b - a) * k as f64 / n as f64)
        };
        let near = |nodes: [u32; 2], [a, b]: [f64; 2], t: f64| if t - a <= b - t { nodes[0] } else { nodes[1] };
        let mut lines = Vec::with_capacity(self.lines.len());
        for (drawn, l) in self.lines.iter().zip(&base.lines) {
            let points = spans.get(&(l.element, l.nodes)).and_then(|&span| {
                let points: Option<Vec<_>> = cuts(span).map(|t| axis(l.element, t).map(|p| (t, p.carries(Vec3::ZERO), p.turn))).collect();
                Some((span, points.filter(|p| p.iter().all(|(_, p, turn)| p.is_finite() && turn.is_finite()))?))
            });
            let Some((span, points)) = points else {
                bent.lines.push(spans.get(&(l.element, l.nodes)).copied().unwrap_or([0.0, 1.0]));
                lines.push(*drawn);
                continue;
            };
            let entry = bent.axes.entry(l.element).or_insert_with(|| (l.nodes[0], Vec::new()));
            entry.1.extend(points.iter().skip(usize::from(!entry.1.is_empty())));
            for w in points.windows(2) {
                let [(t0, a, _), (t1, b, _)] = *w else { continue };
                bent.lines.push([t0, t1]);
                lines.push(DisplayLine { a, b, nodes: [near(l.nodes, span, t0), near(l.nodes, span, t1)], ..*l });
            }
        }
        // [`extrude_beam_profile`] gives each side of a section two triangles, (a₀, a₁, b₁) and
        // (a₀, b₁, b₀), and three edges: across each end, then along.
        let (mut tris, mut edges) = (Vec::new(), Vec::new());
        // The axis of the beam whose sides are being drawn: they all stand on the same points of it.
        let mut stations: Option<(u32, [f64; 2], Vec<(f64, AxisPoint)>)> = None;
        let sides = base.beam_tris.chunks(2).zip(base.beam_edges.chunks(3)).zip(self.beam_tris.chunks(2).zip(self.beam_edges.chunks(3)));
        for ((flat, rim), (drawn, drawn_rim)) in sides {
            let [one, two] = flat else { continue };
            let nodes = [one.nodes[0], one.nodes[2]];
            let element = one.element;
            let offset = |p: Vec3, n: u32| base.node_position(n).map(|q| p - q);
            // A three-node beam's section stands across its curved axis, not across the half it is drawn on.
            let chord = base.node_position(nodes[0]).zip(base.node_position(nodes[1])).map(|(a, b)| b - a).filter(|_| one.kind.is_quadratic());
            let across = |t: f64, offset: Vec3| {
                let tangent = |c: Vec3| {
                    let ends = axis(element, (t - TANGENT).max(0.0)).zip(axis(element, (t + TANGENT).min(1.0)))?;
                    turn_onto(offset, c.normalized()?, (ends.1.at - ends.0.at).normalized()?)
                };
                chord.and_then(tangent).unwrap_or(offset)
            };
            let span = spans.get(&(element, nodes)).copied();
            if let Some(span) = span.filter(|s| stations.as_ref().is_none_or(|(of, on, _)| (*of, on) != (element, s))) {
                stations = cuts(span).map(|t| Some((t, axis(element, t)?))).collect::<Option<Vec<_>>>().map(|points| (element, span, points));
            }
            let place = |span: [f64; 2]| {
                let (_, _, points) = stations.as_ref().filter(|(of, on, _)| (*of, *on) == (element, span))?;
                let [a0, a1] = [offset(one.p[0], nodes[0])?, offset(one.p[1], nodes[0])?];
                let [b0, b1] = [offset(two.p[2], nodes[1])?, offset(one.p[2], nodes[1])?];
                // The same section at both ends of the drawn segment, or turning a little between them along a curve.
                let ring = |(t, p): &(f64, AxisPoint)| {
                    let u = (t - span[0]) / (span[1] - span[0]);
                    let on = between([a0, a1], [b0, b1], u).map(|o| across(*t, o));
                    (*t, on.map(|o| p.carries(o)), on)
                };
                let rings: Vec<_> = points.iter().map(ring).collect();
                Some(rings).filter(|r| r.iter().all(|(_, p, _)| p.iter().all(|p| p.is_finite())))
            };
            let Some((span, rings)) = span.and_then(|s| Some((s, place(s)?))) else {
                for (t, b) in drawn.iter().zip(flat) {
                    let span = span.unwrap_or([0.0, 1.0]);
                    let at = |k: usize| (if b.nodes[k] == nodes[0] { span[0] } else { span[1] }, offset(b.p[k], b.nodes[k]).unwrap_or(Vec3::ZERO));
                    bent.tris.push([at(0), at(1), at(2)]);
                    tris.push(*t);
                }
                edges.extend_from_slice(drawn_rim);
                continue;
            };
            for w in rings.windows(2) {
                let [(t0, [p0, p1], [a0, a1]), (t1, [q0, q1], [b0, b1])] = *w else { continue };
                let (n0, n1) = (near(nodes, span, t0), near(nodes, span, t1));
                for (p, labels, on) in
                    [([p0, p1, q1], [n0, n0, n1], [(t0, a0), (t0, a1), (t1, b1)]), ([p0, q1, q0], [n0, n1, n1], [(t0, a0), (t1, b1), (t1, b0)])]
                {
                    let side = if (one.p[1] - one.p[0]).cross(one.p[2] - one.p[0]).dot(one.normal) < 0.0 { -1.0 } else { 1.0 };
                    let normal = ((p[1] - p[0]).cross(p[2] - p[0]) * side).normalized().unwrap_or(one.normal);
                    tris.push(DisplayTri { p, nodes: labels, normal, ..*one });
                    bent.tris.push(on);
                }
                edges.push(BeamEdge { p: [p0, q0], nodes: [n0, n1], facet: rim.last().is_some_and(|e| e.facet) });
            }
            for ((_, ring, _), rim) in [rings.first(), rings.last()].into_iter().flatten().zip(rim) {
                edges.push(BeamEdge { p: *ring, ..*rim });
            }
        }
        for (_, axis) in bent.axes.values() {
            for (_, p, _) in axis {
                self.bounds.add(*p);
                self.mesh_bounds.add(*p);
            }
        }
        (self.lines, self.beam_tris, self.beam_edges, self.bent) = (lines, tris, edges, Some(bent));
    }
}

/// The most points a section outline is drawn with along every beam: what rounded corners need,
/// far below what an outline may hold.
const DRAWN_OUTLINE_POINTS: usize = 400;

/// The fewest points a loop that has them keeps: what a round hole needs to look like one.
const DRAWN_LOOP_POINTS: usize = 12;

/// An outline's loops as the beams are drawn with them: every point, or, of an outline with more than
/// [`DRAWN_OUTLINE_POINTS`], evenly chosen ones of its longest loops. A loop of few points, as a rectangle
/// round a fine bore, keeps them all.
fn drawn_outline(loops: &[Vec<[f64; 2]>]) -> Vec<Vec<[f64; 2]>> {
    let points: usize = loops.iter().map(Vec::len).sum();
    // The most points per loop: the shortest loops leave the rest of their share to the longer ones.
    let mut most = usize::MAX;
    if points > DRAWN_OUTLINE_POINTS {
        let mut lengths: Vec<usize> = loops.iter().map(Vec::len).collect();
        lengths.sort_unstable();
        let mut left = DRAWN_OUTLINE_POINTS;
        for (k, n) in lengths.iter().enumerate() {
            most = left / (lengths.len() - k);
            if *n > most {
                break;
            }
            left -= n;
        }
        most = most.max(DRAWN_LOOP_POINTS);
    }
    loops.iter().map(|l| l.iter().step_by(l.len().div_ceil(most).max(1)).copied().collect()).collect()
}

/// The turn (radians) at a profile's point from which a line is drawn along the beam there: below the 22.5° of the
/// circles of [`beam_profile_loops`], above that of an outline's rounded corners and bores, which would fill with lines.
const DRAWN_CORNER: f64 = std::f64::consts::PI / 9.0;

/// Whether the loop turns by [`DRAWN_CORNER`] or more at point `i`.
fn is_drawn_corner(l: &[[f64; 2]], i: usize) -> bool {
    let n = l.len();
    let at = |k: usize| l.get(k % n).copied().unwrap_or_default();
    let (before, here, after) = (at(i + n - 1), at(i), at(i + 1));
    let (u, v) = ([here[0] - before[0], here[1] - before[1]], [after[0] - here[0], after[1] - here[1]]);
    (u[0] * v[1] - u[1] * v[0]).atan2(u[0] * v[0] + u[1] * v[1]).abs() >= DRAWN_CORNER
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
        // An outline's shape is the model's (`Model::section_outline`).
        BeamProfile::General { .. } | BeamProfile::Outline { .. } => Vec::new(),
    }
}

#[allow(clippy::too_many_arguments)]
fn extrude_beam_profile(
    [a, b]: [Vec3; 2],
    orientation: [f64; 3],
    loops: &[Vec<[f64; 2]>],
    round: bool,
    element: u32,
    kind: ElementKind,
    nodes: [u32; 2],
    turns: [[f64; 3]; 2],
    tris: &mut Vec<DisplayTri>,
    edges: &mut Vec<BeamEdge>,
) {
    let Some(axis) = (b - a).normalized() else { return };
    let v = Vec3::from(orientation);
    let Some(local1) = (v - axis * v.dot(axis)).normalized() else { return };
    let local2 = axis.cross(local1);
    for loop_pts in loops {
        let n = loop_pts.len();
        if n < 3 {
            continue;
        }
        let ring = |origin: Vec3, turn: [f64; 3]| -> Vec<Vec3> {
            let [across, up] = [local1, local2].map(|v| Vec3::from(fieldcraft_model::beam_joints::turned([v.x, v.y, v.z], turn)));
            loop_pts.iter().map(|&[y, z]| origin + across * y + up * z).collect()
        };
        let ra = ring(a, turns[0]);
        let rb = ring(b, turns[1]);
        for i in 0..n {
            let next = (i + 1) % n;
            let (a0, a1, b0, b1) = (ra[i], ra[next], rb[i], rb[next]);
            let side = (a1 - a0).cross(axis).normalized().unwrap_or(local1);
            for (p, nodes) in [([a0, a1, b1], [nodes[0], nodes[0], nodes[1]]), ([a0, b1, b0], [nodes[0], nodes[1], nodes[1]])] {
                // Ends turned on their cuts lean the side, and differently turned ones bend it along its diagonal.
                let normal = if turns == [[0.0; 3]; 2] { side } else { (p[1] - p[0]).cross(p[2] - p[0]).normalized().unwrap_or(side) };
                tris.push(DisplayTri { p, normal, nodes, kind, element, face: 0, wire: false });
            }
            edges.push(BeamEdge { p: [a0, a1], nodes: [nodes[0]; 2], facet: false });
            edges.push(BeamEdge { p: [b0, b1], nodes: [nodes[1]; 2], facet: false });
            edges.push(BeamEdge { p: [a0, b0], nodes, facet: round || !is_drawn_corner(loop_pts, i) });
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

    /// Between two cuts turned against each other a section keeps its shape: a 2 × 4 one with its ends turned 20° each way.
    #[test]
    fn a_section_keeps_its_shape_between_turned_cuts() {
        let (s, c) = 20f64.to_radians().sin_cos();
        let turned = |v: Vec3, s: f64| Vec3::new(v.x * c - v.y * s, v.x * s + v.y * c, v.z);
        let corners = [Vec3::new(0.0, 1.0, 2.0), Vec3::new(0.0, -1.0, 2.0), Vec3::new(0.0, -1.0, -2.0)];
        for w in corners.windows(2) {
            let side = [w[0], w[1]];
            for (u, want) in [(0.0, side.map(|v| turned(v, -s))), (0.5, side), (1.0, side.map(|v| turned(v, s)))] {
                let got = between(side.map(|v| turned(v, -s)), side.map(|v| turned(v, s)), u);
                assert!(got.iter().zip(want).all(|(g, w)| g.dist(w) < 1e-12), "{u}: {got:?}, not {want:?}");
            }
        }
    }

    /// Bent, it runs on from its first end over the middle node to the second, each half once: straight, curved
    /// and with its middle node off the middle.
    #[test]
    fn a_bent_three_node_beam_is_drawn_to_its_second_end() {
        for middle in [[1.0, 0.0, 0.0], [1.0, 0.5, 0.0], [1.4, 0.0, 0.0]] {
            let mut m = Model::default();
            let ends = [[0., 0., 0.], [2., 0., 0.], middle];
            for (i, p) in ends.into_iter().enumerate() {
                m.set_node(i as u32 + 1, p).unwrap();
            }
            m.set_element(1, ElementKind::Beam3, vec![1, 2, 3]).unwrap();
            m.add_set("beam", fieldcraft_model::Set { elements: vec![1], ..Default::default() }).unwrap();
            let elastic = Some(fieldcraft_model::Elastic::Isotropic { young: 1.0, poisson: 0.0 });
            m.add_material("Mat", fieldcraft_model::Material { elastic, ..Default::default() }).unwrap();
            let profile = fieldcraft_model::BeamProfile::Rectangle { width: 0.1, height: 0.2 };
            let section = fieldcraft_model::Section {
                set: "beam".into(),
                material: "Mat".into(),
                kind: fieldcraft_model::SectionKind::Beam { profile, orientation: [0.0, 0.0, 1.0] },
                formulation: Default::default(),
                reference_point: None,
            };
            m.add_section("beam", section).unwrap();
            let base = DisplayMesh::from_model(&m);
            let axis = |_: u32, t: f64| {
                let xi = 2.0 * t - 1.0;
                let n = [0.5 * xi * (xi - 1.0), 0.5 * xi * (xi + 1.0), 1.0 - xi * xi];
                let at = ends.iter().zip(n).fold(Vec3::ZERO, |s, (p, n)| s + Vec3::from(*p) * n);
                Some(AxisPoint { at, shift: Vec3::new(0.0, 0.0, t * (1.0 - t)), turn: Vec3::ZERO })
            };
            let mut d = base.clone();
            d.bend(&base, 8, &axis);
            assert_eq!(d.lines.len(), 8);
            assert!(d.lines[0].a.dist(Vec3::from(ends[0])) < 1e-12 && d.lines[7].b.dist(Vec3::from(ends[1])) < 1e-12, "{middle:?}: {:?}", d.lines);
            assert!(d.lines.windows(2).all(|w| w[0].b.dist(w[1].a) < 1e-12), "{middle:?}: {:?}", d.lines);
            assert_eq!(d.bent.as_ref().unwrap().axes[&1].1.len(), 9);
            // Its section stands across the curve at the first end: x' = −3/2 a − 1/2 b + 2 c there.
            let along = (Vec3::from(middle) * 2.0 - Vec3::from(ends[1]) * 0.5 - Vec3::from(ends[0]) * 1.5).normalized().unwrap();
            let bent = d.bent.as_ref().unwrap();
            let first: Vec<Vec3> = bent.tris.iter().flatten().filter(|(t, _)| *t == 0.0).map(|(_, offset)| *offset).collect();
            assert!(first.len() >= 8 && first.iter().all(|o| o.len() > 0.05 && o.dot(along).abs() < 1e-3 * o.len()), "{middle:?}: {first:?}");
        }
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

    /// An arc of straight beams is one tube: at each node within it the sections of the two beams there are the same,
    /// undeformed and bent, and a beam that branches off keeps its own square end.
    #[test]
    fn an_arc_of_straight_beams_has_no_gaps() {
        use fieldcraft_model::{BeamProfile, Elastic, Material, Section, SectionKind, Set};
        let mut m = Model::default();
        for k in 0..=6u32 {
            let a = f64::from(k) * std::f64::consts::PI / 24.0;
            m.set_node(k + 1, [3.0 * a.cos(), 3.0 * a.sin(), 0.0]).unwrap();
        }
        m.set_node(8, [0.0, 0.0, 0.0]).unwrap();
        for e in 1..=6u32 {
            m.set_element(e, ElementKind::Beam2, if e % 2 == 0 { vec![e + 1, e] } else { vec![e, e + 1] }).unwrap();
        }
        m.set_element(7, ElementKind::Beam2, vec![4, 8]).unwrap();
        m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Default::default() }).unwrap();
        m.add_set("beams", Set { elements: (1..=7).collect(), ..Default::default() }).unwrap();
        let kind = SectionKind::Beam { profile: BeamProfile::I { height: 0.3, width: 0.2, web: 0.02, flange: 0.03 }, orientation: [0.0, 0.0, 1.0] };
        m.add_section(
            "beams",
            Section { set: "beams".into(), material: "Steel".into(), kind, formulation: Default::default(), reference_point: None },
        )
        .unwrap();
        let flat = DisplayMesh::from_model(&m);
        let mut bent = flat.displaced(|_| Some(Vec3::Z));
        let at = |n: u32| Vec3::from(m.node(n).unwrap().xyz);
        // Each triangle is lit by its own normal, the ends' turns included.
        for t in &flat.beam_tris {
            let own = (t.p[1] - t.p[0]).cross(t.p[2] - t.p[0]).normalized().unwrap();
            assert!(own.dot(t.normal) > 1.0 - 1e-9, "element {}: {own:?}, not {:?}", t.element, t.normal);
        }
        bent.bend(&flat, 4, &|e, t| {
            let n = &m.element(e)?.nodes;
            let (a, b) = (at(n[0]), at(n[1]));
            Some(AxisPoint { at: a + (b - a) * t, shift: Vec3::Z, turn: Vec3::ZERO })
        });
        for (mesh, lift) in [(&flat, Vec3::ZERO), (&bent, Vec3::Z)] {
            // The corners of a beam's section at a node, in space: each is on one of the section's upright edges, and a
            // bent beam's edges along it are level.
            let corners = |n: u32| {
                let axis = at(n) + lift;
                let mut p: Vec<[i64; 3]> = mesh
                    .beam_edges
                    .iter()
                    .filter(|b| b.nodes == [n, n] && (b.p[0] - b.p[1]).normalized().is_some_and(|d| d.z.abs() > 0.5))
                    .flat_map(|b| b.p)
                    .filter(|p| p.dist(axis) < 0.5)
                    .map(|p| [p.x, p.y, p.z].map(|v| (v * 1e9).round() as i64))
                    .collect();
                p.sort_unstable();
                p.dedup();
                p.len()
            };
            // Two beams on one I: its 12 corners, not 24. Node 4 also holds the branch's own.
            for n in 2..=6u32 {
                assert_eq!(corners(n), if n == 4 { 24 } else { 12 }, "node {n}");
            }
        }
        // As thick between its nodes as at them.
        let on = &bent.bent.as_ref().unwrap().tris;
        for (_, from) in on.iter().flatten() {
            let corner = [(0.1f64, 0.15f64), (0.01, 0.12), (0.1, 0.12)].map(|(y, z)| y.hypot(z));
            assert!(corner.iter().any(|c| (from.len() - c).abs() < 1e-9), "{from:?}");
        }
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

        // A line along the beam at every corner, also between a drawn circle's sides, but not round a finer one.
        let lines = |l: &[[f64; 2]]| (0..l.len()).filter(|i| is_drawn_corner(l, *i)).count();
        let circle = beam_profile_loops(&fieldcraft_model::BeamProfile::Circle { radius: 1.0 });
        let fine: Vec<[f64; 2]> = (0..24).map(|k| f64::from(k) * std::f64::consts::TAU / 24.0).map(|a| [a.cos(), a.sin()]).collect();
        assert_eq!((lines(&circle[0]), lines(&fine), lines(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]])), (16, 0, 3));

        // An outline draws its own shape, the hole's walls too; one of very many points draws fewer.
        let ring = |n: usize, r: f64, turn: f64| -> Vec<[f64; 2]> {
            (0..n).map(|k| turn * std::f64::consts::TAU * k as f64 / n as f64).map(|a| [r * a.cos(), r * a.sin()]).collect()
        };
        assert_eq!(drawn_outline(&[ring(6, 1.0, 1.0), ring(4, 0.5, -1.0)]), vec![ring(6, 1.0, 1.0), ring(4, 0.5, -1.0)]);
        let bored = drawn_outline(&[ring(4, 2.0, 1.0), ring(400, 1.0, -1.0)]);
        assert!(bored[0].len() == 4 && bored[1].len() == 200, "{} {}", bored[0].len(), bored[1].len());
        let holes = drawn_outline(&vec![ring(300, 1.0, 1.0); 100]);
        assert!(holes.iter().all(|l| l.len() == DRAWN_LOOP_POINTS));
        let many = drawn_outline(&[ring(10_000, 1.0, 1.0)]);
        assert!(many[0].len() <= DRAWN_OUTLINE_POINTS && many[0].len() > DRAWN_OUTLINE_POINTS / 2);
    }
}
