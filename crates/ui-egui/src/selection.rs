//! Selection by picking in the viewport.
//!
//! A click picks what is under the pointer through the selection filter: a geometry face, edge,
//! vertex or body, or a mesh node, element face or element. A box drag picks every visible node,
//! element face or element inside it. What is picked is kept in the model's persistent terms
//! ([`Item`]): geometry by name ([`GeometryRef`], body and face name), so a selection survives a
//! remesh, and the mesh by label. A [`Selection`]'s members are a set definition
//! ([`Selection::params`]), which is how command forms and `model.set.create` take it.
//!
//! Picking runs on the CPU against the display data the viewport draws (the GPU draws the same
//! triangles, so both renderers show what a pick finds): a ray through the pointer's pixel finds
//! the first face it hits with the watertight test of [`fieldcraft_render::pick`]; nodes, vertices
//! and edges are the nearest on screen within a few pixels whose own ray reaches them before any
//! face. Every choice is the nearest, ties going to the lower index, so a pick is deterministic.
//!
//! Geometry is named through the mesh's geometry tags ([`fieldcraft_model::Classification`]) once
//! the model is meshed, and through the drawn bodies' face names before. A design's edges are
//! picked on its drawn B-rep edges by their persistent names (`<face>|<face>`, before and after
//! meshing); other edges and vertices have names only on a mesh that carries them (block and
//! planar meshes).

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_engine::cmd::{BeamEnd, BeamMembers};
use fieldcraft_model::{ElementEdge, ElementFace, ElementKind, Entity, GeometryRef, Model, Set, check_name};
use fieldcraft_render::pick::{DepthMap, Projector, first_hit_of, segment_distance};
use fieldcraft_render::section::{CapTri, Plane, clip_segment, clip_triangle};
use fieldcraft_render::{DisplayLine, DisplayMesh, Rgb, Scene, SceneLine, ScenePoint, SceneTri, Vec3};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

pub mod tools;

/// Most items a selection holds; a box or a list beyond it is cut there (and says so).
pub const MAX_SELECTION: usize = 100_000;
/// How far (pixels) from a node or vertex, and from an edge, a click still picks it.
const POINT_RADIUS: f64 = 8.0;
const EDGE_RADIUS: f64 = 6.0;
/// The nearest candidates on screen whose visibility is checked with a ray of their own.
const VISIBILITY_CHECKS: usize = 16;
/// Width of a highlighted edge and size of a highlighted node (points).
pub(crate) const EDGE_WIDTH: f64 = 4.0;
/// The width a marked half of a beam is drawn at: over the beam's own line, plainly wider.
const BEAM_HALF_WIDTH: f64 = 7.0;
const NODE_SIZE: f64 = 9.0;
/// Width of the outline around highlighted faces (points).
const OUTLINE_WIDTH: f64 = 2.5;
/// How far a point may lie behind the first face along its ray and still be on it, as a fraction
/// of the model's diagonal, and at least (metres).
const SLACK: f64 = 1e-4;
const MIN_SLACK: f64 = 1e-9; // unit-factors: a floor in metres (SI)
/// How far past a section view's plane a point still counts as on it, as a fraction of the slack:
/// a rounding error, for the crossing points clipping puts on the plane.
const ON_PLANE: f64 = 1e-3; // unit-factors: a fraction of the slack
/// The smallest area of a cap triangle that holds a point, as a fraction of its longest edge
/// squared: below it the triangle is degenerate (its corners at one node or on one line).
const MIN_CAP_AREA: f64 = 1e-12; // unit-factors: a ratio of areas

/// What a pick selects.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Filter {
    /// Geometry faces.
    #[default]
    Faces,
    Edges,
    Vertices,
    Bodies,
    /// Mesh nodes.
    Nodes,
    ElementFaces,
    Elements,
    ElementEdges,
    /// Beam ends, by the half of the beam under the pointer: what the Beam Ends form picks, not
    /// one of the kinds the pickers list ([`Filter::ALL`]).
    BeamEnds,
}

impl Filter {
    /// The geometry kinds, then the mesh kinds, in the order the pickers list them.
    pub const GEOMETRY: [Filter; 4] = [Filter::Bodies, Filter::Faces, Filter::Edges, Filter::Vertices];
    pub const MESH: [Filter; 4] = [Filter::Nodes, Filter::Elements, Filter::ElementFaces, Filter::ElementEdges];
    pub const ALL: [Filter; 8] =
        [Filter::Bodies, Filter::Faces, Filter::Edges, Filter::Vertices, Filter::Nodes, Filter::Elements, Filter::ElementFaces, Filter::ElementEdges];

    pub fn label(self) -> &'static str {
        match self {
            Filter::Faces => "Faces",
            Filter::Edges => "Edges",
            Filter::Vertices => "Vertices",
            Filter::Bodies => "Bodies",
            Filter::Nodes => "Nodes",
            Filter::ElementFaces => "Element faces",
            Filter::Elements => "Elements",
            Filter::ElementEdges => "Element edges",
            Filter::BeamEnds => "Beam ends",
        }
    }

    /// The label on a selector segment.
    pub fn short_label(self) -> &'static str {
        match self {
            Filter::ElementFaces => "El. faces",
            Filter::ElementEdges => "El. edges",
            f => f.label(),
        }
    }

    /// The filter that picks `item`.
    pub fn of(item: &Item) -> Filter {
        match item {
            Item::Geometry(g) => match g.entity {
                Entity::Body => Filter::Bodies,
                Entity::Face(_) => Filter::Faces,
                Entity::Edge(_) => Filter::Edges,
                Entity::Vertex(_) => Filter::Vertices,
            },
            Item::Node(_) => Filter::Nodes,
            Item::Element(_) => Filter::Elements,
            Item::Face(_) => Filter::ElementFaces,
            Item::Edge(_) => Filter::ElementEdges,
            Item::BeamEnd(_) => Filter::BeamEnds,
        }
    }

    /// Geometry (named) rather than mesh (labelled) entities.
    pub fn geometry(self) -> bool {
        matches!(self, Filter::Faces | Filter::Edges | Filter::Vertices | Filter::Bodies)
    }

    /// The same kind on the other side: a body's elements, a face's element faces, an edge's
    /// element edges, a vertex's nodes, and back.
    pub fn counterpart(self) -> Filter {
        match self {
            Filter::Bodies => Filter::Elements,
            Filter::Faces => Filter::ElementFaces,
            Filter::Edges => Filter::ElementEdges,
            Filter::Vertices => Filter::Nodes,
            Filter::Elements => Filter::Bodies,
            Filter::ElementFaces => Filter::Faces,
            Filter::ElementEdges | Filter::BeamEnds => Filter::Edges,
            Filter::Nodes => Filter::Vertices,
        }
    }
}

/// One selected entity, in the model's persistent terms.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Item {
    Geometry(GeometryRef),
    Node(u32),
    Element(u32),
    Face(ElementFace),
    Edge(ElementEdge),
    /// The end of a beam, shown as the half of the beam it is the end of.
    BeamEnd(BeamEnd),
}

impl Item {
    /// The item in words: `face F2:top of body Body1`, `node 5`, `element 3 face 2`.
    pub fn describe(&self) -> String {
        match self {
            Item::Geometry(g) => g.to_string(),
            Item::Node(n) => format!("node {n}"),
            Item::Element(e) => format!("element {e}"),
            Item::Face(f) => format!("element {} face {}", f.element, f.face),
            Item::Edge(e) => format!("element {} edge {}", e.element, e.edge),
            Item::BeamEnd(e) => format!("end {} of beam element {}", e.end + 1, e.element),
        }
    }

    /// The item as JSON: a geometry reference (`{"body", "face"}`), `{"node"}`, `{"element"}` or
    /// `{"element", "face"}`; a beam's end is `{"element", "end"}`, 1 at the element's first node and 2 at its second.
    pub fn to_json(&self) -> Value {
        match self {
            Item::Geometry(g) => json!(g),
            Item::Node(n) => json!({"node": n}),
            Item::Element(e) => json!({"element": e}),
            Item::Face(f) => json!(f),
            Item::Edge(e) => json!(e),
            Item::BeamEnd(e) => json!({"element": e.element, "end": e.end + 1}),
        }
    }
}

/// How picked items change the selection.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Mode {
    /// The picked items become the selection (a plain click).
    #[default]
    Replace,
    /// Added (Shift).
    Add,
    Remove,
    /// Added, or removed when already selected (Cmd/Ctrl).
    Toggle,
}

/// The selected items, sorted and without repeats, at most [`MAX_SELECTION`].
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Selection {
    items: BTreeSet<Item>,
    /// Items were left out to stay within [`MAX_SELECTION`].
    capped: bool,
}

impl Selection {
    pub fn items(&self) -> &BTreeSet<Item> {
        &self.items
    }

    /// The one filter that picks every selected item (`None` when empty or mixed).
    pub fn filter(&self) -> Option<Filter> {
        let mut kinds = self.items.iter().map(Filter::of);
        let first = kinds.next()?;
        kinds.all(|k| k == first).then_some(first)
    }

    pub fn len(&self) -> usize {
        self.items.len()
    }

    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    pub fn capped(&self) -> bool {
        self.capped
    }

    pub fn clear(&mut self) {
        self.items.clear();
        self.capped = false;
    }

    /// Mark the selection capped: what it was given was itself cut short (a `mesh.on_geometry`
    /// reply that listed only the first [`MAX_SELECTION`] of what it found).
    pub fn mark_capped(&mut self) {
        self.capped = true;
    }

    /// Change the selection by `items` as `mode` says; anything past [`MAX_SELECTION`] is left
    /// out and marks the selection capped. Returns whether the items changed.
    pub fn apply(&mut self, items: impl IntoIterator<Item = Item>, mode: Mode) -> bool {
        let mut changed = false;
        if mode == Mode::Replace {
            // A replacement counts as a change, even by the same items; one of nothing still
            // drops the capped mark a toggle left on it.
            changed = !self.is_empty();
            self.clear();
        }
        for item in items {
            changed |= match mode {
                Mode::Remove => self.items.remove(&item),
                Mode::Toggle if self.items.remove(&item) => true,
                _ if self.items.contains(&item) => false,
                _ if self.items.len() >= MAX_SELECTION => {
                    self.capped = true;
                    false
                }
                _ => self.items.insert(item),
            };
        }
        changed
    }

    /// Keep only the items `keep` accepts.
    pub fn retain(&mut self, keep: impl FnMut(&Item) -> bool) {
        self.items.retain(keep);
    }

    /// The selection as a set definition's members (`model.set.create`'s parameters without the
    /// name): `geometry`, `nodes`, `elements` and `faces`, each only when it has members.
    pub fn params(&self) -> Value {
        let mut set = Set::default();
        for item in &self.items {
            match item {
                Item::Geometry(g) => set.geometry.push(g.clone()),
                Item::Node(n) => set.nodes.push(*n),
                Item::Element(e) => set.elements.push(*e),
                Item::Face(f) => set.faces.push(*f),
                Item::Edge(e) => set.edges.push(*e),
                // No member of a set.
                Item::BeamEnd(_) => {}
            }
        }
        // A set's JSON form leaves out its empty lists.
        serde_json::to_value(set).unwrap_or_else(|_| json!({}))
    }

    /// What is selected in a few words: `2 faces, 15 nodes`.
    pub fn summary(&self) -> String {
        let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
        for item in &self.items {
            let kind = match item {
                Item::Geometry(g) => g.entity.kind(),
                Item::Node(_) => "node",
                Item::Element(_) => "element",
                Item::Face(_) => "element face",
                Item::Edge(_) => "element edge",
                Item::BeamEnd(_) => "beam end",
            };
            *counts.entry(kind).or_default() += 1;
        }
        if counts.is_empty() {
            return "nothing selected".into();
        }
        let plural = |kind: &str, n: usize| match (kind, n) {
            (k, 1) => k.to_string(),
            ("body", _) => "bodies".into(),
            ("vertex", _) => "vertices".into(),
            (k, _) => format!("{k}s"),
        };
        counts.iter().map(|(k, n)| format!("{n} {}", plural(k, *n))).collect::<Vec<_>>().join(", ")
    }
}

/// The members a selection is made of: a set definition's.
const MEMBERS: [&str; 5] = ["geometry", "nodes", "elements", "faces", "edges"];

/// Read set members (`geometry`, `nodes`, `elements`, `faces`, `edges`, as [`Selection::params`] writes
/// them) as items, checked as `model.set.create` checks a set. Each list holds at most
/// [`MAX_SELECTION`] entries.
pub fn items_from_params(p: &Value) -> Result<Vec<Item>, String> {
    let mut members = serde_json::Map::new();
    for key in MEMBERS {
        match p.get(key) {
            None | Some(Value::Null) => {}
            Some(Value::Array(a)) if a.len() <= MAX_SELECTION => {
                members.insert(key.into(), Value::Array(a.clone()));
            }
            Some(_) => return Err(format!("`{key}` must be a list of at most {MAX_SELECTION} entries")),
        }
    }
    if members.is_empty() {
        return Ok(Vec::new());
    }
    let set: Set = serde_json::from_value(Value::Object(members)).map_err(|e| e.to_string())?;
    // Empty lists are no members; anything else is checked as a set's members are.
    if set.is_empty() {
        return Ok(Vec::new());
    }
    let set = set.normalized().map_err(|e| e.to_string())?;
    let mut items: Vec<Item> = set.geometry.into_iter().map(Item::Geometry).collect();
    items.extend(set.nodes.into_iter().map(Item::Node));
    items.extend(set.elements.into_iter().map(Item::Element));
    items.extend(set.faces.into_iter().map(Item::Face));
    items.extend(set.edges.into_iter().map(Item::Edge));
    Ok(items)
}

/// A drawn geometry surface's names: its body and, by face tag, its faces; by edge index, its
/// B-rep edges ([`DisplayMesh::curves`]) and the faces each bounds; its B-rep vertices with their
/// points.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct BodyNames {
    pub name: String,
    pub faces: Vec<String>,
    pub edges: Vec<String>,
    /// By edge index, the faces it bounds, by face tag.
    pub edge_faces: Vec<Vec<u32>>,
    pub vertices: Vec<(String, Vec3)>,
    /// By edge index, its length along its exact curve (mm, [`fieldcraft_geometry::Edge::length`]),
    /// which the engine sizes seeds by; empty where it is not known (the drawn polyline's then).
    pub edge_lengths: Vec<f64>,
}

impl BodyNames {
    /// The reference to face `face` of this body, when it has a name.
    pub fn face(&self, face: u32) -> Option<GeometryRef> {
        GeometryRef::face(self.name.clone(), self.faces.get(face as usize)?.clone()).ok()
    }

    /// The reference to B-rep vertex `name` of this body.
    fn vertex(&self, name: &str) -> Option<GeometryRef> {
        GeometryRef::new(self.name.clone(), Entity::Vertex(name.to_string())).ok()
    }

    /// The reference to B-rep edge `edge` of this body, when it has a name.
    pub fn edge(&self, edge: u32) -> Option<GeometryRef> {
        GeometryRef::new(self.name.clone(), Entity::Edge(self.edges.get(edge as usize)?.clone())).ok()
    }

    /// The faces B-rep edge `edge` of this body bounds (those with names).
    pub fn faces_of_edge(&self, edge: u32) -> Vec<GeometryRef> {
        self.edge_faces.get(edge as usize).into_iter().flatten().filter_map(|&f| self.face(f)).collect()
    }
}

/// Where the mesh's drawn primitives lie on the geometry: built once per model revision from the
/// geometry tags.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Index {
    /// Per element face triangle: the geometry face it lies on (a boundary face's tag, or the
    /// face a shell fills).
    face_tag: Vec<Option<u32>>,
    /// Per element face triangle: the entity its element fills (a body for a solid).
    region_tag: Vec<Option<u32>>,
    /// Per line element: the entity it fills (an edge).
    line_tag: Vec<Option<u32>>,
    /// Element edges on geometry edges: their corner nodes ([`edge_key`]) → tag.
    edge_tag: BTreeMap<(u32, u32), u32>,
    /// Nodes on geometry vertices, and the vertex's tag.
    vertices: Vec<(u32, u32)>,
    /// Per drawn element edge ([`edge_key`]), the element edges of the shown elements on those
    /// corners, by element label: each is a name of the one edge.
    edge_owners: BTreeMap<(u32, u32), Vec<ElementEdge>>,
    /// The model's two-node beams as members, whose ends are picked by halves.
    members: BeamMembers,
}

/// An edge's key, whichever way round its corner nodes come.
fn edge_key(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// For each corner-node key, the element edges with those corners of the elements not `hidden`,
/// by element label.
fn element_edges(model: &Model, hidden: &BTreeSet<u32>, keys: &BTreeSet<(u32, u32)>) -> BTreeMap<(u32, u32), Vec<ElementEdge>> {
    let mut out: BTreeMap<(u32, u32), Vec<ElementEdge>> = BTreeMap::new();
    if keys.is_empty() {
        return out;
    }
    for (&element, e) in model.elements().iter().filter(|(l, _)| !hidden.contains(l)) {
        for (i, local) in e.kind.edges().iter().enumerate() {
            let corner = |k: usize| local.get(k).and_then(|&n| e.nodes.get(n)).copied();
            let (Some(a), Some(b), Ok(edge)) = (corner(0), corner(1), u8::try_from(i + 1)) else { continue };
            let key = edge_key(a, b);
            if keys.contains(&key) {
                out.entry(key).or_default().push(ElementEdge { element, edge });
            }
        }
    }
    out
}

impl Index {
    /// The index of `display`, drawn from `model` without its `hidden` elements.
    pub fn new(model: &Model, display: &DisplayMesh, hidden: &BTreeSet<u32>) -> Index {
        let c = model.classification();
        let dimension = |tag: u32| c.entity(tag).map(|e| e.entity.dimension());
        let tags = |element: u32| c.elements().get(&element);
        let region = |element: u32| tags(element).and_then(|t| t.region);
        let face_tag = display
            .tris
            .iter()
            .map(|t| tags(t.element).and_then(|g| g.faces.get(&t.face).copied().or(g.region.filter(|r| dimension(*r) == Some(2)))))
            .collect();
        let region_tag = display.tris.iter().map(|t| region(t.element)).collect();
        let line_tag = display.lines.iter().map(|l| region(l.element).filter(|r| dimension(*r) == Some(1))).collect();
        let mut edge_tag = BTreeMap::new();
        for (&element, t) in c.elements() {
            for (&edge, &tag) in &t.edges {
                if let Some(nodes) = model.edge_nodes(ElementEdge { element, edge })
                    && let (Some(&a), Some(&b)) = (nodes.first(), nodes.get(1))
                {
                    edge_tag.entry(edge_key(a, b)).or_insert(tag);
                }
            }
        }
        let vertices = c.nodes().iter().filter(|(_, t)| dimension(**t) == Some(0)).map(|(n, t)| (*n, *t)).collect();
        let keys: BTreeSet<(u32, u32)> = display.edges.iter().map(|e| edge_key(e.corners[0], e.corners[1])).collect();
        let edge_owners = element_edges(model, hidden, &keys);
        Index { face_tag, region_tag, line_tag, edge_tag, vertices, edge_owners, members: BeamMembers::new(model) }
    }
}

/// What picking looks at: the drawn display data and the names behind it.
pub struct Picker<'a> {
    /// What the viewport draws: the model's display data, or a results plot's.
    pub display: &'a DisplayMesh,
    pub names: &'a [BodyNames],
    pub model: &'a Model,
    pub index: &'a Index,
    /// Element faces are drawn (and picked).
    pub elements: bool,
    /// Geometry surfaces are drawn (and picked).
    pub geometry: bool,
    /// The geometry's B-rep edges are drawn (and picked), over the mesh too.
    pub curves: bool,
    /// The section view's plane: what lies on its far side is not drawn, so it is not picked,
    /// and a pick ray starts where it enters the kept side (#1591).
    pub section: Option<Plane>,
    /// The section view's caps on the mesh's solid elements ([`mesh_caps`]): a click on one picks
    /// the element it cuts. Empty without a section view.
    pub caps: &'a [CapTri],
}

/// Whether `q`, a point on the plane of triangle `t` whose normal is `n`, lies on the triangle
/// (its edges included, either winding). A triangle with no area seen along `n` holds no point
/// (a cap through a node, its corners coinciding, would hold every one).
/// Whether triangle `t` has an area: its corners neither at one point nor on one line (the area
/// as a fraction of its longest edge squared, [`MIN_CAP_AREA`]). A section view's clipped pieces
/// and caps collapse so where the plane meets a node; such a piece is not drawn.
fn has_area(t: &[Vec3; 3]) -> bool {
    let c = (t[1] - t[0]).cross(t[2] - t[0]);
    let scale = [t[1] - t[0], t[2] - t[0], t[2] - t[1]].iter().map(|e| e.dot(*e)).fold(0.0, f64::max);
    c.dot(c).sqrt() > MIN_CAP_AREA * scale
}

fn on_triangle(t: [Vec3; 3], n: Vec3, q: Vec3) -> bool {
    let area = (t[1] - t[0]).cross(t[2] - t[0]).dot(n).abs();
    let scale = (t[1] - t[0]).dot(t[1] - t[0]).max((t[2] - t[0]).dot(t[2] - t[0]));
    if !(area > MIN_CAP_AREA * scale) {
        return false;
    }
    let side = |a: Vec3, b: Vec3| (b - a).cross(q - a).dot(n);
    let s = [side(t[0], t[1]), side(t[1], t[2]), side(t[2], t[0])];
    s.iter().all(|v| *v >= 0.0) || s.iter().all(|v| *v <= 0.0)
}

/// Where a ray `o + t d` is on the kept side of `plane` (the side [`Plane::distance`] is at most
/// 0): from `t0` to `t1` (infinite when it never leaves). `None` when it never reaches it.
pub fn kept_span(plane: &Plane, o: Vec3, d: Vec3) -> Option<(f64, f64)> {
    let (at, along) = (plane.distance(o), d.dot(plane.normal));
    if at > 0.0 {
        // Starts on the side taken away: kept from where it crosses, if it heads back.
        (along < 0.0).then(|| (-at / along, f64::INFINITY))
    } else if along > 0.0 {
        Some((0.0, -at / along))
    } else {
        Some((0.0, f64::INFINITY))
    }
}

/// The candidate nearest on screen within `radius` whose point passes `visible`: candidates are
/// (index, screen distance, the point to check); the first of the nearest few that passes wins.
fn nearest_passing(mut near: Vec<(usize, f64, Vec3)>, radius: f64, visible: impl Fn(Vec3) -> bool) -> Option<usize> {
    near.retain(|c| c.1 <= radius);
    near.sort_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)));
    near.into_iter().take(VISIBILITY_CHECKS).find(|c| visible(c.2)).map(|c| c.0)
}

/// The first drawn face along a ray.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Surface {
    /// An element face triangle ([`DisplayMesh::tris`]) and the distance.
    Element(usize, f64),
    /// A geometry surface triangle ([`DisplayMesh::surface_tris`]).
    Geometry(usize, f64),
    /// A section view's cap triangle ([`Picker::caps`]).
    Cap(usize, f64),
}

impl Surface {
    fn t(self) -> f64 {
        match self {
            Surface::Element(_, t) | Surface::Geometry(_, t) | Surface::Cap(_, t) => t,
        }
    }

    /// The same hit, `by` further along its ray.
    fn later(self, by: f64) -> Surface {
        match self {
            Surface::Element(i, t) => Surface::Element(i, t + by),
            Surface::Geometry(i, t) => Surface::Geometry(i, t + by),
            Surface::Cap(i, t) => Surface::Cap(i, t + by),
        }
    }
}

impl Picker<'_> {
    fn entity(&self, tag: u32) -> Option<&GeometryRef> {
        self.model.classification().entity(tag)
    }

    /// Whether `p` is drawn: not on the far side of a section view's plane. A point the clipping
    /// put on the plane counts as on it within a rounding error ([`ON_PLANE`] of the slack).
    fn kept(&self, p: Vec3) -> bool {
        self.section.is_none_or(|plane| plane.distance(p) <= self.slack() * ON_PLANE)
    }

    /// The part of segment `a`–`b` a section view draws (all of it without one).
    fn clip(&self, a: Vec3, b: Vec3) -> Option<(Vec3, Vec3)> {
        match &self.section {
            Some(plane) => clip_segment(plane, a, b),
            None => Some((a, b)),
        }
    }

    /// The triangles a section view draws of triangle `p` (`p` itself without one).
    fn clip_tri(&self, p: [Vec3; 3]) -> Vec<[Vec3; 3]> {
        match &self.section {
            // A piece the plane collapses to a point or a line is not drawn (review of #1620).
            Some(plane) => clip_triangle(plane, p).into_iter().filter(has_area).collect(),
            None => vec![p],
        }
    }

    /// The distance along ray `o + t d` to the first drawn point: on a face, or on a section
    /// view's cap; `None` when it hits nothing drawn.
    pub fn first_hit(&self, o: Vec3, d: Vec3) -> Option<f64> {
        self.surface(o, d).map(Surface::t)
    }

    /// The design's own triangle first along the ray on a section view's kept side, drawn or not.
    fn design_hit(&self, o: Vec3, d: Vec3) -> Option<Surface> {
        let (t0, t1) = match &self.section {
            Some(plane) => kept_span(plane, o, d)?,
            None => (0.0, f64::INFINITY),
        };
        let h = self.display.hit_surface(o + d * t0, d)?;
        (h.t + t0 <= t1).then_some(Surface::Geometry(h.index, h.t + t0))
    }

    /// [`nearest_passing`] among the candidates whose point a section view keeps: those it takes
    /// away are never visible, so they do not use up the visibility checks.
    fn nearest_kept(&self, mut near: Vec<(usize, f64, Vec3)>, radius: f64, visible: impl Fn(Vec3) -> bool) -> Option<usize> {
        near.retain(|c| self.kept(c.2));
        nearest_passing(near, radius, visible)
    }

    /// The screen distance from `at` to the drawn part of segment `a`–`b`, and its point nearest
    /// `at`: the candidate a segment makes for a click.
    fn segment_candidate(&self, proj: &Projector, at: [f64; 2], a: Vec3, b: Vec3) -> Option<(f64, Vec3)> {
        let (a, b) = self.clip(a, b)?;
        let (sa, sb) = (proj.screen(a)?, proj.screen(b)?);
        let (distance, k) = segment_distance(at, [sa[0], sa[1]], [sb[0], sb[1]]);
        Some((distance, proj.along(a, b, k)))
    }

    /// The first drawn face a ray hits; an element face wins a tie with a geometry face. With a
    /// section view, only on the kept side: the ray starts where it enters it and ends where it
    /// leaves it.
    fn surface(&self, o: Vec3, d: Vec3) -> Option<Surface> {
        let Some(plane) = &self.section else { return self.first_surface(o, d) };
        let (t0, t1) = kept_span(plane, o, d)?;
        let start = o + d * t0;
        // Entering through the plane where a cap closes the cut: the cut element is what shows.
        if t0 > 0.0
            && self.elements
            && let Some(i) = self.caps.iter().position(|c| on_triangle(c.positions(), plane.normal, start))
        {
            return Some(Surface::Cap(i, t0));
        }
        if let Some(s) = self.first_surface(start, d).map(|s| s.later(t0)).filter(|s| s.t() <= t1) {
            return Some(s);
        }
        // Leaving through the plane where a cap closes the cut (an eye inside the kept part): the
        // cap is what shows there, a kept face before it having won above.
        let end = o + d * t1;
        (t1.is_finite() && self.elements)
            .then(|| self.caps.iter().position(|c| on_triangle(c.positions(), plane.normal, end)))
            .flatten()
            .map(|i| Surface::Cap(i, t1))
    }

    /// [`Picker::surface`] of everything drawn before a section view cuts it.
    fn first_surface(&self, o: Vec3, d: Vec3) -> Option<Surface> {
        let e = self.elements.then(|| self.display.hit_element_face(o, d)).flatten().map(|h| Surface::Element(h.index, h.t));
        let g = self.geometry.then(|| self.display.hit_surface(o, d)).flatten().map(|h| Surface::Geometry(h.index, h.t));
        match (e, g) {
            (Some(e), Some(g)) => Some(if g.t() < e.t() { g } else { e }),
            (e, g) => e.or(g),
        }
    }

    /// The drawn faces' triangles (for a depth map): with a section view, their kept pieces and
    /// its caps.
    fn drawn(&self) -> impl Iterator<Item = [Vec3; 3]> + '_ {
        let e = self.display.tris.iter().filter(|t| self.elements && !t.wire).map(|t| t.p);
        let drawn = e.chain(self.display.surface_tris.iter().filter(|_| self.geometry).map(|t| t.p)).flat_map(|p| self.clip_tri(p));
        drawn.chain(self.caps.iter().filter(|_| self.elements).map(CapTri::positions))
    }

    /// The shown element edge of the lowest label on `corners`.
    fn lowest_owner(&self, corners: [u32; 2]) -> Option<ElementEdge> {
        self.index.edge_owners.get(&edge_key(corners[0], corners[1]))?.first().copied()
    }

    /// The corner key of element edge `e`.
    fn corners_of(&self, e: ElementEdge) -> Option<(u32, u32)> {
        let nodes = self.model.edge_nodes(e)?;
        Some(edge_key(*nodes.first()?, *nodes.get(1)?))
    }

    /// `items` with each element edge as every shown element's edge on its corners, by label.
    pub fn every_owner(&self, items: Vec<Item>) -> Vec<Item> {
        let mut out = Vec::with_capacity(items.len());
        for item in items {
            match item {
                Item::Edge(e) => match self.corners_of(e).and_then(|k| self.index.edge_owners.get(&k)) {
                    Some(owners) => out.extend(owners.iter().copied().map(Item::Edge)),
                    None => out.push(Item::Edge(e)),
                },
                other => out.push(other),
            }
        }
        out
    }

    /// `items` with one element edge per corner pair: the first of each.
    pub fn lowest_owners(&self, items: Vec<Item>) -> Vec<Item> {
        let mut seen = BTreeSet::new();
        items
            .into_iter()
            .filter(|item| match item {
                Item::Edge(e) => self.corners_of(*e).is_none_or(|k| seen.insert(k)),
                _ => true,
            })
            .collect()
    }

    /// How far a point may lie behind the first face along its ray and still be on it.
    fn slack(&self) -> f64 {
        let d = self.display.bounds.diagonal();
        if d.is_finite() { (d * SLACK).max(MIN_SLACK) } else { MIN_SLACK }
    }

    /// Whether `p` is in front: the ray through its pixel reaches it before any drawn face.
    fn visible(&self, proj: &Projector, p: Vec3) -> bool {
        self.visible_within(proj, p, self.slack())
    }

    /// Whether `p` is in front, counting it on the first face along its ray within `slack`.
    fn visible_within(&self, proj: &Projector, p: Vec3, slack: f64) -> bool {
        if !self.kept(p) {
            return false;
        }
        let Some([x, y, _]) = proj.screen(p) else { return false };
        let (o, d) = proj.ray(x, y);
        let along = (p - o).dot(d);
        self.surface(o, d).is_none_or(|s| along <= s.t() + slack)
    }

    /// The candidate nearest on screen to `at` within `radius` that is visible ([`nearest_passing`]).
    fn nearest_visible(&self, proj: &Projector, near: Vec<(usize, f64, Vec3)>, radius: f64) -> Option<usize> {
        self.nearest_kept(near, radius, |p| self.visible(proj, p))
    }

    /// Whether a point of a B-rep edge is in front. The edge's polyline and the drawn faces are
    /// two approximations of the same curve, which can lie apart by the tessellation's chord
    /// error: a point still counts as on the first face within a hundredth of the model's size.
    fn curve_visible(&self, proj: &Projector, p: Vec3) -> bool {
        self.visible_within(proj, p, self.slack() * 100.0)
    }

    /// The design edge (a [`DisplayMesh::curves`] segment's) nearest `at` on screen, visible.
    fn pick_curve(&self, proj: &Projector, at: [f64; 2]) -> Option<GeometryRef> {
        if !self.curves {
            return None;
        }
        let near = self.display.curves.iter().enumerate().filter_map(|(i, c)| {
            let (distance, p) = self.segment_candidate(proj, at, c.a, c.b)?;
            (distance <= EDGE_RADIUS).then_some((i, distance, p))
        });
        let i = self.nearest_kept(near.collect(), EDGE_RADIUS, |p| self.curve_visible(proj, p))?;
        let c = self.display.curves.get(i)?;
        self.names.get(c.body as usize)?.edge(c.edge)
    }

    /// The geometry face of an element face triangle or a geometry triangle.
    fn geometry_face(&self, s: Surface) -> Option<GeometryRef> {
        match s {
            Surface::Element(i, _) => self.entity((*self.index.face_tag.get(i)?)?).cloned(),
            Surface::Geometry(i, _) => {
                let t = self.display.surface_tris.get(i)?;
                self.names.get(t.body as usize)?.face(t.face)
            }
            // A cap lies inside a body, on no face of it.
            Surface::Cap(..) => None,
        }
    }

    /// The body an element face triangle or a geometry triangle belongs to.
    fn body(&self, s: Surface) -> Option<GeometryRef> {
        let name = match s {
            Surface::Element(i, _) => {
                let tag = self.index.region_tag.get(i).copied().flatten().or(self.index.face_tag.get(i).copied().flatten())?;
                self.entity(tag)?.body.clone()
            }
            Surface::Geometry(i, _) => self.names.get(self.display.surface_tris.get(i)?.body as usize)?.name.clone(),
            Surface::Cap(i, _) => {
                let element = self.caps.get(i)?.element;
                let tag = self.model.classification().elements().get(&element)?.region?;
                self.entity(tag)?.body.clone()
            }
        };
        GeometryRef::body(name).ok()
    }

    /// The geometry `resolve` names on the first drawn surface along the ray; where that is an
    /// element face with no geometry tag (a mesh made without the design's tags), the design's own
    /// triangle along the same ray, drawn or not.
    fn on_geometry(&self, o: Vec3, d: Vec3, resolve: impl Fn(Surface) -> Option<GeometryRef>) -> Option<GeometryRef> {
        let first = self.surface(o, d)?;
        resolve(first).or_else(|| match first {
            Surface::Element(..) => resolve(self.design_hit(o, d)?),
            Surface::Geometry(..) | Surface::Cap(..) => None,
        })
    }

    /// The drawn beam under pixel `at` and the point on its axis there: the first drawn section
    /// the ray hits, else the axis nearest `at`.
    fn beam_at(&self, proj: &Projector, at: [f64; 2]) -> Option<(&DisplayLine, Vec3)> {
        if !self.elements {
            return None;
        }
        let (o, d) = proj.ray(at[0], at[1]);
        let sections = self.display.beam_tris.iter().enumerate().flat_map(|(i, t)| self.clip_tri(t.p).into_iter().map(move |p| (i, p)));
        if let Some(h) = first_hit_of(o, d, sections)
            && self.surface(o, d).is_none_or(|s| h.t <= s.t() + self.slack())
            && let Some(t) = self.display.beam_tris.get(h.index)
            && let Some(l) = self.display.lines.iter().find(|l| l.element == t.element)
        {
            return Some((l, o + d * h.t));
        }
        let near = self.display.lines.iter().enumerate().filter(|(_, l)| l.kind == ElementKind::Beam2).filter_map(|(i, l)| {
            let (distance, p) = self.segment_candidate(proj, at, l.a, l.b)?;
            Some((i, distance, p))
        });
        let near: Vec<(usize, f64, Vec3)> = near.collect();
        let i = self.nearest_visible(proj, near.clone(), EDGE_RADIUS)?;
        Some((self.display.lines.get(i)?, near.iter().find(|n| n.0 == i)?.2))
    }

    /// The part of the drawn beam `l` between the shares `from` and `to` of its length from its
    /// first node.
    fn beam_part(l: &DisplayLine, [from, to]: [f64; 2]) -> (Vec3, Vec3) {
        (l.a + (l.b - l.a) * from, l.a + (l.b - l.a) * to)
    }

    /// The pieces of the triangle `t` of the drawn section of beam `l` between the shares `share` of its length.
    fn section_part(l: &DisplayLine, share: [f64; 2], t: [Vec3; 3]) -> Vec<[Vec3; 3]> {
        let (a, b) = Self::beam_part(l, share);
        // Cut across the beam where the part stops.
        let (Some(start), Some(stop)) = (Plane::new(a, a - b), Plane::new(b, b - a)) else { return Vec::new() };
        clip_triangle(&start, t).into_iter().flat_map(|p| clip_triangle(&stop, p)).filter(has_area).collect()
    }

    /// What is under pixel `at` with `filter`.
    pub fn pick(&self, proj: &Projector, at: [f64; 2], filter: Filter) -> Option<Item> {
        if !(at[0].is_finite() && at[1].is_finite()) {
            return None;
        }
        let (o, d) = proj.ray(at[0], at[1]);
        let screen = |p: Vec3| proj.screen(p).map(|s| ((s[0] - at[0]).powi(2) + (s[1] - at[1]).powi(2)).sqrt());
        match filter {
            Filter::Faces => self.on_geometry(o, d, |s| self.geometry_face(s)).map(Item::Geometry),
            Filter::Bodies => self.on_geometry(o, d, |s| self.body(s)).map(Item::Geometry),
            Filter::ElementFaces => match self.surface(o, d)? {
                Surface::Element(i, _) => {
                    let t = self.display.tris.get(i)?;
                    Some(Item::Face(ElementFace { element: t.element, face: t.seen_face(d) }))
                }
                // A cap is a cut through an element, none of its faces.
                Surface::Geometry(..) | Surface::Cap(..) => None,
            },
            Filter::Elements => {
                let lines = self.display.lines.iter().enumerate().filter_map(|(i, l)| {
                    let (distance, p) = self.segment_candidate(proj, at, l.a, l.b)?;
                    Some((i, distance, p))
                });
                if let Some(l) = self.nearest_visible(proj, lines.collect(), EDGE_RADIUS).and_then(|i| self.display.lines.get(i)) {
                    return Some(Item::Element(l.element));
                }
                match self.surface(o, d)? {
                    Surface::Element(i, _) => self.display.tris.get(i).map(|t| Item::Element(t.element)),
                    Surface::Cap(i, _) => self.caps.get(i).map(|c| Item::Element(c.element)),
                    Surface::Geometry(..) => None,
                }
            }
            Filter::ElementEdges => {
                let near = self.display.edges.iter().enumerate().filter_map(|(i, e)| {
                    let (distance, p) = self.segment_candidate(proj, at, e.p[0], e.p[1])?;
                    Some((i, distance, p))
                });
                let e = self.display.edges.get(self.nearest_visible(proj, near.collect(), EDGE_RADIUS)?)?;
                self.lowest_owner(e.corners).map(Item::Edge)
            }
            Filter::BeamEnds => {
                let (l, p) = self.beam_at(proj, at)?;
                let along = l.b - l.a;
                let t = (p - l.a).dot(along) / along.dot(along);
                self.index.members.nearest_end(l.element, if t.is_finite() { t.clamp(0.0, 1.0) } else { 0.0 }).map(Item::BeamEnd)
            }
            Filter::Nodes => {
                let near = self.display.nodes.iter().enumerate().filter_map(|(i, n)| Some((i, screen(n.p)?, n.p))).collect();
                self.nearest_visible(proj, near, POINT_RADIUS).and_then(|i| self.display.nodes.get(i)).map(|n| Item::Node(n.label))
            }
            Filter::Vertices => {
                // A design's B-rep vertices first, by their persistent names.
                if self.curves {
                    let design: Vec<(&BodyNames, &(String, Vec3))> = self.names.iter().flat_map(|b| b.vertices.iter().map(move |v| (b, v))).collect();
                    let near = design.iter().enumerate().filter_map(|(i, (_, (_, p)))| Some((i, screen(*p)?, *p))).collect();
                    if let Some((b, (name, _))) = self.nearest_kept(near, POINT_RADIUS, |p| self.curve_visible(proj, p)).and_then(|i| design.get(i)) {
                        return b.vertex(name).map(Item::Geometry);
                    }
                }
                let tagged = &self.index.vertices;
                let near = tagged.iter().enumerate().filter_map(|(i, (n, _))| {
                    let p = self.display.node_position(*n)?;
                    Some((i, screen(p)?, p))
                });
                let (_, tag) = tagged.get(self.nearest_visible(proj, near.collect(), POINT_RADIUS)?)?;
                self.entity(*tag).cloned().map(Item::Geometry)
            }
            Filter::Edges => {
                // A design's B-rep edges first: they are what an edge is named by before meshing,
                // and what seeds and sets refer to after.
                if let Some(g) = self.pick_curve(proj, at) {
                    return Some(Item::Geometry(g));
                }
                // Element edges and line elements on geometry edges.
                let mut tagged: Vec<(Vec3, Vec3, u32)> = self
                    .display
                    .edges
                    .iter()
                    .filter_map(|e| Some((e.p[0], e.p[1], *self.index.edge_tag.get(&edge_key(e.corners[0], e.corners[1]))?)))
                    .collect();
                tagged.extend(self.display.lines.iter().zip(&self.index.line_tag).filter_map(|(l, t)| Some((l.a, l.b, (*t)?))));
                let near = tagged.iter().enumerate().filter_map(|(i, (a, b, _))| {
                    // The drawn part's point nearest the pointer on screen is the one checked.
                    let (distance, p) = self.segment_candidate(proj, at, *a, *b)?;
                    Some((i, distance, p))
                });
                let (_, _, tag) = tagged.get(self.nearest_visible(proj, near.collect(), EDGE_RADIUS)?)?;
                self.entity(*tag).cloned().map(Item::Geometry)
            }
        }
    }

    /// What `filter` picks inside the screen box `rect` ([x0, y0, x1, y1], any two opposite
    /// corners), sorted: a node or vertex whose point is inside; an element face, element or
    /// element edge whose drawn pieces are all inside; a geometry face, body or edge whose every
    /// drawn piece is inside. Unless `through`, only what is visible counts (a point, or a piece's
    /// centre, in front of every drawn face). ([`Selection::apply`] keeps at most
    /// [`MAX_SELECTION`].)
    pub fn pick_box(&self, proj: &Projector, rect: [f64; 4], filter: Filter, through: bool) -> Vec<Item> {
        if !rect.iter().all(|v| v.is_finite()) {
            return Vec::new();
        }
        let (x0, x1, y0, y1) = (rect[0].min(rect[2]), rect[0].max(rect[2]), rect[1].min(rect[3]), rect[1].max(rect[3]));
        let inside = |p: Vec3| proj.screen(p).is_some_and(|s| (x0..=x1).contains(&s[0]) && (y0..=y1).contains(&s[1]));
        // The half of a beam is seen by its drawn section, which also hides the beams behind it.
        let sections: Vec<_> = self.display.beam_tris.iter().filter(|_| self.elements && filter == Filter::BeamEnds).collect();
        let drawn_sections = sections.iter().flat_map(|t| self.clip_tri(t.p));
        let depth = if through { None } else { DepthMap::new(proj, self.drawn().chain(drawn_sections)) };
        if !through && depth.is_none() {
            return Vec::new();
        }
        let seen = |p: Vec3| depth.as_ref().is_none_or(|d| d.visible(p));
        // Per item: every drawn piece inside, and some piece seen. With a section view the pieces
        // are what it draws: a triangle's or segment's kept part, nothing of what it takes away
        // (an element the plane cuts is drawn, capped, so it counts).
        let mut found: BTreeMap<Item, (bool, bool)> = BTreeMap::new();
        // Callers pass only drawn pieces: clipped triangles and segments, kept points.
        let mut piece = |item: Item, points: &[Vec3], centre: Vec3| {
            let e = found.entry(item).or_insert((true, false));
            e.0 &= points.iter().all(|p| inside(*p));
            e.1 |= seen(centre);
        };
        let tri_centre = |p: &[Vec3; 3]| (p[0] + p[1] + p[2]) * (1.0 / 3.0);
        // A wireframe body's faces are not drawn, so a box does not take them.
        let elements = self.display.tris.iter().enumerate().filter(|(_, t)| self.elements && !t.wire);
        match filter {
            Filter::Nodes => {
                for n in self.display.nodes.iter().filter(|n| self.kept(n.p)) {
                    piece(Item::Node(n.label), &[n.p], n.p);
                }
            }
            Filter::ElementFaces | Filter::Elements => {
                let faces = filter == Filter::ElementFaces;
                for (_, t) in elements {
                    let centre = tri_centre(&t.p);
                    let item = if faces {
                        let dir = proj.screen(centre).map_or(Vec3::ZERO, |s| proj.ray(s[0], s[1]).1);
                        Item::Face(ElementFace { element: t.element, face: t.seen_face(dir) })
                    } else {
                        Item::Element(t.element)
                    };
                    for q in self.clip_tri(t.p) {
                        piece(item.clone(), &q, tri_centre(&q));
                    }
                }
                if !faces {
                    for l in &self.display.lines {
                        if let Some((a, b)) = self.clip(l.a, l.b) {
                            piece(Item::Element(l.element), &[a, b], (a + b) * 0.5);
                        }
                    }
                    // A section view's caps: an element inside the body, whose faces are all
                    // hidden, is drawn by its cap alone.
                    for c in self.caps.iter().filter(|c| self.elements && has_area(&c.positions())) {
                        let p = c.positions();
                        piece(Item::Element(c.element), &p, tri_centre(&p));
                    }
                }
            }
            Filter::ElementEdges => {
                for e in &self.display.edges {
                    if let (Some(edge), Some((a, b))) = (self.lowest_owner(e.corners), self.clip(e.p[0], e.p[1])) {
                        piece(Item::Edge(edge), &[a, b], (a + b) * 0.5);
                    }
                }
            }
            Filter::BeamEnds => {
                // The half of a beam an end is shown as, all inside.
                let ends = self.index.members.members.iter().filter_map(|m| BeamMembers::ends(m)).flatten();
                let lines: BTreeMap<u32, &DisplayLine> = self.display.lines.iter().filter(|_| self.elements).map(|l| (l.element, l)).collect();
                let mut around: BTreeMap<u32, Vec<[Vec3; 3]>> = BTreeMap::new();
                for t in &sections {
                    around.entry(t.element).or_default().push(t.p);
                }
                for end in ends {
                    for (element, share) in self.index.members.half(end) {
                        let Some(line) = lines.get(&element) else { continue };
                        let (a, b) = Self::beam_part(line, share);
                        let Some((a, b)) = self.clip(a, b) else { continue };
                        // Its axis is inside its section: a piece of that is what can be seen, or the line of a beam
                        // without one.
                        let part = around.get(&element).into_iter().flatten().flat_map(|t| Self::section_part(line, share, *t));
                        let centres: Vec<Vec3> = part.flat_map(|p| self.clip_tri(p)).map(|p| tri_centre(&p)).collect();
                        let centre = centres.iter().find(|c| seen(**c)).or(centres.first()).copied().unwrap_or((a + b) * 0.5);
                        piece(Item::BeamEnd(end), &[a, b], centre);
                    }
                }
            }
            Filter::Faces | Filter::Bodies => {
                let item = |s: Surface| if filter == Filter::Faces { self.geometry_face(s) } else { self.body(s) };
                for (i, t) in elements {
                    if let Some(g) = item(Surface::Element(i, 0.0)) {
                        for q in self.clip_tri(t.p) {
                            piece(Item::Geometry(g.clone()), &q, tri_centre(&q));
                        }
                    }
                }
                for (i, t) in self.display.surface_tris.iter().enumerate().filter(|_| self.geometry) {
                    if let Some(g) = item(Surface::Geometry(i, 0.0)) {
                        for q in self.clip_tri(t.p) {
                            piece(Item::Geometry(g.clone()), &q, tri_centre(&q));
                        }
                    }
                }
                // A cut body's caps are its own (a cap is no face): seen from the side taken
                // away, they may be all of the body that shows.
                if filter == Filter::Bodies {
                    for (i, c) in self.caps.iter().enumerate().filter(|(_, c)| self.elements && has_area(&c.positions())) {
                        if let Some(g) = self.body(Surface::Cap(i, 0.0)) {
                            let p = c.positions();
                            piece(Item::Geometry(g), &p, tri_centre(&p));
                        }
                    }
                }
            }
            Filter::Edges => {
                for c in self.display.curves.iter().filter(|_| self.curves) {
                    if let (Some(g), Some((a, b))) = (self.names.get(c.body as usize).and_then(|b| b.edge(c.edge)), self.clip(c.a, c.b)) {
                        piece(Item::Geometry(g), &[a, b], (a + b) * 0.5);
                    }
                }
                for e in &self.display.edges {
                    let g = self.index.edge_tag.get(&edge_key(e.corners[0], e.corners[1])).and_then(|t| self.entity(*t));
                    if let (Some(g), Some((a, b))) = (g, self.clip(e.p[0], e.p[1])) {
                        piece(Item::Geometry(g.clone()), &[a, b], (a + b) * 0.5);
                    }
                }
                for (l, t) in self.display.lines.iter().zip(&self.index.line_tag) {
                    if let (Some(g), Some((a, b))) = (t.and_then(|t| self.entity(t)), self.clip(l.a, l.b)) {
                        piece(Item::Geometry(g.clone()), &[a, b], (a + b) * 0.5);
                    }
                }
            }
            Filter::Vertices => {
                for body in self.names.iter().filter(|_| self.curves) {
                    for (name, p) in body.vertices.iter().filter(|(_, p)| self.kept(*p)) {
                        if let Some(g) = body.vertex(name) {
                            piece(Item::Geometry(g), &[*p], *p);
                        }
                    }
                }
                for (n, t) in &self.index.vertices {
                    if let (Some(p), Some(g)) = (self.display.node_position(*n).filter(|p| self.kept(*p)), self.entity(*t)) {
                        piece(Item::Geometry(g.clone()), &[p], p);
                    }
                }
            }
        }
        found.into_iter().filter(|(_, (all, any))| *all && *any).map(|(item, _)| item).collect()
    }

    /// The selection and the hovered item drawn over the scene: their faces in `selected` (or
    /// `hover`) colour, their edges as wide lines and their nodes as large points.
    pub fn overlay(&self, selection: &Selection, hover: Option<&Item>, selected: Rgb, hover_color: Rgb) -> Scene {
        let mut s = Scene::default();
        self.mark(&Marks::of(self, selection.items().iter()), selected, &mut s);
        if let Some(h) = hover {
            self.mark(&Marks::of(self, std::iter::once(h)), hover_color, &mut s);
        }
        s
    }

    /// `items` (a set's members) drawn over the scene in `color`.
    pub fn items_overlay(&self, items: &[Item], color: Rgb) -> Scene {
        let mut s = Scene::default();
        self.mark(&Marks::of(self, items.iter()), color, &mut s);
        s
    }

    /// The hovered item drawn over the scene in `color`. With `fill` off (while result contours
    /// are shown) its faces are left out and only their outline, edges and nodes are drawn, so
    /// the hover never hides the colours under the pointer.
    pub fn hover(&self, item: &Item, color: Rgb, fill: bool) -> Scene {
        let mut s = Scene::default();
        self.mark(&Marks::of(self, std::iter::once(item)), color, &mut s);
        if !fill {
            s.tris.clear();
        }
        s
    }

    fn mark(&self, m: &Marks, color: Rgb, s: &mut Scene) {
        if m.is_empty() {
            return;
        }
        let first = s.tris.len();
        let flag = |flags: &[bool], tag: Option<u32>| tag.is_some_and(|t| flags.get(t as usize).copied().unwrap_or(false));
        let on = |tag: Option<u32>| flag(&m.tags, tag);
        let in_body = |tag: Option<u32>| flag(&m.in_bodies, tag);
        if self.elements {
            for (i, t) in self.display.tris.iter().enumerate() {
                let (face, region) = (self.index.face_tag.get(i).copied().flatten(), self.index.region_tag.get(i).copied().flatten());
                // A shell's triangle draws both of its sides.
                let shell_back = t.kind.dimension() == 2 && m.faces.contains(&ElementFace { element: t.element, face: 2 });
                if m.elements.contains(&t.element)
                    || m.faces.contains(&ElementFace { element: t.element, face: t.face })
                    || shell_back
                    || on(face)
                    || in_body(region)
                    || in_body(face)
                {
                    s.tris.push(SceneTri::flat(t.p, t.normal, color));
                }
            }
            for (l, tag) in self.display.lines.iter().zip(&self.index.line_tag) {
                if m.elements.contains(&l.element) || on(*tag) {
                    s.lines.push(SceneLine { a: l.a, b: l.b, color, width: EDGE_WIDTH });
                }
                for share in m.beam_halves.get(&l.element).into_iter().flatten() {
                    let (a, b) = Self::beam_part(l, *share);
                    s.lines.push(SceneLine { a, b, color, width: BEAM_HALF_WIDTH });
                }
            }
            if !m.beam_halves.is_empty() {
                self.mark_sections(m, color, s);
            }
        }
        if self.geometry && !m.refs.is_empty() {
            // Which faces of each drawn body are marked, worked out once per face.
            let marked: Vec<Vec<bool>> = self
                .names
                .iter()
                .map(|body| {
                    (0..body.faces.len())
                        .map(|f| {
                            let face = body.face(u32::try_from(f).unwrap_or(u32::MAX));
                            m.refs.iter().any(|r| match &r.entity {
                                Entity::Body => r.body == body.name,
                                _ => face.as_ref().is_some_and(|g| r.selects(g)),
                            })
                        })
                        .collect()
                })
                .collect();
            let whole = |b: usize| self.names.get(b).is_some_and(|n| m.bodies.contains(&n.name));
            for t in &self.display.surface_tris {
                let b = t.body as usize;
                if whole(b) || marked.get(b).and_then(|f| f.get(t.face as usize)).copied().unwrap_or(false) {
                    s.tris.push(SceneTri::flat(t.p, t.normal, color));
                }
            }
        }
        outline(s, first, color);
        // A design edge is marked along its own polyline, which the scene draws over the mesh too
        // (most meshes do not tag their element edges with the design's edge names), and along
        // the mesh's edges a mesh does tag with it (below).
        if m.edges && self.curves {
            // Which edges of each drawn body are marked, worked out once per edge.
            let marked: Vec<Vec<bool>> = self
                .names
                .iter()
                .map(|body| {
                    (0..body.edges.len())
                        .map(|e| body.edge(u32::try_from(e).unwrap_or(u32::MAX)).is_some_and(|g| m.refs.iter().any(|r| r.selects(&g))))
                        .collect()
                })
                .collect();
            for c in &self.display.curves {
                if marked.get(c.body as usize).and_then(|b| b.get(c.edge as usize)).copied().unwrap_or(false) {
                    s.lines.push(SceneLine { a: c.a, b: c.b, color, width: EDGE_WIDTH });
                }
            }
        }
        if m.edges || !m.element_edges.is_empty() {
            for e in &self.display.edges {
                let key = edge_key(e.corners[0], e.corners[1]);
                if m.element_edges.contains(&key) || (m.edges && on(self.index.edge_tag.get(&key).copied())) {
                    s.lines.push(SceneLine { a: e.p[0], b: e.p[1], color, width: EDGE_WIDTH });
                }
            }
        }
        if m.vertices && self.curves {
            for body in self.names {
                for (name, p) in &body.vertices {
                    if body.vertex(name).is_some_and(|g| m.refs.iter().any(|r| r.selects(&g))) {
                        s.points.push(ScenePoint { p: *p, color, size: NODE_SIZE });
                    }
                }
            }
        }
        let vertices = self.index.vertices.iter().filter(|_| m.vertices).filter(|(_, t)| on(Some(*t))).map(|(n, _)| *n);
        for n in m.nodes.iter().copied().chain(vertices) {
            if let Some(p) = self.display.node_position(n) {
                s.points.push(ScenePoint { p, color, size: NODE_SIZE });
            }
        }
    }
}

impl Picker<'_> {
    /// The drawn sections of the beams, over the halves `m` marks.
    fn mark_sections(&self, m: &Marks, color: Rgb, s: &mut Scene) {
        let lines: BTreeMap<u32, &DisplayLine> =
            self.display.lines.iter().filter(|l| m.beam_halves.contains_key(&l.element)).map(|l| (l.element, l)).collect();
        for t in &self.display.beam_tris {
            let (Some(l), Some(shares)) = (lines.get(&t.element), m.beam_halves.get(&t.element)) else { continue };
            for share in shares {
                s.tris.extend(Self::section_part(l, *share, t.p).into_iter().map(|p| SceneTri::flat(p, t.normal, color)));
            }
        }
    }
}

/// The outline of the triangles `s.tris[first..]`: their sides no other of them shares, drawn as
/// lines so a highlight reads at a glance.
fn outline(s: &mut Scene, first: usize, color: Rgb) {
    let key = |p: Vec3| [p.x, p.y, p.z].map(f64::to_bits);
    let mut sides: Vec<([[u64; 3]; 2], Vec3, Vec3)> = Vec::new();
    for t in s.tris.get(first..).unwrap_or(&[]) {
        for (a, b) in [(t.p[0], t.p[1]), (t.p[1], t.p[2]), (t.p[2], t.p[0])] {
            let (ka, kb) = (key(a), key(b));
            sides.push((if ka < kb { [ka, kb] } else { [kb, ka] }, a, b));
        }
    }
    sides.sort_by_key(|x| x.0);
    for run in sides.chunk_by(|x, y| x.0 == y.0) {
        if let [(_, a, b)] = run {
            s.lines.push(SceneLine { a: *a, b: *b, color, width: OUTLINE_WIDTH });
        }
    }
}

/// What a group of items marks, for drawing.
#[derive(Default)]
struct Marks {
    /// Geometry tags selected (by index).
    tags: Vec<bool>,
    /// Geometry tags of an entity of a body selected whole.
    in_bodies: Vec<bool>,
    /// Bodies selected whole.
    bodies: BTreeSet<String>,
    /// The geometry references (for the drawn geometry surfaces).
    refs: Vec<GeometryRef>,
    /// Whether an edge or a vertex is among the references.
    edges: bool,
    vertices: bool,
    nodes: BTreeSet<u32>,
    elements: BTreeSet<u32>,
    faces: BTreeSet<ElementFace>,
    /// Element edges, by their corner nodes ([`edge_key`]).
    element_edges: BTreeSet<(u32, u32)>,
    /// Halves of beams: per element, the shares of its length between which it is marked.
    beam_halves: BTreeMap<u32, Vec<[f64; 2]>>,
}

impl Marks {
    fn of<'a>(p: &Picker, items: impl Iterator<Item = &'a Item>) -> Marks {
        let c = p.model.classification();
        let n = c.entities().len();
        let mut m = Marks { tags: vec![false; n], in_bodies: vec![false; n], ..Marks::default() };
        for item in items {
            match item {
                Item::Geometry(g) => {
                    match g.entity {
                        Entity::Body => {
                            m.bodies.insert(g.body.clone());
                        }
                        Entity::Edge(_) => m.edges = true,
                        Entity::Vertex(_) => m.vertices = true,
                        Entity::Face(_) => {}
                    }
                    for t in c.tags_selected_by(g) {
                        if let Some(slot) = m.tags.get_mut(t as usize) {
                            *slot = true;
                        }
                    }
                    m.refs.push(g.clone());
                }
                Item::Node(n) => {
                    m.nodes.insert(*n);
                }
                Item::Element(e) => {
                    m.elements.insert(*e);
                }
                Item::Face(f) => {
                    m.faces.insert(*f);
                }
                Item::Edge(e) => {
                    if let Some(n) = p.model.edge_nodes(*e)
                        && let (Some(&a), Some(&b)) = (n.first(), n.get(1))
                    {
                        m.element_edges.insert(edge_key(a, b));
                    }
                }
                Item::BeamEnd(end) => {
                    for (element, share) in p.index.members.half(*end) {
                        m.beam_halves.entry(element).or_default().push(share);
                    }
                }
            }
        }
        if !m.bodies.is_empty() {
            for (slot, e) in m.in_bodies.iter_mut().zip(c.entities()) {
                *slot = m.bodies.contains(&e.body);
            }
        }
        m
    }

    fn is_empty(&self) -> bool {
        self.refs.is_empty()
            && self.nodes.is_empty()
            && self.elements.is_empty()
            && self.faces.is_empty()
            && self.element_edges.is_empty()
            && self.beam_halves.is_empty()
    }
}

/// Where a command form puts the selection.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Target {
    /// The members themselves (a set's definition).
    Members,
    /// A set made from the selection, named in `target: {"set"}` (boundary conditions, forces).
    TargetSet,
    /// A set made from the selection, named in `set` (sections, couplings, surface and body
    /// loads).
    Set,
    /// The selected geometry edges, as `edges: [{body, edge}]` (edge seeds).
    Edges,
    /// A point at what is selected (`geometry.centre`: a vertex, a node, a hole's centre, a
    /// centroid), as the reference point's `xyz`.
    Position,
    /// A datum point on what is selected: at a vertex, along an edge, at a face's centre, or at
    /// the point `geometry.centre` finds (a hole's centre, nodes, several items).
    DatumPoint,
    /// The selected bodies (or the bodies of the selected faces, edges and vertices) as the
    /// `bodies` list (the cells of a partitioned mesh).
    Bodies,
    /// The one body picked (or the body of a picked face, edge or vertex) as `body`: the solid a
    /// midsurface is made of, the body a surface check checks. Its form shows the body in a box
    /// of its own, not as a selection.
    Body,
    /// The face picked as `face: {body, face}` (the face a split cuts, the face an absorption
    /// takes out); for an absorption, a second face of the same body is the one it goes `into`.
    Face,
    /// The selected faces as an extrusion's `source` while it has none, then as its
    /// `to_surface`: pick the source face, then the target surface.
    ExtrudeFaces,
    /// The selected geometry faces as `faces: [{body, face}]`, in place of a sphere or labels
    /// (the faces Relax Nodes relaxes, the faces a local size refines).
    Faces,
    /// What a hex method is held to ([`with_hex_picks`]): a face as its `source` (a sweep's
    /// `target` once it has one), an edge as an extrusion's `direction` or a revolution's
    /// `axis`, all on one `body`; picked bodies alone as `bodies`.
    HexMethod,
    /// The selected beam ends, as `ends: [{element, end}]`.
    BeamEnds,
}

/// Where command `id`'s form takes the selection, if it does. `params` (the form's current
/// parameters) tells a force (target) from a pressure (set).
pub fn target(id: &str, params: &Value) -> Option<Target> {
    match id {
        "model.set.create" | "model.set.edit" => Some(Target::Members),
        "mesh.seed.edge" | "mesh.seed.clear" => Some(Target::Edges),
        "model.reference_point.create" | "model.reference_point.edit" => Some(Target::Position),
        "geometry.datum.point" | "geometry.datum.point.edit" => Some(Target::DatumPoint),
        "mesh.cells" => Some(Target::Bodies),
        "model.beam.ends" if params.get("set").and_then(Value::as_str).is_none_or(str::is_empty) => Some(Target::BeamEnds),
        "geometry.midsurface" => Some(Target::Body),
        "mesh.surface.check" if params.get("surface").is_none_or(Value::is_null) => Some(Target::Body),
        "geometry.faces.merge" => Some(Target::Faces),
        "geometry.face.split" => Some(Target::Face),
        "geometry.face.absorb" if params.get("from_check") != Some(&Value::Bool(true)) => Some(Target::Face),
        "mesh.hex.extrude" => Some(Target::ExtrudeFaces),
        "mesh.node.relax" | "mesh.seed.face" | "model.fluid_region.boundary" => Some(Target::Faces),
        "mesh.size.set" => match SizeRegion::of(params) {
            SizeRegion::Faces => Some(Target::Faces),
            SizeRegion::Bodies => Some(Target::Bodies),
            SizeRegion::Box | SizeRegion::Sphere => None,
        },
        "mesh.hex.generate" if !hex_slots(params).is_empty() => Some(Target::HexMethod),
        // A mesher on picked bodies (its Bodies row on Picked); on every body it takes no picks.
        "mesh.hex.generate" | "mesh.tet.generate" | "mesh.hex.octree" | "mesh.shell"
            if ["body", "bodies"].iter().any(|k| params.get(k).is_some_and(|v| !v.is_null())) =>
        {
            Some(Target::Bodies)
        }
        "model.boundary_condition.create" | "model.boundary_condition.edit" => Some(Target::TargetSet),
        "model.section.create" | "model.section.edit" | "model.coupling.create" | "model.coupling.edit" | "interaction.rigid_wall" => {
            Some(Target::Set)
        }
        "model.load.create" | "model.load.edit" => {
            let kind = params.get("type").and_then(Value::as_str);
            Some(if matches!(kind, None | Some("force" | "moment" | "temperature")) { Target::TargetSet } else { Target::Set })
        }
        _ => None,
    }
}

/// The one region a local size (`mesh.size.set`) refines, by the key its parameters hold: faces
/// (also while none is given), bodies, a box or a sphere.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SizeRegion {
    Faces,
    Bodies,
    Box,
    Sphere,
}

impl SizeRegion {
    pub const ALL: [SizeRegion; 4] = [SizeRegion::Faces, SizeRegion::Bodies, SizeRegion::Box, SizeRegion::Sphere];

    /// The parameter that holds this region.
    pub fn key(self) -> &'static str {
        match self {
            SizeRegion::Faces => "faces",
            SizeRegion::Bodies => "bodies",
            SizeRegion::Box => "box",
            SizeRegion::Sphere => "sphere",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            SizeRegion::Faces => "Faces",
            SizeRegion::Bodies => "Bodies",
            SizeRegion::Box => "Box",
            SizeRegion::Sphere => "Sphere",
        }
    }

    /// The region `params` holds: the first of bodies, box and sphere present, else faces.
    pub fn of(params: &Value) -> SizeRegion {
        [SizeRegion::Bodies, SizeRegion::Box, SizeRegion::Sphere]
            .into_iter()
            .find(|r| params.get(r.key()).is_some_and(|v| !v.is_null()))
            .unwrap_or(SizeRegion::Faces)
    }
}

/// The filter command `id`'s form picks with, when its target is one kind of entity: edges for
/// edge seeds, faces for face seeds, an extrusion and a local size on faces, bodies for cells and
/// a local size on bodies, the vertex, edge or face a datum point is defined on, and what the Hex
/// form's active pick `slot` takes.
pub fn form_filter(id: &str, params: &Value, slot: Option<Slot>) -> Option<Filter> {
    match (target(id, params), id) {
        (Some(Target::Edges), _) => return Some(Filter::Edges),
        (Some(Target::BeamEnds), _) => return Some(Filter::BeamEnds),
        (Some(Target::ExtrudeFaces | Target::Face), _)
        | (Some(Target::Faces), "mesh.seed.face" | "mesh.size.set" | "geometry.faces.merge" | "model.fluid_region.boundary") => {
            return Some(Filter::Faces);
        }
        (Some(Target::Bodies | Target::Body), _) => return Some(Filter::Bodies),
        (Some(Target::HexMethod), _) => {
            let picking_bodies = params.get("bodies").and_then(Value::as_array).is_some_and(Vec::is_empty);
            return match slot.or_else(|| hex_default_slot(params)) {
                _ if picking_bodies => Some(Filter::Bodies),
                slot => slot.map(Slot::filter),
            };
        }
        _ => {}
    }
    match id {
        "geometry.datum.point" | "geometry.datum.point.edit" => match params.pointer("/by/type").and_then(Value::as_str) {
            Some("vertex") => Some(Filter::Vertices),
            Some("edge") => Some(Filter::Edges),
            Some("face_centre") => Some(Filter::Faces),
            _ => None,
        },
        _ => None,
    }
}

/// The picks form parameters `params` already hold for `target`, as items: the design edges,
/// faces or bodies they name. Empty for a set target (a set is not a pick) and for anything that
/// does not read as geometry.
pub fn form_picks(target: Target, params: &Value) -> Vec<Item> {
    if target == Target::BeamEnds {
        let held = params.get("ends").and_then(Value::as_array).into_iter().flatten();
        return held.filter_map(beam_end).take(MAX_SELECTION).map(Item::BeamEnd).collect();
    }
    let geometry = match target {
        Target::Edges => params.get("edges").cloned(),
        Target::Faces => params.get("faces").cloned(),
        Target::Bodies => Some(picked_bodies(params)),
        Target::Face => {
            let mut held: Vec<Value> = params.get("face").filter(|f| f.is_object()).cloned().into_iter().collect();
            if let (Some(body), Some(into)) = (params.pointer("/face/body").and_then(Value::as_str), params.get("into").and_then(Value::as_str)) {
                held.push(json!({"body": body, "face": into}));
            }
            Some(Value::Array(held))
        }
        Target::HexMethod => {
            let body = params.get("body").and_then(Value::as_str);
            let name = |k: &str| params.get(k).and_then(Value::as_str).filter(|n| !n.is_empty());
            let mut held: Vec<Value> = Vec::new();
            if let Some(b) = body {
                held.extend(["source", "target"].into_iter().filter_map(name).map(|f| json!({"body": b, "face": f})));
                held.extend(["direction", "axis"].into_iter().filter_map(name).map(|e| json!({"body": b, "edge": e})));
            }
            held.extend(params.get("to_surface").and_then(Value::as_array).into_iter().flatten().cloned());
            Some(if held.is_empty() { picked_bodies(params) } else { Value::Array(held) })
        }
        _ => None,
    };
    geometry.and_then(|g| items_from_params(&json!({"geometry": g})).ok()).unwrap_or_default()
}

/// The bodies `params` name (`bodies`, `body`) as geometry.
fn picked_bodies(params: &Value) -> Value {
    let mut names: Vec<&str> =
        params.get("bodies").and_then(Value::as_array).map(|n| n.iter().filter_map(Value::as_str).collect()).unwrap_or_default();
    names.extend(params.get("body").and_then(Value::as_str));
    Value::Array(names.into_iter().map(|b| json!({"body": b})).collect())
}

/// A box of the Hex form that takes a pick from the view: the active one decides what the view
/// picks and where a pick goes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Slot {
    /// The face a sweep or an extrusion starts from.
    Source,
    /// The face a sweep ends on.
    Target,
    /// A revolution's axis, a straight edge.
    Axis,
    /// The surfaces an extrusion ends on instead of its opposite face: faces of any body.
    Surface,
}

impl Slot {
    /// The parameter it fills.
    pub fn key(self) -> &'static str {
        match self {
            Slot::Source => "source",
            Slot::Target => "target",
            Slot::Axis => "axis",
            Slot::Surface => "to_surface",
        }
    }

    /// What the view picks for it: faces for a face or a surface, edges for an axis.
    pub fn filter(self) -> Filter {
        match self {
            Slot::Source | Slot::Target | Slot::Surface => Filter::Faces,
            Slot::Axis => Filter::Edges,
        }
    }
}

/// The slots of the method the Hex form's `params` choose, in order; none for Automatic and
/// Mapped, which hold to nothing picked.
pub fn hex_slots(params: &Value) -> &'static [Slot] {
    match params.get("method").and_then(Value::as_str) {
        Some("extrude") => &[Slot::Source, Slot::Surface],
        Some("sweep") => &[Slot::Source, Slot::Target],
        Some("revolve") => &[Slot::Axis],
        _ => &[],
    }
}

/// Whether `params` hold something under `slot`.
fn holds(params: &Value, slot: Slot) -> bool {
    params.get(slot.key()).is_some_and(|v| !v.is_null() && v.as_str().is_none_or(|s| !s.is_empty()))
}

/// The slot the method starts on: an extrusion's source, a sweep's source (its target once it
/// holds a source), a revolution's axis.
pub fn hex_default_slot(params: &Value) -> Option<Slot> {
    match hex_slots(params) {
        [Slot::Source, Slot::Target] if holds(params, Slot::Source) => Some(Slot::Target),
        slots => slots.first().copied(),
    }
}

/// The slot active once `filled` took a pick: the next of the method's slots that holds nothing,
/// else `filled`.
pub fn next_slot(params: &Value, filled: Slot) -> Slot {
    let slots = hex_slots(params);
    let after = slots.iter().position(|s| *s == filled).map_or(0, |i| i + 1);
    slots.get(after..).unwrap_or_default().iter().copied().find(|s| !holds(params, *s)).unwrap_or(filled)
}

/// The Hex form's parameters with the selection's pick in the active `slot`, on the picked
/// entity's body (the old picks go when it is another body): a face for the source or target, an
/// edge for the axis; the pick not already held there, and never a target that is
/// the source. An extrusion's target surfaces are the faces picked on any body but its `source`
/// (body and face: held, or found from the part). Bodies picked alone become `bodies`. `None`
/// when the selection holds nothing the slot takes.
pub fn with_hex_picks(params: &Value, selection: &Selection, slot: Slot, source: Option<(&str, &str)>) -> Option<Value> {
    if hex_slots(params).is_empty() {
        return None;
    }
    let named = |kind: &str| -> Vec<(String, String)> {
        selection
            .items()
            .iter()
            .filter_map(|i| match i {
                Item::Geometry(g) if g.entity.kind() == kind => g.entity.name().map(|n| (g.body.clone(), n.to_string())),
                _ => None,
            })
            .collect()
    };
    let (faces, edges) = (named("face"), named("edge"));
    let mut out = params.as_object().cloned().unwrap_or_default();
    if faces.is_empty() && edges.is_empty() {
        let bodies = bodies(selection)?;
        for key in ["body", "source", "target", "direction", "axis", "to_surface"] {
            out.remove(key);
        }
        out.insert("bodies".into(), json!(bodies));
        return Some(Value::Object(out));
    }
    if slot == Slot::Surface {
        let surfaces: Vec<Value> =
            faces.iter().filter(|(b, f)| source != Some((b.as_str(), f.as_str()))).map(|(b, f)| json!({"body": b, "face": f})).collect();
        if surfaces.is_empty() {
            return None;
        }
        out.insert(slot.key().into(), Value::Array(surfaces));
        return Some(Value::Object(out));
    }
    let picks = if slot.filter() == Filter::Faces { faces } else { edges };
    let body = picks.first()?.0.clone();
    if out.get("body").and_then(Value::as_str).is_some_and(|b| b != body) {
        for key in ["source", "target", "direction", "axis"] {
            out.remove(key);
        }
    }
    let held = |key: &str| out.get(key).and_then(Value::as_str).map(str::to_string);
    let (now, source) = (held(slot.key()), held("source"));
    let taken = |n: &str| Some(n) == now.as_deref() || (slot == Slot::Target && Some(n) == source.as_deref());
    let on_body: Vec<&str> = picks.iter().filter(|(b, _)| *b == body).map(|(_, n)| n.as_str()).collect();
    let pick = on_body.iter().find(|n| !taken(n)).or(on_body.first()).map(|n| n.to_string())?;
    out.remove("bodies");
    out.insert("body".into(), json!(body));
    out.insert(slot.key().into(), json!(pick));
    // A sweep's target is never its source.
    if out.get("target").is_some_and(|t| out.get("source") == Some(t)) {
        out.remove("target");
    }
    Some(Value::Object(out))
}

/// Why the selection holds nothing the Hex form's `slot` takes ([`with_hex_picks`] gave `None`
/// with the method's `source`), the faces by name in backticks: the source picked as an
/// extrusion's target, an edge for a face, a face for an axis.
pub fn hex_pick_refusal(selection: &Selection, slot: Slot, source: Option<(&str, &str)>) -> String {
    let picked_source = selection.items().iter().any(|i| match i {
        Item::Geometry(g) if g.entity.kind() == "face" => source == Some((g.body.as_str(), g.entity.name().unwrap_or_default())),
        _ => false,
    });
    match slot {
        Slot::Surface => match source.filter(|_| picked_source) {
            Some((_, face)) => format!("`{face}` is the source face: pick the surface the extrusion ends on"),
            None => "pick the face the extrusion ends on (Select: Faces)".into(),
        },
        Slot::Axis => "an axis is a straight edge or a datum axis: pick one (Select: Edges)".into(),
        Slot::Source | Slot::Target => "pick a face (Select: Faces)".into(),
    }
}

/// `params` with the selection's members put in (replacing any members it had).
pub fn with_members(params: &Value, selection: &Selection) -> Value {
    let mut out = params.as_object().cloned().unwrap_or_default();
    for key in ["geometry", "nodes", "elements", "faces", "edges"] {
        out.remove(key);
    }
    if let Value::Object(members) = selection.params() {
        out.extend(members);
    }
    Value::Object(out)
}

/// `params` with the selection's geometry edges as `edges` (replacing any it had); `None` when no
/// edge is selected.
pub fn with_edges(params: &Value, selection: &Selection) -> Option<Value> {
    let edges: Vec<Value> = selection
        .items()
        .iter()
        .filter_map(|i| match i {
            Item::Geometry(g) if matches!(g.entity, Entity::Edge(_)) => Some(json!(g)),
            _ => None,
        })
        .collect();
    if edges.is_empty() {
        return None;
    }
    let mut out = params.as_object().cloned().unwrap_or_default();
    out.insert("edges".into(), Value::Array(edges));
    Some(Value::Object(out))
}

/// A beam's end from its JSON, `{element, end}` with `end` 1 or 2.
fn beam_end(v: &Value) -> Option<BeamEnd> {
    let element = u32::try_from(v.get("element")?.as_u64()?).ok()?;
    let end = v.get("end")?.as_u64().filter(|e| (1..=2).contains(e))?;
    Some(BeamEnd { element, end: usize::from(end == 2) })
}

/// `params` with the selected beam ends as `ends` (replacing any it had); `None` when none is
/// selected.
pub fn with_beam_ends(params: &Value, selection: &Selection) -> Option<Value> {
    let ends: Vec<Value> = selection.items().iter().filter(|i| matches!(i, Item::BeamEnd(_))).map(Item::to_json).collect();
    if ends.is_empty() {
        return None;
    }
    let mut out = params.as_object().cloned().unwrap_or_default();
    out.insert("ends".into(), Value::Array(ends));
    Some(Value::Object(out))
}

/// The selected geometry faces as `(body, face)` name pairs.
pub fn geometry_face_refs(selection: &Selection) -> impl Iterator<Item = (&str, &str)> {
    selection.items().iter().filter_map(|i| match i {
        Item::Geometry(g) => match &g.entity {
            Entity::Face(face) => Some((g.body.as_str(), face.as_str())),
            _ => None,
        },
        _ => None,
    })
}

/// The selected geometry faces as `[{"body": ..., "face": ...}]`.
pub fn geometry_faces(selection: &Selection) -> Vec<Value> {
    geometry_face_refs(selection).map(|(body, face)| json!({"body": body, "face": face})).collect()
}

/// `params` with the selection's geometry faces as `faces`, and no sphere, nodes or elements
/// (what Relax Nodes relaxes); `None` when no face is selected.
pub fn with_faces(params: &Value, selection: &Selection) -> Option<Value> {
    let faces = geometry_faces(selection);
    if faces.is_empty() {
        return None;
    }
    let mut out = params.as_object().cloned().unwrap_or_default();
    for key in ["center", "radius", "around_element", "nodes", "elements"] {
        out.remove(key);
    }
    out.insert("faces".into(), Value::Array(faces));
    Some(Value::Object(out))
}

/// `params` with the picked face (one click picks one; of several, the last in the selection's
/// order) as `face: {body, face}`. With `into` (an absorption), a face
/// picked while `face` holds another of the same body is the face it goes `into`; otherwise a new
/// face replaces the old and its `into`. `None` when no face is picked.
pub fn with_face(params: &Value, selection: &Selection, into: bool) -> Option<Value> {
    let (body, face) = selection.items().iter().rev().find_map(|i| match i {
        Item::Geometry(g) if matches!(g.entity, Entity::Face(_)) => g.entity.name().map(|n| (g.body.clone(), n.to_string())),
        _ => None,
    })?;
    let mut out = params.as_object().cloned().unwrap_or_default();
    let held = |k: &str| params.pointer(&format!("/face/{k}")).and_then(Value::as_str);
    match (held("body"), held("face")) {
        (Some(b), Some(f)) if b == body && f == face => {}
        (Some(b), Some(_)) if into && b == body => {
            out.insert("into".into(), json!(face));
        }
        _ => {
            out.insert("face".into(), json!({"body": body, "face": face}));
            out.remove("into");
        }
    }
    Some(Value::Object(out))
}

/// The one selected design entity of `kind` (`face`, `edge` or `vertex`), of `body` when given,
/// as its body and persistent name: what a name field's Pick fills in (a face of a set's
/// geometry row, the face an absorption goes into). `None` when none, or more than one, is
/// selected: the form does not guess which.
pub fn topology_name(selection: &Selection, kind: &str, body: Option<&str>) -> Option<(String, String)> {
    let mut found = selection.items().iter().filter_map(|i| match i {
        Item::Geometry(g) if g.entity.kind() == kind && body.is_none_or(|b| b == g.body) => g.entity.name().map(|n| (g.body.clone(), n.to_string())),
        _ => None,
    });
    let first = found.next()?;
    found.next().is_none().then_some(first)
}

/// The key of an extrusion's form the selected faces go into: `source` while it names no face
/// (and no `source_set`), then `to_surface`.
pub fn extrude_key(params: &Value) -> &'static str {
    let named = |k: &str| {
        params
            .get(k)
            .is_some_and(|v| v.as_array().is_some_and(|a| a.iter().any(|f| f.get("face").and_then(Value::as_str).is_some_and(|n| !n.is_empty()))))
    };
    if named("source") || params.get("source_set").and_then(Value::as_str).is_some_and(|s| !s.is_empty()) { "to_surface" } else { "source" }
}

/// `params` with the selection's faces as an extrusion's source or target surface
/// ([`extrude_key`]); `None` when no face is selected.
pub fn with_extrude_faces(params: &Value, selection: &Selection) -> Option<Value> {
    let faces: Vec<Value> = selection
        .items()
        .iter()
        .filter_map(|i| match i {
            Item::Geometry(g) if matches!(g.entity, Entity::Face(_)) => Some(json!(g)),
            _ => None,
        })
        .collect();
    if faces.is_empty() {
        return None;
    }
    let mut out = params.as_object().cloned().unwrap_or_default();
    out.insert(extrude_key(params).into(), Value::Array(faces));
    Some(Value::Object(out))
}

/// `params` with the set `set` as the target.
pub fn with_set(params: &Value, target: Target, set: &str) -> Value {
    let mut out = params.as_object().cloned().unwrap_or_default();
    match target {
        Target::TargetSet => {
            out.insert("target".into(), json!({"set": set}));
        }
        Target::Set => {
            out.insert("set".into(), json!(set));
        }
        Target::BeamEnds
        | Target::Members
        | Target::Edges
        | Target::Position
        | Target::DatumPoint
        | Target::Bodies
        | Target::Body
        | Target::Face
        | Target::ExtrudeFaces
        | Target::Faces
        | Target::HexMethod => {}
    }
    Value::Object(out)
}

/// The set command `id`'s parameters `params` are applied to, as [`with_set`] puts it: the
/// target's set or the `set` field, by the command's [`target`].
pub(crate) fn region<'a>(id: &str, params: &'a Value) -> Option<&'a str> {
    let set = match target(id, params)? {
        Target::TargetSet => params.pointer("/target/set"),
        Target::Set => params.get("set"),
        _ => None,
    };
    set.and_then(Value::as_str).filter(|s| !s.is_empty())
}

/// `new` with the region of `old` carried over when an edit moved where command `id` takes its
/// set (a load switched from a force, whose target holds the set, to a pressure or gravity, which
/// have a `set` field, or back), `new` names none and its form has the field to hold one (a dipole
/// or a plane wave has no region).
pub fn carry_region(id: &str, old: &Value, new: &Value) -> Value {
    match (target(id, old), target(id, new), region(id, old)) {
        (Some(was), Some(now), Some(set))
            if was != now && region(id, new).is_none() && takes(id, new, if now == Target::TargetSet { "target" } else { "set" }) =>
        {
            with_set(new, now, set)
        }
        _ => new.clone(),
    }
}

/// Whether command `id`'s form, for the variant `params` names, has field `key`.
fn takes(id: &str, params: &Value, key: &str) -> bool {
    use fieldcraft_engine::schema::Kind;
    let Some(fields) = fieldcraft_engine::find_command(id).and_then(|c| c.form) else { return false };
    fields.iter().any(|f| {
        f.key == key
            || match f.kind {
                Kind::Variants { tag, .. } if f.key.is_empty() => {
                    params.get(tag).and_then(Value::as_str).and_then(|t| f.kind.variant(t)).is_some_and(|v| v.fields.iter().any(|g| g.key == key))
                }
                _ => false,
            }
    })
}

/// The set of `model` whose members are exactly those of `set` (`model.set.create`'s
/// parameters), if any.
pub fn same_set(model: &Model, set: &Value) -> Option<String> {
    let wanted = members_set(set)?;
    model.sets().iter().find(|(_, s)| **s == wanted).map(|(n, _)| n.clone())
}

/// Whether set `name` of `model` has exactly the members of `set` (`model.set.create`'s
/// parameters), whatever other set has them too.
pub fn set_holds(model: &Model, name: &str, set: &Value) -> bool {
    members_set(set).is_some_and(|wanted| model.set(name) == Some(&wanted))
}

/// The members of a set given as `model.set.create`'s parameters (its name left out), as a
/// definition; `None` when they are not one.
pub fn members_set(set: &Value) -> Option<Set> {
    let mut members = set.as_object().cloned()?;
    members.remove("name");
    serde_json::from_value::<Set>(Value::Object(members)).ok()?.normalized().ok()
}

/// The bodies of the selection's geometry (a body, or the body of a face, edge or vertex), each
/// once; `None` when no geometry is selected.
pub fn bodies(selection: &Selection) -> Option<Vec<String>> {
    let mut out: Vec<String> = Vec::new();
    for item in selection.items() {
        if let Item::Geometry(g) = item
            && !out.contains(&g.body)
        {
            out.push(g.body.clone());
        }
    }
    (!out.is_empty()).then_some(out)
}

/// A datum point's `by` for the selection, given the point `geometry.centre` found for it
/// (`centre`: its reply): one vertex, one edge or one face by name, unless the centre is a
/// hole's (`from: circle`); anything else at the centre's coordinates.
pub fn datum_point_by(selection: &Selection, centre: &Value) -> Value {
    let circle = centre.get("from").and_then(Value::as_str) == Some("circle");
    let point = centre.get("point").cloned().unwrap_or(Value::Null);
    let items = selection.items();
    match items.iter().next() {
        Some(Item::Geometry(g)) if items.len() == 1 && !circle => match &g.entity {
            Entity::Vertex(v) => json!({"type": "vertex", "body": g.body, "vertex": v}),
            Entity::Edge(e) => json!({"type": "edge", "body": g.body, "edge": e, "fraction": 0.5}),
            Entity::Face(f) => json!({"type": "face_centre", "body": g.body, "face": f}),
            Entity::Body => json!({"type": "coordinates", "point": point}),
        },
        _ => json!({"type": "coordinates", "point": point}),
    }
}

/// A set name not taken in `model`: `<base>`, then `<base>-2`, `<base>-3`, …; `Set` when
/// `base` is not a valid name.
pub fn fresh_set_name(model: &Model, base: &str) -> String {
    let base = if check_name("set", base).is_ok() { base } else { "Set" };
    std::iter::once(base.to_string())
        .chain((2..100_000).map(|k| format!("{base}-{k}")))
        .find(|n| check_name("set", n).is_ok() && model.set(n).is_none())
        .unwrap_or_else(|| "Set".into())
}

#[cfg(test)]
pub(crate) mod tests {
    use fieldcraft_model::ElementKind;
    use fieldcraft_render::{Camera, StandardView};

    /// A load switched between a type whose target holds the set and one with a `set` field keeps
    /// its region; a region the new type already names, or a whole-model load, stays as it is.
    #[test]
    fn a_load_keeps_its_region_when_its_type_changes() {
        let id = "model.load.create";
        let force = json!({"name": "L", "type": "force", "target": {"set": "A"}, "vector": [0, 0, -1]});
        let gravity = json!({"name": "L", "type": "gravity", "acceleration": [0, 0, -9.81]});
        assert_eq!(carry_region(id, &force, &gravity).get("set"), Some(&json!("A")));
        let named = json!({"name": "L", "type": "gravity", "acceleration": [0, 0, -9.81], "set": "B"});
        assert_eq!(carry_region(id, &force, &named), named);
        let back = json!({"name": "L", "type": "force", "vector": [0, 0, -1]});
        assert_eq!(
            carry_region(id, &json!({"name": "L", "type": "pressure", "set": "A", "magnitude": 1}), &back).pointer("/target/set"),
            Some(&json!("A"))
        );
        let temperature = json!({"name": "L", "type": "temperature", "value": 20});
        assert_eq!(carry_region(id, &force, &temperature), temperature, "both take the set in their target");
        assert_eq!(carry_region(id, &gravity, &back), back, "a whole-model gravity names no set to carry");
        let dipole = json!({"name": "L", "type": "dipole", "point": [0, 0, 0], "moment": [0, 0, 1]});
        assert_eq!(carry_region(id, &force, &dipole), dipole, "a dipole has no region to take one");
    }

    use super::*;

    /// The filter a selection holds: one kind names it, a mix or nothing names none (#341).
    #[test]
    fn a_selection_names_the_filter_of_what_it_holds() {
        let edge = Item::Geometry(GeometryRef::new("Bar", Entity::Edge("top".into())).unwrap());
        let mut sel = Selection::default();
        assert_eq!(sel.filter(), None);
        sel.apply([edge], Mode::Replace);
        assert_eq!(sel.filter(), Some(Filter::Edges));
        sel.apply([Item::Node(3)], Mode::Add);
        assert_eq!(sel.filter(), None);
        sel.apply([Item::Node(4)], Mode::Replace);
        assert_eq!(sel.filter(), Some(Filter::Nodes));
    }

    /// `nx × ny × nz` unit hex8 cells, the faces at x = nx tagged as face `end` of body `Bar`, the
    /// solids as the body, the edge along x = nx, z = nz as edge `top` and the corner node at
    /// (nx, 0, 0) as vertex `v`.
    pub(crate) fn bar(nx: u32, ny: u32, nz: u32) -> Model {
        let mut m = Model::default();
        let id = |i: u32, j: u32, k: u32| 1 + i + j * (nx + 1) + k * (nx + 1) * (ny + 1);
        for k in 0..=nz {
            for j in 0..=ny {
                for i in 0..=nx {
                    m.set_node(id(i, j, k), [i as f64, j as f64, k as f64]).unwrap();
                }
            }
        }
        let body = m.geometry_tag(&GeometryRef::body("Bar").unwrap()).unwrap();
        let end = m.geometry_tag(&GeometryRef::face("Bar", "end").unwrap()).unwrap();
        let top = m.geometry_tag(&GeometryRef::new("Bar", Entity::Edge("top".into())).unwrap()).unwrap();
        let v = m.geometry_tag(&GeometryRef::new("Bar", Entity::Vertex("v".into())).unwrap()).unwrap();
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
                    m.tag_element(label, body).unwrap();
                    if i + 1 == nx {
                        // Hex8 face 4: corners 1, 2, 6, 5 (x = i + 1).
                        m.tag_element_face(label, 4, end).unwrap();
                        if k + 1 == nz {
                            // Hex8 edge 6 joins corners 5 and 6 (x = i + 1, z = k + 1).
                            m.tag_element_edge(label, 6, top).unwrap();
                        }
                    }
                    label += 1;
                }
            }
        }
        m.tag_node(id(nx, 0, 0), v).unwrap();
        m
    }

    pub(in crate::selection) struct Scene3 {
        pub(in crate::selection) model: Model,
        pub(in crate::selection) display: DisplayMesh,
        pub(in crate::selection) index: Index,
    }

    impl Scene3 {
        pub(in crate::selection) fn new(model: Model) -> Scene3 {
            let display = DisplayMesh::from_model(&model);
            let index = Index::new(&model, &display, &BTreeSet::new());
            Scene3 { model, display, index }
        }
        pub(in crate::selection) fn picker(&self) -> Picker<'_> {
            Picker {
                display: &self.display,
                names: &[],
                model: &self.model,
                index: &self.index,
                elements: true,
                geometry: false,
                curves: false,
                section: None,
                caps: &[],
            }
        }
    }

    /// A front-on view of the bar's end (looking along −x from +x), 400 × 300 pixels.
    pub(in crate::selection) fn end_view(d: &DisplayMesh) -> Projector {
        let mut cam = Camera::default();
        cam.set_view(StandardView::Right);
        cam.fit(&d.bounds);
        Projector::new(&cam, 400.0, 300.0, d.bounds.diagonal())
    }

    pub(in crate::selection) fn pixel(p: &Projector, at: Vec3) -> [f64; 2] {
        let s = p.screen(at).unwrap();
        [s[0], s[1]]
    }

    #[test]
    fn a_click_on_the_end_picks_its_face_body_element_face_element_and_node() {
        let s = Scene3::new(bar(4, 2, 2));
        let p = s.picker();
        let proj = end_view(&s.display);
        // The centre of the end cell at y ∈ [0, 1], z ∈ [1, 2]: element 1 + 3 + 0·4 + 1·8 = 12.
        let at = pixel(&proj, Vec3::new(4.0, 0.5, 1.5));
        assert_eq!(p.pick(&proj, at, Filter::Faces), Some(Item::Geometry(GeometryRef::face("Bar", "end").unwrap())));
        assert_eq!(p.pick(&proj, at, Filter::Bodies), Some(Item::Geometry(GeometryRef::body("Bar").unwrap())));
        assert_eq!(p.pick(&proj, at, Filter::ElementFaces), Some(Item::Face(ElementFace { element: 12, face: 4 })));
        assert_eq!(p.pick(&proj, at, Filter::Elements), Some(Item::Element(12)));
        // Near the corner (4, 1, 2), its node; far from every node, nothing.
        let corner = pixel(&proj, Vec3::new(4.0, 1.0, 2.0));
        let n = p.pick(&proj, [corner[0] + 3.0, corner[1] - 2.0], Filter::Nodes);
        assert_eq!(n, Some(Item::Node(1 + 4 + 5 + 2 * 15)));
        assert_eq!(p.pick(&proj, at, Filter::Nodes), None);
        // The tagged vertex and edge.
        let v = pixel(&proj, Vec3::new(4.0, 0.0, 0.0));
        assert_eq!(p.pick(&proj, v, Filter::Vertices), Some(Item::Geometry(GeometryRef::new("Bar", Entity::Vertex("v".into())).unwrap())));
        let e = pixel(&proj, Vec3::new(4.0, 1.5, 2.0));
        assert_eq!(
            p.pick(&proj, [e[0], e[1] + 2.0], Filter::Edges),
            Some(Item::Geometry(GeometryRef::new("Bar", Entity::Edge("top".into())).unwrap()))
        );
        // Off the model, and hostile pixels.
        assert_eq!(p.pick(&proj, [2.0, 2.0], Filter::Faces), None);
        assert_eq!(p.pick(&proj, [f64::NAN, 1.0], Filter::Nodes), None);
        assert_eq!(p.pick(&proj, [1e300, -1e300], Filter::Edges), None);
    }

    /// With a section view on, what the cut takes away is not picked: a click on the cut shows
    /// and picks the element the plane cuts, nodes behind the cap or beyond the plane are not
    /// picked, and a box takes nothing beyond the plane (#1591).
    #[test]
    fn a_section_view_picks_what_it_draws() {
        let s = Scene3::new(bar(4, 2, 2));
        let proj = end_view(&s.display);
        // Away: x > 2.5, so the end column (i = 3) is gone and i = 2 is cut through its middle.
        let plane = Plane::new(Vec3::new(2.5, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let caps = fieldcraft_render::section::mesh_caps(&s.model, &|l| s.display.node_position(l), &BTreeSet::new(), &plane);
        assert!(!caps.is_empty());
        let p = Picker { section: Some(plane), caps: &caps, ..s.picker() };
        let at = pixel(&proj, Vec3::new(2.5, 0.5, 1.5));
        // Element 1 + 2 + 0·4 + 1·8 = 11 is cut there; 12, at the end, was drawn in front before.
        assert_eq!(s.picker().pick(&proj, at, Filter::Elements), Some(Item::Element(12)));
        assert_eq!(p.pick(&proj, at, Filter::Elements), Some(Item::Element(11)));
        assert_eq!(p.pick(&proj, at, Filter::ElementFaces), None, "a cap is no element face");
        assert_eq!(p.pick(&proj, at, Filter::Bodies), Some(Item::Geometry(GeometryRef::body("Bar").unwrap())));
        // The end's corner node is cut away; the nodes behind the cap are hidden by it.
        let corner = pixel(&proj, Vec3::new(4.0, 1.0, 2.0));
        assert_eq!(p.pick(&proj, [corner[0] + 3.0, corner[1] - 2.0], Filter::Nodes), None);
        let v = pixel(&proj, Vec3::new(4.0, 0.0, 0.0));
        assert!(s.picker().pick(&proj, v, Filter::Vertices).is_some());
        assert_eq!(p.pick(&proj, v, Filter::Vertices), None, "the vertex at x = 4 is cut away");
        // A box over everything: through or not, no node beyond the plane.
        let all = [0.0, 0.0, 400.0, 300.0];
        let x = |n: &Item| match n {
            Item::Node(l) => s.model.node(*l).map_or(f64::NAN, |n| n.xyz[0]),
            _ => f64::NAN,
        };
        let through = p.pick_box(&proj, all, Filter::Nodes, true);
        assert_eq!(through.len(), 3 * 3 * 3, "the layers x = 0, 1 and 2");
        assert!(p.pick_box(&proj, all, Filter::Nodes, false).iter().all(|n| x(n) <= 2.5));
        assert!(through.iter().all(|n| x(n) <= 2.5));
        // Visible only: every kept node (x <= 2) lies behind the cap at x = 2.5, which the depth
        // map holds, so none is taken (review of #1620).
        assert!(p.pick_box(&proj, all, Filter::Nodes, false).is_empty());
        // Seen from the end taken away, the caps are what shows of the body: a visible box over
        // them takes it.
        assert_eq!(p.pick_box(&proj, all, Filter::Bodies, false), vec![Item::Geometry(GeometryRef::body("Bar").unwrap())]);
    }

    /// A plane through a layer of nodes makes caps with no area (their corners at a node): they
    /// hold no point, so a click in empty space picks nothing; an element inside the body, all
    /// its faces hidden, is boxed by its cap alone.
    #[test]
    fn a_section_through_nodes_picks_nothing_in_empty_space_and_boxes_inner_elements_by_their_caps() {
        let s = Scene3::new(bar(4, 2, 2));
        let proj = end_view(&s.display);
        let plane = Plane::new(Vec3::new(2.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let caps = fieldcraft_render::section::mesh_caps(&s.model, &|l| s.display.node_position(l), &BTreeSet::new(), &plane);
        let p = Picker { section: Some(plane), caps: &caps, ..s.picker() };
        for corner in [[1.0, 1.0], [399.0, 1.0], [1.0, 299.0], [399.0, 299.0]] {
            assert_eq!(p.pick(&proj, corner, Filter::Elements), None, "{corner:?}");
        }
        assert!(p.pick(&proj, pixel(&proj, Vec3::new(2.0, 0.5, 0.5)), Filter::Elements).is_some());

        let s = Scene3::new(bar(4, 3, 3));
        let proj = end_view(&s.display);
        let plane = Plane::new(Vec3::new(2.5, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let caps = fieldcraft_render::section::mesh_caps(&s.model, &|l| s.display.node_position(l), &BTreeSet::new(), &plane);
        let p = Picker { section: Some(plane), caps: &caps, ..s.picker() };
        // Element 1 + 2 + 1·4 + 1·12 = 19, the middle of the cut layer.
        let boxed = p.pick_box(&proj, [0.0, 0.0, 400.0, 300.0], Filter::Elements, true);
        assert!(boxed.contains(&Item::Element(19)), "{boxed:?}");
        assert!(!boxed.contains(&Item::Element(20)), "beyond the plane: {boxed:?}");
    }

    /// A tet the plane keeps only a corner of is drawn as nothing: its clipped faces and cap
    /// collapse to that corner, and a box around it takes neither the element nor its faces
    /// (review of #1620).
    #[test]
    fn a_box_takes_nothing_of_pieces_a_section_collapses_to_a_point() {
        let mut m = Model::default();
        for (label, xyz) in [(1, [0.0, 0.0, 0.0]), (2, [1.0, 1.0, 0.0]), (3, [1.0, 1.0, 1.0]), (4, [1.0, 0.0, 1.0])] {
            m.set_node(label, xyz).unwrap();
        }
        m.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
        let s = Scene3::new(m);
        let proj = end_view(&s.display);
        let plane = Plane::new(Vec3::ZERO, Vec3::X).unwrap();
        let caps = fieldcraft_render::section::mesh_caps(&s.model, &|l| s.display.node_position(l), &BTreeSet::new(), &plane);
        let p = Picker { section: Some(plane), caps: &caps, ..s.picker() };
        let at = pixel(&proj, Vec3::ZERO);
        let around = [at[0] - 3.0, at[1] - 3.0, at[0] + 3.0, at[1] + 3.0];
        for filter in [Filter::Elements, Filter::ElementFaces] {
            for through in [true, false] {
                assert_eq!(p.pick_box(&proj, around, filter, through), vec![], "{filter:?}, through: {through}");
            }
        }
        // Without the section view the whole tet is drawn and the box over it takes it.
        assert_eq!(s.picker().pick_box(&proj, [0.0, 0.0, 400.0, 300.0], Filter::Elements, true), vec![Item::Element(1)]);
    }

    /// Nodes behind the end face are not picked through it, even right under the pointer.
    #[test]
    fn hidden_nodes_are_not_picked() {
        let s = Scene3::new(bar(4, 2, 2));
        let p = s.picker();
        let mut cam = Camera::default();
        cam.set_view(StandardView::Right);
        cam.fit(&s.display.bounds);
        // Orthographic along −x: the node (3, 1, 1) projects onto (4, 1, 1), which is in front.
        let proj = Projector::new(&cam, 400.0, 300.0, s.display.bounds.diagonal());
        let at = pixel(&proj, Vec3::new(4.0, 1.0, 1.0));
        let front = 1 + 4 + 5 + 15;
        assert_eq!(p.pick(&proj, at, Filter::Nodes), Some(Item::Node(front)));
        let items = p.pick_box(&proj, [0.0, 0.0, 400.0, 300.0], Filter::Nodes, false);
        assert_eq!(items.len(), 3 * 3, "the end's nodes only: {items:?}");
        assert!(items.contains(&Item::Node(front)));
        // Element faces and elements in the box: the end's eight cells.
        let faces = p.pick_box(&proj, [0.0, 0.0, 400.0, 300.0], Filter::ElementFaces, false);
        assert_eq!(faces.len(), 4);
        assert!(faces.iter().all(|f| matches!(f, Item::Face(ElementFace { face: 4, .. }))));
        let elements = p.pick_box(&proj, [400.0, 300.0, 0.0, 0.0], Filter::Elements, false);
        assert_eq!(elements, vec![Item::Element(4), Item::Element(8), Item::Element(12), Item::Element(16)]);
        // Geometry in the box: the end face, whole; empty and hostile boxes.
        assert_eq!(p.pick_box(&proj, [0.0, 0.0, 400.0, 300.0], Filter::Faces, false), vec![Item::Geometry(GeometryRef::face("Bar", "end").unwrap())]);
        assert_eq!(p.pick_box(&proj, [5.0, 5.0, 6.0, 6.0], Filter::Nodes, false), vec![]);
        assert_eq!(p.pick_box(&proj, [f64::NAN, 0.0, 1.0, 1.0], Filter::Nodes, false), vec![]);
    }

    #[test]
    fn an_empty_scene_picks_nothing() {
        let s = Scene3::new(Model::default());
        let p = s.picker();
        let proj = Projector::new(&Camera::default(), 400.0, 300.0, 1.0);
        for f in Filter::ALL {
            assert_eq!(p.pick(&proj, [200.0, 150.0], f), None);
            assert_eq!(p.pick_box(&proj, [0.0, 0.0, 400.0, 300.0], f, false), vec![]);
            assert_eq!(p.pick_box(&proj, [0.0, 0.0, 400.0, 300.0], f, true), vec![]);
        }
        assert!(p.overlay(&Selection::default(), None, Rgb(1, 2, 3), Rgb(4, 5, 6)).tris.is_empty());
    }

    /// Geometry surfaces (no mesh) are named by their bodies' face names.
    #[test]
    fn drawn_geometry_names_its_faces() {
        let mut display = DisplayMesh::default();
        let square = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]];
        // Its one B-rep edge: the diagonal between the two faces.
        display.add_curves(&[vec![square[0], square[2]]]);
        display.add_surface(&square, &[[0, 1, 2], [0, 2, 3]], &[0, 1]);
        let names = [BodyNames {
            name: "Plate".into(),
            faces: vec!["F1:a".into(), "F1:b".into()],
            edges: vec!["F1:a|F1:b".into()],
            edge_faces: vec![vec![0, 1]],
            vertices: Vec::new(),
            edge_lengths: Vec::new(),
        }];
        let model = Model::default();
        let index = Index::new(&model, &display, &BTreeSet::new());
        let p = Picker {
            display: &display,
            names: &names,
            model: &model,
            index: &index,
            elements: false,
            geometry: true,
            curves: true,
            section: None,
            caps: &[],
        };
        let mut cam = Camera::default();
        cam.set_view(StandardView::Top);
        cam.fit(&display.bounds);
        let proj = Projector::new(&cam, 400.0, 300.0, 2.0);
        let at = pixel(&proj, Vec3::new(0.8, 0.2, 0.0));
        let face = GeometryRef::face("Plate", "F1:a").unwrap();
        assert_eq!(p.pick(&proj, at, Filter::Faces), Some(Item::Geometry(face.clone())));
        assert_eq!(p.pick(&proj, at, Filter::Bodies), Some(Item::Geometry(GeometryRef::body("Plate").unwrap())));
        assert_eq!(p.pick(&proj, at, Filter::ElementFaces), None);
        // The face is highlighted: its one triangle in the selection colour.
        let mut sel = Selection::default();
        sel.apply([Item::Geometry(face)], Mode::Replace);
        let o = p.overlay(&sel, None, Rgb(9, 9, 9), Rgb(0, 0, 0));
        assert_eq!(o.tris.len(), 1);
        assert_eq!(o.tris[0].color, Rgb(9, 9, 9));
        // The design edge is picked by its persistent name, and drawn wide when selected.
        let edge = GeometryRef::new("Plate", Entity::Edge("F1:a|F1:b".into())).unwrap();
        let on = pixel(&proj, Vec3::new(0.5, 0.5, 0.0));
        assert_eq!(p.pick(&proj, on, Filter::Edges), Some(Item::Geometry(edge.clone())));
        assert_eq!(p.pick(&proj, at, Filter::Edges), None);
        sel.apply([Item::Geometry(edge)], Mode::Replace);
        let o = p.overlay(&sel, None, Rgb(9, 9, 9), Rgb(0, 0, 0));
        assert_eq!((o.tris.len(), o.lines.len()), (0, 1));
        // Without the curves drawn, the edge is not picked.
        let hidden = Picker { curves: false, ..p };
        assert_eq!(hidden.pick(&proj, on, Filter::Edges), None);
    }

    #[test]
    fn the_overlay_marks_what_is_selected_and_hovered() {
        let s = Scene3::new(bar(4, 2, 2));
        let p = s.picker();
        let (sel_c, hov_c) = (Rgb(200, 0, 0), Rgb(0, 200, 0));
        let mut sel = Selection::default();
        sel.apply([Item::Geometry(GeometryRef::face("Bar", "end").unwrap())], Mode::Replace);
        let o = p.overlay(&sel, None, sel_c, hov_c);
        // Four quads at the end, two triangles each.
        assert_eq!(o.tris.len(), 8);
        assert!(o.tris.iter().all(|t| t.p.iter().all(|q| q.x == 4.0)));
        // Hovering an element adds its skin triangles in the hover colour, drawn after.
        let o = p.overlay(&sel, Some(&Item::Element(1)), sel_c, hov_c);
        assert_eq!(o.tris.iter().filter(|t| t.color == hov_c).count(), 6);
        // Over result contours the hover is its outline only: no face fills.
        let filled = p.hover(&Item::Element(1), hov_c, true);
        assert_eq!(filled.tris.len(), 6);
        let outlined = p.hover(&Item::Element(1), hov_c, false);
        assert!(outlined.tris.is_empty());
        assert_eq!(outlined.lines, filled.lines);
        assert!(!outlined.lines.is_empty());
        // Nodes, the edge and the vertex.
        sel.apply(
            [
                Item::Node(1),
                Item::Geometry(GeometryRef::new("Bar", Entity::Edge("top".into())).unwrap()),
                Item::Geometry(GeometryRef::new("Bar", Entity::Vertex("v".into())).unwrap()),
            ],
            Mode::Replace,
        );
        let o = p.overlay(&sel, None, sel_c, hov_c);
        assert_eq!((o.tris.len(), o.lines.len(), o.points.len()), (0, 2, 2));
        // A whole body: every skin triangle.
        sel.apply([Item::Geometry(GeometryRef::body("Bar").unwrap())], Mode::Replace);
        assert_eq!(p.overlay(&sel, None, sel_c, hov_c).tris.len(), s.display.tris.len());
    }

    /// A1-11: a name field's Pick takes the one selected face, edge or vertex (of the form's body
    /// when it names one), with its body; none, or two of that kind, fill nothing.
    /// The Beam Ends form picks a beam by halves (#2352): the half under the pointer is the one highlighted, on the
    /// beam's line and on its drawn section, and its end is what the form takes.
    #[test]
    fn a_beam_end_is_picked_and_shown_as_the_half_of_its_beam() {
        use fieldcraft_model::{BeamProfile, Elastic, Formulation, Material, Section, SectionKind};
        // A member of three elements along x, 0 to 6, the middle one longer and pointing back.
        let mut m = Model::default();
        for (l, x) in [(1, 0.0), (2, 1.0), (3, 5.0), (4, 6.0)] {
            m.set_node(l, [x, 0.0, 0.0]).unwrap();
        }
        for (l, nodes) in [(1, [1, 2]), (2, [3, 2]), (3, [3, 4])] {
            m.set_element(l, ElementKind::Beam2, nodes.to_vec()).unwrap();
        }
        m.add_set("beams", Set { elements: vec![1, 2, 3], ..Set::default() }).unwrap();
        m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
        for section in [false, true] {
            if section {
                let profile = BeamProfile::I { height: 0.6, width: 0.4, web: 0.05, flange: 0.05 };
                let kind = SectionKind::Beam { profile, orientation: [0.0, 1.0, 0.0] };
                let formulation = Formulation::default();
                m.add_section("I", Section { set: "beams".into(), material: "Steel".into(), kind, formulation, reference_point: None }).unwrap();
            }
            let s = Scene3::new(m.clone());
            assert_eq!(s.display.beam_tris.is_empty(), !section);
            let p = s.picker();
            let mut cam = Camera::default();
            cam.set_view(StandardView::Front);
            cam.fit(&s.display.bounds);
            let proj = Projector::new(&cam, 400.0, 300.0, s.display.bounds.diagonal());
            let at = |x: f64| p.pick(&proj, pixel(&proj, Vec3::new(x, 0.0, 0.0)), Filter::BeamEnds);
            let (first, last) = (Item::BeamEnd(BeamEnd { element: 1, end: 0 }), Item::BeamEnd(BeamEnd { element: 3, end: 1 }));
            for x in [0.1, 1.5, 2.8] {
                assert_eq!(at(x), Some(first.clone()), "at {x}");
                assert_eq!(at(6.0 - x), Some(last.clone()), "at {}", 6.0 - x);
            }
            assert_eq!(p.pick(&proj, [2.0, 2.0], Filter::BeamEnds), None);
            // The highlight stops at the middle of the member.
            for (end, from, to) in [(&first, 0.0, 3.0), (&last, 3.0, 6.0)] {
                let o = p.hover(end, Rgb(1, 2, 3), true);
                let xs: Vec<f64> = o.lines.iter().flat_map(|l| [l.a.x, l.b.x]).chain(o.tris.iter().flat_map(|t| t.p.map(|p| p.x))).collect();
                let (lo, hi) = xs.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| (lo.min(*x), hi.max(*x)));
                assert!((lo - from).abs() < 1e-9 && (hi - to).abs() < 1e-9, "{lo} to {hi}, not {from} to {to}");
                assert_eq!(o.tris.is_empty(), !section);
            }
            let all = p.pick_box(&proj, [0.0, 0.0, 400.0, 300.0], Filter::BeamEnds, true);
            assert_eq!(all, [first.clone(), last.clone()]);
            let left = p.pick_box(&proj, [0.0, 0.0, pixel(&proj, Vec3::new(4.0, 0.0, 0.0))[0], 300.0], Filter::BeamEnds, true);
            assert_eq!(left, std::slice::from_ref(&first));
            // Into the form, and back from it.
            let mut sel = Selection::default();
            sel.apply(all, Mode::Replace);
            assert_eq!(sel.summary(), "2 beam ends");
            assert_eq!(sel.params(), json!({}), "no members of a set");
            let form = with_beam_ends(&json!({"release": "pinned"}), &sel).unwrap();
            assert_eq!(form, json!({"release": "pinned", "ends": [{"element": 1, "end": 1}, {"element": 3, "end": 2}]}));
            assert_eq!(form_picks(Target::BeamEnds, &form), [first, last]);
        }
        assert_eq!(target("model.beam.ends", &json!({})), Some(Target::BeamEnds));
        assert_eq!(form_filter("model.beam.ends", &json!({}), None), Some(Filter::BeamEnds));
        assert_eq!(target("model.beam.ends", &json!({"set": "beams"})), None);
        let hostile = json!({"ends": [{"element": -1, "end": 1}, {"element": 1, "end": 7}, {"element": 1}, 5]});
        assert_eq!(form_picks(Target::BeamEnds, &hostile), []);
        assert!(!Filter::ALL.contains(&Filter::BeamEnds), "only its form offers it");
    }

    /// A box takes the ends of the beams that are seen: a beam behind another's section is not, unless it takes through.
    #[test]
    fn a_box_leaves_the_ends_of_hidden_beams() {
        use fieldcraft_model::{BeamProfile, Elastic, Formulation, Material, Section, SectionKind};
        let mut m = Model::default();
        // Three beams along x, one behind the other in the front view, a small one between two large ones.
        for (l, y) in [(1, -2.0), (2, 0.0), (3, 2.0)] {
            m.set_node(2 * l, [0.0, y, 0.0]).unwrap();
            m.set_node(2 * l + 1, [6.0, y, 0.0]).unwrap();
            m.set_element(l, ElementKind::Beam2, vec![2 * l, 2 * l + 1]).unwrap();
        }
        m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
        for (name, elements, size) in [("outer", vec![1, 3], 1.0), ("inner", vec![2], 0.4)] {
            m.add_set(name, Set { elements, ..Set::default() }).unwrap();
            let kind = SectionKind::Beam { profile: BeamProfile::Rectangle { width: size, height: size }, orientation: [0.0, 1.0, 0.0] };
            let formulation = Formulation::default();
            m.add_section(name, Section { set: name.into(), material: "Steel".into(), kind, formulation, reference_point: None }).unwrap();
        }
        let s = Scene3::new(m);
        let p = s.picker();
        let mut cam = Camera::default();
        cam.set_view(StandardView::Front);
        cam.fit(&s.display.bounds);
        let proj = Projector::new(&cam, 400.0, 300.0, s.display.bounds.diagonal());
        let taken = |through: bool| -> Vec<u32> {
            let ends = p.pick_box(&proj, [0.0, 0.0, 400.0, 300.0], Filter::BeamEnds, through);
            ends.iter().filter_map(|i| if let Item::BeamEnd(e) = i { Some(e.element) } else { None }).collect()
        };
        assert_eq!(taken(true), [1, 1, 2, 2, 3, 3]);
        let seen = taken(false);
        assert!(seen == [1, 1] || seen == [3, 3], "only the one in front: {seen:?}");
    }

    #[test]
    fn a_pick_takes_the_one_selected_entity_of_its_kind() {
        let geo = |body: &str, entity: Entity| Item::Geometry(GeometryRef { body: body.into(), entity });
        let mut s = Selection::default();
        s.apply([geo("Plate", Entity::Face("F3".into())), geo("Plate", Entity::Edge("F3:F4".into())), Item::Node(2)], Mode::Replace);
        assert_eq!(topology_name(&s, "face", None), Some(("Plate".into(), "F3".into())));
        assert_eq!(topology_name(&s, "edge", Some("Plate")), Some(("Plate".into(), "F3:F4".into())));
        assert_eq!(topology_name(&s, "edge", Some("Post")), None, "not of the form's body");
        assert_eq!(topology_name(&s, "vertex", None), None, "no vertex selected");
        assert_eq!(topology_name(&s, "body", None), None, "a body has no persistent name");
        s.apply([geo("Post", Entity::Face("F1".into()))], Mode::Add);
        assert_eq!(topology_name(&s, "face", None), None, "two faces: which one is unclear");
        assert_eq!(topology_name(&s, "face", Some("Post")), Some(("Post".into(), "F1".into())), "the body tells them apart");
    }

    /// An extrusion's form takes the source face first, then the target surface (#400).
    #[test]
    fn an_extrusion_takes_its_source_then_its_target_surface() {
        assert_eq!(target("mesh.hex.extrude", &json!({})), Some(Target::ExtrudeFaces));
        assert_eq!(form_filter("mesh.hex.extrude", &json!({}), None), Some(Filter::Faces));
        let mut s = Selection::default();
        s.apply([Item::Geometry(GeometryRef::face("Post", "F1:-z").unwrap()), Item::Node(4)], Mode::Replace);
        let form = with_extrude_faces(&json!({"layers": 4, "source": [{"body": "", "face": ""}]}), &s).unwrap();
        assert_eq!(form, json!({"layers": 4, "source": [{"body": "Post", "face": "F1:-z"}]}));
        s.apply([Item::Geometry(GeometryRef::face("Wall", "F7").unwrap())], Mode::Replace);
        let form = with_extrude_faces(&form, &s).unwrap();
        assert_eq!(form["to_surface"], json!([{"body": "Wall", "face": "F7"}]));
        assert_eq!(form["source"], json!([{"body": "Post", "face": "F1:-z"}]), "the source stays");
        // Picking again replaces the target surface; a source set counts as a source.
        assert_eq!(extrude_key(&form), "to_surface");
        assert_eq!(extrude_key(&json!({"source_set": "Section"})), "to_surface");
        s.apply([Item::Node(4)], Mode::Replace);
        assert!(with_extrude_faces(&form, &s).is_none(), "no face selected");
    }

    /// The geometry forms take their picks straight in: Merge Faces its faces, Split Face its
    /// face, Absorb its face then the neighbour it goes into, Check Surface and Midsurface a body.
    #[test]
    fn geometry_forms_take_their_picks() {
        let face = |b: &str, f: &str| Item::Geometry(GeometryRef::face(b, f).unwrap());
        assert_eq!(target("geometry.faces.merge", &json!({})), Some(Target::Faces));
        assert_eq!(form_filter("geometry.faces.merge", &json!({}), None), Some(Filter::Faces));
        assert_eq!(target("geometry.face.split", &json!({})), Some(Target::Face));
        assert_eq!(target("geometry.face.absorb", &json!({"from_check": true})), None);
        assert_eq!(target("mesh.surface.check", &json!({})), Some(Target::Body));
        assert_eq!(target("mesh.surface.check", &json!({"surface": 0})), None);
        assert_eq!(form_filter("mesh.surface.check", &json!({}), None), Some(Filter::Bodies));
        let mut s = Selection::default();
        s.apply([face("Plate", "F3:top")], Mode::Replace);
        let held = with_face(&json!({"name": "A"}), &s, true).unwrap();
        assert_eq!(held, json!({"name": "A", "face": {"body": "Plate", "face": "F3:top"}}));
        s.apply([face("Plate", "F4:side")], Mode::Replace);
        let into = with_face(&held, &s, true).unwrap();
        assert_eq!(into["into"], "F4:side", "{into}");
        assert_eq!(form_picks(Target::Face, &into).len(), 2);
        let split = with_face(&held, &s, false).unwrap();
        assert_eq!((split["face"]["face"].as_str(), split.get("into")), (Some("F4:side"), None), "a split takes the new face");
        s.apply([face("Other", "F1")], Mode::Replace);
        let moved = with_face(&into, &s, true).unwrap();
        assert_eq!((moved["face"]["body"].as_str(), moved.get("into")), (Some("Other"), None), "another body starts again");
        s.apply([Item::Node(1)], Mode::Replace);
        assert!(with_face(&into, &s, true).is_none());
    }

    /// The Hex form's active pick slot decides what the view picks and where a pick lands; the next
    /// empty slot becomes active, and a pick on another body starts again on it.
    #[test]
    fn a_hex_method_takes_its_picks_into_the_active_slot() {
        let face = |b: &str, f: &str| Item::Geometry(GeometryRef::face(b, f).unwrap());
        let edge = |b: &str, e: &str| Item::Geometry(GeometryRef::new(b, Entity::Edge(e.into())).unwrap());
        let id = "mesh.hex.generate";
        assert_eq!(target(id, &json!({"method": "auto"})), None);
        assert_eq!(target(id, &json!({"method": "mapped", "bodies": []})), Some(Target::Bodies));
        assert_eq!(target(id, &json!({"method": "sweep"})), Some(Target::HexMethod));
        // Defaults: an extrusion's source, a revolution's axis, a sweep's target once it has a source.
        let extrude = json!({"method": "extrude"});
        assert_eq!(form_filter(id, &extrude, None), Some(Filter::Faces));
        assert_eq!(form_filter(id, &json!({"method": "revolve"}), None), Some(Filter::Edges));
        assert_eq!(form_filter(id, &json!({"method": "sweep", "bodies": []}), None), Some(Filter::Bodies));
        assert_eq!(hex_default_slot(&json!({"method": "sweep", "source": "F1:in"})), Some(Slot::Target));
        // Under Extrude, the source, then the target surfaces: faces of any body but the source.
        assert_eq!(form_filter(id, &extrude, Some(Slot::Surface)), Some(Filter::Faces));
        let mut s = Selection::default();
        s.apply([edge("Rod", "F2:end|F2:side"), face("Rod", "F2:end")], Mode::Replace);
        let form = with_hex_picks(&extrude, &s, Slot::Source, None).unwrap();
        assert_eq!(form, json!({"method": "extrude", "body": "Rod", "source": "F2:end"}));
        assert_eq!(next_slot(&extrude, Slot::Source), Slot::Surface);
        let source = Some(("Rod", "F2:end"));
        assert!(with_hex_picks(&form, &s, Slot::Surface, source).is_none(), "the source is no target");
        assert!(with_hex_picks(&extrude, &s, Slot::Surface, source).is_none(), "nor is the source found from the part");
        assert_eq!(hex_pick_refusal(&s, Slot::Surface, source), "`F2:end` is the source face: pick the surface the extrusion ends on");
        s.apply([face("Wall", "F7:inner")], Mode::Add);
        let form = with_hex_picks(&form, &s, Slot::Surface, source).unwrap();
        assert_eq!(form, json!({"method": "extrude", "body": "Rod", "source": "F2:end", "to_surface": [{"body": "Wall", "face": "F7:inner"}]}));
        assert!(form_picks(Target::HexMethod, &form).contains(&face("Wall", "F7:inner")));
        // A sweep: source, then target; the target is never the source.
        let sweep = json!({"method": "sweep", "bodies": []});
        s.apply([face("Pipe", "F1:in")], Mode::Replace);
        let form = with_hex_picks(&sweep, &s, Slot::Source, None).unwrap();
        assert_eq!(form, json!({"method": "sweep", "body": "Pipe", "source": "F1:in"}));
        assert_eq!(next_slot(&form, Slot::Source), Slot::Target);
        s.apply([face("Pipe", "F1:out")], Mode::Add);
        let form = with_hex_picks(&form, &s, Slot::Target, None).unwrap();
        assert_eq!((form["source"].clone(), form["target"].clone()), (json!("F1:in"), json!("F1:out")));
        // On another body the old picks go.
        s.apply([face("Rod", "F2:end")], Mode::Replace);
        assert_eq!(with_hex_picks(&form, &s, Slot::Source, None).unwrap(), json!({"method": "sweep", "body": "Rod", "source": "F2:end"}));
        assert!(with_hex_picks(&form, &s, Slot::Axis, None).is_none(), "an axis takes no face");
        assert!(hex_pick_refusal(&s, Slot::Axis, None).starts_with("an axis is a straight edge"));
        assert!(with_hex_picks(&json!({"method": "auto"}), &s, Slot::Source, None).is_none(), "Automatic takes no pick");
        // Bodies alone go to the Bodies row; the picks the form holds are selected on opening.
        s.apply([Item::Geometry(GeometryRef::body("Rod").unwrap())], Mode::Replace);
        assert_eq!(with_hex_picks(&extrude, &s, Slot::Source, None).unwrap(), json!({"method": "extrude", "bodies": ["Rod"]}));
        let held = json!({"method": "extrude", "body": "Rod", "source": "F2:end", "direction": "F2:end|F2:side"});
        assert_eq!(form_picks(Target::HexMethod, &held), vec![face("Rod", "F2:end"), edge("Rod", "F2:end|F2:side")]);
    }

    #[test]
    fn selections_add_remove_toggle_and_cap() {
        let mut s = Selection::default();
        s.apply([Item::Node(3), Item::Node(1), Item::Node(3)], Mode::Replace);
        assert_eq!(s.len(), 2);
        s.apply([Item::Element(7)], Mode::Add);
        s.apply([Item::Node(1), Item::Node(9)], Mode::Toggle);
        assert_eq!(s.items().iter().cloned().collect::<Vec<_>>(), vec![Item::Node(3), Item::Node(9), Item::Element(7)]);
        s.apply([Item::Node(3)], Mode::Remove);
        assert_eq!(s.summary(), "1 element, 1 node");
        s.apply((1..=MAX_SELECTION as u32 + 10).map(Item::Node), Mode::Replace);
        assert!(s.len() == MAX_SELECTION && s.capped());
        s.clear();
        assert!(s.is_empty() && !s.capped() && s.summary() == "nothing selected");
    }

    /// The selection becomes a set's members, and reads back from them.
    #[test]
    fn the_selection_maps_to_set_members_and_command_parameters() {
        let mut s = Selection::default();
        let face = GeometryRef::face("Body1", "F2:top").unwrap();
        s.apply([Item::Geometry(face.clone()), Item::Node(5), Item::Element(2), Item::Face(ElementFace { element: 2, face: 3 })], Mode::Replace);
        let p = s.params();
        assert_eq!(
            p,
            json!({"geometry": [{"body": "Body1", "face": "F2:top"}], "nodes": [5], "elements": [2], "faces": [{"element": 2, "face": 3}]})
        );
        assert_eq!(items_from_params(&p).unwrap().into_iter().collect::<BTreeSet<_>>(), *s.items());
        assert_eq!(s.summary(), "1 element, 1 element face, 1 face, 1 node");
        // A set's form: the members replace the old ones, the name stays.
        let form = with_members(&json!({"name": "end", "nodes": [1, 2], "edges": [{"element": 1, "edge": 1}]}), &s);
        assert_eq!(form["name"], "end");
        assert_eq!(form["nodes"], json!([5]));
        assert!(form.get("edges").is_none());
        // Definitions that take a set.
        assert_eq!(target("model.set.create", &json!({})), Some(Target::Members));
        assert_eq!(target("model.boundary_condition.create", &json!({})), Some(Target::TargetSet));
        assert_eq!(target("model.load.create", &json!({"type": "force"})), Some(Target::TargetSet));
        assert_eq!(target("model.load.create", &json!({"type": "pressure"})), Some(Target::Set));
        assert_eq!(target("model.section.edit", &json!({})), Some(Target::Set));
        assert_eq!(target("model.coupling.create", &json!({})), Some(Target::Set));
        assert_eq!(target("mesh.node.add", &json!({})), None);
        assert_eq!(form_filter("mesh.seed.edge", &json!({}), None), Some(Filter::Edges));
        assert_eq!(form_filter("geometry.datum.point", &json!({"by": {"type": "vertex"}}), None), Some(Filter::Vertices));
        assert_eq!(form_filter("model.load.create", &json!({}), None), None);
        assert_eq!(with_set(&json!({"name": "fix"}), Target::TargetSet, "fix-set"), json!({"name": "fix", "target": {"set": "fix-set"}}));
        assert_eq!(with_set(&json!({"name": "web"}), Target::Set, "web-set"), json!({"name": "web", "set": "web-set"}));
        let mut m = Model::default();
        assert_eq!(fresh_set_name(&m, "fix-set"), "fix-set");
        m.add_set("fix-set", fieldcraft_model::Set { nodes: vec![1], ..Default::default() }).unwrap();
        assert_eq!(fresh_set_name(&m, "fix-set"), "fix-set-2");
        assert_eq!(fresh_set_name(&m, " \u{7}"), "Set");
        assert_eq!(fresh_set_name(&m, "my clamp-set"), "Set");
    }

    #[test]
    fn hostile_members_are_refused() {
        for bad in [
            json!({"nodes": [0]}),
            json!({"nodes": "x"}),
            json!({"nodes": [-1]}),
            json!({"elements": [1.5]}),
            json!({"faces": [{"element": 1, "face": 0}]}),
            json!({"faces": [{"element": 0, "face": 1}]}),
            json!({"geometry": [{"body": ""}]}),
            json!({"geometry": [{"body": "B", "face": "f", "edge": "e"}]}),
            json!({"nodes": vec![1; MAX_SELECTION + 1]}),
        ] {
            assert!(items_from_params(&bad).is_err(), "{bad}");
        }
        assert_eq!(items_from_params(&json!({})).unwrap(), vec![]);
        assert_eq!(items_from_params(&json!(null)).unwrap(), vec![]);
    }

    #[test]
    fn fluid_region_boundary_takes_picked_faces() {
        assert_eq!(target("model.fluid_region.boundary", &json!({})), Some(Target::Faces));
        assert_eq!(form_filter("model.fluid_region.boundary", &json!({}), None), Some(Filter::Faces));
        let mut s = Selection::default();
        s.apply([Item::Geometry(GeometryRef::face("Wake", "F1:left").unwrap())], Mode::Replace);
        let filled = with_faces(&json!({"region": "Wake", "condition": {"type": "inflow", "velocity": [1, 0, 0]}}), &s).unwrap();
        assert_eq!(filled["region"], "Wake");
        assert_eq!(filled["condition"]["type"], "inflow");
        assert_eq!(filled["faces"], json!([{"body": "Wake", "face": "F1:left"}]));
    }
}
