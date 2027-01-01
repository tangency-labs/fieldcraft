//! Pick tools: how a pick is made ([`By`]) and what narrows or widens it ([`Tool`]: visible only
//! or through, one part, an existing set, grow across a feature angle). The set form's selector
//! and the view's Select bar show and change this one state; a pick made with it is still only
//! the selection, which `model.set.create` takes as its member lists.
//!
//! Grow follows the feature-angle criterion of mesh segmentation: neighbouring faces join a region
//! while the dihedral angle across their shared edge stays at most a threshold (Shamir, "A survey
//! on mesh segmentation techniques", Computer Graphics Forum 27(6), 2008, §4.1, region growing).

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use fieldcraft_model::{ElementEdge, ElementFace, Entity, GeometryRef, Model};
use fieldcraft_render::Vec3;

use super::{BodyNames, Filter, Item, MAX_SELECTION, Picker, edge_key};

/// The milestone the planned pick methods and filters (Lasso, Facing) are scheduled for.
pub const PLANNED: &str = "M9";

/// Grow's angle until one is chosen (degrees, the New Set design's "Grow ≤ 20°"): blends and
/// tangent faces meet at 0°, prismatic features at 90°, so any value between keeps them apart.
pub const GROW_DEGREES: f64 = 20.0;

/// How a pick is made.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum By {
    /// A click picks what is under the pointer.
    #[default]
    Click,
    /// A left drag picks what lies inside the box.
    Box,
    /// A free-hand outline (planned).
    Lasso,
    /// Mesh labels typed in a field.
    Ids,
}

impl By {
    pub const ALL: [By; 4] = [By::Click, By::Box, By::Lasso, By::Ids];

    pub fn label(self) -> &'static str {
        match self {
            By::Click => "Click",
            By::Box => "Box",
            By::Lasso => "Lasso",
            By::Ids => "Ids",
        }
    }

    /// Why this method cannot pick `filter`'s kind, if it cannot.
    pub fn unavailable(self, filter: Filter) -> Option<String> {
        match self {
            By::Lasso => Some(format!("Lasso selection is planned ({PLANNED})")),
            By::Ids if filter.geometry() => Some("Ids pick mesh nodes, elements, element faces and element edges".into()),
            _ => None,
        }
    }
}

/// A part picks are limited to: its label and its bodies.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Part {
    pub label: String,
    pub bodies: Vec<String>,
}

/// The pick method and the filters applied to every pick.
#[derive(Clone, Debug, PartialEq)]
pub struct Tool {
    pub by: By,
    /// A box picks through the model (else only what is visible).
    pub through: bool,
    /// Only items on this part.
    pub part: Option<Part>,
    /// Only members of this set.
    pub in_set: Option<String>,
    /// Grow is on.
    pub grow: bool,
    /// Grow's largest dihedral angle (radians).
    pub grow_angle: f64,
    /// The labels typed for [`By::Ids`].
    pub ids: String,
    /// The typed labels that are not in the mesh, as typed back.
    pub ids_missing: Vec<String>,
    /// Why the typed text is not labels.
    pub ids_error: Option<String>,
    /// The form opening whose members were read into the selection.
    pub loaded: Option<u64>,
    /// The form opening that rebuilds a stale set from geometry: its OK waits for a face, an edge or a body.
    pub rebuild: Option<u64>,
    /// Select on geometry: while the filter picks the mesh, picks are of this geometry kind and
    /// select the mesh on it (`mesh.on_geometry`).
    pub on_geometry: Option<Filter>,
}

impl Default for Tool {
    fn default() -> Tool {
        Tool {
            by: By::Click,
            through: false,
            part: None,
            in_set: None,
            grow: false,
            grow_angle: GROW_DEGREES.to_radians(),
            ids: String::new(),
            ids_missing: Vec::new(),
            ids_error: None,
            loaded: None,
            rebuild: None,
            on_geometry: None,
        }
    }
}

/// Whether grow widens picks of `filter`: faces across edges, element faces across element
/// edges, edges along tangent edges.
pub fn grows(filter: Filter) -> bool {
    matches!(filter, Filter::Faces | Filter::ElementFaces | Filter::Edges)
}

impl Tool {
    /// The kind a click or a box picks with `filter`: the geometry kind of Select on geometry
    /// while the filter is a mesh kind it finds on geometry (not the ends of beams), else the
    /// filter's own. Grow follows this kind, as [`Tool::refine`] is given it.
    pub fn picks(&self, filter: Filter) -> Filter {
        match self.on_geometry {
            Some(on) if on.geometry() && !filter.geometry() && filter != Filter::BeamEnds => on,
            _ => filter,
        }
    }

    /// The active filters in a few words: `Visible · Bracket · in Holes · ≤ 20°`.
    pub fn summary(&self, filter: Filter) -> String {
        let mut words = vec![if self.through { "Through".to_string() } else { "Visible".to_string() }];
        if let Some(p) = &self.part {
            words.push(p.label.clone());
        }
        if let Some(s) = &self.in_set {
            words.push(format!("in {s}"));
        }
        if self.grow && grows(self.picks(filter)) {
            words.push(format!("≤ {}°", crate::fields::format_number(self.grow_angle.to_degrees())));
        }
        if let Some(on) = self.on_geometry.filter(|on| *on == self.picks(filter) && !filter.geometry()) {
            words.push(format!("on {}", on.label().to_lowercase()));
        }
        words.join(" · ")
    }

    /// `items` picked with `filter`, grown and narrowed by the filters. An element edge is every
    /// shown element's edge on its corners: the filters choose among them, the lowest label left
    /// names it.
    pub fn refine(&self, p: &Picker, filter: Filter, items: Vec<Item>) -> Vec<Item> {
        let items = if self.grow && grows(filter) { grow(p, items, self.grow_angle) } else { items };
        p.lowest_owners(self.narrow(p.model, p.every_owner(items)))
    }

    /// `items` narrowed by the part and set filters.
    pub fn narrow(&self, model: &Model, mut items: Vec<Item>) -> Vec<Item> {
        if let Some(part) = &self.part {
            items = on_bodies(model, items, &part.bodies);
        }
        if let Some(set) = &self.in_set {
            items = in_set(model, items, set);
        }
        items
    }
}

/// The items on `bodies`: geometry of those bodies, and mesh entities of their elements.
pub fn on_bodies(model: &Model, items: Vec<Item>, bodies: &[String]) -> Vec<Item> {
    let elements: BTreeSet<u32> = bodies.iter().flat_map(|b| model.body_elements(b)).collect();
    let nodes: BTreeSet<u32> = if items.iter().any(|i| matches!(i, Item::Node(_))) {
        elements.iter().filter_map(|e| model.element(*e)).flat_map(|e| e.nodes.iter().copied()).collect()
    } else {
        BTreeSet::new()
    };
    items
        .into_iter()
        .filter(|item| match item {
            Item::Geometry(g) => bodies.contains(&g.body),
            Item::Node(n) => nodes.contains(n),
            Item::Element(e) => elements.contains(e),
            Item::Face(f) => elements.contains(&f.element),
            Item::Edge(e) => elements.contains(&e.element),
            Item::BeamEnd(e) => elements.contains(&e.element),
        })
        .collect()
}

/// The items that are members of set `name` (none when there is no such set): geometry it names
/// (a whole body naming its faces, edges and vertices too), mesh entities it resolves to.
pub fn in_set(model: &Model, items: Vec<Item>, name: &str) -> Vec<Item> {
    let (Some(set), Some(resolved)) = (model.set(name), model.resolve_set_partial(name)) else { return Vec::new() };
    items
        .into_iter()
        .filter(|item| match item {
            Item::Geometry(g) => set.geometry.iter().any(|r| r.selects(g) || (r.entity == Entity::Body && r.body == g.body)),
            Item::Node(n) => resolved.nodes.binary_search(n).is_ok(),
            Item::Element(e) => resolved.elements.binary_search(e).is_ok(),
            Item::Face(f) => resolved.faces.binary_search(f).is_ok(),
            Item::Edge(e) => resolved.edges.binary_search(e).is_ok(),
            Item::BeamEnd(e) => resolved.elements.binary_search(&e.element).is_ok(),
        })
        .collect()
}

/// `items` with the faces, element faces and edges reached from them across edges (for edges:
/// at ends) where the surface turns by at most `angle` (radians); other items as they are.
pub fn grow(p: &Picker, items: Vec<Item>, angle: f64) -> Vec<Item> {
    if !angle.is_finite() || angle < 0.0 {
        return items;
    }
    let cos_max = angle.min(std::f64::consts::PI).cos();
    let mut out: BTreeSet<Item> = items.iter().cloned().collect();
    // Element faces: across the drawn element edges, a shell's back side to the back sides.
    let seeds: BTreeSet<(u32, u8)> = items.iter().filter_map(|i| if let Item::Face(f) = i { Some((f.element, f.face)) } else { None }).collect();
    if !seeds.is_empty() {
        let tris = p.display.tris.iter().filter(|_| p.elements).flat_map(|t| {
            let back = t.seen_face(t.normal);
            std::iter::once(((t.element, t.face), t.nodes, t.normal)).chain((back != t.face).then_some(((t.element, back), t.nodes, -t.normal)))
        });
        out.extend(grow_labels(tris, &seeds, cos_max).into_iter().map(|(element, face)| Item::Face(ElementFace { element, face })));
    }
    let faces: Vec<&GeometryRef> = items.iter().filter_map(geometry_of(|e| matches!(e, Entity::Face(_)))).collect();
    if !faces.is_empty() {
        out.extend(grow_geometry_faces(p, &faces, cos_max).into_iter().map(Item::Geometry));
    }
    let edges: Vec<&GeometryRef> = items.iter().filter_map(geometry_of(|e| matches!(e, Entity::Edge(_)))).collect();
    if !edges.is_empty() {
        out.extend(grow_edges(p, &edges, cos_max).into_iter().map(Item::Geometry));
    }
    out.into_iter().take(MAX_SELECTION).collect()
}

fn geometry_of(kind: impl Fn(&Entity) -> bool) -> impl Fn(&Item) -> Option<&GeometryRef> {
    move |i| match i {
        Item::Geometry(g) if kind(&g.entity) => Some(g),
        _ => None,
    }
}

/// The labels reached from `seeds` over triangles (label, corner nodes, unit normal) that share
/// an edge, where the largest angle between the normals across any shared edge of two labels
/// has a cosine of at least `cos_max`.
fn grow_labels<L: Ord + Copy>(tris: impl Iterator<Item = (L, [u32; 3], Vec3)>, seeds: &BTreeSet<L>, cos_max: f64) -> BTreeSet<L> {
    let mut sides: BTreeMap<(u32, u32), Vec<(L, Vec3)>> = BTreeMap::new();
    for (label, n, normal) in tris {
        for (a, b) in [(n[0], n[1]), (n[1], n[2]), (n[2], n[0])] {
            sides.entry(edge_key(a, b)).or_default().push((label, normal));
        }
    }
    // Per pair of labels, the smallest cosine across their shared edges.
    let mut joint: BTreeMap<(L, L), f64> = BTreeMap::new();
    for around in sides.values() {
        for (i, (la, na)) in around.iter().enumerate() {
            for (lb, nb) in around.iter().skip(i + 1) {
                if la != lb {
                    let key = if la < lb { (*la, *lb) } else { (*lb, *la) };
                    let c = joint.entry(key).or_insert(1.0);
                    *c = c.min(na.dot(*nb));
                }
            }
        }
    }
    let mut next: BTreeMap<L, Vec<L>> = BTreeMap::new();
    for ((a, b), c) in joint {
        if c >= cos_max {
            next.entry(a).or_default().push(b);
            next.entry(b).or_default().push(a);
        }
    }
    reach(seeds, |l| next.get(l).cloned().unwrap_or_default())
}

/// Everything reached from `seeds` through `next`, the seeds included; at most [`MAX_SELECTION`].
fn reach<L: Ord + Copy>(seeds: &BTreeSet<L>, next: impl Fn(&L) -> Vec<L>) -> BTreeSet<L> {
    let mut seen = seeds.clone();
    let mut queue: VecDeque<L> = seeds.iter().copied().collect();
    while let Some(l) = queue.pop_front() {
        for n in next(&l) {
            if seen.len() >= MAX_SELECTION {
                return seen;
            }
            if seen.insert(n) {
                queue.push_back(n);
            }
        }
    }
    seen
}

/// The geometry faces reached from `seeds`: across the mesh's tagged element faces when the mesh
/// carries face tags, else across the drawn design's B-rep edges.
fn grow_geometry_faces(p: &Picker, seeds: &[&GeometryRef], cos_max: f64) -> Vec<GeometryRef> {
    let c = p.model.classification();
    let tagged = p.elements && p.index.face_tag.iter().any(Option::is_some);
    if tagged {
        let start: BTreeSet<u32> = seeds.iter().flat_map(|g| c.tags_selected_by(g)).collect();
        let tris = p.display.tris.iter().zip(&p.index.face_tag).filter_map(|(t, tag)| Some(((*tag)?, t.nodes, t.normal)));
        return grow_labels(tris, &start, cos_max).into_iter().filter_map(|t| c.entity(t).cloned()).collect();
    }
    let mut out = Vec::new();
    for (b, body) in p.names.iter().enumerate() {
        let start: BTreeSet<u32> = (0..body.faces.len())
            .filter_map(|f| u32::try_from(f).ok())
            .filter(|&f| body.face(f).is_some_and(|g| seeds.iter().any(|s| s.selects(&g))))
            .collect();
        if start.is_empty() {
            continue;
        }
        let next = brep_face_neighbours(p, b, body, cos_max);
        out.extend(reach(&start, |f| next.get(f).cloned().unwrap_or_default()).into_iter().filter_map(|f| body.face(f)));
    }
    out
}

/// Per face of drawn body `b`, the faces across a B-rep edge along which the two faces' normals
/// stay within the angle: sampled at the edge's polyline points, each face's normal taken at its
/// drawn vertex nearest the point.
fn brep_face_neighbours(p: &Picker, b: usize, body: &BodyNames, cos_max: f64) -> BTreeMap<u32, Vec<u32>> {
    let mut vertices: BTreeMap<u32, Vec<(Vec3, Vec3)>> = BTreeMap::new();
    for t in p.display.surface_tris.iter().filter(|t| t.body as usize == b) {
        let normals = t.normals.unwrap_or([t.normal; 3]);
        vertices.entry(t.face).or_default().extend(t.p.iter().copied().zip(normals));
    }
    let normal_at =
        |face: u32, at: Vec3| vertices.get(&face)?.iter().min_by(|x, y| x.0.dist(at).total_cmp(&y.0.dist(at))).and_then(|v| v.1.normalized());
    let mut points: BTreeMap<u32, Vec<Vec3>> = BTreeMap::new();
    for c in p.display.curves.iter().filter(|c| c.body as usize == b) {
        points.entry(c.edge).or_default().extend([c.a, c.b]);
    }
    let mut next: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for (edge, faces) in body.edge_faces.iter().enumerate() {
        let (Some(&f), Some(&g)) = (faces.first(), faces.get(1)) else { continue };
        let Some(along) = u32::try_from(edge).ok().and_then(|e| points.get(&e)) else { continue };
        if f == g {
            continue;
        }
        let smooth = along.iter().all(|&at| match (normal_at(f, at), normal_at(g, at)) {
            (Some(a), Some(n)) => a.dot(n) >= cos_max,
            _ => false,
        });
        if smooth {
            next.entry(f).or_default().push(g);
            next.entry(g).or_default().push(f);
        }
    }
    next
}

/// The design edges reached from `seeds` through shared ends where the edges run on within the
/// angle (their outward directions at the end are opposite within it).
fn grow_edges(p: &Picker, seeds: &[&GeometryRef], cos_max: f64) -> Vec<GeometryRef> {
    let mut out = Vec::new();
    let slack = p.slack();
    for (b, body) in p.names.iter().enumerate() {
        let start: BTreeSet<u32> = (0..body.edges.len())
            .filter_map(|e| u32::try_from(e).ok())
            .filter(|&e| body.edge(e).is_some_and(|g| seeds.iter().any(|s| s.selects(&g))))
            .collect();
        if start.is_empty() {
            continue;
        }
        let ends = edge_ends(p, b);
        let mut next: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
        for (i, (e, ei)) in ends.iter().enumerate() {
            for (f, fi) in ends.iter().skip(i + 1) {
                if e != f && ei.0.dist(fi.0) <= slack && ei.1.dot(fi.1) <= -cos_max {
                    next.entry(*e).or_default().push(*f);
                    next.entry(*f).or_default().push(*e);
                }
            }
        }
        out.extend(reach(&start, |e| next.get(e).cloned().unwrap_or_default()).into_iter().filter_map(|e| body.edge(e)));
    }
    out
}

/// The open ends of drawn body `b`'s B-rep edge polylines: (edge, (point, unit direction out of
/// the edge)). A point used by one segment of its edge is an end.
fn edge_ends(p: &Picker, b: usize) -> Vec<(u32, (Vec3, Vec3))> {
    let key = |v: Vec3| [v.x, v.y, v.z].map(f64::to_bits);
    let mut uses: BTreeMap<(u32, [u64; 3]), (usize, Vec3, Vec3)> = BTreeMap::new();
    for c in p.display.curves.iter().filter(|c| c.body as usize == b) {
        for (at, from) in [(c.a, c.b), (c.b, c.a)] {
            let e = uses.entry((c.edge, key(at))).or_insert((0, at, at - from));
            e.0 += 1;
        }
    }
    uses.into_iter().filter(|(_, (n, _, _))| *n == 1).filter_map(|((edge, _), (_, at, out))| Some((edge, (at, out.normalized()?)))).collect()
}

/// What typed labels pick with `filter`: the items in the mesh and the labels that are not, as
/// typed back. An error when the text is not labels or `filter` takes none.
pub fn parse_ids(model: &Model, filter: Filter, text: &str) -> Result<(Vec<Item>, Vec<String>), String> {
    let mut items = Vec::new();
    let mut missing = Vec::new();
    let bad = || "type labels and ranges: 1-40, 77, 80-96".to_string();
    match filter {
        Filter::Nodes | Filter::Elements => {
            for label in crate::fields::parse_labels(text, MAX_SELECTION).ok_or_else(bad)? {
                let Ok(l) = u32::try_from(label) else {
                    missing.push(label.to_string());
                    continue;
                };
                let present = if filter == Filter::Nodes { model.node(l).is_some() } else { model.element(l).is_some() };
                if present {
                    items.push(if filter == Filter::Nodes { Item::Node(l) } else { Item::Element(l) });
                } else {
                    missing.push(label.to_string());
                }
            }
        }
        Filter::ElementFaces | Filter::ElementEdges => {
            let sides = crate::fields::parse_sides(text, MAX_SELECTION).ok_or_else(|| "type element:side, e.g. 1-20:3, 25:1".to_string())?;
            for (element, side) in sides {
                let item = match (u32::try_from(element), u8::try_from(side)) {
                    (Ok(element), Ok(face)) if filter == Filter::ElementFaces => {
                        let f = ElementFace { element, face };
                        model.face_nodes(f).is_some().then_some(Item::Face(f))
                    }
                    (Ok(element), Ok(edge)) => {
                        let e = ElementEdge { element, edge };
                        model.edge_nodes(e).is_some().then_some(Item::Edge(e))
                    }
                    _ => None,
                };
                match item {
                    Some(i) => items.push(i),
                    None => missing.push(format!("{element}:{side}")),
                }
            }
        }
        _ => return Err("Ids pick mesh nodes, elements, element faces and element edges".into()),
    }
    Ok((items, missing))
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::{Element, Set};
    use fieldcraft_render::{DisplayMesh, SurfaceCurve, SurfaceTri};

    use super::*;
    use crate::selection::Index;
    use crate::selection::tests::{Scene3, bar, end_view};

    fn face(name: &str) -> Item {
        Item::Geometry(GeometryRef::face("Bar", name).unwrap())
    }

    /// `bar(4, 2, 2)` with its y = 0 faces tagged `y0` and the upper half of its end `end_top`.
    fn tagged_bar() -> Model {
        let mut m = bar(4, 2, 2);
        let y0 = m.geometry_tag(&GeometryRef::face("Bar", "y0").unwrap()).unwrap();
        let top = m.geometry_tag(&GeometryRef::face("Bar", "end_top").unwrap()).unwrap();
        let elements: Vec<(u32, Element)> = m.elements().iter().map(|(l, e)| (*l, e.clone())).collect();
        for (label, e) in elements {
            for (i, local) in e.kind.faces().iter().enumerate() {
                let xyz: Vec<[f64; 3]> = local.iter().map(|&n| m.node(e.nodes[n]).unwrap().xyz).collect();
                let face = u8::try_from(i + 1).unwrap();
                if xyz.iter().all(|p| p[1] == 0.0) {
                    m.tag_element_face(label, face, y0).unwrap();
                }
                if xyz.iter().all(|p| p[0] == 4.0 && p[2] >= 1.0) {
                    m.tag_element_face(label, face, top).unwrap();
                }
            }
        }
        m
    }

    /// Visible only picks the end's nine nodes in a box over the whole view; Through picks all 45,
    /// and every boundary element face (40) where visible only has the end's four.
    #[test]
    fn a_box_picks_visible_only_or_through() {
        let s = Scene3::new(bar(4, 2, 2));
        let (p, proj) = (s.picker(), end_view(&s.display));
        let all = [0.0, 0.0, 400.0, 300.0];
        assert_eq!(p.pick_box(&proj, all, Filter::Nodes, false).len(), 9);
        assert_eq!(p.pick_box(&proj, all, Filter::Nodes, true).len(), 5 * 3 * 3);
        assert_eq!(p.pick_box(&proj, all, Filter::ElementFaces, false).len(), 4);
        assert_eq!(p.pick_box(&proj, all, Filter::ElementFaces, true).len(), 2 * 8 + 2 * 8 + 2 * 4);
        assert_eq!(p.pick_box(&proj, all, Filter::Bodies, false), vec![Item::Geometry(GeometryRef::body("Bar").unwrap())]);
        let top = Item::Geometry(GeometryRef::new("Bar", Entity::Edge("top".into())).unwrap());
        assert_eq!(p.pick_box(&proj, all, Filter::Edges, false), vec![top]);
        let v = Item::Geometry(GeometryRef::new("Bar", Entity::Vertex("v".into())).unwrap());
        assert_eq!(p.pick_box(&proj, all, Filter::Vertices, false), vec![v]);
        // The end's element edges (a 4 × 2 grid of lines on the end) are among the visible ones.
        let edges = p.pick_box(&proj, all, Filter::ElementEdges, false);
        let on_end = |i: &Item| match i {
            Item::Edge(e) => s.model.edge_nodes(*e).unwrap().iter().all(|n| s.model.node(*n).unwrap().xyz[0] == 4.0),
            _ => false,
        };
        assert_eq!(edges.iter().filter(|i| on_end(i)).count(), 3 * 2 + 3 * 2);
        assert!(p.pick_box(&proj, all, Filter::ElementEdges, true).len() > edges.len());
        // A box around part of the end holds no geometry face whole.
        assert_eq!(p.pick_box(&proj, [0.0, 0.0, 200.0, 300.0], Filter::Faces, false), vec![]);
    }

    /// Part keeps the picks on its bodies: geometry by body, mesh entities by their elements.
    #[test]
    fn part_keeps_the_picks_on_its_bodies() {
        let m = bar(2, 1, 1);
        let other = Item::Geometry(GeometryRef::face("Other", "f").unwrap());
        let picks = vec![face("end"), other.clone(), Item::Element(1), Item::Node(1), Item::Face(ElementFace { element: 2, face: 4 })];
        assert_eq!(
            on_bodies(&m, picks.clone(), &["Bar".into()]),
            vec![face("end"), Item::Element(1), Item::Node(1), Item::Face(ElementFace { element: 2, face: 4 })]
        );
        assert_eq!(on_bodies(&m, picks, &["Other".into()]), vec![other]);
    }

    /// In set keeps the picks that are members of the set, geometry or mesh; an unknown set
    /// keeps nothing.
    #[test]
    fn in_set_keeps_the_members() {
        let mut m = bar(2, 1, 1);
        m.add_set("ends", Set { geometry: vec![GeometryRef::face("Bar", "end").unwrap()], elements: vec![1], ..Set::default() }).unwrap();
        m.add_set("body", Set { geometry: vec![GeometryRef::body("Bar").unwrap()], ..Set::default() }).unwrap();
        let picks = vec![face("end"), face("side"), Item::Element(1), Item::Element(2)];
        assert_eq!(in_set(&m, picks.clone(), "ends"), vec![face("end"), Item::Element(1)]);
        assert_eq!(in_set(&m, picks.clone(), "body"), vec![face("end"), face("side"), Item::Element(1), Item::Element(2)]);
        assert_eq!(in_set(&m, picks, "nothing"), vec![]);
    }

    /// Grow from an end element face reaches the coplanar end faces at 20° and the whole skin
    /// past 90°; from the lower end face it reaches the coplanar upper one, never the side at 90°.
    #[test]
    fn grow_crosses_edges_within_the_angle() {
        let s = Scene3::new(tagged_bar());
        let p = s.picker();
        let seed = vec![Item::Face(ElementFace { element: 12, face: 4 })];
        let small = grow(&p, seed.clone(), GROW_DEGREES.to_radians());
        assert_eq!(small.len(), 4);
        assert!(small.iter().all(|i| matches!(i, Item::Face(ElementFace { face: 4, .. }))));
        assert_eq!(grow(&p, seed, 95.0_f64.to_radians()).len(), 40);
        assert_eq!(grow(&p, vec![face("end")], GROW_DEGREES.to_radians()), vec![face("end"), face("end_top")]);
        assert_eq!(grow(&p, vec![face("end")], 95.0_f64.to_radians()), vec![face("end"), face("end_top"), face("y0")]);
        // Hostile angles leave the pick as it is.
        assert_eq!(grow(&p, vec![face("end")], f64::NAN), vec![face("end")]);
        assert_eq!(grow(&p, vec![face("end")], -1.0), vec![face("end")]);
    }

    /// Grow over a drawn design: across a B-rep edge between coplanar faces, not across a fold;
    /// along an edge that runs straight on, not round a corner.
    #[test]
    fn grow_follows_the_design() {
        let v = |x: f64, y: f64, z: f64| Vec3::new(x, y, z);
        let tri = |p: [Vec3; 3], normal: Vec3, face: u32| SurfaceTri { p, normal, normals: None, body: 0, face };
        let mut display = DisplayMesh::default();
        let up = v(0.0, 0.0, 1.0);
        display.surface_tris = vec![
            tri([v(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)], up, 0),
            tri([v(1.0, 0.0, 0.0), v(1.0, 1.0, 0.0), v(0.0, 1.0, 0.0)], up, 1),
            tri([v(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)], v(0.0, -1.0, 0.0), 2),
        ];
        let curve = |a: Vec3, b: Vec3, edge: u32| SurfaceCurve { a, b, body: 0, edge };
        display.curves = vec![
            curve(v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), 0),
            curve(v(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), 1),
            curve(v(1.0, 0.0, 0.0), v(2.0, 0.0, 0.0), 2),
            curve(v(1.0, 0.0, 0.0), v(1.0, 0.0, 1.0), 3),
        ];
        let names = vec![BodyNames {
            name: "P".into(),
            faces: vec!["a".into(), "b".into(), "c".into()],
            edges: vec!["d".into(), "e".into(), "f".into(), "g".into()],
            edge_faces: vec![vec![0, 1], vec![0, 2], vec![], vec![]],
            vertices: Vec::new(),
            edge_lengths: Vec::new(),
        }];
        let (model, index) = (Model::default(), Index::default());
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
        let f = |n: &str| Item::Geometry(GeometryRef::face("P", n).unwrap());
        let e = |n: &str| Item::Geometry(GeometryRef::new("P", Entity::Edge(n.into())).unwrap());
        assert_eq!(grow(&p, vec![f("a")], GROW_DEGREES.to_radians()), vec![f("a"), f("b")]);
        assert_eq!(grow(&p, vec![f("a")], 95.0_f64.to_radians()), vec![f("a"), f("b"), f("c")]);
        assert_eq!(grow(&p, vec![e("e")], GROW_DEGREES.to_radians()), vec![e("e"), e("f")]);
    }

    /// Grow from a shell's back side reaches the coplanar shell's back side, as from its front
    /// side it reaches the front.
    #[test]
    fn grow_keeps_a_shells_side() {
        let mut m = Model::default();
        for (i, xyz) in [[0., 0., 0.], [1., 0., 0.], [2., 0., 0.], [0., 1., 0.], [1., 1., 0.], [2., 1., 0.]].into_iter().enumerate() {
            m.set_node(u32::try_from(i + 1).unwrap(), xyz).unwrap();
        }
        m.set_element(1, fieldcraft_model::ElementKind::Quad4, vec![1, 2, 5, 4]).unwrap();
        m.set_element(2, fieldcraft_model::ElementKind::Quad4, vec![2, 3, 6, 5]).unwrap();
        let s = Scene3::new(m);
        let p = s.picker();
        let side = |element: u32, face: u8| Item::Face(ElementFace { element, face });
        assert_eq!(grow(&p, vec![side(1, 1)], GROW_DEGREES.to_radians()), vec![side(1, 1), side(2, 1)]);
        assert_eq!(grow(&p, vec![side(1, 2)], GROW_DEGREES.to_radians()), vec![side(1, 2), side(2, 2)]);
    }

    /// An element edge two bodies share is named by the shown element: with body A's element
    /// hidden, a box picks body B's; with both shown, Part B keeps the edge as B's.
    #[test]
    fn a_shared_element_edge_is_named_by_a_shown_eligible_element() {
        let mut m = bar(2, 1, 1);
        let a = m.geometry_tag(&GeometryRef::body("A").unwrap()).unwrap();
        m.tag_element(1, a).unwrap();
        let hidden = BTreeSet::from([1]);
        let display = DisplayMesh::from_model_hiding(&m, &hidden);
        let index = Index::new(&m, &display, &hidden);
        let p = Picker {
            display: &display,
            names: &[],
            model: &m,
            index: &index,
            elements: true,
            geometry: false,
            curves: false,
            section: None,
            caps: &[],
        };
        let edges = p.pick_box(&end_view(&display), [0.0, 0.0, 400.0, 300.0], Filter::ElementEdges, true);
        assert!(!edges.is_empty() && edges.iter().all(|i| matches!(i, Item::Edge(ElementEdge { element: 2, .. }))), "{edges:?}");
        let s = Scene3::new(m);
        let p = s.picker();
        let shared = s.index.edge_owners.values().find(|o| o.len() == 2).and_then(|o| o.first()).copied().unwrap();
        assert_eq!(shared.element, 1);
        let tool = Tool { part: Some(Part { label: "B".into(), bodies: vec!["Bar".into()] }), ..Tool::default() };
        let kept = tool.refine(&p, Filter::ElementEdges, vec![Item::Edge(shared)]);
        assert!(matches!(kept.as_slice(), [Item::Edge(ElementEdge { element: 2, .. })]), "{kept:?}");
        assert_eq!(Tool::default().refine(&p, Filter::ElementEdges, vec![Item::Edge(shared)]), vec![Item::Edge(shared)]);
    }

    /// Typed ids are narrowed by Part and In set as a click or a box is.
    #[test]
    fn typed_ids_are_narrowed_by_the_filters() {
        let mut m = bar(2, 1, 1);
        let a = m.geometry_tag(&GeometryRef::body("A").unwrap()).unwrap();
        m.tag_element(1, a).unwrap();
        let (items, _) = parse_ids(&m, Filter::Elements, "1-2").unwrap();
        let tool = Tool { part: Some(Part { label: "B".into(), bodies: vec!["Bar".into()] }), ..Tool::default() };
        assert_eq!(tool.narrow(&m, items), vec![Item::Element(2)]);
    }

    /// Typed ids pick what is in the mesh and list the rest; text that is not labels, and
    /// geometry kinds, are refused.
    #[test]
    fn ids_pick_and_list_the_missing() {
        let m = bar(4, 2, 2);
        let (items, missing) = parse_ids(&m, Filter::Elements, "1-3, 15-18").unwrap();
        assert_eq!(items, [1, 2, 3, 15, 16].map(Item::Element).to_vec());
        assert_eq!(missing, ["17", "18"]);
        let (items, missing) = parse_ids(&m, Filter::Nodes, "45 46").unwrap();
        assert_eq!((items, missing), (vec![Item::Node(45)], vec!["46".to_string()]));
        let (items, missing) = parse_ids(&m, Filter::ElementFaces, "12:4, 99:1, 1:7").unwrap();
        assert_eq!(items, vec![Item::Face(ElementFace { element: 12, face: 4 })]);
        assert_eq!(missing, ["99:1", "1:7"]);
        let (items, _) = parse_ids(&m, Filter::ElementEdges, "1:1").unwrap();
        assert_eq!(items, vec![Item::Edge(ElementEdge { element: 1, edge: 1 })]);
        assert!(parse_ids(&m, Filter::Nodes, "0").is_err());
        assert!(parse_ids(&m, Filter::Nodes, "a-b").is_err());
        assert!(parse_ids(&m, Filter::Faces, "1").is_err());
        assert!(parse_ids(&m, Filter::Nodes, "1-99999999999").is_err());
    }

    /// The filters in a few words, as the Select bar's Filter button shows them.
    #[test]
    fn the_summary_names_the_active_filters() {
        let mut t = Tool::default();
        assert_eq!(t.summary(Filter::Faces), "Visible");
        t.through = true;
        t.part = Some(Part { label: "Bracket".into(), bodies: vec!["Body1".into()] });
        t.in_set = Some("Holes".into());
        t.grow = true;
        assert_eq!(t.summary(Filter::Faces), "Through · Bracket · in Holes · ≤ 20°");
        assert_eq!(t.summary(Filter::Nodes), "Through · Bracket · in Holes");
        // Grow follows the kind picked: nodes picked on faces grow, element faces on bodies don't.
        t.on_geometry = Some(Filter::Faces);
        assert_eq!(t.picks(Filter::Nodes), Filter::Faces);
        assert_eq!(t.summary(Filter::Nodes), "Through · Bracket · in Holes · ≤ 20° · on faces");
        t.on_geometry = Some(Filter::Bodies);
        assert_eq!(t.summary(Filter::ElementFaces), "Through · Bracket · in Holes · on bodies");
        assert_eq!(t.picks(Filter::Faces), Filter::Faces, "a geometry filter picks its own kind");
        assert_eq!(t.picks(Filter::BeamEnds), Filter::BeamEnds, "no geometry stands for the end of a beam");
        assert_eq!(t.summary(Filter::BeamEnds), "Through · Bracket · in Holes");
    }
}
