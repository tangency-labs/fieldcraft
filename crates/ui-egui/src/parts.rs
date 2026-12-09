//! The parts and assemblies of the model's geometry, as the browser's Geometry tree lists them.
//!
//! A design without instances (or with one placed part) is one part; several top-level parts
//! are a row each; an assembly lists its sub-assemblies, its parts and their bodies. A part used
//! more than once under one parent is one row ("2 instances") with its instances below it; used
//! once, the instance is the part. A mesh read without a design is one part named after the
//! document. The tree is a flat list in drawing order, each node with its depth.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_model::units::{Quantity, format_number};
use fieldcraft_model::{DisplaySystem, ElementKind, GeometryRef, Model, PartInstance};

/// The elements on a body or a part: how many, and their kind when they share one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct PartMesh {
    pub count: usize,
    pub kind: Option<ElementKind>,
}

impl PartMesh {
    pub fn join(a: Option<PartMesh>, b: PartMesh) -> PartMesh {
        match a {
            None => b,
            Some(a) => PartMesh { count: a.count + b.count, kind: if a.kind == b.kind { a.kind } else { None } },
        }
    }

    /// `2,410 tet10`, or the count alone for mixed kinds.
    pub fn note(self) -> String {
        let n = fieldcraft_engine::thousands(self.count);
        match self.kind {
            Some(kind) => format!("{n} {}", kind.name()),
            None => n,
        }
    }
}

/// What a node of the tree is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Kind {
    /// An assembly or sub-assembly instance (it has children).
    Assembly,
    /// A part: one placed instance, all instances of one component under one parent, or the
    /// design itself when it places none.
    Part,
    /// One of a part's several instances.
    Instance,
    Body,
}

/// One row of the Geometry tree.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Node {
    /// Unique within the tree; the fold key.
    pub key: String,
    pub kind: Kind,
    /// Below Geometry's children (0 = a child of Geometry).
    pub depth: usize,
    pub label: String,
    pub note: String,
    /// The bodies the row stands for (a body row: itself).
    pub bodies: Vec<String>,
    /// The placed instance the row is (instances, and parts placed once).
    pub instance: Option<String>,
    /// The enclosing assembly's label.
    pub parent: Option<String>,
    /// Suppressed in the design (or inside a suppressed assembly).
    pub dim: bool,
    /// Has rows below it.
    pub folds: bool,
    /// Assemblies start open; parts start closed (their bodies are seldom needed).
    pub open_default: bool,
    /// The component the row places (none for a design without instances, and for bodies).
    pub component: Option<String>,
    /// The elements on the row's bodies (a mesh read without a design: all of them).
    pub mesh: Option<PartMesh>,
}

/// What the tree is built from.
pub(crate) struct Source<'a> {
    /// The design's name, else the document's for a mesh read without a design.
    pub name: &'a str,
    /// The design's bodies, in its order.
    pub bodies: &'a [String],
    pub instances: &'a [PartInstance],
    /// The elements on each body.
    pub meshes: &'a BTreeMap<String, PartMesh>,
    /// The elements on no body (a mesh read on its own).
    pub loose: Option<PartMesh>,
}

/// The Geometry tree and its totals.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct Parts {
    pub nodes: Vec<Node>,
    /// Distinct components placed (a design without instances: 1).
    pub parts: usize,
    /// Placed part instances.
    pub instances: usize,
    /// Parts whose every instance is meshed.
    pub meshed: usize,
    /// All elements, the loose ones included.
    pub mesh: Option<PartMesh>,
}

/// The elements on `bodies`.
fn mesh_of(bodies: &[String], meshes: &BTreeMap<String, PartMesh>) -> Option<PartMesh> {
    bodies.iter().filter_map(|b| meshes.get(b).copied()).fold(None, |acc, m| Some(PartMesh::join(acc, m)))
}

/// A row's mesh state from its bodies.
fn state(bodies: &[String], meshes: &BTreeMap<String, PartMesh>) -> &'static str {
    let on = bodies.iter().filter(|b| meshes.contains_key(*b)).count();
    if on == 0 {
        "no mesh"
    } else if on == bodies.len() {
        "meshed"
    } else {
        "partly meshed"
    }
}

impl Parts {
    pub fn build(s: &Source) -> Parts {
        let mesh = s.meshes.values().copied().chain(s.loose).fold(None, |acc, m| Some(PartMesh::join(acc, m)));
        let index = Index::new(s.instances);
        let single = match index.tops.as_slice() {
            [] => true,
            [only] => index.children.get(*only).is_none_or(Vec::is_empty),
            _ => false,
        };
        if single {
            let bodies: Vec<String> = match index.tops.first().and_then(|&i| s.instances.get(i)) {
                Some(inst) => inst.bodies.clone(),
                None => s.bodies.to_vec(),
            };
            if bodies.is_empty() && s.loose.is_none() {
                return Parts { mesh, ..Parts::default() };
            }
            let meshed = if bodies.is_empty() { s.loose.is_some() } else { state(&bodies, s.meshes) == "meshed" };
            let note = if bodies.is_empty() { "part · meshed".to_string() } else { format!("part · {}", state(&bodies, s.meshes)) };
            let key = format!("part:{}", s.name);
            let instance = index.tops.first().and_then(|&i| s.instances.get(i)).map(|inst| inst.id.clone());
            let mut nodes = vec![Node {
                key: key.clone(),
                kind: Kind::Part,
                depth: 0,
                label: s.name.to_string(),
                note,
                bodies: bodies.clone(),
                instance,
                parent: None,
                dim: false,
                folds: !bodies.is_empty(),
                open_default: false,
                component: index.tops.first().and_then(|&i| s.instances.get(i)).map(|inst| inst.component.clone()),
                mesh: if bodies.is_empty() { s.loose } else { mesh_of(&bodies, s.meshes) },
            }];
            push_bodies(&mut nodes, &key, &bodies, 1, false);
            return Parts { nodes, parts: 1, instances: 1, meshed: usize::from(meshed), mesh };
        }
        let mut b = Builder { s, index: &index, nodes: Vec::new(), seen: vec![false; s.instances.len()] };
        b.emit(&index.tops, 0, None, false);
        let nodes = b.nodes;
        // Totals over the placed parts (leaves), by component.
        let mut components: BTreeMap<&str, bool> = BTreeMap::new();
        let mut instances = 0;
        for (i, inst) in s.instances.iter().enumerate() {
            if index.children.get(i).is_some_and(|c| !c.is_empty()) {
                continue;
            }
            instances += 1;
            let on = state(&inst.bodies, s.meshes) == "meshed";
            let all = components.entry(inst.component.as_str()).or_insert(true);
            *all &= on;
        }
        let meshed = components.values().filter(|on| **on).count();
        Parts { nodes, parts: components.len(), instances, meshed, mesh }
    }

    /// Geometry's note: `1 part`, `3 parts`, `5 parts · 9 instances`; empty without parts.
    pub fn note(&self) -> String {
        let parts = crate::feature_graph::plural(self.parts, "part", "parts");
        match self.parts {
            0 => String::new(),
            _ if self.instances > self.parts => format!("{parts} · {} instances", self.instances),
            _ => parts,
        }
    }

    /// Mesh's note: the elements (`160 hex8`) when every part is meshed, else how many parts are
    /// (`2 of 3 parts`, with the elements when there are some of one kind).
    pub fn mesh_note(&self) -> Option<String> {
        let all = self.meshed == self.parts;
        match (all, self.mesh) {
            (true, Some(m)) => Some(m.note()),
            (true, None) => None,
            (false, Some(m)) if m.kind.is_some() => Some(format!("{} of {} parts · {}", self.meshed, self.parts, m.note())),
            (false, _) => Some(format!("{} of {} parts", self.meshed, self.parts)),
        }
    }

    /// The part rows (the rows Mesh lists one each).
    pub fn part_rows(&self) -> impl Iterator<Item = &Node> {
        self.nodes.iter().filter(|n| n.kind == Kind::Part)
    }
}

fn push_bodies(nodes: &mut Vec<Node>, parent: &str, bodies: &[String], depth: usize, dim: bool) {
    for b in bodies {
        nodes.push(Node {
            key: format!("{parent}>{b}"),
            kind: Kind::Body,
            depth,
            label: b.clone(),
            note: String::new(),
            bodies: vec![b.clone()],
            instance: None,
            parent: None,
            dim,
            folds: false,
            open_default: false,
            component: None,
            mesh: None,
        });
    }
}

/// Parents and children of the instances by index (an unknown parent makes an instance top-level).
struct Index {
    tops: Vec<usize>,
    children: Vec<Vec<usize>>,
}

impl Index {
    fn new(instances: &[PartInstance]) -> Index {
        let ids: BTreeMap<&str, usize> = instances.iter().enumerate().map(|(i, inst)| (inst.id.as_str(), i)).collect();
        let mut tops = Vec::new();
        let mut children = vec![Vec::new(); instances.len()];
        for (i, inst) in instances.iter().enumerate() {
            match inst.parent.as_deref().and_then(|p| ids.get(p)).and_then(|&p| children.get_mut(p)) {
                Some(c) => c.push(i),
                None => tops.push(i),
            }
        }
        Index { tops, children }
    }
}

struct Builder<'a, 'b> {
    s: &'a Source<'a>,
    index: &'b Index,
    nodes: Vec<Node>,
    /// Each instance is listed once, so a parent cycle cannot recurse without end.
    seen: Vec<bool>,
}

impl Builder<'_, '_> {
    fn has_children(&self, i: usize) -> bool {
        self.index.children.get(i).is_some_and(|c| !c.is_empty())
    }

    /// The bodies of an instance and everything below it.
    fn subtree_bodies(&self, root: usize) -> Vec<String> {
        let mut out = Vec::new();
        let mut stack = vec![root];
        let mut visited = vec![false; self.s.instances.len()];
        while let Some(i) = stack.pop() {
            let Some(v) = visited.get_mut(i) else { continue };
            if *v {
                continue;
            }
            *v = true;
            if let Some(inst) = self.s.instances.get(i) {
                out.extend(inst.bodies.iter().cloned());
            }
            if let Some(c) = self.index.children.get(i) {
                stack.extend(c.iter().rev());
            }
        }
        out
    }

    fn emit(&mut self, list: &[usize], depth: usize, parent: Option<(&str, &str)>, dim: bool) {
        let s = self.s;
        // Leaves grouped by component, each group at its first leaf's place.
        let mut groups: Vec<(&str, Vec<usize>)> = Vec::new();
        let mut order: Vec<Result<usize, usize>> = Vec::new();
        for &i in list {
            let Some(inst) = s.instances.get(i) else { continue };
            if self.seen.get(i).copied().unwrap_or(true) {
                continue;
            }
            if let Some(v) = self.seen.get_mut(i) {
                *v = true;
            }
            if self.has_children(i) {
                order.push(Ok(i));
            } else if let Some(g) = groups.iter_mut().find(|(c, _)| *c == inst.component) {
                g.1.push(i);
            } else {
                order.push(Err(groups.len()));
                groups.push((inst.component.as_str(), vec![i]));
            }
        }
        let parent_label = parent.map(|(_, label)| label.to_string());
        let parent_id = parent.map_or("", |(id, _)| id);
        for entry in order {
            match entry {
                Ok(i) => {
                    let Some(inst) = s.instances.get(i) else { continue };
                    let off = dim || inst.suppressed;
                    let key = format!("asm:{}", inst.id);
                    let bodies = self.subtree_bodies(i);
                    self.nodes.push(Node {
                        key,
                        kind: Kind::Assembly,
                        depth,
                        label: inst.component.clone(),
                        note: if depth == 0 { "assembly" } else { "sub-assembly" }.to_string(),
                        mesh: mesh_of(&bodies, s.meshes),
                        bodies,
                        instance: Some(inst.id.clone()),
                        parent: parent_label.clone(),
                        dim: off,
                        folds: true,
                        open_default: true,
                        component: Some(inst.component.clone()),
                    });
                    let children = self.index.children.get(i).cloned().unwrap_or_default();
                    self.emit(&children, depth + 1, Some((&inst.id, &inst.component)), off);
                }
                Err(g) => {
                    let Some((component, members)) = groups.get(g) else { continue };
                    self.part(component, members, depth, parent_id, parent_label.as_deref(), dim);
                }
            }
        }
    }

    fn part(&mut self, component: &str, members: &[usize], depth: usize, parent_id: &str, parent: Option<&str>, dim: bool) {
        let s = self.s;
        let insts: Vec<&PartInstance> = members.iter().filter_map(|&i| s.instances.get(i)).collect();
        let bodies: Vec<String> = insts.iter().flat_map(|i| i.bodies.iter().cloned()).collect();
        let off = dim || insts.iter().all(|i| i.suppressed);
        let parent = parent.map(str::to_string);
        if let [only] = insts.as_slice() {
            let key = format!("inst:{}", only.id);
            self.nodes.push(Node {
                key: key.clone(),
                kind: Kind::Part,
                depth,
                label: component.to_string(),
                note: state(&bodies, s.meshes).to_string(),
                bodies: bodies.clone(),
                instance: Some(only.id.clone()),
                parent,
                dim: off,
                folds: !bodies.is_empty(),
                open_default: false,
                component: Some(component.to_string()),
                mesh: mesh_of(&bodies, s.meshes),
            });
            push_bodies(&mut self.nodes, &key, &bodies, depth + 1, off);
            return;
        }
        let key = format!("part:{parent_id}/{component}");
        let n = insts.len();
        let note = match state(&bodies, s.meshes) {
            "meshed" => format!("{n} instances"),
            other => format!("{n} instances · {other}"),
        };
        self.nodes.push(Node {
            key,
            kind: Kind::Part,
            depth,
            label: component.to_string(),
            note,
            mesh: mesh_of(&bodies, s.meshes),
            bodies,
            instance: None,
            parent: parent.clone(),
            dim: off,
            folds: true,
            open_default: false,
            component: Some(component.to_string()),
        });
        for inst in insts {
            let key = format!("inst:{}", inst.id);
            let o = dim || inst.suppressed;
            self.nodes.push(Node {
                key: key.clone(),
                kind: Kind::Instance,
                depth: depth + 1,
                label: inst.name.clone(),
                note: state(&inst.bodies, s.meshes).to_string(),
                bodies: inst.bodies.clone(),
                instance: Some(inst.id.clone()),
                parent: parent.clone(),
                dim: o,
                folds: !inst.bodies.is_empty(),
                open_default: false,
                component: Some(component.to_string()),
                mesh: mesh_of(&inst.bodies, s.meshes),
            });
            push_bodies(&mut self.nodes, &key, &inst.bodies, depth + 2, o);
        }
    }
}

/// The node a selection of exactly `selected` bodies is: the deepest part, instance or assembly
/// row whose bodies are those (an instance before its part, a part before its assembly).
pub(crate) fn selected_node<'p>(parts: &'p Parts, selected: &BTreeSet<&str>) -> Option<&'p Node> {
    parts.nodes.iter().filter(|n| n.kind != Kind::Body && covers(n, selected)).max_by_key(|n| n.depth)
}

/// Whether `selected` is exactly the row's bodies.
pub(crate) fn covers(n: &Node, selected: &BTreeSet<&str>) -> bool {
    !n.bodies.is_empty() && n.bodies.len() == selected.len() && n.bodies.iter().all(|b| selected.contains(b.as_str()))
}

/// The part Selection card: its title and rows.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Card {
    pub title: String,
    pub rows: Vec<(&'static str, String)>,
}

/// Rotation angles about x, y and z in degrees of a row-major rigid placement, as X-Y-Z fixed
/// angles (R = Rz(α)·Ry(β)·Rx(γ); Craig, *Introduction to Robotics*, §2.8).
fn fixed_angles(t: &[f64; 16]) -> [f64; 3] {
    let (r00, r01, r10, r11, r20, r21, r22) = (t[0], t[1], t[4], t[5], t[8], t[9], t[10]);
    let beta = (-r20).atan2(r00.hypot(r10));
    let cb = beta.cos();
    // At β = ±90° only α ∓ γ is defined: α = 0 (Craig's convention).
    let (alpha, gamma) = if cb.abs() <= f64::EPSILON.sqrt() {
        (0.0, beta.signum() * r01.atan2(r11))
    } else {
        ((r10 / cb).atan2(r00 / cb), (r21 / cb).atan2(r22 / cb))
    };
    [gamma.to_degrees(), beta.to_degrees(), alpha.to_degrees()]
}

/// The Selection card of `node`, a part, instance or assembly row.
pub(crate) fn card(node: &Node, model: &Model, units: &DisplaySystem) -> Card {
    let what = match node.kind {
        Kind::Assembly => "assembly",
        Kind::Instance => "part instance",
        Kind::Part | Kind::Body => "part",
    };
    let mut rows: Vec<(&'static str, String)> = Vec::new();
    rows.push(("Part", node.component.clone().unwrap_or_else(|| node.label.clone())));
    if let Some(parent) = &node.parent {
        rows.push(("In", parent.clone()));
    }
    if let Some(inst) = node.instance.as_deref().and_then(|id| model.instances().iter().find(|i| i.id == id)) {
        let symbol = units.symbol(Quantity::Length);
        let xyz: Option<Vec<String>> = inst.origin().iter().map(|v| units.express(Quantity::Length, *v).ok().map(format_number)).collect();
        if let Some([x, y, z]) = xyz.as_deref() {
            rows.push(("Position", format!("x {x} · y {y} · z {z} {symbol}")));
        }
        let [a, b, c] = fixed_angles(&inst.transform).map(format_number);
        rows.push(("Rotation", format!("{a}° · {b}° · {c}°")));
    }
    rows.push(("Bodies", node.bodies.len().to_string()));
    rows.push(("Mesh", node.mesh.map_or_else(|| "none".to_string(), PartMesh::note)));
    let sections: Vec<&str> = model
        .sections()
        .iter()
        .filter(|(_, s)| {
            model.sets().get(&s.set).is_some_and(|set| {
                set.geometry.iter().any(|g| node.bodies.iter().any(|b| GeometryRef::body(b.as_str()).is_ok_and(|r| g.selects(&r) || r.selects(g))))
            })
        })
        .map(|(n, _)| n.as_str())
        .collect();
    rows.push(("Section", if sections.is_empty() { "none".to_string() } else { sections.join(", ") }));
    Card { title: format!("{} · {what}", node.label), rows }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn inst(id: &str, name: &str, component: &str, parent: Option<&str>, bodies: &[&str]) -> PartInstance {
        PartInstance {
            id: id.into(),
            occurrence_path: Vec::new(),
            name: name.into(),
            path: String::new(),
            component: component.into(),
            parent: parent.map(str::to_string),
            transform: PartInstance::IDENTITY_TRANSFORM,
            bodies: bodies.iter().map(|b| b.to_string()).collect(),
            visible: true,
            suppressed: false,
        }
    }

    fn tet10(count: usize) -> PartMesh {
        PartMesh { count, kind: Some(ElementKind::Tet10) }
    }

    /// The rows above the bodies: depth, label, note.
    fn rows(p: &Parts) -> Vec<(usize, &str, &str)> {
        p.nodes.iter().filter(|n| n.kind != Kind::Body).map(|n| (n.depth, n.label.as_str(), n.note.as_str())).collect()
    }

    /// A design without instances is one part named after it, with its bodies below it.
    #[test]
    fn one_part() {
        let bodies = vec!["Body".to_string()];
        let meshes = BTreeMap::from([("Body".to_string(), PartMesh { count: 160, kind: Some(ElementKind::Hex8) })]);
        let p = Parts::build(&Source { name: "Cantilever", bodies: &bodies, instances: &[], meshes: &meshes, loose: None });
        assert_eq!(rows(&p), [(0, "Cantilever", "part · meshed")]);
        assert_eq!(p.nodes.iter().filter(|n| n.kind == Kind::Body).map(|n| (n.depth, n.label.as_str())).collect::<Vec<_>>(), [(1, "Body")]);
        assert_eq!(p.note(), "1 part");
        assert_eq!(p.mesh_note().as_deref(), Some("160 hex8"));
        assert!(p.nodes[0].folds && !p.nodes[0].open_default);
    }

    /// A mesh read without a design is one meshed part, named after the document, with no bodies.
    #[test]
    fn a_mesh_alone_is_one_part() {
        let p = Parts::build(&Source { name: "Cantilever", bodies: &[], instances: &[], meshes: &BTreeMap::new(), loose: Some(tet10(5)) });
        assert_eq!(rows(&p), [(0, "Cantilever", "part · meshed")]);
        assert!(!p.nodes[0].folds && p.nodes[0].bodies.is_empty());
        let empty = Parts::build(&Source { name: "Untitled", bodies: &[], instances: &[], meshes: &BTreeMap::new(), loose: None });
        assert!(empty.nodes.is_empty() && empty.note().is_empty());
    }

    /// Three top-level parts are a row each, with their mesh state; Mesh counts the meshed ones.
    #[test]
    fn three_parts() {
        let instances =
            [inst("1", "Bracket:1", "Bracket", None, &["B"]), inst("2", "Plate:1", "Plate", None, &["P"]), inst("3", "Bolt:1", "Bolt", None, &["Q"])];
        let meshes = BTreeMap::from([("B".to_string(), tet10(2410)), ("P".to_string(), PartMesh { count: 640, kind: Some(ElementKind::Hex8) })]);
        let p = Parts::build(&Source { name: "Bench", bodies: &[], instances: &instances, meshes: &meshes, loose: None });
        assert_eq!(rows(&p), [(0, "Bracket", "meshed"), (0, "Plate", "meshed"), (0, "Bolt", "no mesh")]);
        assert_eq!(p.note(), "3 parts");
        assert_eq!(p.mesh_note().as_deref(), Some("2 of 3 parts"));
        assert_eq!(p.part_rows().count(), 3);
    }

    /// The clamp: Base plate, Jaw ×2, Bolt M8 ×4 and a Lever group of Lever and Pin.
    pub(crate) fn clamp() -> Vec<PartInstance> {
        let mut out = vec![inst("1", "Clamp:1", "Clamp", None, &[]), inst("1/2", "Base plate:1", "Base plate", Some("1"), &["Base"])];
        out.push(inst("1/3", "Jaw:1", "Jaw", Some("1"), &["Jaw1"]));
        out.push(inst("1/4", "Jaw:2", "Jaw", Some("1"), &["Jaw2"]));
        for k in 1..=4 {
            out.push(inst(&format!("1/b{k}"), &format!("Bolt M8:{k}"), "Bolt M8", Some("1"), &[&format!("Bolt{k}")]));
        }
        out.push(inst("1/9", "Lever group:1", "Lever group", Some("1"), &[]));
        out.push(inst("1/9/10", "Lever:1", "Lever", Some("1/9"), &["Lever"]));
        out.push(inst("1/9/11", "Pin:1", "Pin", Some("1/9"), &["Pin"]));
        out
    }

    /// The Pen's assembly: assembly › parts › instances, a sub-assembly, "5 parts · 9 instances".
    #[test]
    fn the_clamp_assembly() {
        let instances = clamp();
        let meshes: BTreeMap<String, PartMesh> = ["Base", "Jaw1", "Jaw2", "Lever"].iter().map(|b| (b.to_string(), tet10(1710))).collect();
        let p = Parts::build(&Source { name: "Clamp", bodies: &[], instances: &instances, meshes: &meshes, loose: None });
        assert_eq!(
            rows(&p),
            [
                (0, "Clamp", "assembly"),
                (1, "Base plate", "meshed"),
                (1, "Jaw", "2 instances"),
                (2, "Jaw:1", "meshed"),
                (2, "Jaw:2", "meshed"),
                (1, "Bolt M8", "4 instances · no mesh"),
                (2, "Bolt M8:1", "no mesh"),
                (2, "Bolt M8:2", "no mesh"),
                (2, "Bolt M8:3", "no mesh"),
                (2, "Bolt M8:4", "no mesh"),
                (1, "Lever group", "sub-assembly"),
                (2, "Lever", "meshed"),
                (2, "Pin", "no mesh"),
            ]
        );
        assert_eq!(p.note(), "5 parts · 9 instances");
        assert_eq!(p.mesh_note().as_deref(), Some("3 of 5 parts · 6,840 tet10"));
        let jaw2 = p.nodes.iter().find(|n| n.label == "Jaw:2").unwrap();
        assert_eq!((jaw2.kind, jaw2.parent.as_deref(), jaw2.bodies.as_slice()), (Kind::Instance, Some("Clamp"), &["Jaw2".to_string()][..]));
        let clamp = &p.nodes[0];
        assert_eq!(clamp.bodies.len(), 9);
        // Picking Jaw:2's body is the Jaw:2 row; both jaws are the Jaw part.
        assert_eq!(selected_node(&p, &BTreeSet::from(["Jaw2"])).map(|n| n.label.as_str()), Some("Jaw:2"));
        assert_eq!(selected_node(&p, &BTreeSet::from(["Jaw1", "Jaw2"])).map(|n| n.label.as_str()), Some("Jaw"));
    }

    /// An instance's card: its part, its assembly, where it is (display units) and how it is turned.
    #[test]
    fn an_instance_card() {
        let mut instances = clamp();
        let jaw2 = instances.iter_mut().find(|i| i.id == "1/4").unwrap();
        // A half turn about z, at (40, 0, 12) mm.
        jaw2.transform = [-1.0, 0.0, 0.0, 0.04, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.012, 0.0, 0.0, 0.0, 1.0];
        let mut model = Model::default();
        model.set_instances(instances.clone()).unwrap();
        let p = Parts::build(&Source { name: "Clamp", bodies: &[], instances: &instances, meshes: &BTreeMap::new(), loose: None });
        let units = DisplaySystem::from_label("mm-t-s-N-MPa").unwrap();
        let node = selected_node(&p, &BTreeSet::from(["Jaw2"])).unwrap();
        let c = card(node, &model, &units);
        assert_eq!(c.title, "Jaw:2 · part instance");
        assert_eq!(
            c.rows,
            [
                ("Part", "Jaw".to_string()),
                ("In", "Clamp".to_string()),
                ("Position", "x 40 · y 0 · z 12 mm".to_string()),
                ("Rotation", "0° · 0° · 180°".to_string()),
                ("Bodies", "1".to_string()),
                ("Mesh", "none".to_string()),
                ("Section", "none".to_string()),
            ]
        );
    }
}
