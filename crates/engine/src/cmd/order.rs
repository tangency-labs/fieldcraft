//! `mesh.order.quadratic`: the mesh, or the mesh of some bodies, in second-order elements, their
//! mid-side nodes on the design's faces and edges ([`fieldcraft_mesh::order`]).
//!
//! **Where a node goes** comes from the mesh's geometry tags. The middle of an edge on one B-rep
//! face goes to the nearest point of that face's exact surface; of an edge along two faces of a
//! body, on a tagged B-rep edge, or on the free edge of a shell, to the nearest point of the
//! body's nearest B-rep edge, if that point lies on the mesh edge's faces too (a neighbouring
//! edge's does not), else as on one face. An edge inside a body, or on geometry the design does
//! not have, stays straight.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::Shape;
use fieldcraft_geometry::exact::ExactFaces;
use fieldcraft_mesh::order::{curve, elevate};
use fieldcraft_model::Model;
use fieldcraft_model::geometry::Entity;
use serde_json::{Value, json};

use super::opt;
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// How far a point of a B-rep edge may be off the faces it bounds, relative to the mesh edge's
/// length: imported edges meet their faces to a tolerance only.
const ON_FACE: f64 = 1e-3; // unit-factors: relative to the edge's length

pub const QUADRATIC: CommandSpec = CommandSpec {
    id: "mesh.order.quadratic",
    label: "Quadratic",
    params: r#"{"bodies"?: ["Body1"] (only their elements; a partitioned body's cells count as it; default the whole mesh), "on_geometry"?: true (mid-side nodes on the design's curved faces and edges; false: every edge stays straight)} — makes the mesh second-order in place: tet4 become tet10, hex8 hex20, pyramid5 pyramid13, tri3 tri6 and quad4 quad8, with a node on the middle of every edge that the elements around it share. Nodes, elements, faces and edges keep their labels and numbers, so sections, sets, loads and geometry tags stay right; a set that lists both ends of an edge gets its middle node too. A mid-side node on a face or an edge of the design goes onto its exact geometry; where that would fold an element it goes part of the way, or stays straight. Refused, changing nothing, for wedge6 elements, which have no second-order kind, for bodies joined to elements that would stay first-order (name them too), and where the curved edges of second-order elements beside it would fold an element. Remeshing a body makes its elements first-order again unless its mesher is asked for second order. Replies with the elements and nodes added, how many mid-side nodes are `on_geometry`, `backed_off` towards the straight edge to keep an element valid, or left straight because the geometry found was `too_far` to be theirs, and the nodes added to each of `sets`"#,
    form: Some(super::forms::ORDER_QUADRATIC),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run,
};

/// What the elements around a mid-side node say about where it lies.
#[derive(Debug, Default)]
struct On {
    /// The B-rep faces of its elements' faces: (body, face name).
    faces: BTreeSet<(String, String)>,
    /// A body whose B-rep edge a tag puts it on.
    edge: Option<String>,
    /// Shell elements around it: one means the shell's free edge.
    shells: usize,
    solids: usize,
}

/// The tags around each of `nodes`.
fn tagged(model: &Model, nodes: &BTreeMap<u32, [u32; 2]>) -> BTreeMap<u32, On> {
    let c = model.classification();
    let face = |tag: u32| {
        c.entity(tag).and_then(|g| match &g.entity {
            Entity::Face(name) => Some((g.body.clone(), name.clone())),
            _ => None,
        })
    };
    let mut out: BTreeMap<u32, On> = BTreeMap::new();
    for (label, e) in model.elements() {
        if e.kind.dimension() < 2 || !e.nodes.iter().any(|n| nodes.contains_key(n)) {
            continue;
        }
        let shell = e.kind.dimension() == 2;
        for n in e.nodes.iter().filter(|n| nodes.contains_key(n)) {
            let on = out.entry(*n).or_default();
            if shell {
                on.shells += 1;
            } else {
                on.solids += 1;
            }
        }
        let Some(tags) = c.elements().get(label) else { continue };
        if shell && let Some(f) = tags.region.and_then(face) {
            for n in e.nodes.iter().filter(|n| nodes.contains_key(n)) {
                out.entry(*n).or_default().faces.insert(f.clone());
            }
        }
        for (number, tag) in &tags.faces {
            let (Some(local), Some(f)) = (e.kind.faces().get(usize::from(*number).wrapping_sub(1)), face(*tag)) else { continue };
            for n in local.iter().filter_map(|i| e.nodes.get(*i)).filter(|n| nodes.contains_key(n)) {
                out.entry(*n).or_default().faces.insert(f.clone());
            }
        }
        for (number, tag) in &tags.edges {
            let Some(g) = c.entity(*tag).filter(|g| matches!(g.entity, Entity::Edge(_))) else { continue };
            let middle = e.kind.edges().get(usize::from(*number).wrapping_sub(1)).and_then(|l| l.get(2)).and_then(|i| e.nodes.get(*i));
            if let Some(n) = middle.filter(|n| nodes.contains_key(n)) {
                out.entry(*n).or_default().edge = Some(g.body.clone());
            }
        }
    }
    out
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|k| (a[k] - b[k]) * (a[k] - b[k])).sum::<f64>().sqrt()
}

/// A body's geometry, or `None` when the design has no such body.
type Loaded<'a> = Option<(&'a Shape, ExactFaces)>;

/// The point of the design for each of `nodes` that lies on it, in millimetres, and the bodies
/// the mesh is tagged with that the design does not have.
fn places(s: &Session, nodes: &BTreeMap<u32, [u32; 2]>) -> Result<(BTreeMap<u32, [f64; 3]>, BTreeSet<String>)> {
    let mut bodies: BTreeMap<String, Loaded> = BTreeMap::new();
    let (mut out, mut missing) = (BTreeMap::new(), BTreeSet::new());
    for (node, on) in tagged(&s.model, nodes) {
        fieldcraft_model::progress::check()?;
        let xyz = |n: u32| s.model.node(n).map(|n| n.xyz);
        let (Some(p), Some(&[a, b])) = (xyz(node), nodes.get(&node)) else { continue };
        let (Some(a), Some(b)) = (xyz(a), xyz(b)) else { continue };
        // The faces of one body: the one with most, the first of equals.
        let mut by_body: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
        for (body, name) in &on.faces {
            by_body.entry(body).or_default().push(name);
        }
        let most = by_body.values().map(Vec::len).max().unwrap_or(0);
        let Some(body) = on.edge.as_deref().or_else(|| by_body.iter().find(|(_, f)| f.len() == most).map(|(b, _)| *b)) else { continue };
        if !bodies.contains_key(body) {
            let shape = s.design.as_deref().and_then(|d| d.body(body));
            bodies.insert(body.to_string(), shape.map(|shape| (shape, shape.exact_surfaces())));
        }
        let Some((shape, surfaces)) = bodies.get(body).and_then(Option::as_ref) else {
            missing.insert(body.to_string());
            continue;
        };
        let faces: Vec<u32> = by_body.get(body).into_iter().flatten().filter_map(|name| shape.face_index(name)).collect();
        // A face name the design does not have: the node stays straight rather than follow the nearest edge.
        if faces.is_empty() && by_body.get(body).is_some_and(|names| !names.is_empty()) {
            continue;
        }
        let along = on.edge.is_some() || faces.len() > 1 || (on.solids == 0 && on.shells == 1);
        let on_edge = if along { shape.closest_edge_point(p)? } else { None };
        // A face with no exact surface (a merged one) cannot be checked, so a node on it stays straight.
        let near = |q: &[f64; 3]| faces.iter().all(|f| surfaces.closest(*f, *q).is_some_and(|r| dist(*q, r) <= ON_FACE * dist(a, b)));
        if let Some(q) = on_edge.filter(near).or_else(|| faces.iter().find_map(|f| surfaces.closest(*f, p))) {
            out.insert(node, q);
        }
    }
    Ok((out, missing))
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let on_geometry = opt(p, "on_geometry")?.unwrap_or(true);
    let elements: BTreeSet<u32> = match super::relax::listed_elements(&s.model, p)? {
        Some((_, elements)) => elements,
        None => s.model.elements().keys().copied().collect(),
    };
    let made = elevate(&mut s.model, &elements)?;
    if made.elements.is_empty() {
        return Err(EngineError::Params("no first-order solid or surface elements there: nothing to make second-order".into()));
    }
    let (places, missing) = if on_geometry { places(s, &made.nodes)? } else { Default::default() };
    let curved = curve(&mut s.model, &made.nodes, &places)?;
    let mut warnings = Vec::new();
    if made.lines > 0 {
        warnings.push(format!(
            "{} two-node line elements run along edges that now have a middle node they do not hold: mesh them again in second order",
            made.lines
        ));
    }
    if !missing.is_empty() {
        let names: Vec<&str> = missing.iter().take(10).map(String::as_str).collect();
        warnings.push(format!("the open design has no body {}: its mid-side nodes stay on straight edges", names.join(", ")));
    }
    let mut kinds: BTreeMap<&str, usize> = BTreeMap::new();
    for e in made.elements.iter().filter_map(|e| s.model.element(*e)) {
        *kinds.entry(e.kind.name()).or_default() += 1;
    }
    Ok(json!({
        "elements": made.elements.len(),
        "kinds": kinds,
        "nodes": made.nodes.len(),
        "on_geometry": curved.placed,
        "backed_off": curved.backed_off,
        "too_far": curved.refused,
        "sets": made.sets,
        "warnings": warnings,
        "total": {"nodes": s.model.nodes().len(), "elements": s.model.elements().len()},
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_model::ElementKind;

    /// The sample plate, 40 × 30 × 10 mm with a 10 mm hole about (15, 15).
    fn plate() -> (crate::tests::TempDir, Session) {
        let bytes = fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap();
        let (dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        (dir, s)
    }

    fn radius(p: [f64; 3]) -> f64 {
        libm::hypot(p[0] - 0.015, p[1] - 0.015)
    }

    /// The mid-side nodes of edges along the hole's wall, by the tags of the elements' faces and
    /// not by where they are: both corners on the circle, on one element face of the skin.
    fn on_the_hole(s: &Session) -> BTreeSet<u32> {
        let xyz = |n: u32| s.model.node(n).unwrap().xyz;
        let near = |n: u32| (radius(xyz(n)) - 0.005).abs() < 1e-4;
        let mut out = BTreeSet::new();
        for (label, tags) in s.model.classification().elements() {
            let e = s.model.element(*label).unwrap();
            for face in tags.faces.keys() {
                let local = e.kind.faces()[usize::from(*face) - 1];
                for edge in e.kind.edges().iter().filter(|edge| edge.iter().all(|i| local.contains(i))) {
                    let [a, b, m] = [edge[0], edge[1], edge[2]].map(|i| e.nodes[i]);
                    // Along the wall or a rim: two corners on the hole less than a radius apart.
                    let (p, q) = (xyz(a), xyz(b));
                    if near(a) && near(b) && libm::hypot(p[0] - q[0], p[1] - q[1]) < 0.005 {
                        out.insert(m);
                    }
                }
            }
        }
        out
    }

    #[test]
    fn a_tet_mesh_follows_a_hole() {
        let (_dir, mut s) = plate();
        s.execute("mesh.tet.generate", &json!({"size": 3})).unwrap();
        let before = s.model.clone();
        let r = s.execute("mesh.order.quadratic", &json!({})).unwrap();
        assert_eq!(r["elements"], before.elements().len(), "{r}");
        assert_eq!(r["kinds"], json!({"tet10": before.elements().len()}));
        assert_eq!((r["too_far"].as_u64(), &r["warnings"]), (Some(0), &json!([])), "{r}");
        assert!(r["on_geometry"].as_u64().unwrap() > 50, "{r}");
        for (label, e) in s.model.elements() {
            assert_eq!((e.kind, &e.nodes[..4]), (ElementKind::Tet10, &before.element(*label).unwrap().nodes[..]));
        }
        assert_eq!(s.model.classification().elements(), before.classification().elements());
        let wall = on_the_hole(&s);
        assert!(wall.len() > 20, "{}", wall.len());
        let off = wall.iter().filter(|n| (radius(s.model.node(**n).unwrap().xyz) - 0.005).abs() > 1e-9).count();
        // Only what had to back off is off the wall.
        assert!(off as u64 <= r["backed_off"].as_u64().unwrap(), "{off} {r}");
        let q = s.execute("mesh.quality", &json!({})).unwrap();
        assert_eq!(q["invalid"]["count"], 0, "{q}");
        // Straight when asked: every added node on its chord.
        let mut t = Session { model: before.clone(), ..Session::default() };
        let r = t.execute("mesh.order.quadratic", &json!({"on_geometry": false})).unwrap();
        assert_eq!((r["on_geometry"].as_u64(), r["backed_off"].as_u64()), (Some(0), Some(0)));
        // Without the design the edges stay straight too, and the reply says so.
        let mut t = Session { model: before, ..Session::default() };
        let r = t.execute("mesh.order.quadratic", &json!({})).unwrap();
        assert_eq!(r["on_geometry"], 0);
        assert!(r["warnings"][0].as_str().unwrap().contains("no body"), "{r}");
        // Again: nothing left to do.
        assert!(s.execute("mesh.order.quadratic", &json!({})).is_err());
    }

    /// A clamped hex8 bar in bending is far too stiff; the same mesh made second-order gives the
    /// beam's deflection, with the sets that hold and load it untouched by hand.
    #[test]
    fn a_solved_model_solves_again_and_better() {
        let mut s = Session::default();
        let corners = json!([[0, 0, 0], [100, 0, 0], [100, 10, 0], [0, 10, 0], [0, 0, 10], [100, 0, 10], [100, 10, 10], [0, 10, 10]]);
        s.execute(
            "mesh.block",
            &json!({"body": "Bar", "kind": "hex8", "corners": corners, "divisions": [10, 1, 1], "faces": {"6": "root", "4": "tip"}}),
        )
        .unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 200_000, "poisson": 0.0}})).unwrap();
        let elements: Vec<u32> = s.model.elements().keys().copied().collect();
        s.execute("model.set.create", &json!({"name": "all", "elements": elements})).unwrap();
        s.execute("model.section.create", &json!({"name": "bar", "set": "all", "material": "Steel", "kind": {"type": "solid"}})).unwrap();
        // One by its nodes' labels, one by the geometry.
        let root: Vec<u32> = s.model.nodes().iter().filter(|(_, n)| n.xyz[0] == 0.0).map(|(l, _)| *l).collect();
        s.execute("model.set.create", &json!({"name": "root", "nodes": root})).unwrap();
        s.execute("model.set.create", &json!({"name": "tip", "geometry": [{"body": "Bar", "face": "tip"}]})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "clamp", "type": "fixed", "target": {"set": "root"}})).unwrap();
        s.execute("model.load.create", &json!({"name": "down", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -10]})).unwrap();
        s.execute(
            "model.step.create",
            &json!({"name": "Bend", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["down"]}),
        )
        .unwrap();
        // P L³/3EI + 1.2 P L/(G A), in millimetres.
        let beam = 10.0 * 1e6 / (3.0 * 200_000.0 * 1e4 / 12.0) + 1.2 * 10.0 * 100.0 / (100_000.0 * 100.0);
        let deflection = |s: &mut Session| {
            let r = s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
            r["max_displacement"]["value"].as_f64().unwrap()
        };
        let first = deflection(&mut s);
        let r = s.execute("mesh.order.quadratic", &json!({})).unwrap();
        assert_eq!(r["kinds"], json!({"hex20": 10}));
        assert_eq!(r["sets"], json!({"root": 4}));
        let second = deflection(&mut s);
        assert!(first < 0.98 * beam, "{first} against {beam}");
        assert!((second / beam - 1.0).abs() < 0.02, "{second} against {beam}");
    }

    #[test]
    fn hostile_params_change_nothing() {
        let mut s = Session::default();
        assert!(s.execute("mesh.order.quadratic", &json!({})).is_err());
        let corners = json!([[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0], [0, 0, 10], [10, 0, 10], [10, 10, 10], [0, 10, 10]]);
        s.execute("mesh.block", &json!({"body": "Wedges", "kind": "wedge6", "corners": corners, "divisions": [1, 1, 1]})).unwrap();
        let before = s.model.clone();
        for bad in [json!({}), json!({"bodies": ["None"]}), json!({"bodies": "Wedges"}), json!({"on_geometry": 2}), json!({"bodies": []})] {
            assert!(s.execute("mesh.order.quadratic", &bad).is_err(), "{bad}");
            assert_eq!(s.model, before);
        }
    }
}
