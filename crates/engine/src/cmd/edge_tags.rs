//! The element edges and nodes of a solid mesh on its body's B-rep edges and vertices.
//!
//! The volume meshers tag each boundary element face with the B-rep face it lies on. The skin
//! passes from one B-rep face to another only across a B-rep edge, so an element edge between
//! boundary faces of two B-rep faces lies on an edge those two bound. Where they bound several,
//! it is the one nearest the element edge's middle. The node at an end of such element edges
//! nearest a B-rep vertex is the vertex's. Sets and loads by edge or vertex then resolve on a
//! solid mesh as they do on a shell's (#2027).
//!
//! A closed face's seam has the same face on both sides, so nothing on the skin tells it from
//! the rest of the face: it gets no tags.

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::Shape;
use fieldcraft_model::{Entity, GeometryRef, Model};

use crate::Result;

type P = [f64; 3];

fn distance(a: P, b: P) -> f64 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// One side of an element edge on the skin: its corner nodes (the smaller label first), the
/// B-rep face of the boundary face it bounds, and the element and the edge's number in it.
type Side = ((u32, u32), u32, u32, u8);

/// The element edges round the tagged boundary faces of `shape`'s elements, sorted.
fn sides(model: &Model, shape: &Shape) -> Result<Vec<Side>> {
    let c = model.classification();
    let faces: BTreeMap<u32, u32> = c
        .entities()
        .iter()
        .enumerate()
        .filter_map(|(tag, g)| match &g.entity {
            Entity::Face(name) if g.body == shape.name => Some((u32::try_from(tag).ok()?, shape.face_index(name)?)),
            _ => None,
        })
        .collect();
    let mut out = Vec::new();
    for label in model.body_elements(&shape.name) {
        fieldcraft_model::progress::check()?;
        let (Some(tags), Some(e)) = (c.elements().get(&label), model.element(label)) else { continue };
        for (&number, tag) in &tags.faces {
            let Some(&face) = faces.get(tag) else { continue };
            let Some(local) = usize::from(number).checked_sub(1).and_then(|i| e.kind.faces().get(i)) else { continue };
            // A face lists its corners first, then as many middle nodes on a quadratic element.
            let corners = local.get(..if e.kind.is_quadratic() { local.len() / 2 } else { local.len() }).unwrap_or_default();
            for (i, edge) in e.kind.edges().iter().enumerate() {
                let &[a, b, ..] = *edge else { continue };
                if let (true, true, Some(&u), Some(&v), Ok(k)) =
                    (corners.contains(&a), corners.contains(&b), e.nodes.get(a), e.nodes.get(b), u8::try_from(i + 1))
                {
                    out.push(((u.min(v), u.max(v)), face, label, k));
                }
            }
        }
    }
    out.sort_unstable();
    Ok(out)
}

/// Tag the element edges and nodes of `shape`'s solid mesh in `model` that lie on its B-rep edges
/// and vertices, from the tags of its boundary faces (the model in the geometry's millimetres, as
/// it is while a mesher runs). An element edge several elements share is tagged in the first of
/// them only, so what acts along the B-rep edge acts on it once.
pub(super) fn tag_solid(model: &mut Model, shape: &Shape) -> Result<()> {
    let sides = sides(model, shape)?;
    if sides.is_empty() {
        return Ok(());
    }
    // The tessellation the names of geometry.bodies come from, so repeated names are numbered alike.
    let tolerance = (shape.size()? * fieldcraft_geometry::EDGE_TOLERANCE).max(1e-4);
    let mesh = shape.tessellate(tolerance)?;
    let names = shape.edge_names(&mesh);
    let mut between: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
    for (i, faces) in mesh.edge_faces.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        let faces: Vec<u32> = faces.iter().copied().collect::<BTreeSet<u32>>().into_iter().collect();
        for (k, &f) in faces.iter().enumerate() {
            for &g in faces.iter().skip(k + 1) {
                between.entry((f, g)).or_default().push(i);
            }
        }
    }
    let at = |n: u32| model.node(n).map_or([f64::NAN; 3], |n| n.xyz);
    let mut on_edges: Vec<(u32, u8, usize)> = Vec::new();
    let mut ends: BTreeSet<u32> = BTreeSet::new();
    for group in sides.chunk_by(|a, b| a.0 == b.0) {
        fieldcraft_model::progress::check()?;
        let Some(&((u, v), first, ..)) = group.first() else { continue };
        if group.iter().all(|s| s.1 == first) {
            continue;
        }
        let faces: Vec<u32> = group.iter().map(|s| s.1).collect::<BTreeSet<u32>>().into_iter().collect();
        let mut edges: Vec<usize> = Vec::new();
        for (k, &f) in faces.iter().enumerate() {
            for &g in faces.iter().skip(k + 1) {
                edges.extend(between.get(&(f, g)).into_iter().flatten());
            }
        }
        let edge = match edges.as_slice() {
            [] => continue,
            &[only] => only,
            several => {
                let (a, b) = (at(u), at(v));
                let middle = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])];
                let off = |i: usize| mesh.edges.get(i).map_or(f64::INFINITY, |e| fieldcraft_mesh::seeds::distance_to(e, middle));
                let Some((_, i)) = several.iter().map(|&i| (off(i), i)).min_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1))) else { continue };
                i
            }
        };
        let Some((element, number)) = group.iter().map(|s| (s.2, s.3)).min() else { continue };
        on_edges.push((element, number, edge));
        ends.extend([u, v]);
    }
    // The nodes on the edges along x, so each vertex looks only at those within the tolerance.
    let mut nodes: Vec<(P, u32)> = ends.into_iter().map(|n| (at(n), n)).collect();
    nodes.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]).then(a.1.cmp(&b.1)));
    let mut at_vertices: Vec<(u32, String)> = Vec::new();
    for vertex in shape.vertex_names(&mesh) {
        fieldcraft_model::progress::check()?;
        let from = nodes.partition_point(|(p, _)| p[0] < vertex.point[0] - tolerance);
        let nearest = nodes
            .iter()
            .skip(from)
            .take_while(|(p, _)| p[0] <= vertex.point[0] + tolerance)
            .map(|&(p, n)| (distance(p, vertex.point), n))
            .filter(|(d, _)| *d <= tolerance)
            .min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        if let Some((_, node)) = nearest {
            at_vertices.push((node, vertex.name));
        }
    }

    let mut tags: BTreeMap<usize, u32> = BTreeMap::new();
    for (element, number, edge) in on_edges {
        fieldcraft_model::progress::check()?;
        let tag = match tags.get(&edge) {
            Some(&t) => t,
            None => {
                let Some(name) = names.get(edge) else { continue };
                let t = model.geometry_tag(&GeometryRef::new(shape.name.clone(), Entity::Edge(name.clone()))?)?;
                tags.insert(edge, t);
                t
            }
        };
        model.tag_element_edge(element, number, tag)?;
    }
    // A joint node this body no longer uses keeps the vertex tag of an earlier mesh of it (the other body still uses the
    // node): drop those, so the one node that takes the corner now is the only one with its tag.
    let own: BTreeSet<u32> =
        model.body_elements(&shape.name).iter().filter_map(|l| model.element(*l)).flat_map(|e| e.nodes.iter().copied()).collect();
    let stale: Vec<u32> = model
        .classification()
        .nodes()
        .iter()
        .filter(|&(n, t)| {
            !own.contains(n) && model.classification().entity(*t).is_some_and(|g| g.body == shape.name && matches!(g.entity, Entity::Vertex(_)))
        })
        .map(|(n, _)| *n)
        .collect();
    for n in stale {
        model.untag_node(n);
    }
    for (node, name) in at_vertices {
        fieldcraft_model::progress::check()?;
        // A node has one vertex: one two bodies share keeps the first body's.
        if !model.classification().nodes().contains_key(&node) {
            let tag = model.geometry_tag(&GeometryRef::new(shape.name.clone(), Entity::Vertex(name))?)?;
            model.tag_node(node, tag)?;
        }
    }
    fieldcraft_model::progress::check()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use serde_json::{Value, json};

    use crate::Session;

    /// The set's nodes, in millimetres, and its number of element edges.
    fn resolved(s: &Session, set: &str) -> (Vec<[f64; 3]>, usize) {
        let r = s.model.resolve_set(set).unwrap();
        (r.nodes.iter().map(|n| crate::units::to_geometry_point(s.model.node(*n).unwrap().xyz)).collect(), r.edges.len())
    }

    /// Sets on an edge, a vertex and a face of the plate resolve on a tet mesh, and again on the
    /// swept hex mesh that replaces it (#2027).
    #[test]
    fn edge_and_vertex_sets_resolve_on_tet_and_swept_hex_meshes() {
        let mut s = super::super::datum::tests::plate().0;
        let (edge, vertex) = ("F2:side:l2|F2:side:l3", "F2:side:l3|F2:side:l4|F2:top");
        let set = |name: &str, on: Value| json!({"name": name, "geometry": [on]});
        s.execute("model.set.create", &set("side", json!({"body": "Body1", "edge": edge}))).unwrap();
        s.execute("model.set.create", &set("corner", json!({"body": "Body1", "vertex": vertex}))).unwrap();
        s.execute("model.set.create", &set("skin", json!({"body": "Body1", "face": "F2:top"}))).unwrap();
        s.execute("mesh.seed.edge", &json!({"edges": [{"body": "Body1", "edge": edge}], "count": 5})).unwrap();
        let body = s.design.as_ref().unwrap().body("Body1").unwrap().clone();
        let line = body.edges().unwrap().into_iter().find(|e| e.name == edge).unwrap().points;
        let corner = body.vertices().unwrap().into_iter().find(|v| v.name == vertex).unwrap().point;
        let runs = [
            ("mesh.tet.generate", json!({"body": "Body1", "size": 5})),
            ("mesh.tet.generate", json!({"body": "Body1", "size": 5, "order": "quadratic"})),
            ("mesh.hex.sweep", json!({"body": "Body1", "size": 5})),
        ];
        for (command, params) in runs {
            s.execute(command, &params).unwrap();
            let middles = if params.get("order").is_some() { 5 } else { 0 };
            let (nodes, edges) = resolved(&s, "side");
            assert_eq!((nodes.len(), edges), (6 + middles, 5), "{command} {params}: {nodes:?}");
            assert!(nodes.iter().all(|p| fieldcraft_mesh::seeds::distance_to(&line, *p) < 1e-6), "{command}: {nodes:?}");
            for end in [line[0], *line.last().unwrap()] {
                assert!(nodes.iter().any(|p| super::distance(*p, end) < 1e-6), "{command}: {end:?} in {nodes:?}");
            }
            let (nodes, _) = resolved(&s, "corner");
            assert_eq!(nodes.len(), 1, "{command}: {nodes:?}");
            assert!(super::distance(nodes[0], corner) < 1e-6, "{command}: {nodes:?} {corner:?}");
            assert!(resolved(&s, "skin").0.len() > 50, "{command}");
        }
    }

    /// Every edge of the plate between two faces, its hole's rims among them, has element edges
    /// that lie on it and join into its whole length, each tagged once.
    #[test]
    fn the_tagged_element_edges_cover_every_edge_between_two_faces() {
        let mut s = super::super::datum::tests::plate().0;
        s.execute("mesh.tet.generate", &json!({"body": "Body1", "size": 5})).unwrap();
        let body = s.design.as_ref().unwrap().body("Body1").unwrap().clone();
        for (i, e) in body.edges().unwrap().iter().filter(|e| e.faces.len() == 2 && e.faces[0] != e.faces[1]).enumerate() {
            let name = format!("e{i}");
            s.execute("model.set.create", &json!({"name": name, "geometry": [{"body": "Body1", "edge": e.name}]})).unwrap();
            let r = s.model.resolve_set(&name).unwrap();
            let mut seen = std::collections::BTreeSet::new();
            let mut length = 0.0;
            for edge in &r.edges {
                let nodes = s.model.edge_nodes(*edge).unwrap();
                assert!(seen.insert((nodes[0].min(nodes[1]), nodes[0].max(nodes[1]))), "{}: an edge tagged twice", e.name);
                let [a, b] = [nodes[0], nodes[1]].map(|n| crate::units::to_geometry_point(s.model.node(n).unwrap().xyz));
                assert!([a, b].iter().all(|p| fieldcraft_mesh::seeds::distance_to(&e.points, *p) < 0.1), "{}: {a:?} {b:?}", e.name);
                length += super::distance(a, b);
            }
            // Chords of a rim are a little shorter than it.
            assert!(length <= e.length * (1.0 + 1e-6) && length > 0.95 * e.length, "{}: {length} of {}", e.name, e.length);
        }
    }

    /// Remeshing one body of a joined pair drops the vertex tag its old corner node kept for the other body, so the
    /// corner set resolves to one node, and that node is one of the body's own.
    #[test]
    fn remeshing_one_body_of_a_joined_pair_leaves_its_corner_on_its_own_node() {
        let (_dir, mut s) = crate::cmd::hex::tests::split_box(true);
        let names = crate::cmd::hex::tests::body_names(&mut s);
        let (a, b) = (names[0].clone(), names[1].clone());
        s.execute("mesh.tet.generate", &json!({"bodies": [a, b]})).unwrap();
        let body = s.design.as_ref().unwrap().body(&a).unwrap().clone();
        let corner = body.vertices().unwrap().into_iter().find(|v| (v.point[0] - 10.0).abs() < 1e-9).unwrap();
        s.execute("model.set.create", &json!({"name": "corner", "geometry": [{"body": a, "vertex": corner.name}]})).unwrap();
        s.execute("mesh.tet.generate", &json!({"body": a})).unwrap();
        let nodes = s.model.resolve_set("corner").unwrap().nodes;
        let own: std::collections::BTreeSet<u32> =
            s.model.body_elements(&a).iter().filter_map(|l| s.model.element(*l)).flat_map(|e| e.nodes.iter().copied()).collect();
        assert_eq!(nodes.len(), 1, "{nodes:?}");
        assert!(own.contains(&nodes[0]), "{nodes:?} is not a node of {a}");
    }
}
