//! Geometry tags on the mesh: which body, face, edge or vertex each mesh entity lies on. Meshers
//! write them; these commands set them by hand (for a mesh from elsewhere) and clear them.

use crate::schema::ProblemKind;
use fieldcraft_model::sets::MAX_SET_REFERENCES;
use fieldcraft_model::{ElementFace, GeometryRef, MAX_ELEMENTS, Set};
use serde_json::{Value, json};

use super::{opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const TAG: CommandSpec = CommandSpec {
    id: "mesh.tag",
    label: "Tag Mesh with Geometry",
    params: r#"{"geometry": {"body": "Body1"} | {"body", "face"} | {"body", "edge"} | {"body", "vertex"}, "elements": [labels] (filling a body, face or edge), "faces": [{"element": 1, "face": 3}] (on a face), "edges": [{"element": 1, "edge": 2}] (on an edge), "nodes": [labels] (on a vertex)} — records where the mesh lies on the geometry, so sets named by geometry resolve"#,
    form: Some(super::forms::TAG),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: tag,
};

pub const TAG_CLEAR: CommandSpec = CommandSpec {
    id: "mesh.tag.clear",
    label: "Clear Geometry Tags",
    params: "{}",
    form: Some(&[]),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: tag_clear,
};

pub const MESH_ON: CommandSpec = CommandSpec {
    id: "mesh.on_geometry",
    label: "Mesh on Geometry",
    params: r#"{"geometry": [{"body": "Body1"} | {"body", "face"} | {"body", "edge"} | {"body", "vertex"}, …], "kind": "nodes|elements|faces|edges"} — the mesh entities of `kind` on the named bodies, faces, edges or vertices, found through the geometry tags the meshers write. `faces` are element faces and `edges` element edges; `elements` are the elements filling the geometry and those with a face or edge on it; `nodes` all their nodes. Replies {"kind", "count", <kind>: [labels or {"element", "face"|"edge"}], "capped"} (at most 100000 listed, the set member list of that kind, so it can be a set's members); in the app the reply becomes the selection. Fails naming the geometry that is not on the mesh"#,
    form: Some(super::forms::MESH_ON),
    kind: CommandKind::Model,
    requires: &[Requirement::Mesh],
    run: mesh_on,
};

/// Most entities `mesh.on_geometry` lists (the app's selection holds as many).
const MESH_ON_LISTED: usize = 100_000;

/// The kinds `mesh.on_geometry` finds, by their set member key.
const MESH_ON_KINDS: [&str; 4] = ["nodes", "elements", "faces", "edges"];

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct ElementEdge {
    element: u32,
    edge: u8,
}

/// An optional list parameter of at most [`MAX_ELEMENTS`] entries.
fn list<'a, T: serde::Deserialize<'a>>(p: &'a Value, key: &str) -> Result<Vec<T>> {
    if p.get(key).and_then(Value::as_array).is_some_and(|a| a.len() > MAX_ELEMENTS) {
        return Err(EngineError::param(key, ProblemKind::NotAList { max: MAX_ELEMENTS, what: "entries" }));
    }
    Ok(opt(p, key)?.unwrap_or_default())
}

fn tag(s: &mut Session, p: &Value) -> Result<Value> {
    let geometry: GeometryRef = req(p, "geometry")?;
    let elements: Vec<u32> = list(p, "elements")?;
    let nodes: Vec<u32> = list(p, "nodes")?;
    let faces: Vec<ElementFace> = list(p, "faces")?;
    let edges: Vec<ElementEdge> = list(p, "edges")?;
    let count = elements.len() + nodes.len() + faces.len() + edges.len();
    if count == 0 {
        return Err(EngineError::Params("list `elements`, `faces`, `edges` or `nodes` to tag".into()));
    }
    let t = s.model.geometry_tag(&geometry)?;
    for e in elements {
        s.model.tag_element(e, t)?;
    }
    for f in faces {
        s.model.tag_element_face(f.element, f.face, t)?;
    }
    for e in edges {
        s.model.tag_element_edge(e.element, e.edge, t)?;
    }
    for n in nodes {
        s.model.tag_node(n, t)?;
    }
    Ok(json!({"geometry": geometry, "tagged": count}))
}

fn tag_clear(s: &mut Session, _: &Value) -> Result<Value> {
    s.model.clear_geometry_tags();
    Ok(Value::Null)
}

/// The first [`MESH_ON_LISTED`] of `items`, with the reply's other keys.
fn mesh_on_reply<T: serde::Serialize>(kind: &str, items: &[T]) -> Value {
    let mut v = serde_json::Map::new();
    v.insert("kind".into(), json!(kind));
    v.insert("count".into(), json!(items.len()));
    v.insert(kind.into(), json!(items.get(..MESH_ON_LISTED).unwrap_or(items)));
    v.insert("capped".into(), json!(items.len() > MESH_ON_LISTED));
    Value::Object(v)
}

fn mesh_on(s: &mut Session, p: &Value) -> Result<Value> {
    mesh_on_geometry(&s.model, p)
}

/// `mesh.on_geometry` on `model`, which it only reads: the UI asks it for a pick on the window
/// thread, where no command runs (it is quick, a resolution of the geometry's tags).
pub fn mesh_on_geometry(model: &fieldcraft_model::Model, p: &Value) -> Result<Value> {
    if p.get("geometry").and_then(Value::as_array).is_some_and(|a| a.len() > MAX_SET_REFERENCES) {
        return Err(EngineError::param("geometry", ProblemKind::NotAList { max: MAX_SET_REFERENCES, what: "entries" }));
    }
    let geometry: Vec<GeometryRef> = req(p, "geometry")?;
    if geometry.is_empty() {
        return Err(EngineError::param("geometry", ProblemKind::Required));
    }
    let kind: String = req(p, "kind")?;
    if !MESH_ON_KINDS.contains(&kind.as_str()) {
        return Err(EngineError::param("kind", ProblemKind::NotAChoice));
    }
    let members = Set::of_geometry(geometry).normalized()?;
    let (r, missing) = model.resolve_definition(&members);
    if !missing.is_empty() {
        return Err(EngineError::Params(missing.join("; ")));
    }
    Ok(match kind.as_str() {
        "nodes" => mesh_on_reply(&kind, &r.nodes),
        "faces" => mesh_on_reply(&kind, &r.faces),
        "edges" => mesh_on_reply(&kind, &r.edges),
        _ => {
            // The elements filling the geometry, and those that touch it by a face or an edge.
            let mut elements = r.elements;
            elements.extend(r.faces.iter().map(|f| f.element).chain(r.edges.iter().map(|e| e.element)));
            elements.sort_unstable();
            elements.dedup();
            mesh_on_reply(&kind, &elements)
        }
    })
}

#[cfg(test)]
mod tests {
    use serde_json::{Value, json};

    use crate::Session;

    /// A 2 × 2 × 2 hex8 block named `Bar` whose x = 0 face is `root`, with the edge `top_root`
    /// along its top and the vertex `corner`.
    fn block() -> Session {
        let mut s = Session::default();
        let corners = json!([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]);
        s.execute(
            "mesh.block",
            &json!({"body": "Bar", "kind": "hex8", "corners": corners, "divisions": [2, 2, 2], "faces": {"6": "root"}, "vertices": {"7": "corner"}, "edges": [{"corners": [5, 8], "name": "top_root"}]}),
        )
        .unwrap();
        s
    }

    fn count(s: &mut Session, geometry: Value, kind: &str) -> Value {
        let r = s.execute("mesh.on_geometry", &json!({"geometry": [geometry], "kind": kind})).unwrap();
        assert_eq!(r["kind"], kind, "{r}");
        assert_eq!(r[kind].as_array().map(Vec::len), r["count"].as_u64().map(|n| n as usize), "{r}");
        assert_eq!(r["capped"], false, "{r}");
        r["count"].clone()
    }

    /// The mesh on a body, a face, an edge and a vertex, by kind: what a set of that geometry
    /// resolves to, the elements touching a face or an edge included.
    #[test]
    fn the_mesh_on_geometry_is_found_by_kind() {
        let mut s = block();
        let body = json!({"body": "Bar"});
        let root = json!({"body": "Bar", "face": "root"});
        let edge = json!({"body": "Bar", "edge": "top_root"});
        let corner = json!({"body": "Bar", "vertex": "corner"});
        for (geometry, kind, n) in [
            (&body, "elements", 8),
            (&body, "nodes", 27),
            (&body, "faces", 4),
            (&root, "faces", 4),
            (&root, "nodes", 9),
            (&root, "elements", 4),
            (&root, "edges", 0),
            (&edge, "edges", 2),
            (&edge, "nodes", 3),
            (&edge, "elements", 2),
            (&corner, "nodes", 1),
            (&corner, "elements", 0),
        ] {
            assert_eq!(count(&mut s, geometry.clone(), kind), json!(n), "{geometry} {kind}");
        }
        // The labels are a set's members of that kind.
        let r = s.execute("mesh.on_geometry", &json!({"geometry": [root], "kind": "faces"})).unwrap();
        s.execute("model.set.create", &json!({"name": "root_faces", "faces": r["faces"]})).unwrap();
        assert_eq!(s.model.resolve_set("root_faces").unwrap().faces.len(), 4);
    }

    /// Geometry not on the mesh, an unknown kind and hostile lists are refused, the model as it was.
    #[test]
    fn missing_geometry_and_bad_parameters_are_refused() {
        let mut s = block();
        let before = s.model.clone();
        for bad in [
            json!({"geometry": [{"body": "Bar", "face": "tip"}], "kind": "faces"}),
            json!({"geometry": [{"body": "Other"}], "kind": "elements"}),
            json!({"geometry": [], "kind": "nodes"}),
            json!({"geometry": [{"body": "Bar"}], "kind": "bodies"}),
            json!({"geometry": [{"body": "Bar"}]}),
            json!({"kind": "nodes"}),
            json!({"geometry": {"body": "Bar"}, "kind": "nodes"}),
            json!({"geometry": [{"body": ""}], "kind": "nodes"}),
            json!({"geometry": vec![json!({"body": "Bar"}); 100_001], "kind": "nodes"}),
        ] {
            assert!(s.execute("mesh.on_geometry", &bad).is_err(), "{bad}");
            assert_eq!(s.model, before);
        }
        let e = s.execute("mesh.on_geometry", &json!({"geometry": [{"body": "Bar", "face": "tip"}], "kind": "faces"})).unwrap_err();
        assert!(e.to_string().contains("tip"), "{e}");
        // No mesh: the command names what it needs.
        assert!(Session::default().execute("mesh.on_geometry", &json!({"geometry": [{"body": "Bar"}], "kind": "nodes"})).is_err());
    }
}
