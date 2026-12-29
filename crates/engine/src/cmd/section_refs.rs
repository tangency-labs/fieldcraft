//! The plane of a Section View placed from picked references (`view.section`'s `through`): a
//! datum plane, a planar design face, a flat element face, a straight design edge and a point off
//! it, or three points in order (design vertices, mesh nodes, coordinates).
//!
//! The plane is worked out from where the references are now and kept as an origin and a normal:
//! a later edit of the design, the mesh or a datum does not move it. Mesh nodes are where the
//! undeformed mesh has them.

use fieldcraft_model::{ElementFace, Entity, GeometryRef};
use fieldcraft_render::Vec3;
use fieldcraft_render::section::Plane;
use serde::Deserialize;
use serde_json::Value;

use crate::{EngineError, Result, Session};

/// How far from flat (or straight) a reference may be, over its own size, and how close to one
/// line three points may lie, over the longest distance between them. A plane tilted by this much
/// moves by less than a pixel across the largest picture `view.image.save` takes (4096 pixels), so
/// what it refuses is what would show.
const FLAT: f64 = 1e-4;

/// Most picks a plane is made of.
const MAX_PICKS: usize = 3;

/// What the section goes through. Lengths are in metres.
#[derive(Debug, Default, Deserialize)]
#[serde(deny_unknown_fields, default)]
pub(super) struct Through {
    pub datum: Option<String>,
    pub geometry: Option<Vec<GeometryRef>>,
    pub nodes: Option<Vec<u32>>,
    pub faces: Option<Vec<ElementFace>>,
    pub points: Option<Vec<[f64; 3]>>,
    pub offset: Option<f64>,
}

/// A plane and what it was made from, in words.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Placed {
    pub plane: Plane,
    pub from: &'static str,
}

fn refuse<T>(why: impl Into<String>) -> Result<T> {
    Err(EngineError::Params(why.into()))
}

/// The plane `through` places, its normal turned round by `flip` after the offset is applied.
pub(super) fn place(s: &Session, through: &Value, flip: bool) -> Result<Placed> {
    let t = Through::deserialize(through).map_err(|e| EngineError::invalid("through", format!("is not valid: {e}")))?;
    let offset = t.offset.unwrap_or(0.0);
    if !offset.is_finite() || offset.abs() > crate::view::MAX_SECTION {
        return refuse(format!("`offset` must be a finite number within ±{}", crate::view::MAX_SECTION));
    }
    let (origin, normal, from) = reference(s, &t)?;
    let Some(normal) = normal.normalized() else { return refuse("the picks do not define a plane") };
    let origin = origin + normal * offset;
    match Plane::new(origin, if flip { -normal } else { normal }) {
        Some(plane) => Ok(Placed { plane, from }),
        None => refuse("the picks do not define a plane"),
    }
}

/// The point, the normal (of any length) and the kind of the reference `t` names.
pub(super) fn reference(s: &Session, t: &Through) -> Result<(Vec3, Vec3, &'static str)> {
    let geometry = t.geometry.as_deref().unwrap_or_default();
    let nodes = t.nodes.as_deref().unwrap_or_default();
    let faces = t.faces.as_deref().unwrap_or_default();
    let coordinates = t.points.as_deref().unwrap_or_default();
    let picks = geometry.len() + nodes.len() + faces.len() + coordinates.len();
    if let Some(name) = &t.datum {
        if picks > 0 {
            return refuse("give a datum plane or picks, not both");
        }
        let (point, normal) = super::datum::datum_plane_of(&s.model, name)?;
        return Ok((point.into(), normal.into(), "datum"));
    }
    if picks == 0 {
        return refuse("pick a planar face, an edge and a point off it, or three points, or name a datum plane");
    }
    if picks > MAX_PICKS {
        return refuse(format!("a plane takes at most {MAX_PICKS} picks, not {picks}"));
    }
    if let [face] = faces
        && picks == 1
    {
        return element_face(s, *face);
    }
    if let [GeometryRef { body, entity: Entity::Face(face) }] = geometry
        && picks == 1
    {
        return design_face(s, body, face);
    }
    if !faces.is_empty() || geometry.iter().any(|g| matches!(g.entity, Entity::Face(_))) {
        return refuse("a face gives the plane alone: pick one face and nothing else");
    }
    let mut edges = Vec::new();
    let mut points: Vec<Vec3> = Vec::new();
    for g in geometry {
        match &g.entity {
            Entity::Edge(edge) => edges.push(design_edge(s, &g.body, edge)?),
            Entity::Vertex(vertex) => points.push(design_vertex(s, &g.body, vertex)?),
            Entity::Face(_) | Entity::Body => return refuse(format!("body `{}` is not a plane: pick a face, an edge or a vertex of it", g.body)),
        }
    }
    for n in nodes {
        let node = s.model.node(*n).ok_or_else(|| EngineError::Params(format!("no node {n}")))?;
        points.push(node.xyz.into());
    }
    for p in coordinates {
        if p.iter().any(|x| !x.is_finite() || x.abs() > crate::view::MAX_SECTION) {
            return refuse(format!("`points` must be finite numbers within ±{}", crate::view::MAX_SECTION));
        }
        points.push((*p).into());
    }
    match (edges.as_slice(), points.as_slice()) {
        ([[a, b]], [p]) => {
            let n = normal_of(*a, *b, *p).ok_or_else(|| EngineError::Params("the point lies on the edge's line: pick a point off it".into()))?;
            Ok((*a, n, "edge and point"))
        }
        ([_], []) => refuse("an edge needs a point off its line: pick a vertex or a node too"),
        ([], [a, b, c]) => {
            let longest = a.dist(*b).max(b.dist(*c)).max(c.dist(*a));
            for (p, q, i, j) in [(a, b, 1, 2), (b, c, 2, 3), (a, c, 1, 3)] {
                if p.dist(*q) <= FLAT * longest {
                    return refuse(format!("points {i} and {j} are at the same place: three different points make a plane"));
                }
            }
            let n = normal_of(*a, *b, *c)
                .ok_or_else(|| EngineError::Params("the three points lie on one line: pick one off the line of the other two".into()))?;
            Ok((*a, n, "three points"))
        }
        ([], few) => refuse(format!("three points make a plane: {} of 3 picked", few.len())),
        _ => refuse("pick one edge and one point off it, or three points"),
    }
}

/// (b − a) × (c − a); `None` when the points lie on one line within [`FLAT`]: the height of
/// their triangle over its longest side.
fn normal_of(a: Vec3, b: Vec3, c: Vec3) -> Option<Vec3> {
    let n = (b - a).cross(c - a);
    let longest = a.dist(b).max(b.dist(c)).max(c.dist(a));
    (n.len() > FLAT * longest * longest).then_some(n)
}

/// The plane of an element's face. All of the face's nodes must lie on it.
fn element_face(s: &Session, face: ElementFace) -> Result<(Vec3, Vec3, &'static str)> {
    let (centre, unit, warp) = facet(s, face)?;
    if warp > FLAT {
        return refuse(format!(
            "face {} of element {} is warped: a node lies {:.2} % of the face's size off its mean plane. Pick three of its nodes, in order, instead",
            face.face,
            face.element,
            warp * 100.0
        ));
    }
    Ok((centre, unit, "element face"))
}

/// The mean plane of an element's face: the middle of its corners, its unit normal out of the
/// element (of a shell, out of the side the face number names), and how far its furthest node lies
/// off the plane, over the face's size.
pub(super) fn facet(s: &Session, face: ElementFace) -> Result<(Vec3, Vec3, f64)> {
    let name = format!("face {} of element {}", face.face, face.element);
    let labels = s.model.face_nodes(face).ok_or_else(|| EngineError::Params(format!("there is no {name}")))?;
    let points: Option<Vec<Vec3>> = labels.iter().map(|n| s.model.node(*n).map(|n| n.xyz.into())).collect();
    let points = points.ok_or_else(|| EngineError::Params(format!("{name} has a node that is not in the model")))?;
    // Corners come first, then the mid-side nodes. Of a quadrilateral, the cross product of the
    // diagonals is its vector area whether it is flat or not.
    let (corners, normal) = match points.as_slice() {
        [a, b, c] | [a, b, c, _, _, _] => (vec![*a, *b, *c], (*b - *a).cross(*c - *a)),
        [a, b, c, d, ..] => (vec![*a, *b, *c, *d], (*c - *a).cross(*d - *b)),
        _ => return refuse(format!("{name} has no plane")),
    };
    let centre = corners.iter().fold(Vec3::ZERO, |sum, p| sum + *p) * (1.0 / corners.len() as f64);
    let size = 2.0 * corners.iter().map(|p| p.dist(centre)).fold(0.0, f64::max);
    let Some(unit) = normal.normalized().filter(|_| normal.len() > FLAT * size * size) else {
        return refuse(format!("{name} has no area: pick another"));
    };
    let warp = points.iter().map(|p| (*p - centre).dot(unit).abs()).fold(0.0, f64::max) / size;
    Ok((centre, unit, warp))
}

/// The distance from `p` to an element's face as it is drawn: of its triangles, through the mid-side
/// nodes where it has them. `None` for a face that is not there.
pub(super) fn facet_distance(s: &Session, face: ElementFace, p: Vec3) -> Option<f64> {
    let points = s.model.face_nodes(face)?.iter().map(|n| s.model.node(*n).map(|n| n.xyz)).collect::<Option<Vec<_>>>()?;
    // Corners come first, then the node on the side after each.
    let corners = if points.len() > 4 { points.len() / 2 } else { points.len() };
    let (corner, mid) = points.split_at_checked(corners)?;
    let fan = |ring: &[[f64; 3]]| -> Vec<[[f64; 3]; 3]> {
        ring.first().into_iter().flat_map(|a| ring.iter().zip(ring.iter().skip(1)).skip(1).map(|(b, c)| [*a, *b, *c])).collect()
    };
    let triangles = if mid.is_empty() {
        fan(corner)
    } else {
        let before = mid.iter().cycle().skip(mid.len().saturating_sub(1));
        corner.iter().zip(mid).zip(before).map(|((c, after), before)| [*c, *after, *before]).chain(fan(mid)).collect()
    };
    let to = |[a, b, c]: [[f64; 3]; 3]| p.dist(fieldcraft_mesh::tet::geometry::closest_on_triangle([p.x, p.y, p.z], a, b, c).into());
    triangles.into_iter().map(to).filter(|d| d.is_finite()).min_by(f64::total_cmp)
}

pub(super) fn design_body<'a>(s: &'a Session, body: &str) -> Result<&'a fieldcraft_geometry::Shape> {
    let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a design first".into()))?;
    design.body(body).ok_or_else(|| EngineError::Params(format!("the design has no body `{body}`")))
}

/// A point of the design (millimetres) in the model's metres.
pub(super) fn metres(p: [f64; 3]) -> Vec3 {
    crate::units::geometry_point(p).into()
}

/// The plane of a design face, its normal out of the body.
fn design_face(s: &Session, body: &str, face: &str) -> Result<(Vec3, Vec3, &'static str)> {
    let shape = design_body(s, body)?;
    let index = shape.face_index(face).ok_or_else(|| EngineError::Params(format!("body `{body}` has no face `{face}`")))?;
    // The surface a face keeps, not the one of a face it was absorbed into: an absorbed curved face is no plane.
    match shape.projection_surfaces()?.get(index as usize) {
        Some(Some(fieldcraft_geometry::FaceSurface::Plane { normal, point })) => Ok((metres(*point), (*normal).into(), "design face")),
        _ => refuse(format!("face `{face}` of `{body}` is not planar: pick a planar face, or three points on it")),
    }
}

fn design_vertex(s: &Session, body: &str, vertex: &str) -> Result<Vec3> {
    let found = design_body(s, body)?.vertices()?.into_iter().find(|v| v.name == vertex);
    found.map(|v| metres(v.point)).ok_or_else(|| EngineError::Params(format!("body `{body}` has no vertex `{vertex}`")))
}

/// The two ends of a straight design edge.
pub(super) fn design_edge(s: &Session, body: &str, edge: &str) -> Result<[Vec3; 2]> {
    let found = design_body(s, body)?.edges()?.into_iter().find(|e| e.name == edge);
    let found = found.ok_or_else(|| EngineError::Params(format!("body `{body}` has no edge `{edge}`")))?;
    let points: Vec<Vec3> = found.points.iter().map(|p| Vec3::from(*p)).collect();
    let ends = points.first().copied().zip(points.last().copied());
    let straight = ends.and_then(|(a, b)| {
        let (chord, along) = (a.dist(b), (b - a).normalized()?);
        let bow = points.iter().map(|p| (*p - a).cross(along).len()).fold(0.0, f64::max);
        // The polyline of a shallow curve can be its chord alone, but the edge's length tells: an
        // arc that rises h over a chord c is longer than it by 8/3 (h/c)² of it, to leading order.
        let longer = (found.length - chord) / chord;
        (bow <= FLAT * chord && longer <= 8.0 / 3.0 * FLAT * FLAT).then_some([a, b])
    });
    match straight {
        Some([a, b]) => Ok([metres([a.x, a.y, a.z]), metres([b.x, b.y, b.z])]),
        None => refuse(format!("edge `{edge}` of `{body}` is not straight: pick a straight edge, or three points")),
    }
}

/// The plane an open Section View form places through its picks so far, or why they make none;
/// `None` when `params` (in the input units, as typed) place it another way. The section on show
/// is not changed.
pub fn preview(s: &Session, params: &Value) -> Option<std::result::Result<Plane, String>> {
    // `off` takes the section away before any pick is read.
    if params.get("off").and_then(Value::as_bool) == Some(true) {
        return None;
    }
    params.get("through").filter(|t| t.as_object().is_some_and(|o| !o.is_empty()))?;
    if ["plane", "at", "origin", "normal"].iter().any(|k| params.get(*k).is_some_and(|v| !v.is_null())) {
        return Some(Err("place the section one way: `through` picks, `plane`, or `origin` and `normal`".into()));
    }
    let placed = crate::units::si_params(s, super::view::SECTION.id, params).and_then(|p| {
        let flip = p.get("flip").and_then(Value::as_bool).unwrap_or(false);
        place(s, p.get("through").unwrap_or(&Value::Null), flip)
    });
    Some(placed.map(|p| p.plane).map_err(|e| e.to_string()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    /// The 12 × 8 × 4 mm block of 3 × 2 × 1 Hex8 elements, in mm.
    fn block() -> Session {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let corners = [[0, 0, 0], [12, 0, 0], [12, 8, 0], [0, 8, 0], [0, 0, 4], [12, 0, 4], [12, 8, 4], [0, 8, 4]];
        s.execute("mesh.block", &json!({"body": "Block", "kind": "hex8", "corners": corners, "divisions": [3, 2, 1]})).unwrap();
        s
    }

    /// The node at a point given in mm.
    fn node(s: &Session, p: [f64; 3]) -> u32 {
        let near = |n: &fieldcraft_model::Node| (0..3).all(|k| (n.xyz[k] * 1e3 - p[k]).abs() < 1e-9);
        s.model.nodes().iter().find(|(_, n)| near(n)).map(|(l, _)| *l).unwrap()
    }

    fn assert_plane(s: &Session, x_mm: f64, normal: Vec3) {
        let p = s.section.unwrap();
        assert!((p.normal - normal).len() < 1e-12, "{p:?}");
        assert!(((p.origin - Vec3::new(x_mm / 1e3, 0.0, 0.0)).dot(normal)).abs() < 1e-12, "{p:?}");
    }

    /// #1962's case: three nodes on X = 4 turned to +X with an offset of 1 mm are the section at
    /// X = 5; the other order takes the other side away; picks that make no plane leave it.
    #[test]
    fn three_nodes_place_the_plane_in_their_order() {
        let mut s = block();
        let [a, b, c] = [[4.0, 0.0, 0.0], [4.0, 4.0, 0.0], [4.0, 0.0, 4.0]].map(|p| node(&s, p));
        let r = s.execute("view.section", &json!({"through": {"nodes": [a, b, c], "offset": 1}})).unwrap();
        assert_eq!(r["from"], "three points");
        assert!((r["origin"][0].as_f64().unwrap() - 5.0).abs() < 1e-9, "{r}");
        assert_plane(&s, 5.0, Vec3::X);
        s.execute("view.section", &json!({"through": {"nodes": [a, c, b]}})).unwrap();
        assert_plane(&s, 4.0, -Vec3::X);
        // Flip turns the side round and leaves the plane where the offset put it.
        s.execute("view.section", &json!({"through": {"nodes": [a, b, c], "offset": 1}, "flip": true})).unwrap();
        assert_plane(&s, 5.0, -Vec3::X);
        let kept = s.section;
        let d = node(&s, [4.0, 8.0, 0.0]);
        for (bad, why) in [
            (json!({"nodes": [a, b, d]}), "on one line"),
            (json!({"nodes": [a, a, b]}), "points 1 and 2 are at the same place"),
            (json!({"nodes": [a, a, a]}), "at the same place"),
            (json!({"nodes": [a, b]}), "2 of 3"),
            (json!({"nodes": [a, b, c, d]}), "at most 3"),
            (json!({"nodes": [a, b, 9999]}), "no node 9999"),
            (json!({"offset": 1}), "pick a planar face"),
            (json!({"nodes": [a, b, c], "offset": 1e300}), "offset"),
            (json!({"points": [[0, 0, 0], [1, 0, 0], [1e300, 1, 0]]}), "points"),
            (json!({"nodes": [a, b, c], "datum": "Mid"}), "not both"),
            (json!({"nodes": [a, b, c], "bogus": 1}), "bogus"),
        ] {
            let e = s.execute("view.section", &json!({"through": bad})).unwrap_err().to_string();
            assert!(e.contains(why), "{bad}: {e}");
            assert_eq!(s.section, kept, "{bad}");
        }
        let through = json!({"nodes": [a, b, c]});
        assert!(s.execute("view.section", &json!({"through": through, "plane": "x"})).is_err(), "one way at a time");
        assert_eq!(s.section, kept);
    }

    #[test]
    fn points_and_datums_place_the_plane_in_the_display_units() {
        let mut s = block();
        s.execute("view.section", &json!({"through": {"points": [[4, 0, 0], [4, 1, 0], [4, 0, 1]], "offset": -1}})).unwrap();
        assert_plane(&s, 3.0, Vec3::X);
        s.execute("geometry.datum", &json!({"name": "Mid", "by": {"type": "offset", "plane": "yz", "offset": 6}})).unwrap();
        let r = s.execute("view.section", &json!({"through": {"datum": "Mid", "offset": 2}})).unwrap();
        assert_eq!(r["from"], "datum");
        assert_plane(&s, 8.0, Vec3::X);
        // The plane is where it was put: a datum edited later does not move it.
        s.execute("geometry.datum.edit", &json!({"name": "Mid", "by": {"type": "offset", "plane": "yz", "offset": 1}})).unwrap();
        assert_plane(&s, 8.0, Vec3::X);
        assert!(s.execute("view.section", &json!({"through": {"datum": "None"}})).is_err());
    }

    #[test]
    fn a_flat_element_face_places_the_plane_and_a_warped_one_is_explained() {
        let mut s = block();
        let corner = [12.0, 8.0, 4.0];
        let label = node(&s, corner);
        let on_end =
            |s: &Session, f: ElementFace| s.model.face_nodes(f).unwrap().iter().all(|n| (s.model.node(*n).unwrap().xyz[0] - 0.012).abs() < 1e-12);
        let faces: Vec<ElementFace> = s.model.elements().keys().flat_map(|e| (1..=6).map(|f| ElementFace { element: *e, face: f })).collect();
        let face = faces.into_iter().find(|f| on_end(&s, *f) && s.model.face_nodes(*f).unwrap().contains(&label)).unwrap();
        let through = json!({"through": {"faces": [face], "offset": -2}});
        assert_eq!(s.execute("view.section", &through).unwrap()["from"], "element face");
        assert_plane(&s, 10.0, Vec3::X);
        let kept = s.section;
        s.model.set_node(label, [0.0125, 0.008, 0.004]).unwrap();
        let e = s.execute("view.section", &through).unwrap_err().to_string();
        assert!(e.contains("warped") && e.contains("three of its nodes"), "{e}");
        assert_eq!(s.section, kept);
        assert!(s.execute("view.section", &json!({"through": {"faces": [{"element": 1, "face": 9}]}})).is_err());
    }

    /// The sample plate (40 × 30 × 10, a hole through it): a planar face, a straight edge with a
    /// vertex off it and three vertices; the hole's face and rim are refused.
    #[test]
    fn design_faces_edges_and_vertices_place_the_plane() {
        use fieldcraft_geometry::FaceSurface;
        let (mut s, dir) = super::super::datum::tests::plate();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let body = s.design.as_ref().unwrap().bodies[0].clone();
        let face = |want: &dyn Fn(&FaceSurface) -> bool| {
            let surfaces = body.face_surfaces().unwrap();
            let i = surfaces.iter().position(|f| f.as_ref().is_some_and(want)).unwrap();
            json!({"body": body.name, "face": body.faces()[i].name})
        };
        let top = face(&|f| matches!(f, FaceSurface::Plane { normal, .. } if normal[2] > 0.99));
        let hole = face(&|f| matches!(f, FaceSurface::Cylinder { .. }));
        let r = s.execute("view.section", &json!({"through": {"geometry": [top], "offset": -4}})).unwrap();
        assert_eq!(r["from"], "design face");
        let p = s.section.unwrap();
        assert!((p.origin.z - 0.006).abs() < 1e-9 && (p.normal - Vec3::Z).len() < 1e-9, "{p:?}");

        let edges = body.edges().unwrap();
        let at = |p: &[f64; 3], q: [f64; 3]| (0..3).all(|k| (p[k] - q[k]).abs() < 1e-6);
        let along_x = edges
            .iter()
            .find(|e| {
                let (a, b) = (e.points.first().unwrap(), e.points.last().unwrap());
                (at(a, [0.0; 3]) && at(b, [40.0, 0.0, 0.0])) || (at(b, [0.0; 3]) && at(a, [40.0, 0.0, 0.0]))
            })
            .unwrap();
        let edge = json!({"body": body.name, "edge": along_x.name});
        let vertices = body.vertices().unwrap();
        let vertex = |q: [f64; 3]| json!({"body": body.name, "vertex": vertices.iter().find(|v| at(&v.point, q)).unwrap().name});
        let r = s.execute("view.section", &json!({"through": {"geometry": [edge, vertex([0.0, 30.0, 10.0])]}})).unwrap();
        assert_eq!(r["from"], "edge and point");
        // Through the edge along X and a point at (y, z) = (30, 10): normal to (0, 1, -3)/√10.
        let p = s.section.unwrap();
        let want = Vec3::new(0.0, 1.0, -3.0).normalized().unwrap();
        assert!((p.normal.dot(want).abs() - 1.0).abs() < 1e-9 && p.origin.len() < 0.041, "{p:?}");
        let three = json!([vertex([0.0; 3]), vertex([0.0, 30.0, 0.0]), vertex([0.0, 0.0, 10.0])]);
        s.execute("view.section", &json!({"through": {"geometry": three}})).unwrap();
        assert!((s.section.unwrap().normal - Vec3::X).len() < 1e-9);

        let rim = edges.iter().find(|e| e.points.iter().all(|p| ((p[0] - 15.0).hypot(p[1] - 15.0) - 5.0).abs() < 1e-6)).unwrap();
        let rim = json!({"body": body.name, "edge": rim.name});
        let kept = s.section;
        for (bad, why) in [
            (json!([hole]), "not planar"),
            (json!([rim, vertex([0.0; 3])]), "not straight"),
            (json!([edge]), "needs a point"),
            (json!([edge, vertex([0.0; 3])]), "on the edge's line"),
            (json!([edge, edge]), "one edge"),
            (json!([top, vertex([0.0; 3])]), "one face"),
            (json!([{"body": body.name}]), "not a plane"),
            (json!([{"body": "Nope", "face": "x"}]), "no body"),
            (json!([{"body": body.name, "face": "nope"}]), "no face"),
        ] {
            let e = s.execute("view.section", &json!({"through": {"geometry": bad}})).unwrap_err().to_string();
            assert!(e.contains(why), "{bad}: {e}");
            assert_eq!(s.section, kept, "{bad}");
        }
        let _ = std::fs::remove_dir_all(dir);
    }

    /// The form's preview reads the numbers as typed, says why picks make no plane, and leaves
    /// the section on show alone.
    #[test]
    fn the_preview_reads_the_form_and_changes_nothing() {
        let s = block();
        let points = |x: f64| json!([[x, 0, 0], [x, 1, 0], [x, 0, 1]]);
        let p = preview(&s, &json!({"through": {"points": points(4.0), "offset": "0.1 cm"}, "flip": true})).unwrap().unwrap();
        assert!((p.origin.x - 0.005).abs() < 1e-12 && p.normal == -Vec3::X, "{p:?}");
        assert!(preview(&s, &json!({"through": {"points": [[0, 0, 0]]}})).unwrap().unwrap_err().contains("1 of 3"));
        for other in [json!({}), json!({"plane": "x"}), json!({"through": {}}), json!(null)] {
            assert_eq!(preview(&s, &other), None, "{other}");
        }
        assert_eq!(s.section, None);
    }
}
