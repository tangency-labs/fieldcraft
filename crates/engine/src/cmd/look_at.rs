//! `view.look_at`: turn the camera to face the section view's cut, a face, an element face or
//! the plane of three points, or to look along an edge, a round rim's axis or a datum axis.
//!
//! It asks the hosts for a camera, as showing a saved view does ([`Session::request_camera`]):
//! nothing else changes, so the section keeps the side it takes away. The scale, the distance and
//! the projection stay as they are unless a fit is asked for. References are read on the
//! undeformed shape.

use fieldcraft_geometry::{FaceSurface, Shape};
use fieldcraft_model::units::Quantity;
use fieldcraft_model::{ElementFace, Entity, GeometryRef};
use fieldcraft_render::{Camera, Orientation, Vec3};
use serde::Deserialize;
use serde_json::{Value, json};

use super::section_refs::{Through, design_body, design_edge, facet, facet_distance, metres, reference};
use crate::view::{Aim, Target};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// How far a point given on a face may be from it, over the body's size (an element face's own): the point is one
/// picked on the face's drawn triangles, which lie within a thousandth of the size of it.
const NEAR: f64 = 1e-2;

/// A direction this close to the line of sight (the sine of their angle) has no upright on
/// screen, and a point this close to a surface's axis (over the body's size) no normal.
const SINGULAR: f64 = 1e-4;

/// The camera faces a direction already when it is within this angle of it (radians): beyond the
/// rounding of its angles and the margin it keeps from the poles (1e-4), and too small to see.
const FACING: f64 = 2e-4;

/// A direction this close to straight up or down (the sine of their angle) is taken as it: well
/// inside [`FACING`], so the camera still faces the direction asked for.
const UPRIGHT: f64 = 1e-2 * FACING;

pub const LOOK_AT: CommandSpec = CommandSpec {
    id: "view.look_at",
    label: "Look At",
    params: concat!(
        r#"{"on"?: {"datum": "Mid"} | {"geometry": [{"body": "Body1", "face" | "edge" | "vertex": "F2:top"}], "nodes": [12, 40, 7], "#,
        r#""faces": [{"element": 5, "face": 3}], "points": [[x, y, z]]}, "near"?: [x, y, z], "#,
        r#""up"?: {"direction": [0, 0, 1]} | {"body": "Body1", "edge" | "face": "F1:top|F2:side"}, "reverse"?: false, "fit"?: false}"#,
        " — turns the camera to face `on` (default the section view, from the side taken away): one design face or element face from",
        " outside, a datum plane or three points in order from the side of their normal; or to look along one straight edge, a round",
        " edge's axis or a datum axis, from the nearer end. A curved face is faced at `near`, the point picked on it, which also is put",
        " in the middle. `up` is what points up on screen (default Z). When the camera faces it already it goes to the other side;",
        " `reverse` false or true gives the side outright. The scale and the projection stay, unless `fit` frames the whole model.",
        " What the section takes away does not change. No edit. Replies where it looks (`at`), the direction to the eye, the camera's",
        " angles in degrees, whether it is `reversed`, and `approximate` when the direction is that of a facet, not of the exact surface"
    ),
    form: Some(super::forms::LOOK_AT),
    kind: CommandKind::Session,
    requires: &[],
    run: look_at,
};

#[derive(Deserialize, Default)]
#[serde(deny_unknown_fields, default)]
struct Params {
    on: Option<Through>,
    near: Option<[f64; 3]>,
    up: Option<Up>,
    reverse: Option<bool>,
    fit: Option<bool>,
}

#[derive(Deserialize, Default)]
#[serde(deny_unknown_fields, default)]
struct Up {
    direction: Option<[f64; 3]>,
    body: Option<String>,
    edge: Option<String>,
    face: Option<String>,
}

/// What the camera faces.
struct Sight {
    /// The middle of the picture, in metres.
    at: Vec3,
    /// From there to the eye (unit).
    to_eye: Vec3,
    /// Either end will do: an axis or an edge has no side of its own.
    either: bool,
    /// The direction is of a facet, not of the exact surface.
    approximate: bool,
    from: &'static str,
}

fn refuse<T>(why: impl Into<String>) -> Result<T> {
    Err(EngineError::Params(why.into()))
}

/// `p` as a point, when every coordinate is a number a view can be of.
fn checked(key: &str, p: [f64; 3]) -> Result<Vec3> {
    if p.iter().any(|x| !x.is_finite() || x.abs() > crate::view::MAX_SECTION) {
        return Err(EngineError::invalid(key, format!("must be finite numbers within ±{}", crate::view::MAX_SECTION)));
    }
    Ok(p.into())
}

fn look_at(s: &mut Session, p: &Value) -> Result<Value> {
    let p = Params::deserialize(p).map_err(|e| EngineError::Params(e.to_string()))?;
    let near = p.near.map(|n| checked("near", n)).transpose()?;
    let now = camera_now(s);
    let mut sight = match p.on.as_ref().filter(|on| !empty(on)) {
        Some(on) => sight(s, on, near)?,
        None => section(s, near)?,
    };
    // The end or the side the camera is on now, or the other once it is there. An explicit `reverse`
    // gives the side outright, so the same request twice gives the same side.
    let back = now.map(|c| c.back());
    if p.reverse.is_none() && sight.either && back.is_some_and(|b| b.dot(sight.to_eye) < 0.0) {
        sight.to_eye = -sight.to_eye;
    }
    let facing = back.is_some_and(|b| b.dot(sight.to_eye) > 0.0 && b.cross(sight.to_eye).len() < FACING);
    let reversed = p.reverse.unwrap_or(facing);
    if reversed {
        sight.to_eye = -sight.to_eye;
    }

    // The camera's angles ([`Camera::back`]): straight up or down, X stays to the right.
    let e = sight.to_eye;
    let yaw = if libm::hypot(e.x, e.y) < UPRIGHT { 0.0 } else { libm::atan2(-e.x, -e.y) };
    let pitch = libm::asin(e.z.clamp(-1.0, 1.0));
    let roll = match p.up {
        Some(up) => roll(yaw, pitch, up_direction(s, up)?)?,
        None => 0.0,
    };
    let length = |m: f64| s.units().express(Quantity::Length, m).unwrap_or(f64::NAN);
    let fit = p.fit.unwrap_or(false);
    let kept = s.camera.as_ref();
    let aim = Aim {
        at: Orientation { yaw: yaw.to_degrees(), pitch: pitch.to_degrees(), distance: kept.and_then(|c| c.at.distance).filter(|_| !fit) },
        target: Some(Target::Point(Vec3::new(length(sight.at.x), length(sight.at.y), length(sight.at.z)))),
        fit,
        fov: kept.and_then(|c| c.fov),
        roll: roll.to_degrees(),
        fit_box: None,
    };
    let mut reply = json!({
        "from": sight.from,
        "at": [sight.at.x, sight.at.y, sight.at.z],
        "direction": [e.x, e.y, e.z],
        "yaw": aim.at.yaw,
        "pitch": aim.at.pitch,
        "roll": aim.roll,
        "reversed": reversed,
    });
    if let Some(o) = reply.as_object_mut().filter(|_| sight.approximate) {
        o.insert("approximate".into(), true.into());
    }
    s.request_camera(aim);
    Ok(reply)
}

/// The camera last aimed, as far as its direction goes; `None` when there was none.
fn camera_now(s: &Session) -> Option<Camera> {
    let aim = s.camera.as_ref()?;
    let mut cam = Camera::default();
    cam.orient(&aim.at);
    Some(cam)
}

fn empty(on: &Through) -> bool {
    on.datum.is_none()
        && on.geometry.as_ref().is_none_or(Vec::is_empty)
        && on.nodes.as_ref().is_none_or(Vec::is_empty)
        && on.faces.as_ref().is_none_or(Vec::is_empty)
        && on.points.as_ref().is_none_or(Vec::is_empty)
}

/// `p` moved along unit `n` onto the plane through `origin`.
fn foot(p: Vec3, origin: Vec3, n: Vec3) -> Vec3 {
    p - n * (p - origin).dot(n)
}

/// The section view's cut, from the side taken away: its middle is the drawn model's, on it.
fn section(s: &Session, near: Option<Vec3>) -> Result<Sight> {
    let plane = s
        .section
        .ok_or_else(|| EngineError::Params("say what to look at with `on` (a face, an edge, a datum), or set a section view first".into()))?;
    let drawn = crate::view::display(s).0;
    let bounds = crate::view::section_bounds(&drawn);
    let distances = bounds.corners().map(|c| plane.distance(c));
    if bounds.is_empty() || distances.iter().all(|d| *d > 0.0) || distances.iter().all(|d| *d <= 0.0) {
        return refuse("the section view cuts nothing here: move its plane into the model, or give `on`");
    }
    // The box can hold a plane that misses every body. An element the plane cuts has nodes on both
    // sides of it, and so has a triangle of a body without elements, drawn beside the mesh: the plane
    // must give one. Without a mesh, the box is all there is to check.
    let hidden = s.hidden_elements();
    let meshed = !s.model.elements().is_empty();
    let straddles = |d: &[f64]| d.iter().any(|x| *x > 0.0) && d.iter().any(|x| *x <= 0.0);
    let cut = s.model.elements().iter().filter(|(label, _)| !hidden.contains(label)).any(|(_, e)| {
        let d: Vec<f64> = e.nodes.iter().filter_map(|n| s.model.node(*n)).map(|n| plane.distance(n.xyz.into())).collect();
        straddles(&d)
    });
    let beside = || drawn.surface_tris.iter().filter(|t| drawn.is_context(t.body)).any(|t| straddles(&t.p.map(|p| plane.distance(p))));
    if meshed && !cut && !beside() {
        return refuse("the section view cuts nothing here: move its plane into the model, or give `on`");
    }
    let at = foot(near.unwrap_or(bounds.center()), plane.origin, plane.normal);
    Ok(Sight { at, to_eye: plane.normal, either: false, approximate: false, from: "section" })
}

fn sight(s: &Session, on: &Through, near: Option<Vec3>) -> Result<Sight> {
    if on.offset.is_some() {
        return refuse("`offset` moves a section plane: it is not for `on`");
    }
    let geometry = on.geometry.as_deref().unwrap_or_default();
    let faces = on.faces.as_deref().unwrap_or_default();
    let count = geometry.len() + faces.len() + on.nodes.as_ref().map_or(0, Vec::len) + on.points.as_ref().map_or(0, Vec::len);
    if let (Some(name), 0) = (&on.datum, count)
        && let Some((point, direction)) = s.model.usable_datum(name)?.axis()
    {
        return along(point.into(), direction.into(), near, "datum axis");
    }
    if on.datum.is_none() && count == 1 {
        match (geometry, faces) {
            ([GeometryRef { body, entity: Entity::Edge(edge) }], _) => return edge_sight(s, body, edge, near),
            ([GeometryRef { body, entity: Entity::Face(face) }], _) => return face_sight(s, body, face, near),
            (_, [face]) => return facet_sight(s, *face, near),
            _ => {}
        }
    }
    let (origin, normal, from) = reference(s, on)?;
    let Some(n) = normal.normalized() else { return refuse("the picks do not define a direction") };
    Ok(Sight { at: near.map_or(origin, |p| foot(p, origin, n)), to_eye: n, either: false, approximate: false, from })
}

/// Along the line through `point`, from either end.
fn along(point: Vec3, direction: Vec3, near: Option<Vec3>, from: &'static str) -> Result<Sight> {
    let Some(d) = direction.normalized() else { return refuse("the line has no direction") };
    let at = near.map_or(point, |p| point + d * (p - point).dot(d));
    Ok(Sight { at, to_eye: d, either: true, approximate: false, from })
}

/// A straight edge from its middle, or a round one along its axis from its centre.
fn edge_sight(s: &Session, body: &str, edge: &str, near: Option<Vec3>) -> Result<Sight> {
    let straight = design_edge(s, body, edge);
    if let Ok([a, b]) = straight {
        return along((a + b) * 0.5, b - a, near, "edge");
    }
    let edges = design_body(s, body)?.edges()?;
    let points = edges.iter().find(|e| e.name == edge).map(|e| e.points.as_slice()).unwrap_or_default();
    let round = super::geometry::circle_centre(points).and_then(|c| {
        let centre = Vec3::from(c);
        let spokes: Vec<Vec3> = points.iter().map(|p| Vec3::from(*p) - centre).collect();
        // The area the points sweep, whose side follows their order round the edge and not a rounding error.
        let axis = spokes.iter().zip(spokes.iter().skip(1)).fold(Vec3::ZERO, |sum, (r, next)| sum + r.cross(*next)).normalized()?;
        Some((metres(c), axis))
    });
    match (round, straight) {
        (Some((centre, axis)), _) => along(centre, axis, None, "round edge"),
        // No such edge, or a curve that is not an arc.
        (None, Err(e)) if points.is_empty() => Err(e),
        _ => refuse(format!("edge `{edge}` of `{body}` is neither straight nor round: pick another, or a face")),
    }
}

/// An element's face, by its mean plane: it stands for the surface that was meshed.
fn facet_sight(s: &Session, face: ElementFace, near: Option<Vec3>) -> Result<Sight> {
    let (centre, n, _) = facet(s, face)?;
    if let Some(p) = near {
        let labels = s.model.face_nodes(face).unwrap_or_default();
        let size = 2.0 * labels.iter().filter_map(|l| s.model.node(*l)).map(|c| centre.dist(c.xyz.into())).fold(0.0, f64::max);
        if facet_distance(s, face, p).is_none_or(|d| d > NEAR * size) {
            return refuse(format!("`near` is not on face {} of element {}: give a point on it", face.face, face.element));
        }
    }
    Ok(Sight { at: near.map_or(centre, |p| foot(p, centre, n)), to_eye: n, either: false, approximate: true, from: "element face" })
}

fn face_sight(s: &Session, body: &str, face: &str, near: Option<Vec3>) -> Result<Sight> {
    let shape = design_body(s, body)?;
    let index = shape.face_index(face).ok_or_else(|| EngineError::Params(format!("body `{body}` has no face `{face}`")))?;
    // The face's own surface: an absorbed face is classified by the one it was absorbed into, and its other
    // parts do not lie on that.
    let surface = shape.projection_surfaces()?.get(index as usize).copied().flatten();
    if surface.is_none()
        && near.is_none()
        && let Some(FaceSurface::Plane { normal, .. }) = shape.face_surfaces()?.get(index as usize).copied().flatten()
        && let Some(n) = Vec3::from(normal).normalized()
    {
        // Without a point on it, such a face is looked at as the plane it is classified by.
        return Ok(Sight { at: metres(shape.face_centre(face)?), to_eye: n, either: false, approximate: true, from: "design face" });
    }
    if let Some(FaceSurface::Plane { normal, point }) = surface {
        let Some(n) = Vec3::from(normal).normalized() else { return refuse(format!("face `{face}` of `{body}` has no direction")) };
        let at = match near {
            Some(p) => {
                // A point off the trimmed face is no point on it, planar or not.
                let size = shape.size()?;
                let p3 = [p.x, p.y, p.z].map(crate::units::to_geometry_length);
                if nearest(shape, index, p3)?.filter(|h| h.distance <= NEAR * size).is_none() {
                    return refuse(format!("`near` is not on face `{face}` of `{body}`: give a point on it"));
                }
                foot(p, metres(point), n)
            }
            None => metres(shape.face_centre(face)?),
        };
        return Ok(Sight { at, to_eye: n, either: false, approximate: false, from: "design face" });
    }
    let Some(near) = near else {
        return refuse(format!("face `{face}` of `{body}` is curved: say where to face it with `near`, a point on it"));
    };
    let near = [near.x, near.y, near.z].map(crate::units::to_geometry_length);
    let size = shape.size()?;
    let hit = nearest(shape, index, near)?.filter(|h| h.distance <= NEAR * size);
    let Some(hit) = hit else {
        return refuse(format!("`near` is not on face `{face}` of `{body}`: give a point on it"));
    };
    let (normal, approximate) = match surface.map(|f| exact_normal(&f, near.into(), SINGULAR * size)) {
        // The surface's own normal through the point, on the side the triangles turn outward.
        Some(Some(n)) => (if n.dot(hit.normal) < 0.0 { -n } else { n }, false),
        Some(None) => return refuse(format!("face `{face}` of `{body}` has no one direction there (its tip or its axis): pick a point beside it")),
        None => (hit.normal, true),
    };
    Ok(Sight { at: metres(hit.at), to_eye: normal, either: false, approximate, from: "design face" })
}

/// The unit normal, one way or the other, of `surface` (millimetres) at `p` on it; `None` within
/// `clear` of where it has none: a cone's tip, a sphere's centre, an axis.
fn exact_normal(surface: &FaceSurface, p: Vec3, clear: f64) -> Option<Vec3> {
    // Away from the axis through `origin`.
    let radial = |origin: [f64; 3], axis: [f64; 3]| {
        let (d, a) = (p - Vec3::from(origin), Vec3::from(axis).normalized()?);
        let r = d - a * d.dot(a);
        (r.len() > clear).then(|| r.normalized()).flatten().map(|r| (r, a))
    };
    match *surface {
        FaceSurface::Plane { normal, .. } => Vec3::from(normal).normalized(),
        FaceSurface::Cylinder { origin, axis, .. } => radial(origin, axis).map(|(r, _)| r),
        // The axis points into the cone: outward leans back from it by the half-angle.
        FaceSurface::Cone { apex, axis, half_angle } => {
            radial(apex, axis).and_then(|(r, a)| (r * libm::cos(half_angle) - a * libm::sin(half_angle)).normalized())
        }
        FaceSurface::Sphere { center, .. } => {
            let d = p - Vec3::from(center);
            (d.len() > clear).then(|| d.normalized()).flatten()
        }
        FaceSurface::Torus { center, axis, major, .. } => {
            let (r, _) = radial(center, axis)?;
            let d = p - (Vec3::from(center) + r * major);
            (d.len() > clear).then(|| d.normalized()).flatten()
        }
    }
}

/// A point of a face's drawn triangles.
struct Hit {
    /// In millimetres.
    at: [f64; 3],
    distance: f64,
    /// Outward: the surface's at the triangle's corners, interpolated, or the triangle's own.
    normal: Vec3,
}

/// The point of face `index` nearest to `p` (millimetres), on its trimmed surface.
fn nearest(shape: &Shape, index: u32, p: [f64; 3]) -> Result<Option<Hit>> {
    let (mesh, normals) = shape.display_mesh()?;
    let mut best: Option<(f64, [f64; 3], [u32; 3])> = None;
    for (t, _) in mesh.triangles.iter().zip(&mesh.tri_face).filter(|(_, f)| **f == index) {
        let [Some(a), Some(b), Some(c)] = t.map(|i| mesh.positions.get(i as usize).copied()) else { continue };
        let q = fieldcraft_mesh::tet::geometry::closest_on_triangle(p, a, b, c);
        let d = Vec3::from(p).dist(q.into());
        if d.is_finite() && best.is_none_or(|(least, ..)| d < least) {
            best = Some((d, q, *t));
        }
    }
    let Some((distance, at, t)) = best else { return Ok(None) };
    let corner = |i: u32| mesh.positions.get(i as usize).copied().map(Vec3::from);
    let [Some(a), Some(b), Some(c)] = t.map(corner) else { return Ok(None) };
    let own = (b - a).cross(c - a);
    let q = Vec3::from(at);
    // Barycentric weights, as areas along the triangle's normal.
    let weights = [(b - q).cross(c - q).dot(own), (c - q).cross(a - q).dot(own), (a - q).cross(b - q).dot(own)];
    let blended = t.iter().zip(weights).try_fold(Vec3::ZERO, |sum, (&i, w)| normals.get(i as usize).map(|n| sum + Vec3::from(*n) * w));
    let normal = blended.and_then(Vec3::normalized).or_else(|| own.normalized());
    Ok(normal.map(|normal| Hit { at, distance, normal: if normal.dot(own) < 0.0 { -normal } else { normal } }))
}

/// The direction `up` names; an edge has two, of which [`roll`] takes the one nearer to upright.
fn up_direction(s: &Session, up: Up) -> Result<(Vec3, bool)> {
    let (d, either) = match (up.direction, up.body, up.edge, up.face) {
        (Some(d), None, None, None) => (checked("up/direction", d)?, false),
        (None, Some(body), Some(edge), None) => {
            let [a, b] = design_edge(s, &body, &edge)?;
            (b - a, true)
        }
        (None, Some(body), None, Some(face)) => {
            let on = Through { geometry: Some(vec![GeometryRef { body, entity: Entity::Face(face) }]), ..Through::default() };
            (reference(s, &on)?.1, false)
        }
        _ => return refuse("`up` takes a `direction`, or a `body` with one `edge` or `face` of it"),
    };
    let d = d.normalized().ok_or_else(|| EngineError::Params("`up` needs a direction that is not zero".into()))?;
    Ok((d, either))
}

/// The roll that stands `up` upright in the view of these angles.
fn roll(yaw: f64, pitch: f64, (up, either): (Vec3, bool)) -> Result<f64> {
    let (right, above, _) = Camera { yaw, pitch, roll: 0.0, ..Camera::default() }.basis();
    let (x, y) = (up.dot(right), up.dot(above));
    if libm::hypot(x, y) < SINGULAR {
        return refuse("`up` points along the line of sight: give another direction, or leave it out");
    }
    let (x, y) = if either && y < 0.0 { (-x, -y) } else { (x, y) };
    // The rolled up axis is above·cos − right·sin ([`Camera::basis`]).
    Ok(libm::atan2(-x, y))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn direction(r: &Value) -> Vec3 {
        let d: [f64; 3] = serde_json::from_value(r["direction"].clone()).unwrap();
        d.into()
    }

    fn at(r: &Value) -> Vec3 {
        let p: [f64; 3] = serde_json::from_value(r["at"].clone()).unwrap();
        p.into()
    }

    /// The camera a host would have after the session's request.
    fn camera(s: &Session) -> Camera {
        crate::view::aim(s, s.camera.as_ref().unwrap(), Camera::default(), 1.5).unwrap()
    }

    fn near(a: Vec3, b: Vec3) {
        assert!((a - b).len() < 1e-5, "{a:?} is not {b:?}");
    }

    /// The sample plate, 40 × 30 × 10 mm with a Ø10 mm hole along Z at (15, 15), and its body.
    fn plate() -> (Session, std::path::PathBuf, Shape) {
        let (s, dir) = super::super::datum::tests::plate();
        let body = s.design.as_ref().unwrap().bodies[0].clone();
        (s, dir, body)
    }

    fn face(body: &Shape, want: impl Fn(&FaceSurface) -> bool) -> Value {
        let surfaces = body.face_surfaces().unwrap();
        let i = surfaces.iter().position(|f| f.as_ref().is_some_and(&want)).unwrap();
        json!({"body": body.name, "face": body.faces()[i].name})
    }

    /// The section is faced from the side taken away; again from behind, with the plane, the
    /// scale and the projection as they were; an empty cut keeps the camera.
    #[test]
    fn the_section_is_faced_and_the_second_time_from_behind() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let corners = [[0, 0, 0], [12, 0, 0], [12, 8, 0], [0, 8, 0], [0, 0, 4], [12, 0, 4], [12, 8, 4], [0, 8, 4]];
        s.execute("mesh.block", &json!({"body": "Block", "kind": "hex8", "corners": corners, "divisions": [3, 2, 1]})).unwrap();
        assert!(s.execute("view.look_at", &json!({})).is_err(), "nothing to look at");
        s.execute("view.section", &json!({"plane": "x", "at": 5})).unwrap();
        s.camera = Some(crate::view::camera(&json!({"yaw": 20, "pitch": 30, "distance": 77, "target": [1, 2, 3], "fov": 40})).unwrap());
        let (plane, journal) = (s.section, s.journal.len());
        let r = s.execute("view.look_at", &json!({})).unwrap();
        assert_eq!((&r["from"], &r["reversed"]), (&json!("section"), &json!(false)));
        near(direction(&r), Vec3::X);
        near(at(&r), Vec3::new(5.0, 4.0, 2.0));
        let c = camera(&s);
        near(c.back(), Vec3::X);
        assert!((c.distance - 0.077).abs() < 1e-9 && (c.fov.to_degrees() - 40.0).abs() < 1e-9 && c.roll == 0.0, "{c:?}");
        near(c.basis().1, Vec3::Z);
        let r = s.execute("view.look_at", &json!({})).unwrap();
        assert_eq!(r["reversed"], true);
        near(camera(&s).back(), -Vec3::X);
        s.execute("view.look_at", &json!({})).unwrap();
        near(camera(&s).back(), Vec3::X);
        s.execute("view.look_at", &json!({"reverse": false})).unwrap();
        near(camera(&s).back(), Vec3::X);
        assert_eq!((s.section, s.journal.len()), (plane, journal), "only the camera moves");
        // Fit asks for the whole model instead of the distance.
        s.execute("view.look_at", &json!({"fit": true})).unwrap();
        assert!(s.camera.as_ref().unwrap().at.distance.is_none());

        // An element face is faced at a point on it, not at one on its plane beside it.
        let on = json!({"faces": [{"element": 1, "face": 1}]});
        let r = s.execute("view.look_at", &json!({"on": on})).unwrap();
        let along = if direction(&r).x.abs() < 0.5 { Vec3::X } else { Vec3::Y };
        let (inside, outside) = (at(&r) + along, at(&r) + along * 300.0);
        let r = s.execute("view.look_at", &json!({"on": on, "near": [inside.x, inside.y, inside.z]})).unwrap();
        near(at(&r), inside);
        let before = s.camera.clone();
        let e = s.execute("view.look_at", &json!({"on": on, "near": [outside.x, outside.y, outside.z]})).unwrap_err().to_string();
        assert!(e.contains("is not on face 1 of element 1"), "{e}");
        assert_eq!(s.camera, before, "a refusal keeps the camera");

        s.execute("view.section", &json!({"origin": [50, 0, 0], "normal": [1, 0, 0]})).unwrap();
        let (kept, asked) = (s.camera.clone(), s.camera_requests());
        for bad in [
            json!({}),
            json!({"on": {"nodes": [1, 2]}}),
            json!({"on": {"faces": [{"element": 99, "face": 1}]}}),
            json!({"on": {"datum": "None"}}),
            json!({"on": {"points": [[0, 0, 0], [1, 0, 0], [0, 1, 0]], "offset": 1}}),
            json!({"on": {"points": [[0, 0, 0], [1, 0, 0], [0, 1, 0]]}, "up": {"direction": [0, 0, 2]}}),
            json!({"on": {"points": [[0, 0, 0], [1, 0, 0], [0, 1, 0]]}, "up": {"direction": [0, 0, 0]}}),
            json!({"on": {"points": [[0, 0, 0], [1, 0, 0], [0, 1, 0]]}, "up": {}}),
            json!({"on": {"points": [[0, 0, 0], [1, 0, 0], [0, 1, 0]]}, "near": [1e300, 0, 0]}),
            json!({"bogus": 1}),
        ] {
            assert!(s.execute("view.look_at", &bad).is_err(), "{bad}");
        }
        assert_eq!((s.camera.clone(), s.camera_requests()), (kept, asked), "a refusal keeps the camera");
    }

    #[test]
    fn up_stands_upright_on_screen() {
        let mut s = Session::default();
        let on = json!({"points": [[0, 0, 0], [1, 0, 0], [0, 1, 0]]});
        // Straight down, X is to the right; then Y left of up, and X up.
        s.execute("view.look_at", &json!({"on": on})).unwrap();
        let (right, up, _) = camera(&s).basis();
        near(right, Vec3::X);
        near(up, Vec3::Y);
        for (given, want) in [([1, 0, 0], Vec3::X), ([0, -3, 1], -Vec3::Y), ([1, 1, 0], Vec3::new(1.0, 1.0, 0.0).normalized().unwrap())] {
            s.execute("view.look_at", &json!({"on": on, "up": {"direction": given}, "reverse": false})).unwrap();
            near(camera(&s).basis().1, want);
        }
        // Almost straight down is still faced as it leans, so a second look is from the other side.
        let leaning = json!({"points": [[0, 0, 0], [0, 1, 0], [-0.9999999968, 0, 0.00008]]});
        let first = s.execute("view.look_at", &json!({"on": leaning, "reverse": false})).unwrap();
        let second = s.execute("view.look_at", &json!({"on": leaning})).unwrap();
        assert_eq!((&first["reversed"], &second["reversed"]), (&json!(false), &json!(true)));
        near(direction(&second), -direction(&first));
        // On a tilted view too.
        let tilted = json!({"points": [[0, 0, 0], [1, 0, 0], [0, 1, 1]]});
        s.execute("view.look_at", &json!({"on": tilted, "up": {"direction": [1, 0, 0]}})).unwrap();
        near(camera(&s).basis().1, Vec3::X);
    }

    /// Two points a quarter turn apart on the hole's wall give perpendicular directions to its
    /// axis; its rim is looked at along the axis; a flat face from outside.
    #[test]
    fn faces_rims_and_edges_of_a_plate() {
        let (mut s, dir, body) = plate();
        let hole = face(&body, |f| matches!(f, FaceSurface::Cylinder { .. }));
        let r = s.execute("view.look_at", &json!({"on": {"geometry": [hole]}, "near": [20, 15, 5]})).unwrap();
        assert!(r.get("approximate").is_none(), "{r}");
        near(direction(&r), -Vec3::X);
        assert!(at(&r).dist(Vec3::new(20.0, 15.0, 5.0)) < 0.1, "{r}");
        let r = s.execute("view.look_at", &json!({"on": {"geometry": [hole]}, "near": [15, 20, 5]})).unwrap();
        near(direction(&r), -Vec3::Y);
        for bad in [json!({"on": {"geometry": [hole]}}), json!({"on": {"geometry": [hole]}, "near": [35, 15, 5]})] {
            assert!(s.execute("view.look_at", &bad).unwrap_err().to_string().contains("near"), "{bad}");
        }
        let top = face(&body, |f| matches!(f, FaceSurface::Plane { normal, .. } if normal[2] > 0.99));
        let r = s.execute("view.look_at", &json!({"on": {"geometry": [top]}, "near": [30, 20, 10]})).unwrap();
        near(direction(&r), Vec3::Z);
        near(at(&r), Vec3::new(30.0, 20.0, 10.0));

        let edges = body.edges().unwrap();
        let named = |e: &fieldcraft_geometry::Edge| json!({"body": body.name, "edge": e.name});
        let on_rim = |p: &[f64; 3]| ((p[0] - 15.0).hypot(p[1] - 15.0) - 5.0).abs() < 1e-6 && (p[2] - 10.0).abs() < 1e-6;
        let rim = edges.iter().find(|e| e.points.iter().all(on_rim)).unwrap();
        // Along the axis: from the end the edge's own direction gives, then from the other.
        let ends = [false, true].map(|reverse| {
            let r = s.execute("view.look_at", &json!({"on": {"geometry": [named(rim)]}, "reverse": reverse})).unwrap();
            assert_eq!(r["from"], "round edge");
            near(at(&r), Vec3::new(15.0, 15.0, 10.0));
            direction(&r)
        });
        near(ends[0], Vec3::Z * ends[0].z.signum());
        near(ends[1], -ends[0]);
        let along_x = |p: &[f64; 3]| p[1].abs() < 1e-6 && p[2].abs() < 1e-6;
        let edge = edges.iter().find(|e| e.points.iter().all(along_x)).unwrap();
        let r = s.execute("view.look_at", &json!({"on": {"geometry": [named(edge)]}})).unwrap();
        assert!((direction(&r).x.abs() - 1.0).abs() < 1e-9 && r["from"] == "edge", "{r}");
        near(at(&r), Vec3::new(20.0, 0.0, 0.0));
        // The top face from above with that edge upright.
        let up = json!({"body": body.name, "edge": edge.name});
        s.execute("view.look_at", &json!({"on": {"geometry": [top]}, "up": up, "reverse": false})).unwrap();
        assert!((camera(&s).basis().1.x.abs() - 1.0).abs() < 1e-5);
        let _ = std::fs::remove_dir_all(dir);
    }

    /// A section between two meshed blocks cuts the unmeshed body there, and nothing where there is none.
    #[test]
    fn a_section_through_a_body_beside_the_mesh_is_faced() {
        let (mut s, dir, _) = plate();
        for (name, x) in [("Left", -30), ("Right", 60)] {
            let corners: Vec<[i32; 3]> = [[0, 0, 0], [5, 0, 0], [5, 5, 0], [0, 5, 0], [0, 0, 5], [5, 0, 5], [5, 5, 5], [0, 5, 5]]
                .iter()
                .map(|c| [c[0] + x, c[1], c[2]])
                .collect();
            s.execute("mesh.block", &json!({"body": name, "kind": "hex8", "corners": corners, "divisions": [1, 1, 1]})).unwrap();
        }
        s.execute("view.section", &json!({"plane": "x", "at": 5})).unwrap();
        let r = s.execute("view.look_at", &json!({})).unwrap();
        near(direction(&r), Vec3::X);
        s.execute("view.section", &json!({"plane": "x", "at": 50})).unwrap();
        assert!(s.execute("view.look_at", &json!({})).unwrap_err().to_string().contains("cuts nothing"));
        let _ = std::fs::remove_dir_all(dir);
    }

    /// The hole's wall absorbed into the top face is faced by its own normal, not by the top's.
    #[test]
    fn an_absorbed_wall_is_not_faced_as_the_face_it_went_into() {
        let (mut s, dir, body) = plate();
        let hole = face(&body, |f| matches!(f, FaceSurface::Cylinder { .. }));
        let top = face(&body, |f| matches!(f, FaceSurface::Plane { normal, .. } if normal[2] > 0.99));
        s.execute("geometry.face.absorb", &json!({"name": "Wall", "face": hole, "into": top["face"]})).unwrap();
        let r = s.execute("view.look_at", &json!({"on": {"geometry": [top]}, "near": [20, 15, 5]})).unwrap();
        assert!(direction(&r).dot(-Vec3::X) > 0.99 && r["approximate"] == true, "{r}");
        assert!(at(&r).dist(Vec3::new(20.0, 15.0, 5.0)) < 0.1, "{r}");
        let r = s.execute("view.look_at", &json!({"on": {"geometry": [top]}, "reverse": false})).unwrap();
        near(direction(&r), Vec3::Z);
        assert_eq!(r["approximate"], true);
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn curved_surfaces_have_their_own_normals() {
        let n = |f: FaceSurface, p: [f64; 3]| exact_normal(&f, p.into(), 1e-6);
        let r = std::f64::consts::FRAC_1_SQRT_2;
        let cone = FaceSurface::Cone { apex: [0.0; 3], axis: [0.0, 0.0, 1.0], half_angle: std::f64::consts::FRAC_PI_4 };
        near(n(cone, [2.0, 0.0, 2.0]).unwrap(), Vec3::new(r, 0.0, -r));
        assert_eq!(n(cone, [0.0; 3]), None, "no direction at the tip");
        let sphere = FaceSurface::Sphere { center: [1.0, 0.0, 0.0], radius: 2.0 };
        near(n(sphere, [1.0, 0.0, 2.0]).unwrap(), Vec3::Z);
        let torus = FaceSurface::Torus { center: [0.0; 3], axis: [0.0, 0.0, 1.0], major: 5.0, minor: 1.0 };
        near(n(torus, [0.0, 5.0, 1.0]).unwrap(), Vec3::Z);
        near(n(torus, [0.0, 4.0, 0.0]).unwrap(), -Vec3::Y);
        assert_eq!(n(torus, [0.0, 0.0, 1.0]), None, "nor on the axis");
    }
}
