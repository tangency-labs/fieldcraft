//! `geometry.interior`: the space inside a hollow solid as a body of its own, to mesh and to set
//! up as any other: the air in a waveguide or a cavity, the fluid in a manifold.
//!
//! An interior is part of the model (`fieldcraft_model::Interior`, its openings by the persistent
//! names of edges or faces); the geometry layer builds it (`fieldcraft_geometry::interior`) after
//! the defeatures and before the partitions, whenever the design is opened or cut again
//! ([`super::datum::partitioned`]).

use fieldcraft_geometry::Design;
use fieldcraft_model::{Interior, Opening, short};
use serde_json::{Value, json};

use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const INTERIOR: CommandSpec = CommandSpec {
    id: "geometry.interior",
    label: "Interior",
    params: r#"{"name": "Air", "body": "Guide" (a hollow solid), "openings"?: [{"face": "F1:+x"} (a face with one hole, which is the opening) | {"edges": ["F1:+x|F2:side:l1", "…"]} (the closed loop of edges round it)] (each flat; none for a closed void), "wall"?: "F2:side:l1" (a face inside the space, where the openings leave several)} — makes the space inside a solid a body `<body>/<name>` beside it, each opening closed by a flat face. `walls` (faces that keep the solid's names) and `openings` (their faces, `opening:1`, … in the order given) are replied as model.set.create takes them, with the `volume`. Refused when the openings do not close the space. Other bodies inside it are not taken out"#,
    form: Some(super::forms::INTERIOR),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: interior,
};

pub const INTERIOR_DELETE: CommandSpec = CommandSpec {
    id: "geometry.interior.delete",
    label: "Delete Interior",
    params: r#"{"name": "Air"} — removes an interior: its body and mesh go (`replaced`), and sets naming its faces are `stale_sets`; `warnings` names what it leaves with nothing to act on, such as a partition of it"#,
    form: Some(super::forms::INTERIOR_DELETE),
    kind: CommandKind::Model,
    requires: &[Requirement::Interior],
    run: delete,
};

fn design(s: &Session) -> Result<&Design> {
    s.design.as_deref().ok_or_else(|| EngineError::Params("open a design first".into()))
}

fn interior(s: &mut Session, p: &Value) -> Result<Value> {
    let name = super::name(p)?.to_string();
    let body: String = super::req(p, "body")?;
    // A body there is, or one partitions cut into cells: a name under a body need not be either.
    let known = design(s)?.body(&body).is_some() || design(s)?.source_body(&body).is_some();
    let solid = design(s)?.source_of(&body).filter(|_| known).map(str::to_string);
    let solid = solid.ok_or_else(|| EngineError::Params(format!("the open design has no body `{}`", short(&body))))?;
    if design(s)?.interiors().iter().any(|i| i.body == solid) {
        return Err(EngineError::invalid("body", "is itself an interior: name the solid"));
    }
    let openings: Vec<Opening> = super::opt(p, "openings")?.unwrap_or_default();
    let wall: Option<String> = super::opt(p, "wall")?;
    // One of that name before may be inside another solid.
    let before = s.model.interiors().iter().find(|m| m.name == name).map(|m| format!("{}/{name}", m.body));
    s.model.set_interior(Interior { name: name.clone(), body: solid.clone(), openings, wall })?;
    let made = format!("{solid}/{name}");
    let mut changed = vec![made.clone()];
    changed.extend(before.filter(|b| *b != made));
    // The cells partitions cut them into keep their names, not their faces.
    let cells =
        design(s)?.bodies.iter().map(|b| &b.name).filter(|n| changed.iter().any(|b| n.strip_prefix(b).is_some_and(|rest| rest.starts_with('/'))));
    let cells: Vec<String> = cells.cloned().collect();
    changed.extend(cells);
    let reply = json!({"name": name, "body": made, "solid": solid});
    let mut reply = super::virtual_faces::reapply(s, &[format!("interior {name}")], &changed, reply)?;
    let design = design(s)?;
    let report = design.interiors().iter().find(|r| r.body == made);
    // As opened: partitions may have cut the body into cells.
    if let (Some(r), Some(shape), Some(o)) = (report, design.source_body(&made), reply.as_object_mut()) {
        // Stored merges are on it again: the names a set takes are theirs.
        let named = |faces: &[String]| -> Value { design.merged_names(&made, faces).iter().map(|f| json!({"body": made, "face": f})).collect() };
        o.insert("walls".into(), named(&r.walls));
        o.insert("openings".into(), named(&r.openings));
        o.insert("volume".into(), json!(shape.measure()?.volume));
    }
    Ok(reply)
}

fn delete(s: &mut Session, p: &Value) -> Result<Value> {
    let name = super::name(p)?;
    let removed = s.model.remove_interior(name)?;
    let made = format!("{}/{name}", removed.body);
    let reply = json!({"deleted": name, "body": made, "solid": removed.body});
    let errors = |s: &Session| -> Vec<(String, String)> {
        s.design.as_deref().map(|d| d.errors.iter().map(|e| (e.feature.clone(), e.message.clone())).collect()).unwrap_or_default()
    };
    let before = errors(s);
    let mut reply = super::virtual_faces::reapply(s, &[], &[made], reply)?;
    // What was on the body, such as a partition of it, has nothing to act on now.
    let lost: Vec<String> = errors(s).into_iter().filter(|e| !before.contains(e)).map(|(feature, message)| format!("{feature}: {message}")).collect();
    if let Some(o) = reply.as_object_mut().filter(|_| !lost.is_empty()) {
        o.insert("warnings".into(), json!(lost));
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use fieldcraft_geometry::sample::{Plate, plate_design};
    use serde_json::json;

    use crate::Session;

    fn plate() -> Session {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let path = std::env::temp_dir().join(format!("fieldcraft-interior-{}-{:?}.sc", std::process::id(), std::thread::current().id()));
        std::fs::write(&path, plate_design(&Plate::default()).unwrap()).unwrap();
        s.execute("geometry.open", &json!({"path": path.to_string_lossy()})).unwrap();
        s
    }

    /// The two faces the plate's hole opens on: those with a loop of edges inside another.
    fn rims(s: &Session) -> (String, Vec<String>) {
        let body = &s.design.as_deref().unwrap().bodies[0];
        let edges = body.edges().unwrap();
        let round: Vec<_> = edges.iter().filter(|e| e.points.first() == e.points.last()).collect();
        assert_eq!(round.len(), 2, "one circle at each end");
        let shared: Vec<u32> = round[0].faces.iter().copied().filter(|f| round[1].faces.contains(f)).collect();
        let face = |f: u32| body.faces()[f as usize].name.clone();
        let faces = round.iter().flat_map(|e| &e.faces).filter(|f| !shared.contains(f)).map(|f| face(*f)).collect();
        (body.name.clone(), faces)
    }

    /// The air in a plate's hole becomes a body that takes sets and a mesh, survives a save and an
    /// open, and goes again with everything it had.
    #[test]
    fn the_air_in_a_hole_is_meshed_saved_and_deleted() {
        let mut s = plate();
        let (body, rims) = rims(&s);
        let p = json!({"name": "Air", "body": body, "openings": [{"face": rims[0]}, {"face": rims[1]}]});
        let r = s.execute("geometry.interior", &p).unwrap();
        let made = format!("{body}/Air");
        let volume = std::f64::consts::PI * 250.0;
        assert_eq!(r["body"], json!(made), "{r}");
        assert!((r["volume"].as_f64().unwrap() - volume).abs() < 1e-6 * volume, "{r}");
        assert_eq!((r["walls"].as_array().unwrap().len(), r["openings"].as_array().unwrap().len()), (1, 2), "{r}");
        s.execute("model.set.create", &json!({"name": "wall", "geometry": r["walls"]})).unwrap();
        s.execute("model.set.create", &json!({"name": "port", "geometry": [r["openings"][0]]})).unwrap();
        s.execute("mesh.tet.generate", &json!({"body": made, "size": 4})).unwrap();
        assert!(!s.model.elements().is_empty());

        let text = serde_json::to_string(&s.model).unwrap();
        let back: fieldcraft_model::Model = serde_json::from_str(&text).unwrap();
        assert_eq!(back.interiors(), s.model.interiors());

        // A refused change leaves the one there is.
        let bad = json!({"name": "Air", "body": body, "openings": [{"face": rims[0]}]});
        let e = s.execute("geometry.interior", &bad).unwrap_err().to_string();
        assert!(e.contains("do not close the space"), "{e}");
        assert!(s.model.interiors()[0].openings.len() == 2 && s.design.as_deref().unwrap().body(&made).is_some());

        let r = s.execute("geometry.interior.delete", &json!({"name": "Air"})).unwrap();
        assert_eq!(r["stale_sets"], json!(["port", "wall"]), "{r}");
        assert!(s.design.as_deref().unwrap().body(&made).is_none() && s.model.elements().is_empty());
    }

    /// Replacing an interior clears the meshes of the cells it was cut into: they keep their names, and their faces are
    /// others (here the two openings trade theirs).
    #[test]
    fn a_replaced_interior_clears_the_meshes_of_its_cells() {
        let mut s = plate();
        let (body, rims) = rims(&s);
        let made = format!("{body}/Air");
        let air = |first: usize| json!({"name": "Air", "body": body, "openings": [{"face": rims[first]}, {"face": rims[1 - first]}]});
        s.execute("geometry.interior", &air(0)).unwrap();
        let middle = Plate::default().thickness / 2.0;
        s.execute("geometry.datum", &json!({"name": "Mid", "by": {"type": "offset", "plane": "xy", "offset": middle}})).unwrap();
        s.execute("geometry.partition", &json!({"name": "Half", "datum": "Mid", "bodies": [made]})).unwrap();
        let cells = |s: &Session| -> Vec<String> {
            let prefix = format!("{made}/");
            s.design.as_deref().unwrap().bodies.iter().map(|b| b.name.clone()).filter(|n| n.starts_with(&prefix)).collect()
        };
        let before = cells(&s);
        assert_eq!(before.len(), 2, "{before:?}");
        s.execute("mesh.tet.generate", &json!({"body": before[0], "size": 4})).unwrap();
        s.execute("mesh.tet.generate", &json!({"body": body, "size": 10})).unwrap();
        let plate = s.model.body_elements(&body).len();
        assert!(plate > 0 && !s.model.body_elements(&before[0]).is_empty());

        s.execute("geometry.interior", &air(1)).unwrap();
        assert_eq!(cells(&s), before);
        assert!(s.model.body_elements(&before[0]).is_empty());
        assert_eq!(s.model.body_elements(&body).len(), plate, "the solid keeps its mesh");
        // The partition stays, with no body to cut.
        let r = s.execute("geometry.interior.delete", &json!({"name": "Air"})).unwrap();
        assert!(r["warnings"].as_array().is_some_and(|w| w.len() == 1 && w[0].as_str().unwrap().starts_with("partition Half: no body")), "{r}");
    }

    /// Faces merged on an interior stay merged when it is made again, and the reply names them as a set takes them. A
    /// partition of the solid leaves the interior whole.
    #[test]
    fn an_interior_made_again_names_its_merged_faces() {
        let mut s = plate();
        let (body, rims) = rims(&s);
        let made = format!("{body}/Air");
        let p = json!({"name": "Air", "body": body, "openings": [{"face": rims[0]}, {"face": rims[1]}]});
        let r = s.execute("geometry.interior", &p).unwrap();
        let faces = json!([r["walls"][0], r["openings"][0]]);
        s.execute("geometry.faces.merge", &json!({"name": "End", "faces": faces})).unwrap();
        let r = s.execute("geometry.interior", &p).unwrap();
        assert_eq!(
            (&r["walls"], &r["openings"][0]),
            (&json!([{"body": made, "face": "merge:End"}]), &json!({"body": made, "face": "merge:End"})),
            "{r}"
        );
        s.execute("model.set.create", &json!({"name": "wall", "geometry": r["walls"]})).unwrap();

        let middle = Plate::default().thickness / 2.0;
        s.execute("geometry.datum", &json!({"name": "Mid", "by": {"type": "offset", "plane": "xy", "offset": middle}})).unwrap();
        s.execute("geometry.partition", &json!({"name": "Half", "datum": "Mid", "bodies": [body]})).unwrap();
        let design = s.design.as_deref().unwrap();
        assert!(design.body(&made).is_some() && design.body(&body).is_none(), "{:?}", design.bodies.iter().map(|b| &b.name).collect::<Vec<_>>());
    }

    /// A wall split, and a piece of it split again, is all its pieces in the reply.
    #[test]
    fn an_interior_made_again_names_the_pieces_of_its_split_wall() {
        let mut s = plate();
        let (body, rims) = rims(&s);
        let made = format!("{body}/Air");
        let p = json!({"name": "Air", "body": body, "openings": [{"face": rims[0]}, {"face": rims[1]}]});
        let mut face = s.execute("geometry.interior", &p).unwrap()["walls"][0].clone();
        for (name, share) in [("Low", 0.5), ("High", 0.75)] {
            let offset = Plate::default().thickness * share;
            s.execute("geometry.datum", &json!({"name": name, "by": {"type": "offset", "plane": "xy", "offset": offset}})).unwrap();
            s.execute("geometry.face.split", &json!({"name": name, "face": face, "datum": name})).unwrap();
            face = json!({"body": made, "face": format!("split:{name}:b")});
        }
        let r = s.execute("geometry.interior", &p).unwrap();
        let walls: Vec<_> = r["walls"].as_array().unwrap().iter().map(|w| w["face"].as_str().unwrap()).collect();
        assert_eq!(walls, ["split:Low:a", "split:High:a", "split:High:b"], "{r}");
        assert_eq!(r["openings"].as_array().unwrap().len(), 2, "{r}");
        s.execute("model.set.create", &json!({"name": "wall", "geometry": r["walls"]})).unwrap();
    }

    #[test]
    fn bad_interiors_are_refused() {
        let mut s = Session::default();
        assert!(s.execute("geometry.interior", &json!({"name": "Air", "body": "Plate"})).is_err(), "no design");
        let mut s = plate();
        let (body, rims) = rims(&s);
        for p in [
            json!({"name": "Air"}),
            json!({"name": "Air", "body": "nothing"}),
            json!({"name": "Air", "body": format!("{body}/not-a-body"), "openings": [{"face": rims[0]}, {"face": rims[1]}]}),
            json!({"name": "a", "body": body, "openings": [{"face": rims[0]}, {"face": rims[1]}]}),
            json!({"name": "Air", "body": body}),
            json!({"name": "Air", "body": body, "openings": [{}]}),
            json!({"name": "Air", "body": body, "openings": [{"face": rims[0], "edges": ["x"]}]}),
            json!({"name": "Air", "body": body, "openings": [{"edges": ["x"]}]}),
            json!({"name": "Air", "body": body, "openings": rims[0]}),
            json!({"name": "Air", "body": body, "openings": [{"face": rims[0]}, {"face": rims[1]}], "wall": rims[0]}),
        ] {
            assert!(s.execute("geometry.interior", &p).is_err(), "{p}");
        }
        assert!(s.model.interiors().is_empty() && s.design.as_deref().unwrap().bodies.len() == 1);
        assert!(s.execute("geometry.interior.delete", &json!({"name": "Air"})).is_err());
    }
}
