//! Export the placed CAD bodies, resolving geometry-bound set names before writing the file.

use std::collections::BTreeMap;
use std::path::Path;

use fieldcraft_geometry::{Design, StepBody, export_named_step};
use fieldcraft_io::roots::Access;
use fieldcraft_model::{Entity, Model};
use serde_json::{Value, json};

use super::names::{FaceNames, bodies_for};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const EXPORT: CommandSpec = CommandSpec {
    id: "geometry.export.step",
    label: "Export Named STEP",
    params: r#"{"path": "named.step"} — writes the current placed CAD bodies to a STEP file before or after meshing. Body and face references in model.set.create sets supply the solid and boundary names; every selected face receives the set name. Other bodies and faces keep their CAD names. Mesh, edge and vertex members, and the regions a load, boundary condition or section owns, do not supply names. A missing body or face or two different set names for the same entity stop the export. An existing CAD file is protected; choose a new STEP file name."#,
    form: Some(super::forms::EXPORT_STEP),
    kind: CommandKind::Session,
    requires: &[Requirement::Design],
    run: export,
};

#[derive(Default)]
struct SetNames<'a> {
    body: Option<&'a str>,
    faces: BTreeMap<u32, &'a str>,
}

fn conflict(body: &str, face: Option<&str>, first: &str, second: &str) -> EngineError {
    let entity = face.map_or_else(|| format!("body `{body}`"), |f| format!("face `{f}` of body `{body}`"));
    EngineError::Params(format!("sets `{first}` and `{second}` both name {entity}; STEP can store one name per entity"))
}

fn named_bodies<'a>(design: &'a Design, model: &'a Model) -> Result<Vec<StepBody<'a>>> {
    let mut resolved_bodies = BTreeMap::new();
    let mut face_names = BTreeMap::new();
    let mut by_body: BTreeMap<&str, SetNames<'_>> = BTreeMap::new();
    for (set, members) in model.sets() {
        // A region a load, boundary condition or section owns is not a named set: it supplies no
        // name, so it never clashes with a named set on the same face.
        if members.is_owned() {
            continue;
        }
        for reference in &members.geometry {
            if matches!(reference.entity, Entity::Edge(_) | Entity::Vertex(_)) {
                continue;
            }
            let bodies = resolved_bodies.entry(reference.body.as_str()).or_insert_with(|| bodies_for(design, &reference.body));
            if bodies.is_empty() {
                return Err(EngineError::Params(format!("set `{set}` refers to missing CAD body `{}`", reference.body)));
            }
            match &reference.entity {
                Entity::Body => {
                    for shape in bodies.iter().copied() {
                        let names = by_body.entry(&shape.name).or_default();
                        if let Some(first) = names.body.replace(set)
                            && first != set
                        {
                            return Err(conflict(&shape.name, None, first, set));
                        }
                    }
                }
                Entity::Face(face) => {
                    let mut found = false;
                    for shape in bodies.iter().copied() {
                        let faces = face_names.entry(shape.name.as_str()).or_insert_with(|| FaceNames::new(shape));
                        for index in faces.indices(reference) {
                            found = true;
                            let index = u32::try_from(index).map_err(|_| EngineError::Params(format!("too many faces in body `{}`", shape.name)))?;
                            if let Some(first) = by_body.entry(&shape.name).or_default().faces.insert(index, set)
                                && first != set
                            {
                                return Err(conflict(&shape.name, Some(face), first, set));
                            }
                        }
                    }
                    if !found {
                        return Err(EngineError::Params(format!("set `{set}` refers to missing face `{face}` of body `{}`", reference.body)));
                    }
                }
                Entity::Edge(_) | Entity::Vertex(_) => {}
            }
        }
    }
    Ok(design
        .bodies
        .iter()
        .map(|shape| {
            let names = by_body.remove(shape.name.as_str()).unwrap_or_default();
            StepBody { shape, name: names.body.unwrap_or(&shape.name), face_names: names.faces }
        })
        .collect())
}

fn export(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let path = super::file_param(s, p, "path", Access::Write)?;
    let target = Path::new(&path);
    if !target.extension().and_then(|e| e.to_str()).is_some_and(|e| e.eq_ignore_ascii_case("step") || e.eq_ignore_ascii_case("stp")) {
        return Err(EngineError::invalid("path", "choose a STEP file name ending in .step or .stp"));
    }
    let design = s.design.as_deref().ok_or_else(|| EngineError::Params("open a CAD design first".into()))?;
    let bodies = named_bodies(design, &s.model)?;
    let file_name = target.file_name().and_then(|name| name.to_str()).ok_or_else(|| EngineError::invalid("path", "choose a STEP file name"))?;
    let step = export_named_step(&bodies, file_name)?;
    fieldcraft_model::progress::check()?;
    fieldcraft_io::fs::write_output(target, step.as_bytes())?;
    Ok(json!({"path": path, "bodies": bodies.len(), "bytes": step.len()}))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn airbox() -> (crate::tests::TempDir, Session, std::path::PathBuf, Value) {
        let (dir, mut s) = super::super::geometry::tests::design(json!([
            {"command": "solid.box", "params": {"length": 5, "width": 4, "height": 3, "body_name": "Box"}}
        ]));
        let path = Path::new(s.sources.design.as_ref().unwrap().path()).with_file_name("named.step");
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        (dir, s, path, bodies[0]["faces"].clone())
    }

    #[test]
    fn exports_body_and_shared_boundary_set_names_without_a_mesh() {
        let (_dir, mut s, path, faces) = airbox();
        let refs: Vec<_> = faces.as_array().unwrap().iter().take(2).map(|f| json!({"body":"Box","face":f["name"]})).collect();
        s.execute("model.set.create", &json!({"name":"outer","geometry":refs})).unwrap();
        s.execute("model.set.create", &json!({"name":"air","geometry":[{"body":"Box"}]})).unwrap();
        let journal = s.journal.len();
        let reply = s.execute("geometry.export.step", &json!({"path":path})).unwrap();
        let step = std::fs::read_to_string(&path).unwrap();
        assert_eq!(reply["bytes"], step.len());
        assert_eq!(reply["bodies"], 1);
        assert_eq!(step.matches("ADVANCED_FACE('outer',").count(), 2);
        assert!(step.contains("MANIFOLD_SOLID_BREP('air',"));
        assert!(step.contains(&format!("ADVANCED_FACE('{}',", faces[2]["name"].as_str().unwrap())));
        assert_eq!(s.journal.len(), journal);
        assert!(s.execute("geometry.export.step", &json!({"path":path})).is_err());
        assert_eq!(std::fs::read_to_string(&path).unwrap(), step);
    }

    #[test]
    fn an_owned_region_on_a_named_face_supplies_no_second_name() {
        let (_dir, mut s, path, faces) = airbox();
        let face = json!({"body": "Box", "face": faces[0]["name"]});
        s.execute("model.set.create", &json!({"name": "end", "geometry": [face]})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "pin", "type": "fixed", "target": {"region": {"geometry": [face]}}})).unwrap();
        assert!(s.model.set("pin-region").is_some_and(fieldcraft_model::Set::is_owned));
        s.execute("geometry.export.step", &json!({"path": path})).unwrap();
        let step = std::fs::read_to_string(&path).unwrap();
        assert_eq!(step.matches("ADVANCED_FACE('end',").count(), 1);
        assert!(!step.contains("pin-region"));
    }

    #[test]
    fn original_body_and_face_sets_resolve_on_partition_cells() {
        let (_dir, mut s, path, _) = airbox();
        s.execute("geometry.datum", &json!({"name":"Mid","by":{"type":"offset","plane":"yz","offset":2.5}})).unwrap();
        let reply = s.execute("geometry.partition", &json!({"name":"Half","datum":"Mid"})).unwrap();
        assert_eq!(reply["cells"], json!(["Box/a", "Box/b"]));
        s.execute("model.set.create", &json!({"name":"air","geometry":[{"body":"Box"},{"body":"Box/a"}]})).unwrap();
        s.execute("model.set.create", &json!({"name":"interface","geometry":[{"body":"Box","face":"partition:Half:a"}]})).unwrap();

        let reply = s.execute("geometry.export.step", &json!({"path":path})).unwrap();
        let step = std::fs::read_to_string(path).unwrap();
        assert_eq!(reply["bodies"], 2);
        assert!(step.contains("FILE_NAME('named.step',"));
        assert_eq!(step.matches("MANIFOLD_SOLID_BREP('air',").count(), 2);
        assert_eq!(step.matches("ADVANCED_FACE('interface',").count(), 1);
    }

    #[test]
    fn model_check_and_step_export_agree_when_a_partition_cell_is_removed() {
        let (_dir, mut s, path, _) = airbox();
        s.execute("geometry.datum", &json!({"name":"Mid","by":{"type":"offset","plane":"yz","offset":2.5}})).unwrap();
        s.execute("geometry.partition", &json!({"name":"Half","datum":"Mid"})).unwrap();
        s.execute("model.set.create", &json!({"name":"cell","geometry":[{"body":"Box"},{"body":"Box/a"}]})).unwrap();
        let cell = s.design.as_deref().unwrap().body("Box/a").unwrap();
        let edge = cell.edges().unwrap().into_iter().next().unwrap().name;
        let vertex = cell.vertices().unwrap().into_iter().next().unwrap().name;
        s.execute("model.set.create", &json!({"name":"edge","geometry":[{"body":"Box/a","edge":edge}]})).unwrap();
        s.execute("model.set.create", &json!({"name":"vertex","geometry":[{"body":"Box/a","vertex":vertex}]})).unwrap();

        let check = s.execute("model.check", &json!({})).unwrap();
        let is_missing_cell = |d: &Value| d["message"].as_str().is_some_and(|message| message.contains("no longer has partition cell"));
        assert!(!check["diagnostics"].as_array().unwrap().iter().any(is_missing_cell));
        let reply = s.execute("geometry.export.step", &json!({"path":path.with_file_name("partitioned.step")})).unwrap();
        assert_eq!(reply["bodies"], 2);

        s.execute("geometry.partition.suppress", &json!({"name":"Half"})).unwrap();
        s.execute("model.set.create", &json!({"name":"mesh_only","geometry":[{"body":"Box/imported"}]})).unwrap();
        let check = s.execute("model.check", &json!({})).unwrap();
        let missing: Vec<_> = check["diagnostics"].as_array().unwrap().iter().filter(|d| is_missing_cell(d)).collect();
        assert_eq!(check["ready"], false);
        assert_eq!(missing.len(), 3, "{check}");
        for (diagnostic, subject) in missing.into_iter().zip(["set `cell`", "set `edge`", "set `vertex`"]) {
            assert_eq!(diagnostic["severity"], "error");
            assert_eq!(diagnostic["subject"], subject);
            assert!(diagnostic["message"].as_str().unwrap().contains("`Box/a`"));
        }

        let error = s.execute("geometry.export.step", &json!({"path":path})).unwrap_err().to_string();
        assert!(error.contains("missing CAD body `Box/a`"), "{error}");
        assert!(!path.exists());

        // A same-named imported surface can supply analysis geometry. STEP still needs the CAD body.
        let surface = path.with_extension("obj");
        std::fs::write(&surface, "o Box/a\nv 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n").unwrap();
        let reply = s.execute("geometry.import.mesh", &json!({"path":surface})).unwrap();
        assert_eq!(reply["surfaces"][0]["name"], "Box/a");
        let check = s.execute("model.check", &json!({})).unwrap();
        let missing: Vec<_> = check["diagnostics"].as_array().unwrap().iter().filter(|d| is_missing_cell(d)).map(|d| &d["subject"]).collect();
        assert_eq!(missing, [&json!("set `edge`"), &json!("set `vertex`")], "{check}");
        let error = s.execute("geometry.export.step", &json!({"path":path})).unwrap_err().to_string();
        assert!(error.contains("missing CAD body `Box/a`"), "{error}");
        assert!(!path.exists());
    }

    #[test]
    fn a_set_on_a_merged_face_member_names_the_whole_boundary() {
        let (_dir, mut s, path, faces) = airbox();
        let refs: Vec<_> = faces.as_array().unwrap().iter().map(|f| json!({"body":"Box","face":f["name"]})).collect();
        s.execute("model.set.create", &json!({"name":"outer","geometry":[refs[0]]})).unwrap();
        s.execute("geometry.faces.merge", &json!({"name":"Enclosure","faces":refs})).unwrap();

        s.execute("model.set.create", &json!({"name":"conflict","geometry":[refs[1]]})).unwrap();
        let error = s.execute("geometry.export.step", &json!({"path":path})).unwrap_err().to_string();
        assert!(error.contains("both name face"), "{error}");
        assert!(!path.exists());
        s.execute("model.set.delete", &json!({"name":"conflict"})).unwrap();

        s.execute("geometry.export.step", &json!({"path":path})).unwrap();
        let step = std::fs::read_to_string(path).unwrap();
        assert_eq!(step.matches("ADVANCED_FACE('outer',").count(), refs.len());
    }

    #[test]
    fn missing_or_conflicting_geometry_set_names_refuse_the_export() {
        let (_dir, mut s, path, faces) = airbox();
        let face = json!({"body":"Box","face":faces[0]["name"]});
        for (first, second, expected) in [
            (face.clone(), face, "both name face"),
            (json!({"body":"Box"}), json!({"body":"Box"}), "both name body"),
            (json!({"body":"Box"}), json!({"body":"gone"}), "missing CAD body"),
            (json!({"body":"Box"}), json!({"body":"Box","face":"gone"}), "missing face"),
        ] {
            s.execute("model.set.create", &json!({"name":"first","geometry":[first]})).unwrap();
            s.execute("model.set.create", &json!({"name":"second","geometry":[second]})).unwrap();
            let error = s.execute("geometry.export.step", &json!({"path":path})).unwrap_err().to_string();
            assert!(error.contains(expected), "{error}");
            assert!(!path.exists());
            for name in ["first", "second"] {
                s.execute("model.set.delete", &json!({"name":name})).unwrap();
            }
        }
    }
}
