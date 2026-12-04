//! Assembly part instance commands: listing placed SolidCraft occurrences / STEP instances
//! and creating geometry sets from them.

use fieldcraft_geometry::Design;
use fieldcraft_model::{Model, PartInstance};
use serde_json::{Value, json};

use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const LIST: CommandSpec = CommandSpec {
    id: "assembly.instance",
    label: "Instances",
    params: r#"{"component"?: "Block", "visible_only"?: false, "include_suppressed"?: true} — list part and sub-assembly instances placed from the open design's SolidCraft occurrences or STEP assembly, with each instance's unique `id`, `occurrence_path`, `name`, hierarchical `path`, `component`, `parent`, rigid `transform` (4×4 row-major, translations in the display length unit), `origin`, local `axes`, mapped `bodies`, and `visible`/`suppressed` state"#,
    form: Some(super::forms::ASSEMBLY_INSTANCE),
    kind: CommandKind::Model,
    requires: &[],
    run: list,
};

pub const SET: CommandSpec = CommandSpec {
    id: "assembly.instance.set",
    label: "Set from Instance",
    params: r#"{"name": "LeftBlock", "instance"?: "Block:1", "component"?: "Block", "include_children"?: true, "include_hidden"?: false} — create a named geometry set holding the active bodies of one instance (`instance`, by id, hierarchical path or unique display name; `include_children` includes descendant instances of a sub-assembly) or every active instance of a `component`. Hidden instances are left out unless `include_hidden` is true"#,
    form: Some(super::forms::ASSEMBLY_INSTANCE_SET),
    kind: CommandKind::Model,
    requires: &[],
    run: create_set,
};

/// Synchronise [`Model::instances`] from `design`.
///
/// When `in_geometry_frame` is true, translations stay in millimetres (the enclosing
/// `Frame::Geometry` execution converts them back to SI metres); otherwise they are converted
/// from millimetres into SI metres immediately.
pub(crate) fn sync_model_instances(model: &mut Model, design: &Design, in_geometry_frame: bool) -> Result<()> {
    let converted: Vec<PartInstance> = design
        .instances
        .iter()
        .cloned()
        .map(|mut inst| {
            if !in_geometry_frame {
                for idx in [3, 7, 11] {
                    inst.transform[idx] = crate::units::geometry_length(inst.transform[idx]);
                }
            }
            inst
        })
        .collect();
    model.set_instances(converted)?;
    Ok(())
}

fn opt_non_empty_str<'a>(p: &'a Value, key: &str) -> Result<Option<&'a str>> {
    match p.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::String(s)) if !s.trim().is_empty() => Ok(Some(s.as_str())),
        Some(_) => Err(EngineError::param(key, ProblemKind::NotAName)),
    }
}

fn opt_bool(p: &Value, key: &str, default: bool) -> Result<bool> {
    match p.get(key) {
        None | Some(Value::Null) => Ok(default),
        Some(Value::Bool(b)) => Ok(*b),
        Some(_) => Err(EngineError::param(key, ProblemKind::NotABool)),
    }
}

fn list(s: &mut Session, p: &Value) -> Result<Value> {
    let component = opt_non_empty_str(p, "component")?;
    let visible_only = opt_bool(p, "visible_only", false)?;
    let include_suppressed = opt_bool(p, "include_suppressed", true)?;

    let mut items = Vec::new();
    let mut active = 0usize;
    let mut suppressed = 0usize;
    for inst in s.model.instances() {
        if component.is_some_and(|c| inst.component != c) {
            continue;
        }
        if visible_only && !inst.visible {
            continue;
        }
        if !include_suppressed && inst.suppressed {
            continue;
        }
        if inst.suppressed {
            suppressed += 1;
        } else {
            active += 1;
        }
        items.push(json!({
            "id": inst.id,
            "occurrence_path": inst.occurrence_path,
            "name": inst.name,
            "path": inst.path,
            "component": inst.component,
            "parent": inst.parent,
            "origin": inst.origin(),
            "axes": inst.axes(),
            "transform": inst.transform,
            "bodies": inst.bodies,
            "visible": inst.visible,
            "suppressed": inst.suppressed,
        }));
    }
    Ok(json!({
        "count": items.len(),
        "active": active,
        "suppressed": suppressed,
        "instances": items,
    }))
}

fn create_set(s: &mut Session, p: &Value) -> Result<Value> {
    let set_name = super::name(p)?.to_string();
    let instance_key = opt_non_empty_str(p, "instance")?;
    let component_key = opt_non_empty_str(p, "component")?;
    let include_children = opt_bool(p, "include_children", true)?;
    let include_hidden = opt_bool(p, "include_hidden", false)?;

    match (instance_key, component_key) {
        (None, None) => return Err(EngineError::Params("give one of `instance` or `component`".into())),
        (Some(_), Some(_)) => return Err(EngineError::Params("give either `instance` or `component`, not both".into())),
        _ => {}
    }

    let (matched_ids, bodies, set) = if let Some(key) = instance_key {
        s.model.body_set_for_instance(key, include_children, include_hidden)?
    } else if let Some(comp) = component_key {
        s.model.body_set_for_component(comp, include_children, include_hidden).map_err(|e| match e {
            fieldcraft_model::Error::NotFound(_) => EngineError::Params(format!("no instances of component `{comp}`")),
            fieldcraft_model::Error::Invalid(msg) => EngineError::Params(msg),
            other => other.into(),
        })?
    } else {
        return Err(EngineError::Params("give one of `instance` or `component`".into()));
    };

    s.model.add_set(&set_name, set)?;
    Ok(json!({
        "name": set_name,
        "instances": matched_ids,
        "bodies": bodies,
    }))
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use crate::Session;

    #[test]
    fn assembly_instance_lists_and_maps_sets_with_display_units() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Block"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 2, "body_name": "B"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "Block", "translate": [100, 0, 0]}},
            {"command": "occurrence.ground", "params": {"occurrence": "Block:1", "grounded": false}},
            {"command": "occurrence.move", "params": {"occurrence": "Block:1", "axis": [0, 0, 1], "angle": "90 deg", "translate": [0, 50, 0]}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();

        // List in default mm-t-s-N-MPa units.
        let list = s.execute("assembly.instance", &json!({})).unwrap();
        assert_eq!(list["count"], json!(2), "{list}");
        assert_eq!(list["active"], json!(2));
        assert_eq!(list["suppressed"], json!(0));
        assert_eq!(list["units"]["length"], json!("mm"));
        let insts = list["instances"].as_array().unwrap();
        let b1 = insts.iter().find(|i| i["name"] == "Block:1").unwrap();
        let b2 = insts.iter().find(|i| i["name"] == "Block:2").unwrap();
        assert!((b1["origin"][1].as_f64().unwrap() - 50.0).abs() < 1e-6);
        assert!((b2["origin"][0].as_f64().unwrap() - 100.0).abs() < 1e-6);
        assert!((b2["transform"][3].as_f64().unwrap() - 100.0).abs() < 1e-6);
        assert_eq!(b1["bodies"], json!(["B"]));
        assert_eq!(b2["bodies"], json!(["B (Block:2)"]));

        // Display in metres converts origins & transform translations while keeping rotation axes.
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        let list_m = s.execute("assembly.instance", &json!({"component": "Block"})).unwrap();
        assert_eq!(list_m["units"]["length"], json!("m"));
        let b2_m = list_m["instances"].as_array().unwrap().iter().find(|i| i["name"] == "Block:2").unwrap();
        assert!((b2_m["origin"][0].as_f64().unwrap() - 0.1).abs() < 1e-9);
        assert!((b2_m["transform"][3].as_f64().unwrap() - 0.1).abs() < 1e-9);
        assert_eq!(b2_m["axes"], json!([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]));

        // Map sets by single instance and by component.
        let set1 = s.execute("assembly.instance.set", &json!({"name": "First", "instance": "Block:1"})).unwrap();
        assert_eq!(set1["bodies"], json!(["B"]));
        let set_all = s.execute("assembly.instance.set", &json!({"name": "AllBlocks", "component": "Block"})).unwrap();
        assert_eq!(set_all["bodies"], json!(["B", "B (Block:2)"]));

        // Mesh and resolve sets against the mesh.
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        s.execute("mesh.tet.generate", &json!({"size": 4.0})).unwrap();
        let r1 = s.execute("model.set.resolve", &json!({"name": "First"})).unwrap();
        let r_all = s.execute("model.set.resolve", &json!({"name": "AllBlocks"})).unwrap();
        assert!(r1["elements"]["count"].as_u64().unwrap() > 0);
        assert!(r_all["elements"]["count"].as_u64().unwrap() > r1["elements"]["count"].as_u64().unwrap());

        // geometry.bodies reports instance association for placed bodies.
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        assert_eq!(bodies[0]["instance"]["component"], json!("Block"));

        // Save and reopen `.fieldcraft` preserves instances even without design re-open,
        // and reopening with the design file keeps everything in sync.
        let dir = crate::tests::TempDir::new();
        let model_path = dir.path().join("asm.fieldcraft");
        s.execute("file.save_as", &json!({"path": model_path})).unwrap();
        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": model_path})).unwrap();
        let back = reopened.execute("assembly.instance", &json!({})).unwrap();
        assert_eq!(back["count"], json!(2));
    }

    #[test]
    fn assembly_instance_filters_hidden_and_suppressed_occurrences() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "PartA"}},
            {"command": "solid.box", "params": {"length": 6, "width": 6, "height": 6, "body_name": "A"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "PartA", "translate": [20, 0, 0]}},
            {"command": "component.create", "params": {"name": "PartB"}},
            {"command": "solid.box", "params": {"length": 6, "width": 6, "height": 6, "body_name": "B"}},
            {"command": "timeline.suppress", "params": {"feature": "Box2", "suppressed": true}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "browser.visibility", "params": {"paths": [[4]], "visible": false}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();

        let all = s.execute("assembly.instance", &json!({})).unwrap();
        assert_eq!(all["count"], json!(3));
        assert_eq!(all["active"], json!(2));
        assert_eq!(all["suppressed"], json!(1));

        let vis = s.execute("assembly.instance", &json!({"visible_only": true, "include_suppressed": false})).unwrap();
        assert_eq!(vis["count"], json!(1));
        assert_eq!(vis["instances"][0]["name"], json!("PartA:1"));

        // Hidden instance requires include_hidden: true to create a set.
        assert!(s.execute("assembly.instance.set", &json!({"name": "HiddenFail", "instance": "PartA:2"})).is_err());
        let ok = s.execute("assembly.instance.set", &json!({"name": "HiddenOk", "instance": "PartA:2", "include_hidden": true})).unwrap();
        assert_eq!(ok["bodies"], json!(["A (PartA:2)"]));
    }

    #[test]
    fn assembly_instance_set_component_respects_include_children() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "SubAsm"}},
            {"command": "solid.box", "params": {"length": 4, "width": 4, "height": 4, "body_name": "Frame"}},
            {"command": "component.create", "params": {"name": "Pin", "parent": "SubAsm"}},
            {"command": "solid.box", "params": {"length": 2, "width": 2, "height": 6, "body_name": "Pin"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "SubAsm", "translate": [20, 0, 0]}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();

        let shallow = s.execute("assembly.instance.set", &json!({"name": "FramesOnly", "component": "SubAsm", "include_children": false})).unwrap();
        assert_eq!(shallow["bodies"], json!(["Frame", "Frame (SubAsm:2)"]));

        let deep = s.execute("assembly.instance.set", &json!({"name": "WithPins", "component": "SubAsm", "include_children": true})).unwrap();
        assert_eq!(deep["bodies"].as_array().unwrap().len(), 4);
    }

    #[test]
    fn schema_instance_names_fall_back_to_id_when_path_is_shadowed() {
        let make = |id: &str, name: &str, path: &str| fieldcraft_model::PartInstance {
            id: id.into(),
            occurrence_path: vec![1],
            name: name.into(),
            path: path.into(),
            component: "Part".into(),
            parent: None,
            transform: fieldcraft_model::PartInstance::IDENTITY_TRANSFORM,
            bodies: Vec::new(),
            visible: true,
            suppressed: false,
        };
        let mut s = Session::default();
        s.model.set_instances(vec![make("Shared", "First:1", "Alpha"), make("2", "Second:1", "Shared")]).unwrap();

        let names = s.names(crate::schema::Collection::Instance);
        assert_eq!(names, vec!["Alpha", "2"]);
        assert_eq!(s.model.instance(&names[0]).unwrap().id, "Shared");
        assert_eq!(s.model.instance(&names[1]).unwrap().id, "2");
    }

    /// A STEP pair with the first product mirrored.
    fn mirrored_pair_step() -> Vec<u8> {
        let bytes = fieldcraft_geometry::sample::step_assembly(10.0).unwrap();
        let text = String::from_utf8(bytes).unwrap();
        let pt = text.lines().find(|l| l.contains("CARTESIAN_POINT(")).unwrap().split_once('=').unwrap().0.trim();
        let start = text.find("ITEM_DEFINED_TRANSFORMATION(").unwrap();
        let end = text[start..].find(");").unwrap() + start + 2;
        format!("{}CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,$,{pt},-1.,$);{}", &text[..start], &text[end..]).into_bytes()
    }

    /// A mirrored occurrence is left out with a warning; the rigid one stays and resolves to a set.
    #[test]
    fn mixed_step_assembly_keeps_rigid_instances_and_warns_for_mirrored() {
        let dir = crate::tests::TempDir::new();
        let path = dir.path().join("mirrored.step");
        std::fs::write(&path, mirrored_pair_step()).unwrap();

        let mut s = Session::default();
        let reply = s.execute("geometry.open", &json!({"path": path})).unwrap();
        let warnings = reply["warnings"].as_array().unwrap();
        assert_eq!(warnings.iter().filter(|w| w.as_str().is_some_and(|m| m.contains("are not instances"))).count(), 1, "{warnings:?}");
        assert!(!warnings.iter().any(|w| w.as_str().is_some_and(|m| m.contains("could not be synced"))), "{warnings:?}");

        let list = s.execute("assembly.instance", &json!({})).unwrap();
        assert_eq!(list["count"], json!(1), "{list}");
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        let owned: Vec<&serde_json::Value> = bodies.as_array().unwrap().iter().filter(|b| b.get("instance").is_some()).collect();
        assert_eq!(owned.len(), 1, "{bodies}");
        let name = owned[0]["name"].as_str().unwrap();
        let id = owned[0]["instance"]["id"].as_str().unwrap();
        let set = s.execute("assembly.instance.set", &json!({"name": "Kept", "instance": id})).unwrap();
        assert_eq!(set["bodies"], json!([name]));
    }

    /// A partition recut of a STEP assembly with a mirrored product succeeds.
    #[test]
    fn mirrored_step_assembly_recuts_after_a_partition() {
        let dir = crate::tests::TempDir::new();
        let path = dir.path().join("mirrored.step");
        std::fs::write(&path, mirrored_pair_step()).unwrap();

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        s.execute("geometry.datum", &json!({"name": "Mid", "by": {"type": "offset", "plane": "xy", "offset": 2}})).unwrap();
        s.execute("geometry.partition", &json!({"name": "Half", "datum": "Mid"})).unwrap();
        assert_eq!(s.execute("assembly.instance", &json!({})).unwrap()["count"], json!(1));
    }

    /// Reopening a model whose stored instances differ from the design's marks it unsaved.
    #[test]
    fn reopen_marks_model_dirty_when_instances_were_replaced() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Block"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 2, "body_name": "B"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "Block", "translate": [100, 0, 0]}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let (_dir, design_path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": design_path})).unwrap();
        let dir = crate::tests::TempDir::new();
        let model_path = dir.path().join("asm.fieldcraft");
        s.execute("file.save_as", &json!({"path": model_path})).unwrap();

        // The stored instances agree with the design: nothing to save.
        let mut same = Session::default();
        same.execute("file.open", &json!({"path": model_path})).unwrap();
        assert_eq!(same.saved_revision, Some(same.revision));

        // Stored instances that differ are replaced from the design, which is a change.
        let kept: Vec<_> = s.model.instances().iter().take(1).cloned().collect();
        s.model.set_instances(kept).unwrap();
        let stale_path = dir.path().join("stale.fieldcraft");
        s.execute("file.save_as", &json!({"path": stale_path})).unwrap();
        let mut changed = Session::default();
        changed.execute("file.open", &json!({"path": stale_path})).unwrap();
        assert_eq!(changed.model.instances().len(), 2);
        assert_ne!(changed.saved_revision, Some(changed.revision));
    }
}
