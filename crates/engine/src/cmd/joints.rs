//! `model.connector.import`: import SolidCraft assembly joints from the open design as mechanical
//! connectors ([`Connector`], [`ReferencePoint`], [`Coupling`], [`Set`]).
//!
//! Supported SolidCraft joint kinds (`rigid`, `revolute`, `slider`, `ball`) become `Rigid`,
//! `Hinge`, `Slider`, and `Spherical` connectors in the local right-handed frame `[e1, e2, e3]`
//! resolved by SolidCraft (`e1 = axis_z`, `e2 = axis_x`), positioned at the resolved pivot in SI
//! metres, and coupled to the persistent target bodies/faces identified by occurrence path and
//! persistent face names.

use std::collections::BTreeSet;

use fieldcraft_geometry::{AssemblyJoint, AssemblyJointKind, AssemblyJointSide};
use fieldcraft_model::{
    Connector, ConnectorKind, Coupling, CouplingKind, Dofs, Entity, GeometryRef, MAX_NAME_LEN, Model, ReferencePoint, Set, Target, check_name,
    suggest_name,
};
use serde_json::{Value, json};

use super::opt;
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const CONNECTOR_IMPORT: CommandSpec = CommandSpec {
    id: "model.connector.import",
    label: "Import Joints",
    params: r#"{"prefix": "Asm" (optional name prefix for imported connectors, couplings, sets and reference points), "replace": false (true: update existing definitions with matching imported names)} — import active rigid, revolute (hinge), slider and ball (spherical) joints from the open SolidCraft assembly as mechanical connectors with coincident reference points and kinematic couplings on the persistent bodies or faces"#,
    form: Some(super::forms::CONNECTOR_IMPORT),
    kind: CommandKind::Model,
    requires: &[Requirement::Design],
    run: import,
};

/// Space reserved for disambiguation (`_999`) and the longest generated role suffix (`_set_a`, `_cpl_a`).
const MAX_DISAMBIGUATION_SUFFIX: usize = "_999".len();
const MAX_ROLE_SUFFIX: usize = "_set_a".len();
const MAX_STEM_LEN: usize = MAX_NAME_LEN - MAX_DISAMBIGUATION_SUFFIX - MAX_ROLE_SUFFIX;

fn import(s: &mut Session, p: &Value) -> Result<Value> {
    let prefix = match opt::<Option<String>>(p, "prefix")?.flatten() {
        Some(raw) if raw.is_empty() => None,
        Some(raw) => {
            let trimmed = raw.trim();
            if trimmed.is_empty() {
                return Err(EngineError::invalid("prefix", "must not be blank"));
            }
            check_name("connector prefix", trimmed).map_err(|e| EngineError::invalid("prefix", e.to_string()))?;
            Some(trimmed.to_string())
        }
        None => None,
    };
    let replace = opt::<Option<bool>>(p, "replace")?.flatten().unwrap_or(false);

    let Some(design) = s.design.as_deref() else {
        return Err(EngineError::Params("open a design first (geometry.open)".into()));
    };
    let report = design.assembly_joints()?;

    let mut next = s.model.clone();
    let mut warnings = report.warnings;
    let mut used_stems = BTreeSet::new();
    let mut imported = Vec::with_capacity(report.joints.len());

    for joint in &report.joints {
        let refs_a = side_refs(&joint.first)?;
        let refs_b = side_refs(&joint.second)?;
        if (refs_a.is_empty() && refs_b.is_empty()) || same_targets(&refs_a, &refs_b) {
            warnings.push(format!("joint `{}` ({}) attaches both sides to the same target; skipped", joint.name, joint.id));
            continue;
        }

        let stem = allocate_stem(&next, &mut used_stems, prefix.as_deref(), joint, replace)?;
        let pivot = crate::units::geometry_point(joint.pivot_mm);
        let kind = map_connector_kind(joint.kind);
        let is_grounded = refs_a.is_empty() || refs_b.is_empty();

        let conn = if !is_grounded {
            let rp_a = install_side(&mut next, &stem, "a", pivot, refs_a, replace)?;
            let rp_b = install_side(&mut next, &stem, "b", pivot, refs_b, replace)?;
            Connector {
                kind,
                first: Target::ReferencePoint(rp_a),
                second: Some(Target::ReferencePoint(rp_b)),
                axis: Some(joint.axis_z),
                axis2: Some(joint.axis_x),
                stiffness: None,
                damping: None,
            }
        } else {
            let primary_refs = if !refs_a.is_empty() { refs_a } else { refs_b };
            let rp_a = install_side(&mut next, &stem, "a", pivot, primary_refs, replace)?;
            Connector {
                kind,
                first: Target::ReferencePoint(rp_a),
                second: None,
                axis: Some(joint.axis_z),
                axis2: Some(joint.axis_x),
                stiffness: None,
                damping: None,
            }
        };

        let replaces_side_b =
            next.connector(&stem).is_some_and(|c| matches!(&c.second, Some(Target::ReferencePoint(rp)) if rp == &format!("{stem}_rp_b")));
        if replace && next.connector(&stem).is_some() {
            next.replace_connector(&stem, conn)?;
        } else {
            next.add_connector(&stem, conn)?;
        }

        if replace && is_grounded && replaces_side_b {
            cleanup_unused_side(&mut next, &stem, "b")?;
        }

        imported.push(json!({
            "name": stem,
            "joint_id": joint.id,
            "kind": connector_kind_name(kind),
            "pivot": pivot,
            "axis": joint.axis_z,
            "axis2": joint.axis_x,
            "first": side_json(&joint.first),
            "second": side_json(&joint.second),
        }));
    }

    s.model = next;
    Ok(json!({
        "imported": imported.len(),
        "skipped_suppressed": report.skipped_suppressed,
        "omitted_rigid_groups": report.omitted_rigid_groups,
        "omitted_motion_links": report.omitted_motion_links,
        "omitted_grounded_occurrences": report.omitted_grounded_occurrences,
        "warnings": warnings,
        "connectors": imported,
    }))
}

fn map_connector_kind(kind: AssemblyJointKind) -> ConnectorKind {
    match kind {
        AssemblyJointKind::Rigid => ConnectorKind::Rigid,
        AssemblyJointKind::Revolute => ConnectorKind::Hinge,
        AssemblyJointKind::Slider => ConnectorKind::Slider,
        AssemblyJointKind::Ball => ConnectorKind::Spherical,
    }
}

fn connector_kind_name(kind: ConnectorKind) -> &'static str {
    match kind {
        ConnectorKind::Rigid => "rigid",
        ConnectorKind::Hinge => "hinge",
        ConnectorKind::Slider => "slider",
        ConnectorKind::Cylindrical => "cylindrical",
        ConnectorKind::Spherical => "spherical",
        ConnectorKind::Planar => "planar",
        ConnectorKind::Bushing => "bushing",
    }
}

fn side_refs(side: &AssemblyJointSide) -> Result<Vec<GeometryRef>> {
    match side {
        AssemblyJointSide::Ground => Ok(Vec::new()),
        AssemblyJointSide::Bodies { bodies, faces, .. } => {
            if !faces.is_empty() {
                Ok(faces.iter().map(|(body, face)| GeometryRef::face(body.clone(), face.clone())).collect::<fieldcraft_model::Result<Vec<_>>>()?)
            } else {
                Ok(bodies.iter().map(|body| GeometryRef::body(body.clone())).collect::<fieldcraft_model::Result<Vec<_>>>()?)
            }
        }
    }
}

fn same_targets(a: &[GeometryRef], b: &[GeometryRef]) -> bool {
    let sort = |refs: &[GeometryRef]| {
        let mut items: Vec<(String, Option<String>)> = refs
            .iter()
            .map(|r| {
                let face = match &r.entity {
                    Entity::Face(f) => Some(f.clone()),
                    Entity::Edge(e) => Some(format!("edge:{e}")),
                    Entity::Vertex(v) => Some(format!("vertex:{v}")),
                    Entity::Body => None,
                };
                (r.body.clone(), face)
            })
            .collect();
        items.sort();
        items.dedup();
        items
    };
    !a.is_empty() && sort(a) == sort(b)
}

fn allocate_stem(model: &Model, used_stems: &mut BTreeSet<String>, prefix: Option<&str>, joint: &AssemblyJoint, replace: bool) -> Result<String> {
    let raw = match prefix {
        Some(pfx) => format!("{pfx}_{}", joint.name),
        None => joint.name.clone(),
    };
    let mut base = suggest_name(&raw).unwrap_or_else(|| format!("joint_{}", joint.id));
    if base.len() > MAX_STEM_LEN {
        base.truncate(MAX_STEM_LEN);
    }

    let names_free = |stem: &str| {
        if used_stems.contains(stem) {
            return false;
        }
        if replace {
            return true;
        }
        let candidates = [
            stem.to_string(),
            format!("{stem}_set_a"),
            format!("{stem}_rp_a"),
            format!("{stem}_cpl_a"),
            format!("{stem}_set_b"),
            format!("{stem}_rp_b"),
            format!("{stem}_cpl_b"),
        ];
        !candidates
            .iter()
            .any(|n| model.connector(n).is_some() || model.coupling(n).is_some() || model.reference_point(n).is_some() || model.set(n).is_some())
    };

    if names_free(&base) {
        used_stems.insert(base.clone());
        return Ok(base);
    }
    let max_attempts =
        model.connectors().len() + model.couplings().len() + model.reference_points().len() + model.sets().len() + used_stems.len() + 2;
    for k in 0..max_attempts {
        let n = k + 2;
        let suffix = format!("_{n}");
        let max_base = MAX_NAME_LEN.saturating_sub(MAX_ROLE_SUFFIX + suffix.len());
        let stem_base = if base.len() > max_base { &base[..max_base] } else { base.as_str() };
        let candidate = format!("{stem_base}{suffix}");
        if names_free(&candidate) {
            used_stems.insert(candidate.clone());
            return Ok(candidate);
        }
    }
    Err(EngineError::Params(format!("cannot find a free connector name derived from `{base}`")))
}

fn install_side(model: &mut Model, stem: &str, tag: &str, pivot: [f64; 3], refs: Vec<GeometryRef>, replace: bool) -> Result<String> {
    let set_name = format!("{stem}_set_{tag}");
    let rp_name = format!("{stem}_rp_{tag}");
    let cpl_name = format!("{stem}_cpl_{tag}");

    let set = Set::of_geometry(refs).normalized()?;
    if replace && model.set(&set_name).is_some() {
        model.replace_set(&set_name, set)?;
    } else {
        model.add_set(&set_name, set)?;
    }

    let rp = ReferencePoint { xyz: pivot, label: 0 };
    if replace && model.reference_point(&rp_name).is_some() {
        model.replace_reference_point(&rp_name, rp)?;
    } else {
        model.add_reference_point(&rp_name, rp)?;
    }

    let coupling = Coupling { reference_point: rp_name.clone(), set: set_name.clone(), kind: CouplingKind::Kinematic, dofs: Dofs::all() };
    if replace && model.coupling(&cpl_name).is_some() {
        model.replace_coupling(&cpl_name, coupling)?;
    } else {
        model.add_coupling(&cpl_name, coupling)?;
    }

    Ok(rp_name)
}

fn ignore_not_found(r: fieldcraft_model::Result<()>) -> Result<()> {
    match r {
        Ok(()) | Err(fieldcraft_model::Error::NotFound(_)) => Ok(()),
        Err(e) => Err(e.into()),
    }
}

fn cleanup_unused_side(model: &mut Model, stem: &str, tag: &str) -> Result<()> {
    let cpl_name = format!("{stem}_cpl_{tag}");
    let rp_name = format!("{stem}_rp_{tag}");
    let set_name = format!("{stem}_set_{tag}");
    ignore_not_found(model.remove_coupling(&cpl_name))?;
    ignore_not_found(model.remove_reference_point(&rp_name))?;
    ignore_not_found(model.remove_set(&set_name))
}

fn side_json(side: &AssemblyJointSide) -> Value {
    match side {
        AssemblyJointSide::Ground => Value::Null,
        AssemblyJointSide::Bodies { instance_id, bodies, faces } => json!({
            "instance": instance_id,
            "bodies": bodies,
            "faces": faces,
        }),
    }
}

#[cfg(test)]
mod tests {
    use fieldcraft_geometry::sample::{Plate, plate_design};
    use serde_json::json;

    use crate::Session;
    use crate::tests::design_file;

    #[test]
    fn imports_assembly_joints_with_exact_frames_and_persistent_ids() {
        // Multi-component assembly with grounded `Base:1`, moved `Arm:1` and `Arm:2` (two copies of
        // the same component), ungrounded cylindrical `Pin:1`, revolute + slider + ball (grounded)
        // joints, plus an unsupported planar joint that must emit a named warning and be skipped.
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Base"}},
            {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "corner": [0, 0, 0], "body_name": "BaseBody"}},
            {"command": "occurrence.ground", "params": {"occurrence": "Base:1", "grounded": true}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "component.create", "params": {"name": "Arm"}},
            {"command": "solid.box", "params": {"length": 20, "width": 6, "height": 4, "corner": [0, 0, 0], "body_name": "ArmBody"}},
            {"command": "occurrence.ground", "params": {"occurrence": "Arm:1", "grounded": false}},
            {"command": "occurrence.move", "params": {"occurrence": "Arm:1", "translate": [30, 0, 0]}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "Arm", "translate": [60, 0, 0]}},
            {"command": "occurrence.ground", "params": {"occurrence": "Arm:2", "grounded": false}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "component.create", "params": {"name": "Pin"}},
            {"command": "solid.cylinder", "params": {"radius": 2, "height": 8, "base": [0, 0, 0], "axis": "Z", "body_name": "PinBody"}},
            {"command": "occurrence.ground", "params": {"occurrence": "Pin:1", "grounded": false}},
            {"command": "occurrence.move", "params": {"occurrence": "Pin:1", "translate": [100, 0, 0]}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "component.create", "params": {"name": "Extra"}},
            {"command": "solid.box", "params": {"length": 4, "width": 4, "height": 4, "corner": [0, 0, 0], "body_name": "ExtraBody"}},
            {"command": "occurrence.ground", "params": {"occurrence": "Extra:1", "grounded": false}},
            {"command": "occurrence.move", "params": {"occurrence": "Extra:1", "translate": [150, 0, 0]}},
            {"command": "joint.create", "params": {"type": "revolute", "name": "Hinge", "a": {"occurrence": "Base:1", "face": [5, 5, 10]}, "b": {"occurrence": "Arm:1", "face": [40, 3, 0]}}},
            {"command": "joint.create", "params": {"type": "slider", "name": "Slide", "a": {"occurrence": "Base:1", "face": [5, 5, 0]}, "b": {"occurrence": "Arm:2", "face": [100, 3, 0]}}},
            {"command": "joint.create", "params": {"type": "ball", "name": "PinGround", "a": {"occurrence": "Pin:1", "circle": [100, 0, 8]}, "b": {"occurrence": "root", "point": [10, 20, 30]}}},
            {"command": "joint.create", "params": {"type": "planar", "name": "SlidePlane", "a": {"occurrence": "Base:1", "face": [10, 5, 5]}, "b": {"occurrence": "Extra:1", "face": [150, 2, 2]}}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let (_dir, path) = design_file(&bytes);

        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        s.execute("geometry.open", &json!({"path": path})).unwrap();

        let reply = s.execute("model.connector.import", &json!({})).unwrap();
        assert_eq!(reply["imported"], 3, "{reply}");
        assert_eq!(reply["omitted_grounded_occurrences"], 1, "{reply}");
        assert_eq!(reply["warnings"].as_array().unwrap().len(), 2, "{reply}");
        assert!(reply["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains("1 grounded occurrence")));
        assert!(reply["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains("SlidePlane")));

        let hinge = s.model.connector("Hinge").unwrap();
        assert_eq!(hinge.kind, fieldcraft_model::ConnectorKind::Hinge);
        assert!(hinge.second.is_some());

        let design = s.design.as_ref().unwrap();
        let base1 = design.instance("Base:1").unwrap();
        let arm1 = design.instance("Arm:1").unwrap();
        let arm2 = design.instance("Arm:2").unwrap();
        let pin1 = design.instance("Pin:1").unwrap();
        assert_ne!(arm1.id, arm2.id);

        let hinge_set_a = s.model.set("Hinge_set_a").unwrap();
        let hinge_set_b = s.model.set("Hinge_set_b").unwrap();
        assert!(hinge_set_a.geometry.iter().all(|g| base1.bodies.contains(&g.body) && matches!(g.entity, fieldcraft_model::Entity::Face(_))));
        assert!(hinge_set_b.geometry.iter().all(|g| arm1.bodies.contains(&g.body) && matches!(g.entity, fieldcraft_model::Entity::Face(_))));

        let slide_set_b = s.model.set("Slide_set_b").unwrap();
        assert!(slide_set_b.geometry.iter().all(|g| arm2.bodies.contains(&g.body) && matches!(g.entity, fieldcraft_model::Entity::Face(_))));

        // In SI metres: Base:1 top is (5, 5, 10) mm -> (0.005, 0.005, 0.01) m; axis +Z.
        let rp_hinge_a = s.model.reference_point("Hinge_rp_a").unwrap();
        let rp_hinge_b = s.model.reference_point("Hinge_rp_b").unwrap();
        assert_eq!(rp_hinge_a.xyz, rp_hinge_b.xyz);
        let close = |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-6);
        assert!(close(rp_hinge_a.xyz, [0.005, 0.005, 0.01]), "{:?}", rp_hinge_a.xyz);
        assert!(close(hinge.axis.unwrap(), [0.0, 0.0, 1.0]), "{:?}", hinge.axis);

        let slide = s.model.connector("Slide").unwrap();
        assert_eq!(slide.kind, fieldcraft_model::ConnectorKind::Slider);
        let rp_slide_a = s.model.reference_point("Slide_rp_a").unwrap();
        assert!(close(rp_slide_a.xyz, [0.005, 0.005, 0.0]), "{:?}", rp_slide_a.xyz);

        let ball = s.model.connector("PinGround").unwrap();
        assert_eq!(ball.kind, fieldcraft_model::ConnectorKind::Spherical);
        assert!(ball.second.is_none());
        let ball_set_a = s.model.set("PinGround_set_a").unwrap();
        assert!(ball_set_a.geometry.iter().all(|g| pin1.bodies.contains(&g.body) && matches!(g.entity, fieldcraft_model::Entity::Face(_))));
        let rp_ball_a = s.model.reference_point("PinGround_rp_a").unwrap();
        assert!(close(rp_ball_a.xyz, [0.01, 0.02, 0.03]), "{:?}", rp_ball_a.xyz);

        // Idempotent replace reuses the imported connector names and reference point node labels.
        let label_before = rp_hinge_a.label;
        let replaced = s.execute("model.connector.import", &json!({"replace": true})).unwrap();
        assert_eq!(replaced["imported"], 3);
        assert_eq!(s.model.reference_point("Hinge_rp_a").unwrap().label, label_before);

        // Importing with a prefix creates prefixed definitions alongside the existing ones.
        let prefixed = s.execute("model.connector.import", &json!({"prefix": "Asm"})).unwrap();
        assert_eq!(prefixed["imported"], 3);
        assert!(s.model.connector("Asm_Hinge").is_some());

        // Switching an imported joint from two-sided to grounded with replace=true refuses if its
        // unused side B reference point is still held by a boundary condition (never drops errors).
        s.execute("model.boundary_condition.create", &json!({"name": "HoldB", "type": "fixed", "target": {"reference_point": "Hinge_rp_b"}}))
            .unwrap();
        let grounded_bytes = fieldcraft_geometry::mutate_doc_for_tests(&bytes, |doc| {
            let grounded_b = doc.assembly.joints.iter().find(|j| j.name == "PinGround").unwrap().b.clone();
            let hinge = doc.assembly.joints.iter_mut().find(|j| j.name == "Hinge").unwrap();
            hinge.b = grounded_b;
        })
        .unwrap();
        std::fs::write(&path, grounded_bytes).unwrap();
        s.execute("geometry.open", &json!({"path": path, "model": "keep"})).unwrap();
        assert!(s.execute("model.connector.import", &json!({"replace": true})).is_err());
        assert!(s.model.coupling("Hinge_cpl_b").is_some());

        // Replacing an already-grounded connector must not delete unrelated `{stem}_rp_b` definitions
        // that the replaced connector never owned as its second target.
        s.execute("model.reference_point.create", &json!({"name": "PinGround_rp_b", "xyz": [1.0, 2.0, 3.0]})).unwrap();
        s.execute("model.boundary_condition.delete", &json!({"name": "HoldB"})).unwrap();
        let rep_keep = s.execute("model.connector.import", &json!({"replace": true})).unwrap();
        assert_eq!(rep_keep["imported"], 3);
        assert!(s.model.reference_point("PinGround_rp_b").is_some(), "unrelated PinGround_rp_b must not be deleted");
        assert!(s.model.reference_point("Hinge_rp_b").is_none(), "replaced two-sided Hinge_rp_b is cleaned up");
    }

    #[test]
    fn hostile_parameters_do_not_mutate_model() {
        let (_dir, path) = design_file(&plate_design(&Plate::default()).unwrap());
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let before = s.model.clone();

        for bad in [
            json!({"prefix": 123}),
            json!({"prefix": "  "}),
            json!({"prefix": "-bad"}),
            json!({"prefix": "has space"}),
            json!({"replace": "yes"}),
            json!({"replace": 1}),
            json!({"unknown": true}),
        ] {
            assert!(s.execute("model.connector.import", &bad).is_err(), "{bad}");
            assert_eq!(s.model, before, "{bad}");
        }
    }
}
