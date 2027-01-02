//! Assembly part instance commands: listing placed SolidCraft occurrences / STEP instances
//! and creating geometry sets from them.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::Arc;

use fieldcraft_geometry::Design;
use fieldcraft_model::{
    BoundaryCondition, InitialField, InstanceMove, Load, Model, MovedWorldItem, PartInstance, SectionKind, Symmetry, compose_transform,
    invert_rigid_transform, rigid_delta, rotate_connector_axes, rotate_symmetric_tensor_with, transform_point_with, transform_vector_with,
};
use serde_json::{Value, json};

use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, MeshBodyBase, Result, Session, WorldBaseValue, WorldItemBase};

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

pub const RENAME: CommandSpec = CommandSpec {
    id: "assembly.instance.rename",
    label: "Rename Instance",
    params: r#"{"instance"?: "Jaw:2", "component"?: "Jaw", "to": "Left jaw"} — give exactly one of `instance` (by id, hierarchical path or unique display name) or `component`. An instance's display name (and the hierarchical `path` of it and its descendants) becomes `to`; its id never changes, so sets made from it keep working. A component is renamed on every instance placed from it. `to` is refused when empty, too long, holding a control character (or `/` for an instance), or already used by another instance (or component)"#,
    form: Some(super::forms::ASSEMBLY_INSTANCE_RENAME),
    kind: CommandKind::Model,
    requires: &[],
    run: rename,
};

pub const MOVE: CommandSpec = CommandSpec {
    id: "assembly.instance.move",
    label: "Move Instance",
    params: r#"{"instance": "Arm:1", "translate"?: [dx, dy, dz], "origin"?: [ox, oy, oz], "axis"?: [ax, ay, az], "angle"?: 30, "from"?: "current" | "initial", "transform"?: [16 numbers], "reset"?: false} — move or rotate a part or sub-assembly instance (and its children) rigidly without reopening the design, keeping geometry sets, isotropic materials, sections, contacts, initial temperatures and steps intact while rigidly transforming exclusive mesh nodes, reference points, section and per-element beam orientations, connectors whose ends move together, point-mass inertia tensors, initial stresses, cylindrical/symmetry supports and bearing/remote/set-scoped centrifugal loads. `transform` (4×4 row-major rigid world matrix) and `reset` are each mutually exclusive with `translate`, `origin`, `axis`, `angle` and `from`. Refused by name when a moved body shares mesh nodes or world-frame definitions with unmoved geometry or another motion, touches a grounded or single-side connector, rotates an orthotropic material, or is referenced by a cyclic symmetry. Replies `instance`, `name`, `path`, `moved_instances`, `moved_bodies`, `moved_nodes`, `changed`, `origin`, `axes` and `transform`"#,
    form: Some(super::forms::ASSEMBLY_INSTANCE_MOVE),
    kind: CommandKind::Model,
    requires: &[],
    run: move_instance,
};

/// Synchronise [`Model::instances`] from `design`. An instance the model already holds (same id)
/// keeps the model's names (`name`, `path`, `component`) and any placement moved with
/// `assembly.instance.move`.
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
    let stored: std::collections::HashMap<&str, &PartInstance> = model.instances().iter().map(|i| (i.id.as_str(), i)).collect();
    let merged: Vec<PartInstance> = converted
        .into_iter()
        .map(|inst| match stored.get(inst.id.as_str()) {
            Some(kept) => {
                let (transform, initial_transform) = match kept.initial_transform {
                    Some(kept_init) if kept_init == inst.transform => (kept.transform, Some(kept_init)),
                    Some(kept_init) => {
                        let delta = compose_transform(&kept.transform, &invert_rigid_transform(&kept_init));
                        (compose_transform(&delta, &inst.transform), Some(inst.transform))
                    }
                    None => (inst.transform, None),
                };
                PartInstance {
                    name: kept.name.clone(),
                    path: kept.path.clone(),
                    component: kept.component.clone(),
                    transform,
                    initial_transform,
                    ..inst
                }
            }
            None => inst,
        })
        .collect();
    model.set_instances(merged)?;
    Ok(())
}

/// Synchronise [`Model::instances`] from `design` and apply any saved `assembly.instance.move`
/// placements onto `design` so the model and design stay aligned after reopen or recut. On an
/// error `design` is as it was, so a caller can still open it.
pub(crate) fn reconcile_instances_and_design(model: &mut Model, design: &mut Design, in_geometry_frame: bool) -> Result<()> {
    sync_model_instances(model, design, in_geometry_frame)?;
    if model.instances().iter().any(|i| i.initial_transform.is_some()) {
        let mm = instances_in_mm(model, in_geometry_frame);
        *design = design.with_instance_transforms(&mm)?;
    }
    Ok(())
}

fn instances_in_mm(model: &Model, in_geometry_frame: bool) -> Vec<PartInstance> {
    model
        .instances()
        .iter()
        .cloned()
        .map(|mut inst| {
            if !in_geometry_frame {
                for idx in [3, 7, 11] {
                    inst.transform[idx] = crate::units::to_geometry_length(inst.transform[idx]);
                    if let Some(init) = &mut inst.initial_transform {
                        init[idx] = crate::units::to_geometry_length(init[idx]);
                    }
                }
            }
            inst
        })
        .collect()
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

fn rename(s: &mut Session, p: &Value) -> Result<Value> {
    let to = match p.get("to") {
        Some(Value::String(t)) => t.as_str(),
        None | Some(Value::Null) => return Err(EngineError::param("to", ProblemKind::Required)),
        Some(_) => return Err(EngineError::param("to", ProblemKind::NotAName)),
    };
    match (opt_non_empty_str(p, "instance")?, opt_non_empty_str(p, "component")?) {
        (None, None) => Err(EngineError::Params("give one of `instance` or `component`".into())),
        (Some(_), Some(_)) => Err(EngineError::Params("give either `instance` or `component`, not both".into())),
        (Some(key), None) => {
            let id = s.model.instance(key).map(|i| i.id.clone());
            s.model.rename_instance(key, to)?;
            Ok(json!({"instance": id, "name": to}))
        }
        (None, Some(from)) => {
            s.model.rename_component(from, to)?;
            Ok(json!({"component": to}))
        }
    }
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

fn opt_vec3(p: &Value, key: &str, default: [f64; 3]) -> Result<(bool, [f64; 3])> {
    match p.get(key) {
        None | Some(Value::Null) => Ok((false, default)),
        Some(Value::Array(a)) if a.len() == 3 => {
            let mut out = [0.0; 3];
            for (slot, item) in out.iter_mut().zip(a) {
                let Some(v) = item.as_f64().filter(|x| x.is_finite()) else {
                    return Err(EngineError::param(key, ProblemKind::NotAVector { len: 3 }));
                };
                *slot = v;
            }
            Ok((true, out))
        }
        Some(_) => Err(EngineError::param(key, ProblemKind::NotAVector { len: 3 })),
    }
}

fn opt_transform16(p: &Value, key: &str) -> Result<Option<[f64; 16]>> {
    match p.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Array(a)) if a.len() == 16 => {
            let mut out = [0.0; 16];
            for (slot, item) in out.iter_mut().zip(a) {
                let Some(v) = item.as_f64().filter(|x| x.is_finite()) else {
                    return Err(EngineError::invalid(key, "must be 16 finite numbers"));
                };
                *slot = v;
            }
            Ok(Some(out))
        }
        Some(_) => Err(EngineError::invalid(key, "must be 16 finite numbers")),
    }
}

fn move_instance(s: &mut Session, p: &Value) -> Result<Value> {
    let key = match p.get("instance") {
        None | Some(Value::Null) => return Err(EngineError::param("instance", ProblemKind::Required)),
        Some(Value::String(s)) if !s.trim().is_empty() => s.as_str(),
        Some(_) => return Err(EngineError::param("instance", ProblemKind::NotAName)),
    };
    let reset = opt_bool(p, "reset", false)?;
    let explicit_transform = opt_transform16(p, "transform")?;
    let (has_translate, translate) = opt_vec3(p, "translate", [0.0; 3])?;
    let (has_origin, origin) = opt_vec3(p, "origin", [0.0; 3])?;
    let (has_axis, axis) = opt_vec3(p, "axis", [0.0, 0.0, 1.0])?;
    let (has_angle, angle_deg) = match p.get("angle") {
        None | Some(Value::Null) => (false, 0.0),
        Some(v) => match v.as_f64().filter(|x| x.is_finite()) {
            Some(deg) => (true, deg),
            None => return Err(EngineError::param("angle", ProblemKind::NotANumber)),
        },
    };
    let from_initial = match p.get("from") {
        None | Some(Value::Null) => false,
        Some(Value::String(mode)) => match mode.as_str() {
            "current" => false,
            "initial" => true,
            _ => return Err(EngineError::param("from", ProblemKind::NotAChoice)),
        },
        Some(_) => return Err(EngineError::param("from", ProblemKind::NotAChoice)),
    };

    let has_motion = has_translate || has_origin || has_axis || has_angle || from_initial;
    if reset && (explicit_transform.is_some() || has_motion) {
        return Err(EngineError::Params("give `reset: true` alone, without `transform`, `translate`, `origin`, `axis`, `angle` or `from`".into()));
    }
    if explicit_transform.is_some() && has_motion {
        return Err(EngineError::Params(
            "give either `transform` or motion parameters (`translate`, `axis`, `angle`, `origin`, `from`), not both".into(),
        ));
    }
    let spec = if reset {
        InstanceMove::Reset
    } else if let Some(m) = explicit_transform {
        InstanceMove::Transform(m)
    } else {
        if !has_translate && !has_angle {
            return Err(EngineError::Params("give `translate`, `angle`, `transform`, or `reset: true`".into()));
        }
        InstanceMove::Motion { translate, origin, axis, angle_rad: angle_deg.to_radians(), from_initial }
    };

    let root_id = s.model.instance(key).ok_or_else(|| fieldcraft_model::Error::NotFound(format!("instance `{key}`")))?.id.clone();

    // Capture exact SI node positions and pre-move world-frame items before moving away from them.
    let subtree_instances = s.model.instance_subtree(&root_id);
    let prev_transforms: HashMap<String, [f64; 16]> = subtree_instances.iter().map(|i| (i.id.clone(), i.transform)).collect();
    let mut pending_bases: BTreeMap<String, MeshBodyBase> = BTreeMap::new();
    if !s.model.elements().is_empty() {
        for inst in &subtree_instances {
            for body in &inst.bodies {
                if s.mesh_bases.contains_key(body) || pending_bases.contains_key(body) {
                    continue;
                }
                let elements: BTreeSet<u32> = s.model.body_elements(body).into_iter().collect();
                if elements.is_empty() {
                    continue;
                }
                let mut nodes = BTreeMap::new();
                for el in elements {
                    let Some(elem) = s.model.element(el) else { continue };
                    for &n in &elem.nodes {
                        if let Some(node) = s.model.node(n) {
                            nodes.entry(n).or_insert(node.xyz);
                        }
                    }
                }
                pending_bases.insert(body.clone(), MeshBodyBase { transform: inst.transform, nodes });
            }
        }
    }
    let snapshot = WorldSnapshot::capture(&s.model);

    let outcome = s.model.move_instance(key, spec)?;
    s.move_bases_updated = true;
    if outcome.changed {
        let subtree_set: BTreeSet<&str> = outcome.moved_instances.iter().map(String::as_str).collect();
        let inst_transforms: HashMap<String, [f64; 16]> =
            s.model.instances().iter().filter(|i| subtree_set.contains(i.id.as_str())).map(|i| (i.id.clone(), i.transform)).collect();
        let body_transforms: Vec<(String, [f64; 16])> = s
            .model
            .instances()
            .iter()
            .filter(|i| subtree_set.contains(i.id.as_str()))
            .flat_map(|i| i.bodies.iter().map(move |b| (b.clone(), i.transform)))
            .collect();
        for (body, next_transform) in body_transforms {
            if let Some(base) = pending_bases.remove(&body) {
                s.mesh_bases.insert(body.clone(), Arc::new(base));
            }
            if let Some(base) = s.mesh_bases.get(&body).cloned() {
                if next_transform == base.transform {
                    for (&n, &xyz) in &base.nodes {
                        s.model.set_node(n, xyz)?;
                    }
                    s.mesh_bases.remove(&body);
                } else {
                    let delta = rigid_delta(&next_transform, &base.transform);
                    for (&n, &base_xyz) in &base.nodes {
                        s.model.set_node(n, transform_point_with(&delta, base_xyz))?;
                    }
                }
            }
        }
        for (item, anchor_id) in &outcome.moved_world_items {
            if s.world_bases.contains_key(item) {
                continue;
            }
            let Some(&transform) = prev_transforms.get(anchor_id) else {
                continue;
            };
            let Some(value) = capture_world_base(item, &snapshot, &outcome.moved_stress_nodes) else {
                continue;
            };
            s.world_bases.insert(item.clone(), Arc::new(WorldItemBase { instance_id: anchor_id.clone(), transform, value }));
        }
        let mut restored_world_items = Vec::new();
        let active_world_bases: Vec<(MovedWorldItem, Arc<WorldItemBase>)> =
            s.world_bases.iter().filter(|(_, base)| subtree_set.contains(base.instance_id.as_str())).map(|(k, v)| (k.clone(), v.clone())).collect();
        for (item, base) in active_world_bases {
            let Some(&next_transform) = inst_transforms.get(base.instance_id.as_str()) else {
                continue;
            };
            let delta = (next_transform != base.transform).then(|| rigid_delta(&next_transform, &base.transform));
            apply_world_base(&mut s.model, &item, &base.value, delta.as_ref())?;
            if delta.is_none() {
                restored_world_items.push(item);
            }
        }
        for item in restored_world_items {
            s.world_bases.remove(&item);
        }
        if let Some(design) = s.design.as_deref() {
            let mm = instances_in_mm(&s.model, false);
            s.design = Some(Arc::new(design.with_instance_transforms(&mm)?));
        }
    }

    let inst = s.model.instance(&outcome.id).ok_or_else(|| fieldcraft_model::Error::NotFound(format!("instance `{}`", outcome.id)))?;
    Ok(json!({
        "instance": outcome.id,
        "name": outcome.name,
        "path": outcome.path,
        "moved_instances": outcome.moved_instances,
        "moved_bodies": outcome.moved_bodies,
        "moved_nodes": outcome.moved_nodes,
        "changed": outcome.changed,
        "origin": inst.origin(),
        "axes": inst.axes(),
        "transform": inst.transform,
    }))
}

struct WorldSnapshot {
    rps: BTreeMap<String, fieldcraft_model::ReferencePoint>,
    sections: BTreeMap<String, fieldcraft_model::Section>,
    beam_orientations: BTreeMap<u32, [f64; 3]>,
    connectors: BTreeMap<String, fieldcraft_model::Connector>,
    masses: BTreeMap<String, fieldcraft_model::PointMass>,
    initial_stresses: BTreeMap<String, BTreeMap<u32, [f64; 6]>>,
    bcs: BTreeMap<String, BoundaryCondition>,
    loads: BTreeMap<String, Load>,
}

impl WorldSnapshot {
    fn capture(model: &Model) -> Self {
        Self {
            rps: model.reference_points().clone(),
            sections: model.sections().clone(),
            beam_orientations: model.elements().iter().filter_map(|(&l, e)| e.beam_orientation.map(|v| (l, v))).collect(),
            connectors: model.connectors().clone(),
            masses: model.masses().clone(),
            initial_stresses: model
                .initial_fields()
                .iter()
                .filter_map(|(k, v)| match v {
                    InitialField::Stress { values, .. } => Some((k.clone(), values.clone())),
                    InitialField::Temperature { .. } => None,
                })
                .collect(),
            bcs: model.boundary_conditions().clone(),
            loads: model.loads().clone(),
        }
    }
}

fn is_identity_rotation(t: &[f64; 16]) -> bool {
    t[0] == 1.0 && t[1] == 0.0 && t[2] == 0.0 && t[4] == 0.0 && t[5] == 1.0 && t[6] == 0.0 && t[8] == 0.0 && t[9] == 0.0 && t[10] == 1.0
}

fn capture_world_base(
    item: &MovedWorldItem,
    snapshot: &WorldSnapshot,
    moved_stress_nodes: &BTreeMap<(String, String), Vec<u32>>,
) -> Option<WorldBaseValue> {
    match item {
        MovedWorldItem::ReferencePoint(name) => snapshot.rps.get(name).map(|rp| WorldBaseValue::ReferencePoint(rp.xyz)),
        MovedWorldItem::Section(name) => match snapshot.sections.get(name)?.kind {
            SectionKind::Beam { orientation, .. } => Some(WorldBaseValue::BeamOrientation(orientation)),
            _ => None,
        },
        MovedWorldItem::ElementBeamOrientation(el) => snapshot.beam_orientations.get(el).copied().map(WorldBaseValue::ElementBeamOrientation),
        MovedWorldItem::Connector(name) => snapshot.connectors.get(name).map(|c| WorldBaseValue::Connector { axis: c.axis, axis2: c.axis2 }),
        MovedWorldItem::PointMass(name) => snapshot.masses.get(name)?.inertia.map(WorldBaseValue::PointMassInertia),
        MovedWorldItem::InitialStress { field, instance_id } => {
            let prev = snapshot.initial_stresses.get(field)?;
            let nodes = moved_stress_nodes.get(&(field.clone(), instance_id.clone()))?;
            let base: BTreeMap<u32, [f64; 6]> = nodes.iter().filter_map(|&n| prev.get(&n).map(|&s| (n, s))).collect();
            (!base.is_empty()).then_some(WorldBaseValue::InitialStress(base))
        }
        MovedWorldItem::BoundaryCondition(name) => match snapshot.bcs.get(name)? {
            BoundaryCondition::Cylindrical { origin, axis, .. } => Some(WorldBaseValue::Cylindrical { origin: *origin, axis: *axis }),
            BoundaryCondition::Symmetry { plane, .. } => Some(WorldBaseValue::Symmetry(*plane)),
            _ => None,
        },
        MovedWorldItem::Load(name) => match snapshot.loads.get(name)? {
            Load::BearingLoad { origin, axis, force, .. } => Some(WorldBaseValue::BearingLoad { origin: *origin, axis: *axis, force: *force }),
            Load::RemoteLoad { point, force, moment, .. } => Some(WorldBaseValue::RemoteLoad { point: *point, force: *force, moment: *moment }),
            Load::Centrifugal { point, axis, .. } => Some(WorldBaseValue::Centrifugal { point: *point, axis: *axis }),
            _ => None,
        },
    }
}

fn apply_world_base(model: &mut Model, item: &MovedWorldItem, base: &WorldBaseValue, delta: Option<&[f64; 16]>) -> Result<()> {
    let pt = |p: [f64; 3]| delta.map_or(p, |d| transform_point_with(d, p));
    let vec = |v: [f64; 3]| delta.filter(|d| !is_identity_rotation(d)).map_or(v, |d| transform_vector_with(d, v));
    match (item, base) {
        (MovedWorldItem::ReferencePoint(name), WorldBaseValue::ReferencePoint(xyz)) => {
            let Some(mut rp) = model.reference_point(name).copied() else {
                return Ok(());
            };
            rp.xyz = pt(*xyz);
            model.replace_reference_point(name, rp)?;
        }
        (MovedWorldItem::Section(name), WorldBaseValue::BeamOrientation(orientation)) => {
            let Some(mut sec) = model.section(name).cloned() else {
                return Ok(());
            };
            if let SectionKind::Beam { profile, .. } = sec.kind {
                sec.kind = SectionKind::Beam { profile, orientation: vec(*orientation) };
                model.replace_section(name, sec)?;
            }
        }
        (MovedWorldItem::ElementBeamOrientation(el), WorldBaseValue::ElementBeamOrientation(orientation)) => {
            if model.beam_orientation(*el).is_some() {
                model.set_beam_orientation(*el, vec(*orientation))?;
            }
        }
        (MovedWorldItem::Connector(name), WorldBaseValue::Connector { axis, axis2 }) => {
            let Some(mut conn) = model.connector(name).cloned() else {
                return Ok(());
            };
            conn.axis = *axis;
            conn.axis2 = *axis2;
            if let Some(d) = delta {
                let (next_axis, next_axis2) = rotate_connector_axes(&conn, d)?;
                conn.axis = next_axis;
                conn.axis2 = next_axis2;
            }
            model.replace_connector(name, conn)?;
        }
        (MovedWorldItem::PointMass(name), WorldBaseValue::PointMassInertia(inertia)) => {
            let Some(mut pm) = model.mass(name).cloned() else {
                return Ok(());
            };
            if pm.inertia.is_some() {
                pm.inertia = Some(delta.map_or(*inertia, |d| rotate_symmetric_tensor_with(d, *inertia)));
                model.replace_mass(name, pm)?;
            }
        }
        (MovedWorldItem::InitialStress { field, .. }, WorldBaseValue::InitialStress(base_values)) => {
            let Some(mut field_val) = model.initial_field(field).cloned() else {
                return Ok(());
            };
            if let InitialField::Stress { values, .. } = &mut field_val {
                for (&node, &sigma) in base_values {
                    if let Some(slot) = values.get_mut(&node) {
                        *slot = delta.map_or(sigma, |d| rotate_symmetric_tensor_with(d, sigma));
                    }
                }
                model.set_initial_field(field, field_val)?;
            }
        }
        (MovedWorldItem::BoundaryCondition(name), WorldBaseValue::Cylindrical { origin, axis }) => {
            let Some(mut bc) = model.boundary_condition(name).cloned() else {
                return Ok(());
            };
            if let BoundaryCondition::Cylindrical { origin: o, axis: a, .. } = &mut bc {
                *o = pt(*origin);
                *a = vec(*axis);
                model.replace_boundary_condition(name, bc)?;
            }
        }
        (MovedWorldItem::BoundaryCondition(name), WorldBaseValue::Symmetry(plane)) => {
            let Some(mut bc) = model.boundary_condition(name).cloned() else {
                return Ok(());
            };
            if let BoundaryCondition::Symmetry { plane: p, .. } = &mut bc {
                *p = match delta {
                    Some(d) if !is_identity_rotation(d) => {
                        plane.unit_normal().and_then(|n| Symmetry::from_normal(transform_vector_with(d, n))).unwrap_or(*plane)
                    }
                    _ => *plane,
                };
                model.replace_boundary_condition(name, bc)?;
            }
        }
        (MovedWorldItem::Load(name), WorldBaseValue::BearingLoad { origin, axis, force }) => {
            let Some(mut load) = model.load(name).cloned() else {
                return Ok(());
            };
            if let Load::BearingLoad { origin: o, axis: a, force: f, .. } = &mut load {
                *o = pt(*origin);
                *a = vec(*axis);
                *f = vec(*force);
                model.replace_load(name, load)?;
            }
        }
        (MovedWorldItem::Load(name), WorldBaseValue::RemoteLoad { point, force, moment }) => {
            let Some(mut load) = model.load(name).cloned() else {
                return Ok(());
            };
            if let Load::RemoteLoad { point: pt_slot, force: f, moment: m, .. } = &mut load {
                *pt_slot = pt(*point);
                *f = vec(*force);
                *m = vec(*moment);
                model.replace_load(name, load)?;
            }
        }
        (MovedWorldItem::Load(name), WorldBaseValue::Centrifugal { point, axis }) => {
            let Some(mut load) = model.load(name).cloned() else {
                return Ok(());
            };
            if let Load::Centrifugal { point: p, axis: a, .. } = &mut load {
                *p = pt(*point);
                *a = vec(*axis);
                model.replace_load(name, load)?;
            }
        }
        _ => {}
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use crate::Session;

    fn rename_session_kept() -> (crate::tests::TempDir, String, Session) {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Jaw"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 2, "body_name": "B"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "Jaw", "translate": [100, 0, 0]}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let (dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        (dir, path, s)
    }

    fn rename_session() -> Session {
        rename_session_kept().2
    }

    #[test]
    fn rename_instance_keeps_id_and_sets_and_undoes() {
        let mut s = rename_session();
        s.execute("assembly.instance.set", &json!({"name": "J2", "instance": "Jaw:2"})).unwrap();
        let before = s.model.instance("Jaw:2").unwrap().clone();
        let r = s.execute("assembly.instance.rename", &json!({"instance": "Jaw:2", "to": "Left jaw"})).unwrap();
        assert_eq!(r["name"], json!("Left jaw"));
        let after = s.model.instance("Left jaw").unwrap();
        assert_eq!((after.id.as_str(), after.path.as_str()), (before.id.as_str(), "Left jaw"));
        assert!(s.model.instance("Jaw:2").is_none());
        assert!(s.model.set("J2").is_some());
        assert_eq!(s.model.instance_of_body("B (Jaw:2)").unwrap().id, before.id);
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.model.instance("Jaw:2").unwrap().name, "Jaw:2");
    }

    /// A renamed instance and component keep their names through save and reopen, where the design
    /// is read again.
    #[test]
    fn a_rename_outlives_save_and_reopen() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Jaw"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 2, "body_name": "B"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "Jaw", "translate": [100, 0, 0]}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let (dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        s.execute("assembly.instance.rename", &json!({"instance": "Jaw:2", "to": "Left jaw"})).unwrap();
        s.execute("assembly.instance.rename", &json!({"component": "Jaw", "to": "Clamp jaw"})).unwrap();
        let model_path = std::path::Path::new(&path).with_extension("fieldcraft");
        s.execute("file.save_as", &json!({"path": model_path})).unwrap();
        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": model_path})).unwrap();
        assert!(reopened.model.instance("Left jaw").is_some(), "{:?}", reopened.model.instances());
        assert!(reopened.model.instances().iter().all(|i| i.component == "Clamp jaw"));
        drop(dir);
    }

    #[test]
    fn rename_component_renames_every_instance_and_undoes() {
        let mut s = rename_session();
        s.execute("assembly.instance.rename", &json!({"component": "Jaw", "to": "Clamp jaw"})).unwrap();
        assert!(s.model.instances().iter().all(|i| i.component == "Clamp jaw"));
        s.execute("edit.undo", &json!({})).unwrap();
        assert!(s.model.instances().iter().all(|i| i.component == "Jaw"));
    }

    #[test]
    fn rename_refusals_leave_the_model_unchanged() {
        let mut s = rename_session();
        let before = s.model.instances().to_vec();
        let long = "x".repeat(64 * 1024 + 1);
        let bad = [
            json!({"to": "A"}),
            json!({"instance": "Jaw:1", "component": "Jaw", "to": "A"}),
            json!({"instance": "Nope", "to": "A"}),
            json!({"component": "Nope", "to": "A"}),
            json!({"instance": "Jaw:1", "to": ""}),
            json!({"instance": "Jaw:1", "to": long}),
            json!({"instance": "Jaw:1", "to": "a\nb"}),
            json!({"instance": "Jaw:1", "to": "a/b"}),
            json!({"instance": "Jaw:1", "to": "Jaw:2"}),
            json!({"instance": "Jaw:1"}),
            json!({"instance": "Jaw:1", "to": 5}),
            json!({"component": "Jaw", "to": ""}),
        ];
        for params in bad {
            assert!(s.execute("assembly.instance.rename", &params).is_err(), "{params}");
            assert_eq!(s.model.instances(), before.as_slice(), "{params}");
        }
        // A component name already in use by another component is refused.
        let mut other = s.model.instances().to_vec();
        other[0].component = "Other".into();
        s.model.set_instances(other.clone()).unwrap();
        assert!(s.execute("assembly.instance.rename", &json!({"component": "Jaw", "to": "Other"})).is_err());
        assert_eq!(s.model.instances(), other.as_slice());
    }

    #[test]
    fn rename_instance_rewrites_descendant_paths() {
        let make = |id: &str, name: &str, path: &str, parent: Option<&str>| fieldcraft_model::PartInstance {
            id: id.into(),
            occurrence_path: vec![1],
            name: name.into(),
            path: path.into(),
            component: "Part".into(),
            parent: parent.map(str::to_string),
            transform: fieldcraft_model::PartInstance::IDENTITY_TRANSFORM,
            initial_transform: None,
            bodies: Vec::new(),
            visible: true,
            suppressed: false,
        };
        let mut s = Session::default();
        s.model.set_instances(vec![make("1", "Sub:1", "Sub:1", None), make("1/2", "Pin:2", "Sub:1/Pin:2", Some("1"))]).unwrap();
        s.execute("assembly.instance.rename", &json!({"instance": "1", "to": "Frame"})).unwrap();
        assert_eq!(s.model.instance("1/2").unwrap().path, "Frame/Pin:2");
        assert_eq!(s.model.instance("1").unwrap().path, "Frame");
    }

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
            initial_transform: None,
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

    #[test]
    fn move_instance_hostile_params_leave_session_unchanged() {
        let mut s = rename_session();
        let model_before = s.model.clone();
        let bodies_before = s.execute("geometry.bodies", &json!({})).unwrap();

        let bad = [
            json!({}),
            json!({"instance": ""}),
            json!({"instance": 42}),
            json!({"instance": "Missing", "translate": [1, 0, 0]}),
            json!({"instance": "Jaw:1"}),
            json!({"instance": "Jaw:1", "origin": [0, 0, 0]}),
            json!({"instance": "Jaw:1", "axis": [0, 0, 1]}),
            json!({"instance": "Jaw:1", "reset": true, "translate": [1, 0, 0]}),
            json!({"instance": "Jaw:1", "reset": true, "angle": 10}),
            json!({"instance": "Jaw:1", "reset": true, "from": "initial"}),
            json!({"instance": "Jaw:1", "reset": true, "transform": [1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1]}),
            json!({"instance": "Jaw:1", "transform": [1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1], "translate": [1, 0, 0]}),
            json!({"instance": "Jaw:1", "transform": [1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1], "angle": 10}),
            json!({"instance": "Jaw:1", "translate": [1, 2]}),
            json!({"instance": "Jaw:1", "translate": [1, 2, "nope"]}),
            json!({"instance": "Jaw:1", "axis": [0, 0, 0], "angle": 15}),
            json!({"instance": "Jaw:1", "angle": "not an angle"}),
            json!({"instance": "Jaw:1", "from": "anywhere", "translate": [1, 0, 0]}),
            json!({"instance": "Jaw:1", "transform": [1,0,0,0, 0,1,0,0, 0,0,1,0]}),
            json!({"instance": "Jaw:1", "transform": [-1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1]}),
            json!({"instance": "Jaw:1", "transform": [1,0.5,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1]}),
        ];
        for params in bad {
            assert!(s.execute("assembly.instance.move", &params).is_err(), "{params}");
            assert_eq!(s.model, model_before, "{params}");
            assert_eq!(s.execute("geometry.bodies", &json!({})).unwrap(), bodies_before, "{params}");
        }
        // Form prefill injects default `"from": "current"`; resetting with it still succeeds cleanly.
        assert!(s.execute("assembly.instance.move", &json!({"instance": "Jaw:1", "from": "current", "reset": true})).is_ok());
        assert_eq!(s.model, model_before);
    }

    #[test]
    fn a_design_whose_instances_cannot_be_synced_is_kept() {
        let s = rename_session();
        let mut design = s.design.as_deref().unwrap().clone();
        let twin = design.instances[0].clone();
        design.instances.push(twin);
        let (bodies, instances) = (design.bodies.len(), design.instances.clone());
        let mut model = s.model.clone();
        assert!(super::reconcile_instances_and_design(&mut model, &mut design, true).is_err());
        assert_eq!((design.bodies.len(), &design.instances), (bodies, &instances));
    }

    #[test]
    fn move_instance_preserves_sets_loads_undoes_and_survives_save_reopen() {
        let (dir, path, mut s) = rename_session_kept();
        s.execute("assembly.instance.set", &json!({"name": "MovedJaw", "instance": "Jaw:2"})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        s.execute("model.section.create", &json!({"name": "Solid", "kind": {"type": "solid"}, "set": "MovedJaw", "material": "Steel"})).unwrap();
        s.execute("model.load.create", &json!({"name": "Down", "type": "force", "target": {"set": "MovedJaw"}, "vector": [0, 0, -100]})).unwrap();

        let pos0 = s.execute("assembly.instance", &json!({})).unwrap();
        let j2_0 = pos0["instances"].as_array().unwrap().iter().find(|i| i["name"] == "Jaw:2").unwrap();
        assert!((j2_0["origin"][0].as_f64().unwrap() - 100.0).abs() < 1e-9);

        // Move in mm + degrees.
        let r = s
            .execute(
                "assembly.instance.move",
                &json!({"instance": "Jaw:2", "origin": [100, 0, 0], "axis": [0, 0, 1], "angle": 90, "translate": [0, 25, 5]}),
            )
            .unwrap();
        assert_eq!(r["changed"], json!(true));
        assert!((r["origin"][0].as_f64().unwrap() - 100.0).abs() < 1e-6);
        assert!((r["origin"][1].as_f64().unwrap() - 25.0).abs() < 1e-6);
        assert!((r["origin"][2].as_f64().unwrap() - 5.0).abs() < 1e-6);

        // Design bodies moved too and sets still exist.
        assert!(s.model.set("MovedJaw").is_some());
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        let moved_body = bodies.as_array().unwrap().iter().find(|b| b["name"] == "B (Jaw:2)").unwrap();
        assert!((moved_body["centroid"][1].as_f64().unwrap() - 30.0).abs() < 1e-5, "{moved_body}");
        assert!((moved_body["centroid"][2].as_f64().unwrap() - 6.0).abs() < 1e-5, "{moved_body}");

        // Undo & redo restore exact transforms and design bodies.
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.execute("assembly.instance", &json!({})).unwrap(), pos0);
        s.execute("edit.redo", &json!({})).unwrap();
        let moved_again = s.execute("assembly.instance", &json!({})).unwrap();
        let j2_again = moved_again["instances"].as_array().unwrap().iter().find(|i| i["name"] == "Jaw:2").unwrap();
        assert!((j2_again["origin"][1].as_f64().unwrap() - 25.0).abs() < 1e-6);

        // Save and reopen keeps moved instance position on both model and design.
        let model_path = std::path::Path::new(&path).with_extension("fieldcraft");
        s.execute("file.save_as", &json!({"path": model_path})).unwrap();
        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path": model_path})).unwrap();
        assert_eq!(reopened.saved_revision, Some(reopened.revision));
        let bodies_reopened = reopened.execute("geometry.bodies", &json!({})).unwrap();
        let moved_reopened = bodies_reopened.as_array().unwrap().iter().find(|b| b["name"] == "B (Jaw:2)").unwrap();
        assert!((moved_reopened["centroid"][1].as_f64().unwrap() - 30.0).abs() < 1e-5);

        // Reset returns to initial pose.
        reopened.execute("assembly.instance.move", &json!({"instance": "Jaw:2", "reset": true})).unwrap();
        assert_eq!(reopened.execute("assembly.instance", &json!({})).unwrap(), pos0);
        drop(dir);
    }

    #[test]
    fn move_instance_refuses_shared_mesh_nodes() {
        let mut s = rename_session();
        // Move Jaw:2 to touch Jaw:1 at x = 10 so we can merge nodes across them.
        s.execute("assembly.instance.move", &json!({"instance": "Jaw:2", "translate": [-90, 0, 0]})).unwrap();
        s.execute("mesh.tet.generate", &json!({"size": 4.0})).unwrap();
        // Manually merge a node from Jaw:2 into Jaw:1 by sharing a node on an element if possible,
        // or test directly with a shared-node mesh on the session.
        let b1 = s.model.body_elements("B")[0];
        let b2 = s.model.body_elements("B (Jaw:2)")[0];
        let n1 = s.model.element(b1).unwrap().nodes[0];
        let n2 = s.model.element(b2).unwrap().nodes[0];
        s.model.merge_nodes(&std::collections::BTreeMap::from([(n2, n1)])).unwrap();
        let before = s.model.clone();
        assert!(s.execute("assembly.instance.move", &json!({"instance": "Jaw:2", "translate": [10, 0, 0]})).is_err());
        assert_eq!(s.model, before);
    }

    /// Solve a mechanism assembly across 10 positions in one script (without reopening the design
    /// or losing sets and loads), then return to the first position and verify bit-for-bit
    /// identical mesh, model, and solver results.
    #[test]
    fn mechanism_ten_positions_and_return_gives_bit_identical_results() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Base"}},
            {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "body_name": "Block"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "component.create", "params": {"name": "Arm"}},
            {"command": "solid.box", "params": {"length": 40, "width": 8, "height": 8, "body_name": "Link"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.ground", "params": {"occurrence": "Arm:1", "grounded": false}},
            {"command": "occurrence.move", "params": {"occurrence": "Arm:1", "translate": [0, 30, 0]}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();

        // Find root face (x = 0) and tip face (x = 40) of Link by face centres.
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        let link = bodies.as_array().unwrap().iter().find(|b| b["name"] == "Link").unwrap();
        let mut min_x_face = ("", f64::INFINITY);
        let mut max_x_face = ("", f64::NEG_INFINITY);
        for f in link["faces"].as_array().unwrap() {
            let fname = f["name"].as_str().unwrap();
            let c = s.execute("geometry.centre", &json!({"geometry": [{"body": "Link", "face": fname}]})).unwrap();
            let cx = c["point"][0].as_f64().unwrap();
            if cx < min_x_face.1 {
                min_x_face = (fname, cx);
            }
            if cx > max_x_face.1 {
                max_x_face = (fname, cx);
            }
        }
        let root_face = min_x_face.0.to_string();
        let tip_face = max_x_face.0.to_string();

        // Define sets, material, sections, BC, load, step, and mesh once.
        s.execute("assembly.instance.set", &json!({"name": "BasePart", "instance": "Base:1"})).unwrap();
        s.execute("assembly.instance.set", &json!({"name": "ArmPart", "instance": "Arm:1"})).unwrap();
        s.execute("model.set.create", &json!({"name": "ArmRoot", "geometry": [{"body": "Link", "face": root_face}]})).unwrap();
        s.execute("model.set.create", &json!({"name": "ArmTip", "geometry": [{"body": "Link", "face": tip_face}]})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        s.execute("model.section.create", &json!({"name": "BaseSec", "kind": {"type": "solid"}, "set": "BasePart", "material": "Steel"})).unwrap();
        s.execute("model.section.create", &json!({"name": "ArmSec", "kind": {"type": "solid"}, "set": "ArmPart", "material": "Steel"})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "FixBase", "type": "fixed", "target": {"set": "BasePart"}})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "FixArmRoot", "type": "fixed", "target": {"set": "ArmRoot"}})).unwrap();
        s.execute("model.load.create", &json!({"name": "TipForce", "type": "force", "target": {"set": "ArmTip"}, "vector": [0, 0, -50]})).unwrap();
        s.execute(
            "model.step.create",
            &json!({"name": "Static", "procedure": {"type": "static"}, "boundary_conditions": ["FixBase", "FixArmRoot"], "loads": ["TipForce"]}),
        )
        .unwrap();
        s.execute("mesh.tet.generate", &json!({"size": 4.0})).unwrap();

        // Solve Position 1 (0 deg).
        let first_reply = s.execute("solve.static", &json!({"step": "Static"})).unwrap();
        let first_result = s.result("Static").unwrap().clone();
        let first_model = s.model.clone();
        let first_nodes_bits: Vec<(u32, [u64; 3])> = s.model.nodes().iter().map(|(&id, n)| (id, n.xyz.map(f64::to_bits))).collect();
        let first_tip_disp = first_reply["max_displacement"]["value"].as_f64().unwrap();
        assert!(first_tip_disp > 0.0);

        // Solve Positions 2..=10 (rotating Arm:1 about its pivot [0, 34, 4] from initial placement).
        for step in 1..=9 {
            let angle = f64::from(step) * 10.0;
            let moved = s
                .execute(
                    "assembly.instance.move",
                    &json!({"instance": "Arm:1", "from": "initial", "origin": [0, 34, 4], "axis": [0, 0, 1], "angle": angle}),
                )
                .unwrap();
            assert_eq!(moved["changed"], json!(true));
            assert!(moved["moved_nodes"].as_u64().unwrap() > 0);
            let reply = s.execute("solve.static", &json!({"step": "Static"})).unwrap();
            let max_u = reply["max_displacement"]["value"].as_f64().unwrap();
            assert!((max_u - first_tip_disp).abs() < 1e-6 * first_tip_disp, "angle {angle}: {max_u} vs {first_tip_disp}");
            assert!(s.model.set("ArmTip").is_some() && s.model.load("TipForce").is_some());
        }

        // Return to Position 1 (0 deg from initial) and verify bit-for-bit equality.
        s.execute("assembly.instance.move", &json!({"instance": "Arm:1", "from": "initial", "origin": [0, 34, 4], "axis": [0, 0, 1], "angle": 0}))
            .unwrap();
        let return_reply = s.execute("solve.static", &json!({"step": "Static"})).unwrap();
        let return_result = s.result("Static").unwrap().clone();
        let return_nodes_bits: Vec<(u32, [u64; 3])> = s.model.nodes().iter().map(|(&id, n)| (id, n.xyz.map(f64::to_bits))).collect();

        assert_eq!(return_nodes_bits, first_nodes_bits);
        assert_eq!(s.model, first_model);
        assert_eq!(return_reply, first_reply);
        assert_eq!(format!("{return_result:?}"), format!("{first_result:?}"));

        // Remeshing after returning to the initial pose also produces the bit-for-bit identical model and result.
        s.execute("mesh.tet.generate", &json!({"size": 4.0})).unwrap();
        let remesh_reply = s.execute("solve.static", &json!({"step": "Static"})).unwrap();
        let remesh_result = s.result("Static").unwrap().clone();
        assert_eq!(s.model, first_model);
        assert_eq!(remesh_reply, first_reply);
        assert_eq!(format!("{remesh_result:?}"), format!("{first_result:?}"));
    }

    /// Rotating Jaw:2 by 90 deg about Z through the origin moves its coupled reference point
    /// `Pin` from (100, 0, 0) mm to (0, 100, 0) mm so the coupling lever arm and solver result
    /// stay physically invariant; coupling `Pin` across moved and unmoved parts is refused by name.
    #[test]
    fn move_instance_rotates_coupled_reference_point_and_preserves_moment_arm() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Jaw"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 4, "body_name": "B"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "Jaw", "translate": [90, 0, 0]}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();

        // Find the x = 90 (fixed) and x = 100 (coupled) faces of B (Jaw:2).
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        let jaw2 = bodies.as_array().unwrap().iter().find(|b| b["name"] == "B (Jaw:2)").unwrap();
        let mut min_x = ("", f64::INFINITY);
        let mut max_x = ("", f64::NEG_INFINITY);
        for f in jaw2["faces"].as_array().unwrap() {
            let fname = f["name"].as_str().unwrap();
            let c = s.execute("geometry.centre", &json!({"geometry": [{"body": "B (Jaw:2)", "face": fname}]})).unwrap();
            let cx = c["point"][0].as_f64().unwrap();
            if cx < min_x.1 {
                min_x = (fname, cx);
            }
            if cx > max_x.1 {
                max_x = (fname, cx);
            }
        }
        let fix_face = min_x.0.to_string();
        let pin_face = max_x.0.to_string();

        s.execute("assembly.instance.set", &json!({"name": "Jaw1Body", "instance": "Jaw:1"})).unwrap();
        s.execute("assembly.instance.set", &json!({"name": "Jaw2Body", "instance": "Jaw:2"})).unwrap();
        s.execute("model.set.create", &json!({"name": "Jaw2Root", "geometry": [{"body": "B (Jaw:2)", "face": fix_face}]})).unwrap();
        s.execute("model.set.create", &json!({"name": "Jaw2PinHole", "geometry": [{"body": "B (Jaw:2)", "face": pin_face}]})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        s.execute("model.section.create", &json!({"name": "S1", "kind": {"type": "solid"}, "set": "Jaw1Body", "material": "Steel"})).unwrap();
        s.execute("model.section.create", &json!({"name": "S2", "kind": {"type": "solid"}, "set": "Jaw2Body", "material": "Steel"})).unwrap();
        s.execute("model.reference_point.create", &json!({"name": "Pin", "xyz": [100, 0, 0]})).unwrap();
        s.execute("model.coupling.create", &json!({"name": "PinLink", "reference_point": "Pin", "set": "Jaw2PinHole", "kind": "kinematic"})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "FixJaw1", "type": "fixed", "target": {"set": "Jaw1Body"}})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "FixJaw2Root", "type": "fixed", "target": {"set": "Jaw2Root"}})).unwrap();
        s.execute("model.load.create", &json!({"name": "PinLoad", "type": "force", "target": {"reference_point": "Pin"}, "vector": [0, 0, -50]}))
            .unwrap();
        s.execute(
            "model.step.create",
            &json!({"name": "Static", "procedure": {"type": "static"}, "boundary_conditions": ["FixJaw1", "FixJaw2Root"], "loads": ["PinLoad"]}),
        )
        .unwrap();
        s.execute("mesh.tet.generate", &json!({"size": 2.0})).unwrap();

        let first_reply = s.execute("solve.static", &json!({"step": "Static"})).unwrap();
        let first_model = s.model.clone();
        let u0 = first_reply["max_displacement"]["value"].as_f64().unwrap();
        assert!(u0 > 0.0);

        // Rotate Jaw:2 by 90 deg about Z through the origin.
        s.execute("assembly.instance.move", &json!({"instance": "Jaw:2", "origin": [0, 0, 0], "axis": [0, 0, 1], "angle": 90})).unwrap();
        let pin_after = s.model.reference_point("Pin").unwrap().xyz;
        assert!(pin_after[0].abs() < 1e-12 && (pin_after[1] - 0.1).abs() < 1e-12 && pin_after[2].abs() < 1e-12, "{pin_after:?}");

        let rotated_reply = s.execute("solve.static", &json!({"step": "Static"})).unwrap();
        let u90 = rotated_reply["max_displacement"]["value"].as_f64().unwrap();
        assert!((u90 - u0).abs() < 1e-6 * u0, "rotated displacement {u90} vs {u0}");

        // Undo & redo preserve `Pin`, and returning to initial restores exact bits.
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.model.reference_point("Pin").unwrap().xyz, [0.1, 0.0, 0.0]);
        s.execute("edit.redo", &json!({})).unwrap();
        assert!((s.model.reference_point("Pin").unwrap().xyz[1] - 0.1).abs() < 1e-12);
        s.execute("assembly.instance.move", &json!({"instance": "Jaw:2", "from": "initial", "origin": [0, 0, 0], "axis": [0, 0, 1], "angle": 0}))
            .unwrap();
        assert_eq!(s.model, first_model);

        // Coupling `Pin` across both Jaw:1 and Jaw:2 refuses the move naming `Pin`.
        s.execute("model.coupling.create", &json!({"name": "PinToJaw1", "reference_point": "Pin", "set": "Jaw1Body", "kind": "kinematic"})).unwrap();
        let snap = s.model.clone();
        let err = s
            .execute("assembly.instance.move", &json!({"instance": "Jaw:2", "origin": [0, 0, 0], "axis": [0, 0, 1], "angle": 90}))
            .unwrap_err()
            .to_string();
        assert!(err.contains("Pin"), "{err}");
        assert_eq!(s.model, snap);
    }

    /// Turning a rectangular beam 90 deg about its own axis rotates the section's `orientation`
    /// vector so I_y and I_z swap with the geometry, then restores exact bits on return.
    #[test]
    fn move_instance_rotates_beam_orientation_when_turned_about_its_axis() {
        let mut s = Session::default();
        let beam_inst = fieldcraft_model::PartInstance {
            id: "1".into(),
            occurrence_path: vec![1],
            name: "Beam:1".into(),
            path: "Beam:1".into(),
            component: "Beam".into(),
            parent: None,
            transform: fieldcraft_model::PartInstance::IDENTITY_TRANSFORM,
            initial_transform: None,
            bodies: vec!["Beam".into()],
            visible: true,
            suppressed: false,
        };
        s.model.set_instances(vec![beam_inst]).unwrap();
        for i in 0..=4u32 {
            s.model.set_node(i + 1, [0.025 * f64::from(i), 0.0, 0.0]).unwrap();
        }
        let edge_tag =
            s.model.geometry_tag(&fieldcraft_model::GeometryRef::new("Beam", fieldcraft_model::Entity::Edge("E1".into())).unwrap()).unwrap();
        for e in 1..=4u32 {
            s.model.set_element(e, fieldcraft_model::ElementKind::Beam2, vec![e, e + 1]).unwrap();
            s.model.tag_element(e, edge_tag).unwrap();
        }

        s.execute("model.set.create", &json!({"name": "BeamBody", "geometry": [{"body": "Beam"}]})).unwrap();
        s.execute("model.set.create", &json!({"name": "Root", "nodes": [1]})).unwrap();
        s.execute("model.set.create", &json!({"name": "Tip", "nodes": [5]})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        s.execute(
            "model.section.create",
            &json!({
                "name": "RectBeam",
                "set": "BeamBody",
                "material": "Steel",
                "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 4, "height": 12}, "orientation": [0, 1, 0]}
            }),
        )
        .unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "Clamp", "type": "fixed", "target": {"set": "Root"}})).unwrap();
        s.execute("model.load.create", &json!({"name": "TipZ", "type": "force", "target": {"set": "Tip"}, "vector": [0, 0, -10]})).unwrap();
        s.execute(
            "model.step.create",
            &json!({"name": "Static", "procedure": {"type": "static"}, "boundary_conditions": ["Clamp"], "loads": ["TipZ"]}),
        )
        .unwrap();

        let stiff_reply = s.execute("solve.static", &json!({"step": "Static"})).unwrap();
        let first_model = s.model.clone();
        let u_stiff = stiff_reply["max_displacement"]["value"].as_f64().unwrap();
        assert!(u_stiff > 0.0);

        // Rotate the beam 90 deg about its X axis: width (4) and height (12) swap, so Z bending stiffness drops 9x.
        s.execute("assembly.instance.move", &json!({"instance": "Beam:1", "origin": [0, 0, 0], "axis": [1, 0, 0], "angle": 90})).unwrap();
        let fieldcraft_model::SectionKind::Beam { orientation, .. } = s.model.section("RectBeam").unwrap().kind else {
            panic!("expected beam section");
        };
        assert!(orientation[0].abs() < 1e-12 && orientation[1].abs() < 1e-12 && (orientation[2] - 1.0).abs() < 1e-12, "{orientation:?}");

        let weak_reply = s.execute("solve.static", &json!({"step": "Static"})).unwrap();
        let u_weak = weak_reply["max_displacement"]["value"].as_f64().unwrap();
        let ratio = u_weak / u_stiff;
        assert!(ratio > 8.0 && ratio < 9.5, "expected ~9x deflection ratio after 90 deg roll, got {ratio} ({u_weak} vs {u_stiff})");

        // Return to 0 deg restores exact orientation, model bits, and reply.
        s.execute("assembly.instance.move", &json!({"instance": "Beam:1", "from": "initial", "origin": [0, 0, 0], "axis": [1, 0, 0], "angle": 0}))
            .unwrap();
        assert_eq!(s.model, first_model);
        assert_eq!(s.execute("solve.static", &json!({"step": "Static"})).unwrap(), stiff_reply);
    }

    /// Moving and rotating an instance with a cylindrical support transforms `origin` and `axis`
    /// rigidly so the support continues to hold the moved cylindrical face and restores on reset.
    #[test]
    fn move_instance_moves_cylindrical_support_origin_and_axis() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Lug"}},
            {"command": "solid.cylinder", "params": {"radius": 5, "height": 10, "body_name": "Pin"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.ground", "params": {"occurrence": "Lug:1", "grounded": false}},
            {"command": "occurrence.move", "params": {"occurrence": "Lug:1", "translate": [100, 0, 0]}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();

        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        let pin = bodies.as_array().unwrap().iter().find(|b| b["name"] == "Pin").unwrap();
        let mut cyl_face = None;
        let mut top_face = ("", f64::NEG_INFINITY);
        for f in pin["faces"].as_array().unwrap() {
            let fname = f["name"].as_str().unwrap();
            let c = s.execute("geometry.centre", &json!({"geometry": [{"body": "Pin", "face": fname}]})).unwrap();
            let cz = c["point"][2].as_f64().unwrap();
            if cz > 1.0 && cz < 9.0 {
                cyl_face = Some(fname.to_string());
            } else if cz > top_face.1 {
                top_face = (fname, cz);
            }
        }
        let cyl_face = cyl_face.unwrap();
        let top_face = top_face.0.to_string();

        s.execute("assembly.instance.set", &json!({"name": "PinBody", "instance": "Lug:1"})).unwrap();
        s.execute("model.set.create", &json!({"name": "CylWall", "geometry": [{"body": "Pin", "face": cyl_face}]})).unwrap();
        s.execute("model.set.create", &json!({"name": "TopCap", "geometry": [{"body": "Pin", "face": top_face}]})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        s.execute("model.section.create", &json!({"name": "Sec", "kind": {"type": "solid"}, "set": "PinBody", "material": "Steel"})).unwrap();
        s.execute(
            "model.boundary_condition.create",
            &json!({
                "name": "CylHold",
                "type": "cylindrical",
                "target": {"set": "CylWall"},
                "origin": [100, 0, 0],
                "axis": [0, 0, 1],
                "radial": 0,
                "axial": 0,
                "tangential": 0
            }),
        )
        .unwrap();
        s.execute("model.load.create", &json!({"name": "Push", "type": "force", "target": {"set": "TopCap"}, "vector": [0, 0, -100]})).unwrap();
        s.execute(
            "model.step.create",
            &json!({"name": "Static", "procedure": {"type": "static"}, "boundary_conditions": ["CylHold"], "loads": ["Push"]}),
        )
        .unwrap();
        s.execute("mesh.tet.generate", &json!({"size": 2.5})).unwrap();

        let r0 = s.execute("solve.static", &json!({"step": "Static"})).unwrap();
        let first_model = s.model.clone();
        let u0 = r0["max_displacement"]["value"].as_f64().unwrap();
        assert!(u0 > 0.0);

        // Rotate 90 deg about Z through origin: origin moves to (0, 100, 0) while axial load stays along Z.
        s.execute("assembly.instance.move", &json!({"instance": "Lug:1", "origin": [0, 0, 0], "axis": [0, 0, 1], "angle": 90})).unwrap();
        let fieldcraft_model::BoundaryCondition::Cylindrical { origin, axis, .. } = s.model.boundary_condition("CylHold").unwrap() else {
            panic!("expected cylindrical BC");
        };
        assert!(origin[0].abs() < 1e-12 && (origin[1] - 0.1).abs() < 1e-12 && origin[2].abs() < 1e-12, "{origin:?}");
        assert!(axis[0].abs() < 1e-12 && axis[1].abs() < 1e-12 && (axis[2] - 1.0).abs() < 1e-12, "{axis:?}");
        let r_z90 = s.execute("solve.static", &json!({"step": "Static"})).unwrap();
        let u_z90 = r_z90["max_displacement"]["value"].as_f64().unwrap();
        assert!((u_z90 - u0).abs() < 1e-6 * u0, "moved cylindrical displacement {u_z90} vs {u0}");

        // Rotate 90 deg about X through (0, 100, 0): axis rotates to (0, -1, 0) and solve still succeeds.
        s.execute("assembly.instance.move", &json!({"instance": "Lug:1", "origin": [0, 100, 0], "axis": [1, 0, 0], "angle": 90})).unwrap();
        let fieldcraft_model::BoundaryCondition::Cylindrical { origin, axis, .. } = s.model.boundary_condition("CylHold").unwrap() else {
            panic!("expected cylindrical BC");
        };
        assert!(origin[0].abs() < 1e-12 && (origin[1] - 0.1).abs() < 1e-12 && origin[2].abs() < 1e-12, "{origin:?}");
        assert!(axis[0].abs() < 1e-12 && (axis[1] + 1.0).abs() < 1e-12 && axis[2].abs() < 1e-12, "{axis:?}");
        let r_x90 = s.execute("solve.static", &json!({"step": "Static"})).unwrap();
        assert!(r_x90["max_displacement"]["value"].as_f64().unwrap() > 0.0);

        // Reset restores exact model bits.
        s.execute("assembly.instance.move", &json!({"instance": "Lug:1", "reset": true})).unwrap();
        assert_eq!(s.model, first_model);
    }

    /// Turning a beam carrying per-element `model.beam.orientation` overrides 90 deg about its
    /// axis rotates each override, swaps I_y/I_z (~9x deflection ratio in global Z), restores
    /// bit-exact on return, and prunes `world_bases` when `model.beam.orientation` or
    /// `model.beam.orientation.clear` runs.
    #[test]
    fn move_instance_rotates_per_element_beam_orientation_and_preserves_bending() {
        let mut s = Session::default();
        let beam_inst = fieldcraft_model::PartInstance {
            id: "1".into(),
            occurrence_path: vec![1],
            name: "Beam:1".into(),
            path: "Beam:1".into(),
            component: "Beam".into(),
            parent: None,
            transform: fieldcraft_model::PartInstance::IDENTITY_TRANSFORM,
            initial_transform: None,
            bodies: vec!["Beam".into()],
            visible: true,
            suppressed: false,
        };
        s.model.set_instances(vec![beam_inst]).unwrap();
        for i in 0..=4u32 {
            s.model.set_node(i + 1, [0.025 * f64::from(i), 0.0, 0.0]).unwrap();
        }
        let edge_tag =
            s.model.geometry_tag(&fieldcraft_model::GeometryRef::new("Beam", fieldcraft_model::Entity::Edge("E1".into())).unwrap()).unwrap();
        for e in 1..=4u32 {
            s.model.set_element(e, fieldcraft_model::ElementKind::Beam2, vec![e, e + 1]).unwrap();
            s.model.tag_element(e, edge_tag).unwrap();
        }

        s.execute("model.set.create", &json!({"name": "BeamBody", "geometry": [{"body": "Beam"}]})).unwrap();
        s.execute("model.set.create", &json!({"name": "Root", "nodes": [1]})).unwrap();
        s.execute("model.set.create", &json!({"name": "Tip", "nodes": [5]})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        // Section orientation is [0, 0, 1] (soft in Z), overridden per element to [0, 1, 0] (stiff in Z).
        s.execute(
            "model.section.create",
            &json!({
                "name": "RectBeam",
                "set": "BeamBody",
                "material": "Steel",
                "kind": {"type": "beam", "profile": {"type": "rectangle", "width": 4, "height": 12}, "orientation": [0, 0, 1]}
            }),
        )
        .unwrap();
        for e in 1..=4u32 {
            s.execute("model.beam.orientation", &json!({"element": e, "orientation": [0, 1, 0]})).unwrap();
        }
        s.execute("model.boundary_condition.create", &json!({"name": "Clamp", "type": "fixed", "target": {"set": "Root"}})).unwrap();
        s.execute("model.load.create", &json!({"name": "TipZ", "type": "force", "target": {"set": "Tip"}, "vector": [0, 0, -10]})).unwrap();
        s.execute(
            "model.step.create",
            &json!({"name": "Static", "procedure": {"type": "static"}, "boundary_conditions": ["Clamp"], "loads": ["TipZ"]}),
        )
        .unwrap();

        let stiff_reply = s.execute("solve.static", &json!({"step": "Static"})).unwrap();
        let first_model = s.model.clone();
        let u_stiff = stiff_reply["max_displacement"]["value"].as_f64().unwrap();
        assert!(u_stiff > 0.0);

        // Rotate 90 deg about X: per-element orientations rotate [0, 1, 0] -> [0, 0, 1] so Z bending softens ~9x.
        s.execute("assembly.instance.move", &json!({"instance": "Beam:1", "origin": [0, 0, 0], "axis": [1, 0, 0], "angle": 90})).unwrap();
        for e in 1..=4u32 {
            let o = s.model.beam_orientation(e).unwrap();
            assert!(o[0].abs() < 1e-12 && o[1].abs() < 1e-12 && (o[2] - 1.0).abs() < 1e-12, "elem {e}: {o:?}");
        }
        let weak_reply = s.execute("solve.static", &json!({"step": "Static"})).unwrap();
        let u_weak = weak_reply["max_displacement"]["value"].as_f64().unwrap();
        let ratio = u_weak / u_stiff;
        assert!(ratio > 8.0 && ratio < 9.5, "expected ~9x deflection ratio after 90 deg roll, got {ratio} ({u_weak} vs {u_stiff})");

        // Undo/redo and bit-exact reset.
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.model.beam_orientation(1), Some([0.0, 1.0, 0.0]));
        s.execute("edit.redo", &json!({})).unwrap();
        s.execute("assembly.instance.move", &json!({"instance": "Beam:1", "from": "initial", "origin": [0, 0, 0], "axis": [1, 0, 0], "angle": 0}))
            .unwrap();
        assert_eq!(s.model, first_model);
        assert_eq!(s.execute("solve.static", &json!({"step": "Static"})).unwrap(), stiff_reply);

        // Pruning check: editing/clearing per-element orientation after a move must not be overwritten on reset.
        s.execute("assembly.instance.move", &json!({"instance": "Beam:1", "origin": [0, 0, 0], "axis": [1, 0, 0], "angle": 90})).unwrap();
        s.execute("model.beam.orientation", &json!({"element": 1, "orientation": [0, 1, 0]})).unwrap();
        s.execute("model.beam.orientation.clear", &json!({"element": 2})).unwrap();
        s.execute("assembly.instance.move", &json!({"instance": "Beam:1", "reset": true})).unwrap();
        let o1 = s.model.beam_orientation(1).unwrap();
        assert!(o1[0].abs() < 1e-12 && o1[1].abs() < 1e-12 && (o1[2] + 1.0).abs() < 1e-12, "{o1:?}");
        assert_eq!(s.model.beam_orientation(2), None);
        assert_eq!(s.model.beam_orientation(3), Some([0.0, 1.0, 0.0]));
        assert_eq!(s.model.beam_orientation(4), Some([0.0, 1.0, 0.0]));
    }

    /// Connectors whose ends move together rotate `axis` (and full frame when anisotropic) and
    /// restore bit-exact on reset; grounded or single-side connectors refuse by name.
    #[test]
    fn move_instance_rotates_connector_axis_and_refuses_single_side_move() {
        let mut s = rename_session();
        s.execute("assembly.instance.set", &json!({"name": "Jaw1Body", "instance": "Jaw:1"})).unwrap();
        s.execute("assembly.instance.set", &json!({"name": "Jaw2Body", "instance": "Jaw:2"})).unwrap();
        s.execute("model.reference_point.create", &json!({"name": "Rp1", "xyz": [100, 0, 0]})).unwrap();
        s.execute("model.reference_point.create", &json!({"name": "Rp2", "xyz": [110, 0, 0]})).unwrap();
        s.execute("model.reference_point.create", &json!({"name": "RpBase", "xyz": [0, 0, 0]})).unwrap();
        s.execute("model.coupling.create", &json!({"name": "C1", "reference_point": "Rp1", "set": "Jaw2Body", "kind": "kinematic"})).unwrap();
        s.execute("model.coupling.create", &json!({"name": "C2", "reference_point": "Rp2", "set": "Jaw2Body", "kind": "kinematic"})).unwrap();
        s.execute("model.coupling.create", &json!({"name": "CBase", "reference_point": "RpBase", "set": "Jaw1Body", "kind": "kinematic"})).unwrap();
        s.execute(
            "model.connector.create",
            &json!({"name": "Hinge2", "kind": "hinge", "first": {"reference_point": "Rp1"}, "second": {"reference_point": "Rp2"}, "axis": [0, 0, 1]}),
        )
        .unwrap();
        s.execute(
            "model.connector.create",
            &json!({
                "name": "Bush2",
                "kind": "bushing",
                "first": {"reference_point": "Rp1"},
                "second": {"reference_point": "Rp2"},
                "stiffness": [10, 20, 30, 0, 0, 0]
            }),
        )
        .unwrap();
        let first_model = s.model.clone();

        // Both ends belong to Jaw:2 -> 90 deg rotation about X rotates hinge axis and bushing frame.
        s.execute("assembly.instance.move", &json!({"instance": "Jaw:2", "origin": [0, 0, 0], "axis": [1, 0, 0], "angle": 90})).unwrap();
        let h_axis = s.model.connector("Hinge2").unwrap().axis.unwrap();
        assert!(h_axis[0].abs() < 1e-12 && (h_axis[1] + 1.0).abs() < 1e-12 && h_axis[2].abs() < 1e-12, "{h_axis:?}");
        let b_frame = s.model.connector("Bush2").unwrap().frame().unwrap();
        assert!((b_frame[1][2] - 1.0).abs() < 1e-12 && (b_frame[2][1] + 1.0).abs() < 1e-12, "{b_frame:?}");

        // Undo/redo and bit-exact reset (including restoring `axis: None, axis2: None` on Bush2).
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.model, first_model);
        s.execute("edit.redo", &json!({})).unwrap();
        s.execute("assembly.instance.move", &json!({"instance": "Jaw:2", "reset": true})).unwrap();
        assert_eq!(s.model, first_model);

        // Grounded connector on Jaw:2 refuses by name without mutating the model.
        s.execute("model.connector.create", &json!({"name": "GroundJ2", "kind": "rigid", "first": {"reference_point": "Rp1"}})).unwrap();
        let snap = s.model.clone();
        let err = s
            .execute("assembly.instance.move", &json!({"instance": "Jaw:2", "origin": [0, 0, 0], "axis": [0, 0, 1], "angle": 90}))
            .unwrap_err()
            .to_string();
        assert!(err.contains("GroundJ2"), "{err}");
        assert_eq!(s.model, snap);

        // Two-point connector spanning moved Jaw:2 and unmoved Jaw:1 refuses by name.
        s.execute("model.connector.delete", &json!({"name": "GroundJ2"})).unwrap();
        s.execute(
            "model.connector.create",
            &json!({"name": "JawBridge", "kind": "hinge", "first": {"reference_point": "Rp1"}, "second": {"reference_point": "RpBase"}, "axis": [0, 0, 1]}),
        )
        .unwrap();
        let snap = s.model.clone();
        let err = s
            .execute("assembly.instance.move", &json!({"instance": "Jaw:2", "origin": [0, 0, 0], "axis": [0, 0, 1], "angle": 90}))
            .unwrap_err()
            .to_string();
        assert!(err.contains("JawBridge"), "{err}");
        assert_eq!(s.model, snap);
    }

    /// Anisotropic `PointMass::inertia` rotates as `R · J · Rᵀ`, stays unchanged on pure
    /// translation, restores bit-exact on reset, and refuses mixed targets by name.
    #[test]
    fn move_instance_rotates_point_mass_inertia_and_resets_bit_exact() {
        let mut s = rename_session();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        s.execute("assembly.instance.set", &json!({"name": "Jaw2Body", "instance": "Jaw:2"})).unwrap();
        s.execute("assembly.instance.set", &json!({"name": "AllJaws", "component": "Jaw"})).unwrap();
        s.execute("model.reference_point.create", &json!({"name": "RotorRP", "xyz": [0.1, 0, 0]})).unwrap();
        s.execute("model.coupling.create", &json!({"name": "CRotor", "reference_point": "RotorRP", "set": "Jaw2Body", "kind": "kinematic"})).unwrap();
        let j0 = [10.0, 25.0, 40.0, 3.0, 4.0, 5.0];
        s.execute("model.mass.create", &json!({"name": "RotorMass", "target": {"reference_point": "RotorRP"}, "mass": 2.0, "inertia": j0})).unwrap();
        let first_model = s.model.clone();

        // Pure translation leaves inertia bit-exact.
        s.execute("assembly.instance.move", &json!({"instance": "Jaw:2", "translate": [0.05, 0, 0]})).unwrap();
        assert_eq!(s.model.mass("RotorMass").unwrap().inertia, Some(j0));

        // 90 deg rotation about Z swaps Ixx/Iyy and transforms products: [25, 10, 40, -3, -5, 4].
        s.execute("assembly.instance.move", &json!({"instance": "Jaw:2", "from": "initial", "origin": [0, 0, 0], "axis": [0, 0, 1], "angle": 90}))
            .unwrap();
        let j90 = s.model.mass("RotorMass").unwrap().inertia.unwrap();
        let want = [25.0, 10.0, 40.0, -3.0, -5.0, 4.0];
        for (k, (&got, &exp)) in j90.iter().zip(&want).enumerate() {
            assert!((got - exp).abs() < 1e-12, "component {k}: {j90:?} vs {want:?}");
        }

        // Undo/redo and bit-exact reset.
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.model.mass("RotorMass").unwrap().inertia, Some(j0));
        s.execute("edit.redo", &json!({})).unwrap();
        s.execute("assembly.instance.move", &json!({"instance": "Jaw:2", "reset": true})).unwrap();
        assert_eq!(s.model, first_model);

        // Mixed target refuses by point-mass name without mutating the model.
        s.execute("model.mass.create", &json!({"name": "SharedInertia", "target": {"set": "AllJaws"}, "inertia": [10.0, 20.0, 30.0, 0.0, 0.0, 0.0]}))
            .unwrap();
        let snap = s.model.clone();
        let err = s
            .execute("assembly.instance.move", &json!({"instance": "Jaw:2", "origin": [0, 0, 0], "axis": [0, 0, 1], "angle": 90}))
            .unwrap_err()
            .to_string();
        assert!(err.contains("SharedInertia"), "{err}");
        assert_eq!(s.model, snap);
    }

    /// Initial stresses on moved nodes rotate as `R · σ · Rᵀ` (keeping static warpage response
    /// invariant under a 90 deg Z turn), unmoved nodes in the same stress field and initial
    /// temperatures remain bit-exact unchanged, and returning to initial restores exact bits.
    #[test]
    fn move_instance_rotates_initial_stress_preserves_solve_and_keeps_temperature() {
        use std::collections::BTreeMap;

        use fieldcraft_model::InitialField;

        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        let mk_inst = |id: &str, name: &str, body: &str| fieldcraft_model::PartInstance {
            id: id.into(),
            occurrence_path: vec![1],
            name: name.into(),
            path: name.into(),
            component: body.into(),
            parent: None,
            transform: fieldcraft_model::PartInstance::IDENTITY_TRANSFORM,
            initial_transform: None,
            bodies: vec![body.into()],
            visible: true,
            suppressed: false,
        };
        s.model.set_instances(vec![mk_inst("1", "Bar:1", "Bar"), mk_inst("2", "Base:1", "Base")]).unwrap();

        let (l, b, h) = (0.1, 0.02, 0.02);
        let bar_corners = [[0.0, 0.0, 0.0], [l, 0.0, 0.0], [l, b, 0.0], [0.0, b, 0.0], [0.0, 0.0, h], [l, 0.0, h], [l, b, h], [0.0, b, h]];
        for (i, xyz) in bar_corners.into_iter().enumerate() {
            s.model.set_node(i as u32 + 1, xyz).unwrap();
        }
        let base_corners =
            [[0.0, 0.5, 0.0], [b, 0.5, 0.0], [b, 0.5 + b, 0.0], [0.0, 0.5 + b, 0.0], [0.0, 0.5, h], [b, 0.5, h], [b, 0.5 + b, h], [0.0, 0.5 + b, h]];
        for (i, xyz) in base_corners.into_iter().enumerate() {
            s.model.set_node(i as u32 + 9, xyz).unwrap();
        }
        s.model.set_element(1, fieldcraft_model::ElementKind::Hex8, (1..=8).collect()).unwrap();
        s.model.set_element(2, fieldcraft_model::ElementKind::Hex8, (9..=16).collect()).unwrap();
        let t_bar = s.model.geometry_tag(&fieldcraft_model::GeometryRef::body("Bar").unwrap()).unwrap();
        let t_base = s.model.geometry_tag(&fieldcraft_model::GeometryRef::body("Base").unwrap()).unwrap();
        s.model.tag_element(1, t_bar).unwrap();
        s.model.tag_element(2, t_base).unwrap();

        s.execute("model.set.create", &json!({"name": "AllSolids", "elements": [1, 2]})).unwrap();
        s.execute("model.set.create", &json!({"name": "BarRoot", "nodes": [1, 4, 5, 8]})).unwrap();
        s.execute("model.set.create", &json!({"name": "BaseAll", "nodes": [9, 10, 11, 12, 13, 14, 15, 16]})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 2.0e11, "poisson": 0.3}})).unwrap();
        s.execute("model.section.create", &json!({"name": "Solid", "set": "AllSolids", "material": "Steel", "kind": {"type": "solid"}})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "FixBarRoot", "type": "fixed", "target": {"set": "BarRoot"}})).unwrap();
        s.execute("model.boundary_condition.create", &json!({"name": "FixBase", "type": "fixed", "target": {"set": "BaseAll"}})).unwrap();
        s.execute("model.step.create", &json!({"name": "Static", "procedure": {"type": "static"}, "boundary_conditions": ["FixBarRoot", "FixBase"]}))
            .unwrap();

        // Linear σ_xx through Z on Bar (tension on top, compression on bottom) + constant σ_xx on Base.
        let mut stress_map = BTreeMap::new();
        for n in 1..=4u32 {
            stress_map.insert(n, [-30e6, 0.0, 0.0, 0.0, 0.0, 0.0]);
        }
        for n in 5..=8u32 {
            stress_map.insert(n, [30e6, 0.0, 0.0, 0.0, 0.0, 0.0]);
        }
        let base_sigma = [50e6, 0.0, 0.0, 0.0, 0.0, 0.0];
        for n in 9..=16u32 {
            stress_map.insert(n, base_sigma);
        }
        s.model.set_initial_field("Residual", InitialField::Stress { values: stress_map, source: "test".into() }).unwrap();
        let temp_map: BTreeMap<u32, f64> = (1..=8u32).map(|n| (n, 350.0)).chain((9..=16u32).map(|n| (n, 300.0))).collect();
        s.model.set_initial_field("InitTemp", InitialField::Temperature { values: temp_map.clone(), source: "test".into() }).unwrap();

        let first_reply = s.execute("solve.static", &json!({"step": "Static"})).unwrap();
        let first_model = s.model.clone();
        let u0 = first_reply["max_displacement"]["value"].as_f64().unwrap();
        assert!(u0 > 0.0);

        // Rotate Bar:1 90 deg about Z: σ_xx rotates to σ_yy, Base stresses and InitTemp stay untouched.
        s.execute("assembly.instance.move", &json!({"instance": "Bar:1", "origin": [0, 0, 0], "axis": [0, 0, 1], "angle": 90})).unwrap();
        let InitialField::Stress { values: s90, .. } = s.model.initial_field("Residual").unwrap() else {
            panic!("expected stress field");
        };
        assert!(s90[&5][0].abs() < 1e-6 && (s90[&5][1] - 30e6).abs() < 1e-6, "{:?}", s90[&5]);
        assert!(s90[&1][0].abs() < 1e-6 && (s90[&1][1] + 30e6).abs() < 1e-6, "{:?}", s90[&1]);
        assert_eq!(s90[&9], base_sigma);
        let InitialField::Temperature { values: t90, .. } = s.model.initial_field("InitTemp").unwrap() else {
            panic!("expected temperature field");
        };
        assert_eq!(t90, &temp_map);

        let rot_reply = s.execute("solve.static", &json!({"step": "Static"})).unwrap();
        let u90 = rot_reply["max_displacement"]["value"].as_f64().unwrap();
        assert!((u90 - u0).abs() < 1e-6 * u0, "rotated residual warpage {u90} vs {u0}");

        // Undo/redo and bit-exact reset.
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.model, first_model);
        s.execute("edit.redo", &json!({})).unwrap();
        s.execute("assembly.instance.move", &json!({"instance": "Bar:1", "from": "initial", "origin": [0, 0, 0], "axis": [0, 0, 1], "angle": 0}))
            .unwrap();
        assert_eq!(s.model, first_model);
        assert_eq!(s.execute("solve.static", &json!({"step": "Static"})).unwrap(), first_reply);

        // Pruning check: deleting the stress field after moving must not resurrect it on reset.
        s.execute("assembly.instance.move", &json!({"instance": "Bar:1", "origin": [0, 0, 0], "axis": [0, 0, 1], "angle": 90})).unwrap();
        s.execute("model.initial_field.delete", &json!({"name": "Residual"})).unwrap();
        s.execute("assembly.instance.move", &json!({"instance": "Bar:1", "reset": true})).unwrap();
        assert!(s.model.initial_field("Residual").is_none());
    }

    /// Rotating a body carrying an orthotropic material refuses by name, while pure translation
    /// and reset succeed cleanly.
    #[test]
    fn move_instance_refuses_orthotropic_rotation_and_allows_translation() {
        let mut s = rename_session();
        s.execute("assembly.instance.set", &json!({"name": "Jaw2Body", "instance": "Jaw:2"})).unwrap();
        s.execute(
            "model.material.create",
            &json!({
                "name": "Carbon",
                "elastic": {"type": "engineering_constants", "young": [140000, 10000, 10000], "poisson": [0.3, 0.3, 0.4], "shear": [5000, 5000, 3800]}
            }),
        )
        .unwrap();
        s.execute("model.section.create", &json!({"name": "CarbonSec", "set": "Jaw2Body", "material": "Carbon", "kind": {"type": "solid"}})).unwrap();
        let snap = s.model.clone();

        let err = s
            .execute("assembly.instance.move", &json!({"instance": "Jaw:2", "origin": [0, 0, 0], "axis": [0, 0, 1], "angle": 30}))
            .unwrap_err()
            .to_string();
        assert!(err.contains("Carbon") && err.contains("CarbonSec"), "{err}");
        assert_eq!(s.model, snap);

        // Pure translation succeeds and reset restores bit-exact state.
        let moved = s.execute("assembly.instance.move", &json!({"instance": "Jaw:2", "translate": [15, 0, 0]})).unwrap();
        assert_eq!(moved["changed"], json!(true));
        s.execute("assembly.instance.move", &json!({"instance": "Jaw:2", "reset": true})).unwrap();
        assert_eq!(s.model, snap);
    }

    /// Moving a body referenced by a `CyclicSymmetry` refuses by name without mutating the model,
    /// while moving an unreferenced body in the same assembly succeeds.
    #[test]
    fn move_instance_refuses_cyclic_symmetry_by_name() {
        let mut s = Session::default();
        let mk_inst = |id: &str, name: &str, body: &str| fieldcraft_model::PartInstance {
            id: id.into(),
            occurrence_path: vec![1],
            name: name.into(),
            path: name.into(),
            component: body.into(),
            parent: None,
            transform: fieldcraft_model::PartInstance::IDENTITY_TRANSFORM,
            initial_transform: None,
            bodies: vec![body.into()],
            visible: true,
            suppressed: false,
        };
        s.model.set_instances(vec![mk_inst("1", "Sector:1", "Sector"), mk_inst("2", "Housing:1", "Housing")]).unwrap();
        for (l, p) in [(1, [0.01, 0.0, 0.0]), (2, [0.02, 0.0, 0.0]), (3, [0.0, 0.01, 0.0]), (4, [0.0, 0.02, 0.0])] {
            s.model.set_node(l, p).unwrap();
        }
        s.model.set_element(1, fieldcraft_model::ElementKind::Quad4, vec![1, 2, 4, 3]).unwrap();
        let t_sec = s.model.geometry_tag(&fieldcraft_model::GeometryRef::face("Sector", "F1").unwrap()).unwrap();
        s.model.tag_element(1, t_sec).unwrap();
        s.execute("model.set.create", &json!({"name": "LowCut", "nodes": [1, 2]})).unwrap();
        s.execute("model.set.create", &json!({"name": "HighCut", "nodes": [3, 4]})).unwrap();
        s.execute(
            "model.cyclic_symmetry.create",
            &json!({"name": "BladeCyc", "origin": [0, 0, 0], "direction": [0, 0, 1], "sectors": 4, "low": "LowCut", "high": "HighCut"}),
        )
        .unwrap();

        let snap = s.model.clone();
        for params in [
            json!({"instance": "Sector:1", "translate": [10, 0, 0]}),
            json!({"instance": "Sector:1", "origin": [0, 0, 0], "axis": [0, 0, 1], "angle": 45}),
        ] {
            let err = s.execute("assembly.instance.move", &params).unwrap_err().to_string();
            assert!(err.contains("BladeCyc"), "{params}: {err}");
            assert_eq!(s.model, snap);
        }

        // Unreferenced Housing:1 moves cleanly.
        let moved = s.execute("assembly.instance.move", &json!({"instance": "Housing:1", "translate": [0, 20, 0]})).unwrap();
        assert_eq!(moved["changed"], json!(true));
    }

    #[test]
    fn partition_on_moved_instance_cuts_at_world_datum() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Jaw"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 4, "body_name": "Block"}},
            {"command": "component.activate", "params": {"component": "root"}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let dir = crate::tests::TempDir::new();
        let path = dir.path().join("jaw.solidcraft");
        std::fs::write(&path, &bytes).unwrap();

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path.to_str().unwrap()})).unwrap();
        s.execute("assembly.instance.move", &json!({"instance": "Jaw:1", "translate": [20, 0, 0]})).unwrap();
        s.execute("geometry.datum", &json!({"name": "X25", "by": {"type": "offset", "plane": "yz", "offset": 25}})).unwrap();
        let rep = s.execute("geometry.partition", &json!({"name": "CutMoved", "datum": "X25"})).unwrap();
        let cells = rep["cells"].as_array().unwrap();
        assert_eq!(cells.len(), 2, "{rep}");
        let design = s.design.as_deref().unwrap();
        let mut xs: Vec<f64> = cells.iter().map(|c| design.body(c.as_str().unwrap()).unwrap().measure().unwrap().centroid[0]).collect();
        xs.sort_by(f64::total_cmp);
        assert!((xs[0] - 22.5).abs() < 1e-6 && (xs[1] - 27.5).abs() < 1e-6, "{xs:?}");

        // Reset + save/reopen must preserve the partition geometry at X=0..5 and X=5..10 (Thread #2).
        s.execute("assembly.instance.move", &json!({"instance": "Jaw:1", "reset": true})).unwrap();
        let save_path = dir.path().join("after_reset.fieldcraft");
        s.execute("file.save_as", &json!({"path": save_path.to_str().unwrap()})).unwrap();
        let mut s2 = Session::default();
        s2.execute("file.open", &json!({"path": save_path.to_str().unwrap()})).unwrap();
        let d2 = s2.design.as_deref().unwrap();
        assert_eq!(d2.bodies.len(), 2, "reopened design must retain both partition cells");
        let mut xs2: Vec<f64> = d2.bodies.iter().map(|b| b.measure().unwrap().centroid[0]).collect();
        xs2.sort_by(f64::total_cmp);
        assert!((xs2[0] - 2.5).abs() < 1e-6 && (xs2[1] - 7.5).abs() < 1e-6, "{xs2:?}");

        // Partition first, move, then default-target partition again resolves cell ownership via source body (Thread #1).
        s2.execute("assembly.instance.move", &json!({"instance": "Jaw:1", "translate": [20, 0, 0]})).unwrap();
        s2.execute("geometry.datum", &json!({"name": "X27", "by": {"type": "offset", "plane": "yz", "offset": 27}})).unwrap();
        let rep2 = s2.execute("geometry.partition", &json!({"name": "CutMovedCell", "datum": "X27"})).unwrap();
        assert_eq!(rep2["cells"].as_array().unwrap().len(), 2, "{rep2}");
        assert_eq!(s2.design.as_deref().unwrap().bodies.len(), 3);
    }

    #[test]
    fn default_target_partition_allows_unintersected_moved_instance() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "A"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 4, "body_name": "BoxA"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "component.create", "params": {"name": "B"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 4, "body_name": "BoxB"}},
            {"command": "component.activate", "params": {"component": "root"}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let dir = crate::tests::TempDir::new();
        let path = dir.path().join("ab.solidcraft");
        std::fs::write(&path, &bytes).unwrap();

        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path.to_str().unwrap()})).unwrap();
        s.execute("assembly.instance.move", &json!({"instance": "B:1", "translate": [120, 0, 0]})).unwrap();
        s.execute("geometry.datum", &json!({"name": "X5", "by": {"type": "offset", "plane": "yz", "offset": 5}})).unwrap();
        let rep = s.execute("geometry.partition", &json!({"name": "CutA", "datum": "X5"})).unwrap();
        assert_eq!(rep["cells"].as_array().unwrap().len(), 2, "{rep}");
        assert_eq!(s.design.as_deref().unwrap().bodies.len(), 3);
    }

    #[test]
    fn world_bases_restore_load_vectors_survive_unrelated_sets_and_drop_on_section_owner_change() {
        let mut s = Session::default();
        let mk_inst = |id: &str, name: &str, body: &str| fieldcraft_model::PartInstance {
            id: id.into(),
            occurrence_path: vec![1],
            name: name.into(),
            path: name.into(),
            component: body.into(),
            parent: None,
            transform: fieldcraft_model::PartInstance::IDENTITY_TRANSFORM,
            initial_transform: None,
            bodies: vec![body.into()],
            visible: true,
            suppressed: false,
        };
        s.model.set_instances(vec![mk_inst("1", "Part:1", "Part")]).unwrap();
        for (l, p) in [(1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]), (3, [1.0, 1.0, 0.0]), (4, [0.0, 1.0, 0.0])] {
            s.model.set_node(l, p).unwrap();
        }
        s.model.set_element(1, fieldcraft_model::ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        let tag = s.model.geometry_tag(&fieldcraft_model::GeometryRef::face("Part", "F1").unwrap()).unwrap();
        s.model.tag_element(1, tag).unwrap();
        s.execute("model.set.create", &json!({"name": "part_el", "elements": [1], "faces": [[1, 1]]})).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 2e11, "poisson": 0.3}})).unwrap();
        s.execute("model.reference_point.create", &json!({"name": "RP", "xyz": [10.0, 0.0, 0.0]})).unwrap();
        s.execute(
            "model.section.create",
            &json!({"name": "gps", "set": "part_el", "material": "Steel", "kind": {"type": "generalized_plane_strain", "thickness": 1.0}, "reference_point": "RP"}),
        )
        .unwrap();
        s.execute(
            "model.load.create",
            &json!({"name": "Rem", "type": "remote_load", "set": "part_el", "point": [1.0, 2.0, 3.0], "force": [10.0, 20.0, 30.0], "moment": [4.0, 5.0, 6.0]}),
        )
        .unwrap();
        s.execute(
            "model.load.create",
            &json!({"name": "Bear", "type": "bearing_load", "set": "part_el", "origin": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0], "force": [100.0, 0.0, 0.0]}),
        )
        .unwrap();

        let rem_before = s.model.load("Rem").cloned().unwrap();
        let bear_before = s.model.load("Bear").cloned().unwrap();
        let rp_before = s.model.reference_point("RP").copied().unwrap();

        // Rotate by 37°, create an unrelated set, then reset: load vectors and RP must restore bit-for-bit.
        s.execute("assembly.instance.move", &json!({"instance": "Part:1", "origin": [0, 0, 0], "axis": [0, 0, 1], "angle": 37.0})).unwrap();
        s.execute("model.set.create", &json!({"name": "unrelated", "nodes": [1]})).unwrap();
        s.execute("assembly.instance.move", &json!({"instance": "Part:1", "reset": true})).unwrap();
        assert_eq!(s.model.load("Rem"), Some(&rem_before));
        assert_eq!(s.model.load("Bear"), Some(&bear_before));
        assert_eq!(s.model.reference_point("RP"), Some(&rp_before));

        // Rotate again, detach RP from its section owner, then reset: RP must NOT be rewritten back.
        s.execute("assembly.instance.move", &json!({"instance": "Part:1", "origin": [0, 0, 0], "axis": [0, 0, 1], "angle": 90.0})).unwrap();
        let rp_moved = s.model.reference_point("RP").copied().unwrap();
        s.execute(
            "model.section.edit",
            &json!({"name": "gps", "set": "part_el", "material": "Steel", "kind": {"type": "plane_stress", "thickness": 1.0}}),
        )
        .unwrap();
        s.execute("assembly.instance.move", &json!({"instance": "Part:1", "reset": true})).unwrap();
        assert_eq!(s.model.reference_point("RP"), Some(&rp_moved), "detached RP must not be overwritten on reset");
    }

    /// Source-frame cuts in `mesh.plan.apply` convert to world coordinates before capturing
    /// `body_transforms` on moved instances, and `mesh.tag.clear` invalidates cached world bases
    /// when mesh classification detaches a coupled reference point.
    #[test]
    fn plan_cut_on_moved_source_body_and_tag_clear_invalidates_world_base() {
        // 1. Source-frame plan cut at X = 5 on a box moved by +20 along X divides it at world X = 25.
        let bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [
                {"command": "component.create", "params": {"name": "Block"}},
                {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "body_name": "B"}}
            ]})
            .to_string(),
        )
        .unwrap();
        let (_dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let body = s.design.as_deref().unwrap().bodies[0].name.clone();
        s.execute("assembly.instance.move", &json!({"instance": "Block:1", "translate": [20.0, 0.0, 0.0]})).unwrap();
        let plan = fieldcraft_model::MeshPlan {
            body: body.clone(),
            size: 0.005,
            tolerance: None,
            layers: 1,
            mesher: fieldcraft_model::PlanMesher::default(),
            direction: None,
            directions: Vec::new(),
            features: Vec::new(),
            cuts: vec![fieldcraft_model::PlanCut {
                point: [0.002, 0.002, 0.002],
                normal: [1.0, 0.0, 0.0],
                role: fieldcraft_model::CutRole::default(),
                feature: None,
                reason: "split".into(),
            }],
            rings: Vec::new(),
            copies: Vec::new(),
            unmapped: Vec::new(),
            notes: Vec::new(),
        };
        s.model.set_mesh_plan("Half", plan).unwrap();
        let reply = s.execute("mesh.plan.apply", &json!({"plan": "Half"})).unwrap();
        let skipped = reply.get("skipped_cuts").and_then(serde_json::Value::as_array).map_or(0, Vec::len);
        assert_eq!(skipped, 0, "source-frame plan cut on moved body must not be skipped: {reply}");
        let (pt, _) = s.model.datum("Half-cut1").and_then(|d| d.plane()).expect("Half-cut1 plane");
        assert!((pt[0] - 0.022).abs() < 1e-9, "expected world datum at X = 22 mm (0.022 m), got {pt:?}");

        // 2. `mesh.tag.clear` detaches an RP coupled to an element set so later moves leave it behind.
        let mut s2 = Session::default();
        s2.execute("geometry.open", &json!({"path": path})).unwrap();
        let body2 = s2.design.as_deref().unwrap().bodies[0].name.clone();
        let face2 = s2.design.as_deref().unwrap().bodies[0].faces()[0].name.clone();
        s2.execute("mesh.node.add", &json!({"label": 1, "xyz": [0.0, 0.0, 0.0]})).unwrap();
        s2.execute("mesh.node.add", &json!({"label": 2, "xyz": [1.0, 0.0, 0.0]})).unwrap();
        s2.execute("mesh.node.add", &json!({"label": 3, "xyz": [1.0, 1.0, 0.0]})).unwrap();
        s2.execute("mesh.node.add", &json!({"label": 4, "xyz": [0.0, 1.0, 0.0]})).unwrap();
        s2.execute("mesh.element.add", &json!({"label": 1, "kind": "quad4", "nodes": [1, 2, 3, 4]})).unwrap();
        s2.execute("mesh.tag", &json!({"geometry": {"body": body2, "face": face2}, "elements": [1]})).unwrap();
        s2.execute("model.set.create", &json!({"name": "el1", "elements": [1]})).unwrap();
        s2.execute("model.reference_point.create", &json!({"name": "RP", "xyz": [0.0, 0.0, 0.0]})).unwrap();
        s2.execute("model.coupling.create", &json!({"name": "C", "reference_point": "RP", "set": "el1", "kind": "kinematic"})).unwrap();
        s2.execute("assembly.instance.move", &json!({"instance": "Block:1", "translate": [10.0, 0.0, 0.0]})).unwrap();
        let rp_after_first = s2.model.reference_point("RP").unwrap().xyz;
        assert!((rp_after_first[0] - 0.010).abs() < 1e-9, "{rp_after_first:?}");
        s2.execute("mesh.tag.clear", &json!({})).unwrap();
        s2.execute("assembly.instance.move", &json!({"instance": "Block:1", "translate": [10.0, 0.0, 0.0]})).unwrap();
        let rp_after_detach = s2.model.reference_point("RP").unwrap().xyz;
        assert!((rp_after_detach[0] - 0.010).abs() < 1e-9, "detached RP must stay at X = 10 mm (0.010 m), got {rp_after_detach:?}");

        // 3. Default symmetric `mesh.plan.apply` on a translated symmetric two-hole plate uses
        //    world symmetry planes for cutting, fundamental-cell selection and mirroring.
        let sym_bytes = fieldcraft_geometry::script_design(
            &json!({"commands": [
                {"command": "component.create", "params": {"name": "Plate"}},
                {"command": "solid.box", "params": {"length": 20, "width": 10, "height": 5, "body_name": "P"}},
                {"command": "solid.cylinder", "params": {"diameter": 4, "height": 5, "base": [5, 5, 0], "operation": "cut", "targets": ["P"]}},
                {"command": "solid.cylinder", "params": {"diameter": 4, "height": 5, "base": [15, 5, 0], "operation": "cut", "targets": ["P"]}}
            ]})
            .to_string(),
        )
        .unwrap();
        let (_sym_dir, sym_path) = crate::tests::design_file(&sym_bytes);
        let mut s3 = Session::default();
        s3.execute("geometry.open", &json!({"path": sym_path})).unwrap();
        let body3 = s3.design.as_deref().unwrap().bodies[0].name.clone();
        s3.execute("assembly.instance.move", &json!({"instance": "Plate:1", "translate": [20.0, 0.0, 0.0]})).unwrap();
        let sym_plan = s3.execute("mesh.plan", &json!({"body": body3, "size": 2.0, "layers": 1})).unwrap();
        let sym_reply = s3.execute("mesh.plan.apply", &json!({"plan": sym_plan["name"]})).unwrap();
        let sym_planes = sym_reply.get("symmetry").and_then(serde_json::Value::as_array).expect("symmetric plan reply");
        assert!(!sym_planes.is_empty(), "translated symmetric plate must preserve symmetry: {sym_reply}");
        assert_eq!(sym_reply["cells"].as_array().map(Vec::len), Some(2), "{sym_reply}");
        assert_eq!(sym_reply["all_hex"], json!(true), "{sym_reply}");
        let x_plane = sym_planes
            .iter()
            .find(|p| p["normal"].as_array().is_some_and(|n| n[0].as_f64().is_some_and(|v| v.abs() > 0.9)))
            .expect("X symmetry plane");
        let x_off = x_plane["offset"].as_f64().unwrap();
        assert!((x_off.abs() - 30.0).abs() < 1e-6, "expected shifted X symmetry plane at 30 mm, got {x_off}");
    }
}
