//! SolidCraft motion & joint bridge (`model.motion.import`).
//!
//! Maps `.solidcraft` assembly joints, joint dynamics, and motion studies (extracted via
//! `fieldcraft_geometry::motion`) onto FieldCraft model primitives:
//! - [`ReferencePoint`]s at joint anchors (millimetres converted via `crate::units::geometry_point`)
//! - [`Coupling`]s to matched face/body [`Set`]s (avoiding distributing coupling on solid-body sets)
//! - [`BoundaryCondition`]s (`Fixed`, `Displacement`, `Symmetry`) constraining locked DOFs and
//!   prescribing driven joint angles/displacements
//! - [`Spring::Spring`] / [`Spring::Dashpot`] for two-body relative constraints and joint damping
//! - Optional [`Load::Gravity`] (using `fieldcraft_model::units::STANDARD_GRAVITY`) and [`Step`]
//!   (`Static`, `NonlinearStatic` with study `load_path`, `Frequency`, or coupling-free `ExplicitDynamic`)

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_geometry::{
    ImportedJoint, ImportedJointDynamics, ImportedJointKind, ImportedJointSide, ImportedMotionStudy, ImportedStudyKey, MotionSpec, design_file_limit,
    parse_motion_spec, parse_motion_spec_for_design,
};
use fieldcraft_model::units::STANDARD_GRAVITY;
use fieldcraft_model::{
    BoundaryCondition, Coupling, CouplingKind, Direction, Dofs, ElementFace, Entity, ExplicitDynamic, GeometryRef, Load, Model, NonlinearStatic,
    Procedure, ReferencePoint, Set, Severity, Spring, Step, Symmetry, Target, check_name,
};
use serde_json::{Value, json};

use fieldcraft_io::roots::Access;

use super::{file::read_file, file_param, opt};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const IMPORT: CommandSpec = CommandSpec {
    id: "model.motion.import",
    label: "Import motion",
    params: "{path?, prefix?, study?, step_type?, include_gravity?, duration?, coupling?}",
    form: Some(super::forms::MOTION_IMPORT),
    kind: CommandKind::Model,
    requires: &[],
    run: import,
};

/// Minimum vector length considered valid for an axis direction.
const MIN_AXIS_NORM: f64 = 1e-12; // unit-factors: minimum vector norm for joint axis normalization
/// Maximum ASCII length allowed for FieldCraft identifiers.
const MAX_NAME_LEN: usize = 64;
/// Number of interior curve sub-samples inserted per eased motion-study segment.
const EASE_SEGMENTS: usize = 4;
/// Relative threshold to consider a step-function edge distinct without duplicate x.
const STEP_EDGE_EPS: f64 = 1e-6; // unit-factors: normalized load-path fraction step epsilon
/// Translational penalty stiffness for two-body elastic connectors in SI (N/m).
const CONNECTOR_TRANS_STIFFNESS: f64 = 1.0e10;
/// Rotational penalty stiffness for two-body elastic connectors in SI (N*m/rad).
const CONNECTOR_ROT_STIFFNESS: f64 = 1.0e7;
/// Minimum nonzero displacement/factor magnitude for normalizing study curves.
const ZERO_TOL: f64 = 1e-12; // unit-factors: dimensionless comparison tolerance
/// Tolerance for detecting a straight identity ramp (scale == t) on normalized waveforms.
const LINEAR_RAMP_TOL: f64 = 1e-9; // unit-factors: dimensionless normalized waveform tolerance

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum StepKind {
    None,
    Static,
    NonlinearStatic,
    Frequency,
    ExplicitDynamic,
}

impl StepKind {
    fn parse(s: &str) -> Result<Self> {
        match s {
            "none" => Ok(Self::None),
            "static" => Ok(Self::Static),
            "nonlinear_static" => Ok(Self::NonlinearStatic),
            "frequency" => Ok(Self::Frequency),
            "explicit_dynamic" => Ok(Self::ExplicitDynamic),
            other => Err(EngineError::invalid(
                "step_type",
                format!("unknown step_type `{other}` (expected none, static, nonlinear_static, frequency, or explicit_dynamic)"),
            )),
        }
    }
}

/// Resolution result for attaching one joint side to the FieldCraft model.
#[derive(Debug, Clone)]
enum SideTarget {
    /// Side is grounded and has no meshed body in FieldCraft (fixed world frame).
    WorldGround,
    /// Side resolves to an existing or newly created FieldCraft set.
    MeshSet { set: String, is_surface: bool, grounded_body: bool },
}

#[derive(Default)]
struct ImportReport {
    sets: Vec<String>,
    reference_points: Vec<String>,
    couplings: Vec<String>,
    boundary_conditions: Vec<String>,
    springs: Vec<String>,
    loads: Vec<String>,
    step: Option<String>,
    imported_joints: Vec<Value>,
    skipped_joints: Vec<Value>,
    warnings: Vec<String>,
}

fn import(s: &mut Session, p: &Value) -> Result<Value> {
    let prefix_raw = opt::<String>(p, "prefix")?.unwrap_or_else(|| "motion".to_string());
    let prefix = sanitize_ident(&prefix_raw, "motion");
    let study_query = opt::<String>(p, "study")?.map(|q| q.trim().to_string()).filter(|q| !q.is_empty());
    let step_raw = opt::<String>(p, "step_type")?.unwrap_or_else(|| "nonlinear_static".to_string());
    let step_kind = StepKind::parse(&step_raw)?;
    let include_gravity = opt::<bool>(p, "include_gravity")?.unwrap_or(false);
    let duration = opt::<f64>(p, "duration")?.unwrap_or(1.0);
    if !(duration.is_finite() && duration > 0.0) {
        return Err(EngineError::invalid("duration", "must be a positive finite number"));
    }
    let coupling_raw = opt::<String>(p, "coupling")?.unwrap_or_else(|| "distributing".to_string());
    let requested_coupling = match coupling_raw.as_str() {
        "distributing" => CouplingKind::Distributing,
        "kinematic" => CouplingKind::Kinematic,
        other => return Err(EngineError::invalid("coupling", format!("unknown coupling `{other}` (expected distributing or kinematic)"))),
    };

    let path_opt = match p.get("path") {
        None | Some(Value::Null) => None,
        Some(Value::String(st)) if st.trim().is_empty() => None,
        Some(_) => Some(file_param(s, p, "path", Access::Read)?),
    };

    let spec: MotionSpec = match path_opt {
        Some(ref path) => {
            let limit = u64::try_from(design_file_limit(path)).unwrap_or(u64::MAX);
            let bytes = read_file(path, limit)?;
            match s.design.as_deref() {
                Some(design) => parse_motion_spec_for_design(&bytes, design)?,
                None => parse_motion_spec(&bytes)?,
            }
        }
        None => match s.design.as_ref() {
            Some(design) => design.motion().cloned().unwrap_or_else(|| MotionSpec {
                design_name: String::new(),
                format: None,
                units: "mm".to_string(),
                ..MotionSpec::default()
            }),
            None => {
                // Message begins with `open a design first` (required by forms test STATE invariants).
                return Err(EngineError::Params("open a design first, or pass `path` to a .solidcraft file".into()));
            }
        },
    };

    let selected_study: Option<ImportedMotionStudy> = match study_query {
        Some(ref q) => {
            Some(spec.study(q).cloned().ok_or_else(|| EngineError::invalid("study", format!("motion study `{q}` was not found in the design")))?)
        }
        None => spec.studies.first().cloned(),
    };

    let mut report = ImportReport::default();
    report.warnings.extend(spec.warnings.iter().cloned());

    if spec.is_empty() {
        report.warnings.push("the SolidCraft design contains no joints, motion links, or motion studies".into());
        return Ok(build_reply(&spec, selected_study.as_ref(), &report));
    }

    // Index study keys by (joint_id, dof_index).
    let mut study_keys: BTreeMap<(u64, usize), &ImportedStudyKey> = BTreeMap::new();
    if let Some(study) = selected_study.as_ref() {
        for key in &study.keys {
            study_keys.insert((key.joint, key.index), key);
        }
    }

    // Precompute tagged face centroids in `s.model` (SI metres) for face disambiguation when a
    // joint omits explicit persistent face names.
    let model_bodies = collect_model_bodies(&s.model);
    let mut face_centroids = collect_face_centroids(&s.model);
    let mut grounded_bodies_done: BTreeSet<String> = BTreeSet::new();
    let mut active_bcs: Vec<String> = Vec::new();
    let mut driven_profiles: Vec<(String, Vec<[f64; 2]>)> = Vec::new();

    for joint in &spec.joints {
        if joint.suppressed {
            report.skipped_joints.push(json!({
                "id": joint.id,
                "name": joint.name,
                "kind": joint.kind.as_str(),
                "reason": "suppressed in SolidCraft",
            }));
            continue;
        }

        if let Some(reason) = unsupported_joint_reason(&joint.kind, step_kind) {
            report.warnings.push(format!("joint `{}` ({}): {reason}", joint.name, joint.kind.as_str()));
            report.skipped_joints.push(json!({
                "id": joint.id,
                "name": joint.name,
                "kind": joint.kind.as_str(),
                "reason": reason,
            }));
            continue;
        }

        let anchor_m = crate::units::geometry_point(joint.anchor);
        let side_a = resolve_side(s, &joint.a, anchor_m, &prefix, &joint.name, "a", &model_bodies, &mut face_centroids, &mut report)?;
        let side_b = resolve_side(s, &joint.b, anchor_m, &prefix, &joint.name, "b", &model_bodies, &mut face_centroids, &mut report)?;

        let (primary_side, secondary_side) = match (&side_a, &side_b) {
            (Some(SideTarget::WorldGround), Some(SideTarget::WorldGround)) => {
                let reason = "both sides refer to grounded/unmeshed occurrences; nothing to constrain in the mesh".to_string();
                report.warnings.push(format!("joint `{}`: {reason}", joint.name));
                report.skipped_joints.push(json!({"id": joint.id, "name": joint.name, "kind": joint.kind.as_str(), "reason": reason}));
                continue;
            }
            (Some(SideTarget::WorldGround), Some(b @ SideTarget::MeshSet { .. })) => (b.clone(), None),
            (Some(a @ SideTarget::MeshSet { .. }), Some(SideTarget::WorldGround)) => (a.clone(), None),
            (Some(a @ SideTarget::MeshSet { grounded_body: true, .. }), Some(b @ SideTarget::MeshSet { grounded_body: false, .. })) => {
                ensure_grounded_set_fixed(s, a, &prefix, &mut grounded_bodies_done, &mut active_bcs, &mut report)?;
                (b.clone(), None)
            }
            (Some(a @ SideTarget::MeshSet { grounded_body: false, .. }), Some(b @ SideTarget::MeshSet { grounded_body: true, .. })) => {
                ensure_grounded_set_fixed(s, b, &prefix, &mut grounded_bodies_done, &mut active_bcs, &mut report)?;
                (a.clone(), None)
            }
            (Some(a @ SideTarget::MeshSet { .. }), Some(b @ SideTarget::MeshSet { .. })) => (a.clone(), Some(b.clone())),
            // One side exists in FieldCraft while the other side is absent (treat absent side as world ground or warn).
            (Some(a @ SideTarget::MeshSet { .. }), None) if joint.b.grounded => (a.clone(), None),
            (None, Some(b @ SideTarget::MeshSet { .. })) if joint.a.grounded => (b.clone(), None),
            (None, _) | (_, None) => {
                let missing_side = if side_a.is_none() { "a" } else { "b" };
                let occ = if side_a.is_none() { &joint.a } else { &joint.b };
                let reason = format!(
                    "side `{missing_side}` (occurrence {:?}, bodies {:?}) could not be matched to any body, face, or set in the FieldCraft model",
                    occ.occurrence_name.as_deref().unwrap_or(""),
                    occ.bodies
                );
                report.warnings.push(format!("joint `{}`: {reason}", joint.name));
                report.skipped_joints.push(json!({"id": joint.id, "name": joint.name, "kind": joint.kind.as_str(), "reason": reason}));
                continue;
            }
        };

        // Validate two-body explicit restriction honestly.
        if secondary_side.is_some() && step_kind == StepKind::ExplicitDynamic {
            let reason = "explicit dynamic steps reject couplings, so two-body kinematic joints cannot be represented directly".to_string();
            report.warnings.push(format!("joint `{}`: {reason}", joint.name));
            report.skipped_joints.push(json!({"id": joint.id, "name": joint.name, "kind": joint.kind.as_str(), "reason": reason}));
            continue;
        }

        // Compute normalized study profiles and end-of-step displacement/rotation targets for each DOF.
        let dof_targets = compute_joint_dof_targets(joint, selected_study.as_ref(), &study_keys, &mut driven_profiles, &mut report.warnings);

        if let Err(reason) = apply_joint(
            s,
            joint,
            anchor_m,
            &primary_side,
            secondary_side.as_ref(),
            &dof_targets,
            &prefix,
            requested_coupling,
            step_kind,
            &mut active_bcs,
            &mut report,
        )? {
            report.warnings.push(format!("joint `{}` ({}): {reason}", joint.name, joint.kind.as_str()));
            report.skipped_joints.push(json!({
                "id": joint.id,
                "name": joint.name,
                "kind": joint.kind.as_str(),
                "reason": reason,
            }));
            continue;
        }

        // Report unmodeled physical limits / effort / velocity / friction honestly.
        emit_unmodeled_joint_warnings(joint, &mut report.warnings);
        report.imported_joints.push(json!({
            "id": joint.id,
            "name": joint.name,
            "kind": joint.kind.as_str(),
            "two_body": secondary_side.is_some(),
        }));
    }

    // SolidCraft motion links (`gear`, `rack_pinion`, `screw`, `cam`) have no direct relative MPC
    // equation command in FieldCraft; report each link clearly.
    for link in &spec.links {
        let kind_label = link.coupling_kind.as_deref().unwrap_or("motion_link");
        report.warnings.push(format!(
            "motion link ({kind_label}: joint {} DOF {} -> joint {} DOF {}, ratio {}) has no native FieldCraft ratio-coupling primitive and was not imported as a constraint",
            link.a, link.ia, link.b, link.ib, link.ratio
        ));
    }

    // Warn when multiple driven curves have distinct shapes in NonlinearStatic (which supports one
    // global load_path scaling all BoundaryCondition::Displacement values).
    let combined_load_path = merge_driven_profiles(&driven_profiles, &mut report.warnings);

    // Optional gravity load + step creation.
    if step_kind != StepKind::None {
        let mut step_loads = Vec::new();
        if include_gravity {
            let grav_name = unique_name(&format!("{prefix}_gravity"), |n| s.model.load(n).is_some());
            s.model.add_load(&grav_name, Load::Gravity { acceleration: [0.0, 0.0, -STANDARD_GRAVITY], set: None })?;
            report.loads.push(grav_name.clone());
            step_loads.push(grav_name);
        }

        let step_base =
            selected_study.as_ref().map(|st| format!("{prefix}_{}", sanitize_ident(&st.name, "study"))).unwrap_or_else(|| format!("{prefix}_step"));
        let step_name = unique_name(&step_base, |n| s.model.step(n).is_some());

        let procedure = match step_kind {
            StepKind::None => return Err(EngineError::Internal { command: IMPORT.id.into(), message: "unexpected StepKind::None".into() }),
            StepKind::Static => {
                if combined_load_path.is_some() {
                    report.warnings.push("linear static step ignores time-varying load_path and solves at end-of-study joint targets".into());
                }
                Procedure::Static {}
            }
            StepKind::NonlinearStatic => Procedure::NonlinearStatic(NonlinearStatic { load_path: combined_load_path, ..Default::default() }),
            StepKind::Frequency => {
                if !driven_profiles.is_empty() {
                    report.warnings.push(
                        "frequency step ignores non-zero prescribed joint displacements and extracts free modes about the constrained state".into(),
                    );
                }
                Procedure::Frequency { modes: 6, min_hz: None, max_hz: None }
            }
            StepKind::ExplicitDynamic => Procedure::ExplicitDynamic(ExplicitDynamic::new(duration)),
        };

        let mut step = Step::new(&step_name, procedure);
        for bc in &active_bcs {
            step.boundary_conditions.insert(bc.clone());
        }
        for load in &step_loads {
            step.loads.insert(load.clone());
        }
        s.model.add_step(step, None)?;
        report.step = Some(step_name);
    } else if include_gravity {
        report.warnings.push("`include_gravity` was ignored because `step_type` is `none`".into());
    }

    // Run `model.check()` warnings as informative diagnostics too (without aborting on warnings).
    for d in s.model.check() {
        if d.severity == Severity::Warning {
            report.warnings.push(format!("model check warning ({}): {}", d.subject, d.message));
        }
    }

    Ok(build_reply(&spec, selected_study.as_ref(), &report))
}

fn build_reply(spec: &MotionSpec, study: Option<&ImportedMotionStudy>, r: &ImportReport) -> Value {
    json!({
        "design_name": spec.design_name,
        "study": study.map(|st| json!({"id": st.id, "name": st.name, "steps": st.steps, "keys": st.keys.len()})),
        "imported_joints": r.imported_joints,
        "skipped_joints": r.skipped_joints,
        "sets": r.sets,
        "reference_points": r.reference_points,
        "couplings": r.couplings,
        "boundary_conditions": r.boundary_conditions,
        "springs": r.springs,
        "loads": r.loads,
        "step": r.step,
        "warnings": r.warnings,
    })
}

fn unsupported_joint_reason(kind: &ImportedJointKind, step_kind: StepKind) -> Option<String> {
    if kind.is_relation() {
        return Some(format!("geometric assembly relation `{}` is not a structural connector constraint", kind.as_str()));
    }
    match kind {
        ImportedJointKind::PinSlot => Some("pin_slot curved track constraint is not supported in FieldCraft".into()),
        ImportedJointKind::Unsupported(raw) => Some(format!("unsupported SolidCraft joint kind `{raw}`")),
        ImportedJointKind::Revolute | ImportedJointKind::Cylindrical | ImportedJointKind::Planar | ImportedJointKind::Ball
            if step_kind == StepKind::ExplicitDynamic =>
        {
            Some(format!("`{}` requires couplings and rotational DOFs which `solve.explicit` forbids", kind.as_str()))
        }
        _ => None,
    }
}

/// Sanitize arbitrary text into a valid FieldCraft ASCII identifier starting with a letter.
fn sanitize_ident(raw: &str, fallback: &str) -> String {
    let mut out = String::new();
    let mut prev_underscore = false;
    for ch in raw.chars() {
        if ch.is_ascii_alphanumeric() {
            out.push(ch);
            prev_underscore = false;
        } else if (ch == '_' || ch == '-' || ch.is_whitespace()) && !out.is_empty() && !prev_underscore {
            out.push('_');
            prev_underscore = true;
        }
    }
    while out.ends_with('_') {
        out.pop();
    }
    if out.is_empty() || !out.as_bytes()[0].is_ascii_alphabetic() {
        let fb = if fallback.as_bytes().first().is_some_and(u8::is_ascii_alphabetic) { fallback } else { "motion" };
        if out.is_empty() {
            out = fb.to_string();
        } else {
            out = format!("{fb}_{out}");
        }
    }
    if out.len() > MAX_NAME_LEN {
        out.truncate(MAX_NAME_LEN);
        while out.ends_with('_') {
            out.pop();
        }
    }
    if check_name("name", &out).is_err() { "motion".to_string() } else { out }
}

/// Generate a valid `check_name`-compliant unique identifier under `exists`.
fn unique_name(base: &str, exists: impl Fn(&str) -> bool) -> String {
    let clean = sanitize_ident(base, "motion");
    if !exists(&clean) {
        return clean;
    }
    for idx in 1..10_000usize {
        let suffix = format!("_{idx}");
        let max_stem = MAX_NAME_LEN.saturating_sub(suffix.len());
        let stem = &clean[..clean.len().min(max_stem)];
        let candidate = format!("{stem}{suffix}");
        if !exists(&candidate) {
            return candidate;
        }
    }
    clean
}

/// Map `body_name` -> tagged face names already classified in `model`.
fn collect_model_bodies(model: &Model) -> BTreeMap<String, Vec<String>> {
    let mut out: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for entity in model.classification().entities() {
        let entry = out.entry(entity.body.clone()).or_default();
        if let Entity::Face(face) = &entity.entity
            && !entry.contains(face)
        {
            entry.push(face.clone());
        }
    }
    out
}

/// Cached `(body, face_name) -> centroid (m)` for boundary faces in `model`.
fn collect_face_centroids(model: &Model) -> BTreeMap<(String, String), ([f64; 3], bool)> {
    let mut accum: BTreeMap<(String, String), ([f64; 3], usize)> = BTreeMap::new();
    let cls = model.classification();
    for (&elem_label, tags) in cls.elements() {
        for (&local_face, &tag) in &tags.faces {
            let Some(entity) = cls.entity(tag) else { continue };
            let Entity::Face(ref face_name) = entity.entity else { continue };
            let Some(face_nodes) = model.face_nodes(ElementFace { element: elem_label, face: local_face }) else {
                continue;
            };
            let mut sum = [0.0; 3];
            let mut count = 0usize;
            for nl in face_nodes {
                if let Some(node) = model.node(nl) {
                    for (acc, coord) in sum.iter_mut().zip(node.xyz) {
                        *acc += coord;
                    }
                    count += 1;
                }
            }
            if count > 0 {
                let entry = accum.entry((entity.body.clone(), face_name.clone())).or_insert(([0.0; 3], 0));
                for (acc, val) in entry.0.iter_mut().zip(sum) {
                    *acc += val;
                }
                entry.1 += count;
            }
        }
    }
    accum
        .into_iter()
        .map(|(k, (sum, n))| {
            let c = [sum[0] / n as f64, sum[1] / n as f64, sum[2] / n as f64];
            (k, (c, false))
        })
        .collect()
}

fn match_body_name(occ_bodies: &[String], occ_name: Option<&str>, model_bodies: &BTreeMap<String, Vec<String>>) -> Option<String> {
    for candidate in occ_bodies {
        if model_bodies.contains_key(candidate) {
            return Some(candidate.clone());
        }
        if let Some((found, _)) = model_bodies.iter().find(|(b, _)| b.eq_ignore_ascii_case(candidate)) {
            return Some(found.clone());
        }
    }
    if let Some(oname) = occ_name {
        if model_bodies.contains_key(oname) {
            return Some(oname.to_string());
        }
        if let Some((found, _)) = model_bodies.iter().find(|(b, _)| b.eq_ignore_ascii_case(oname)) {
            return Some(found.clone());
        }
    }
    None
}

fn match_set_name(side: &ImportedJointSide, model: &Model) -> Option<String> {
    for f in &side.faces {
        if model.set(f).is_some() {
            return Some(f.clone());
        }
    }
    for b in &side.bodies {
        if model.set(b).is_some() {
            return Some(b.clone());
        }
    }
    if let Some(oname) = side.occurrence_name.as_deref()
        && model.set(oname).is_some()
    {
        return Some(oname.to_string());
    }
    None
}

fn dist2(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    dx * dx + dy * dy + dz * dz
}

/// Resolve one joint side to `SideTarget`, creating a named geometry `Set` if needed.
#[allow(clippy::too_many_arguments)]
fn resolve_side(
    s: &mut Session,
    side: &ImportedJointSide,
    anchor_m: [f64; 3],
    prefix: &str,
    joint_name: &str,
    slot_tag: &str,
    model_bodies: &BTreeMap<String, Vec<String>>,
    face_centroids: &mut BTreeMap<(String, String), ([f64; 3], bool)>,
    report: &mut ImportReport,
) -> Result<Option<SideTarget>> {
    // 1. Check classified bodies/faces in `s.model`.
    if let Some(body) = match_body_name(&side.bodies, side.occurrence_name.as_deref(), model_bodies) {
        let body_faces = model_bodies.get(&body).map(Vec::as_slice).unwrap_or(&[]);
        // Exact face match first.
        let mut chosen_faces: Vec<String> = side.faces.iter().filter_map(|want| body_faces.iter().find(|have| *have == want).cloned()).collect();
        // If SolidCraft didn't carry persistent face tags (or resolved outside), pick nearest
        // unclaimed boundary face on `body` to avoid whole-body kinematic lockups.
        if chosen_faces.is_empty() && !body_faces.is_empty() {
            let best_face = face_centroids
                .iter()
                .filter(|((b, _), (_, claimed))| b == &body && !*claimed)
                .min_by(|(_, (ca, _)), (_, (cb, _))| dist2(*ca, anchor_m).total_cmp(&dist2(*cb, anchor_m)))
                .or_else(|| {
                    face_centroids
                        .iter()
                        .filter(|((b, _), _)| b == &body)
                        .min_by(|(_, (ca, _)), (_, (cb, _))| dist2(*ca, anchor_m).total_cmp(&dist2(*cb, anchor_m)))
                })
                .map(|((_, face), _)| face.clone());
            if let Some(face) = best_face {
                if let Some(entry) = face_centroids.get_mut(&(body.clone(), face.clone())) {
                    entry.1 = true;
                }
                chosen_faces.push(face);
                report.warnings.push(format!(
                    "joint `{joint_name}` side `{slot_tag}`: no matching persistent face name on body `{body}`; selected nearest boundary face `{}`",
                    chosen_faces[0]
                ));
            }
        }

        let refs: Vec<GeometryRef> = if chosen_faces.is_empty() {
            vec![GeometryRef::body(&body)?]
        } else {
            chosen_faces.iter().map(|f| GeometryRef::face(&body, f)).collect::<fieldcraft_model::Result<Vec<_>>>()?
        };
        let set_name = unique_name(&format!("{prefix}_{joint_name}_{slot_tag}"), |n| s.model.set(n).is_some());
        s.model.add_set(&set_name, Set::of_geometry(refs))?;
        report.sets.push(set_name.clone());
        let is_surface = set_is_pure_surface(&s.model, &set_name, !chosen_faces.is_empty());
        return Ok(Some(SideTarget::MeshSet { set: set_name, is_surface, grounded_body: side.grounded }));
    }

    // 2. Fallback to existing user Set matching face/body/occurrence name (supports orphan meshes).
    if let Some(existing_set) = match_set_name(side, &s.model) {
        let is_surface = set_is_pure_surface(&s.model, &existing_set, false);
        return Ok(Some(SideTarget::MeshSet { set: existing_set, is_surface, grounded_body: side.grounded }));
    }

    // 3. Unmeshed grounded occurrence represents the fixed world frame.
    if side.grounded {
        return Ok(Some(SideTarget::WorldGround));
    }

    // 4. Unmeshed design body if open design knows it.
    if let Some(design) = s.design.as_ref() {
        for cand in &side.bodies {
            if design.body(cand).is_some() {
                let refs = if side.faces.is_empty() {
                    vec![GeometryRef::body(cand)?]
                } else {
                    side.faces.iter().map(|f| GeometryRef::face(cand, f)).collect::<fieldcraft_model::Result<Vec<_>>>()?
                };
                let set_name = unique_name(&format!("{prefix}_{joint_name}_{slot_tag}"), |n| s.model.set(n).is_some());
                s.model.add_set(&set_name, Set::of_geometry(refs))?;
                report.sets.push(set_name.clone());
                return Ok(Some(SideTarget::MeshSet { set: set_name, is_surface: !side.faces.is_empty(), grounded_body: side.grounded }));
            }
        }
    }

    Ok(None)
}

/// Whether `set_name` resolves solely to boundary element faces (safe for distributing coupling).
fn set_is_pure_surface(model: &Model, set_name: &str, default_if_unmeshed: bool) -> bool {
    if model.elements().is_empty() {
        return default_if_unmeshed;
    }
    let Ok(resolved) = model.resolve_set(set_name) else {
        return false;
    };
    if resolved.faces.is_empty() {
        // Distributing coupling also supports pure non-collinear node sets (>= 3 nodes without interior solid nodes).
        return resolved.elements.is_empty() && resolved.nodes.len() >= 3;
    }
    let mut face_nodes = BTreeSet::new();
    for f in &resolved.faces {
        if let Some(ns) = model.face_nodes(*f) {
            face_nodes.extend(ns);
        }
    }
    !face_nodes.is_empty() && resolved.nodes.iter().all(|n| face_nodes.contains(n))
}

fn ensure_grounded_set_fixed(
    s: &mut Session,
    side: &SideTarget,
    prefix: &str,
    grounded_done: &mut BTreeSet<String>,
    active_bcs: &mut Vec<String>,
    report: &mut ImportReport,
) -> Result<()> {
    let SideTarget::MeshSet { set, .. } = side else {
        return Ok(());
    };
    if !grounded_done.insert(set.clone()) {
        return Ok(());
    }
    let bc_name = unique_name(&format!("{prefix}_{set}_ground"), |n| s.model.boundary_condition(n).is_some());
    s.model.add_boundary_condition(&bc_name, BoundaryCondition::Fixed { target: Target::Set(set.clone()) })?;
    report.boundary_conditions.push(bc_name.clone());
    active_bcs.push(bc_name);
    Ok(())
}

/// Per-DOF study result: `Some(target_si)` if driven by a study key, else `None` (free).
fn compute_joint_dof_targets(
    joint: &ImportedJoint,
    study: Option<&ImportedMotionStudy>,
    study_keys: &BTreeMap<(u64, usize), &ImportedStudyKey>,
    driven_profiles: &mut Vec<(String, Vec<[f64; 2]>)>,
    warnings: &mut Vec<String>,
) -> Vec<Option<f64>> {
    let dof_count = joint.kind.dofs().len();
    let mut targets = vec![None; dof_count];
    for (idx, slot) in targets.iter_mut().enumerate() {
        let Some(&key) = study_keys.get(&(joint.id, idx)) else {
            continue;
        };
        let is_angle = joint.kind.is_angle(idx);
        let to_si = |raw: f64| if is_angle { raw } else { crate::units::geometry_length(raw) };
        let samples = sample_study_key(key, study.map(|st| st.steps).unwrap_or(1));
        if samples.is_empty() {
            continue;
        }
        let max_abs = samples.iter().fold(0.0f64, |m, p| m.max(p[1].abs()));
        let end_val = samples.last().map_or(0.0, |p| p[1]);
        // Pick end value when non-zero (standard monotonic motion), or peak value for cyclic
        // return-to-zero motion so `u(t) = factor(t) * ref_val` matches everywhere.
        let ref_val_raw = if end_val.abs() > ZERO_TOL * max_abs.max(1.0) {
            end_val
        } else if max_abs > ZERO_TOL {
            samples.iter().max_by(|a, b| a[1].abs().total_cmp(&b[1].abs())).map_or(0.0, |p| p[1])
        } else {
            0.0
        };

        if let Some(expr) = key.exprs.iter().flatten().next() {
            warnings.push(format!(
                "joint `{}` DOF {idx}: expression driver `{expr}` evaluated from keyframe points only; arbitrary runtime expressions are not re-evaluated",
                joint.name
            ));
        }
        if let Some(curve) = key.curves.iter().flatten().next() {
            warnings.push(format!("joint `{}` DOF {idx}: formula curve `{curve}` evaluated from keyframe points only", joint.name));
        }

        let target_si = to_si(ref_val_raw);
        *slot = Some(target_si);

        if ref_val_raw.abs() > ZERO_TOL {
            let mut normalized: Vec<[f64; 2]> = samples.into_iter().map(|p| [p[0], p[1] / ref_val_raw]).collect();
            enforce_load_path_endpoints(&mut normalized);
            driven_profiles.push((format!("{} DOF {}", joint.name, idx), normalized));
        }
    }
    targets
}

/// Sample a `StudyKey` over `[0.0, 1.0]` including eased curves and step edges.
fn sample_study_key(key: &ImportedStudyKey, default_steps: u32) -> Vec<[f64; 2]> {
    if key.points.is_empty() {
        return Vec::new();
    }
    let start_t = key.points.first().map_or(0.0, |p| p[0]);
    let end_t = key.points.last().map_or(f64::from(default_steps.max(1)), |p| p[0]).max(start_t);
    let span = end_t - start_t;
    if span <= ZERO_TOL {
        let v = key.points.last().map_or(0.0, |p| p[1]);
        return vec![[0.0, 0.0], [1.0, v]];
    }

    let mut out = Vec::new();
    for (seg_idx, w) in key.points.windows(2).enumerate() {
        let (Some(a), Some(b)) = (w.first(), w.get(1)) else { continue };
        let fa = ((a[0] - start_t) / span).clamp(0.0, 1.0);
        let fb = ((b[0] - start_t) / span).clamp(0.0, 1.0);
        if fb - fa <= ZERO_TOL {
            continue;
        }
        let easing = key.easings.get(seg_idx).copied().unwrap_or_default();
        if seg_idx == 0 {
            out.push([fa, a[1]]);
        }
        match easing {
            fieldcraft_geometry::ImportedStudyEasing::Linear => {}
            fieldcraft_geometry::ImportedStudyEasing::Step => {
                if fb - fa > 2.0 * STEP_EDGE_EPS {
                    out.push([fb - STEP_EDGE_EPS, a[1]]);
                }
            }
            fieldcraft_geometry::ImportedStudyEasing::EaseIn
            | fieldcraft_geometry::ImportedStudyEasing::EaseOut
            | fieldcraft_geometry::ImportedStudyEasing::EaseInOut => {
                for k in 1..=EASE_SEGMENTS {
                    let u = (k as f64) / ((EASE_SEGMENTS + 1) as f64);
                    let frac = fa + u * (fb - fa);
                    let val = key.value_at(a[0] + u * (b[0] - a[0])).unwrap_or(b[1]);
                    out.push([frac, val]);
                }
            }
        }
        out.push([fb, b[1]]);
    }
    if out.is_empty() {
        let v = key.points.last().map_or(0.0, |p| p[1]);
        return vec![[0.0, 0.0], [1.0, v]];
    }
    out
}

fn enforce_load_path_endpoints(points: &mut Vec<[f64; 2]>) {
    let mut cleaned: Vec<[f64; 2]> = Vec::with_capacity(points.len() + 2);
    for &[f, v] in points.iter() {
        if !f.is_finite() || !v.is_finite() {
            continue;
        }
        let f = f.clamp(0.0, 1.0);
        if let Some(prev) = cleaned.last()
            && f <= prev[0] + ZERO_TOL
        {
            continue;
        }
        cleaned.push([f, v]);
    }
    if cleaned.is_empty() || cleaned[0][0] > ZERO_TOL {
        cleaned.insert(0, [0.0, 0.0]);
    } else {
        cleaned[0] = [0.0, 0.0];
    }
    if cleaned.last().is_some_and(|p| p[0] < 1.0 - ZERO_TOL) {
        let end_v = cleaned.last().map_or(1.0, |p| p[1]);
        cleaned.push([1.0, end_v]);
    } else if let Some(last) = cleaned.last_mut() {
        last[0] = 1.0;
    }
    *points = cleaned;
}

fn merge_driven_profiles(profiles: &[(String, Vec<[f64; 2]>)], warnings: &mut Vec<String>) -> Option<Vec<[f64; 2]>> {
    let (primary_name, primary) = profiles.first()?;
    if profiles.len() > 1 {
        let differing: Vec<&str> = profiles[1..].iter().filter(|(_, p)| p != primary).map(|(name, _)| name.as_str()).collect();
        if !differing.is_empty() {
            warnings.push(format!(
                "NonlinearStatic supports one shared load_path for prescribed displacements; using `{primary_name}` waveform (tracks {} follow the same time factor)",
                differing.join(", ")
            ));
        }
    }
    if is_linear_ramp(primary) { None } else { Some(primary.clone()) }
}

fn is_linear_ramp(points: &[[f64; 2]]) -> bool {
    points.iter().all(|p| (p[0] - p[1]).abs() < LINEAR_RAMP_TOL)
}

fn unit_vec(v: [f64; 3]) -> Option<[f64; 3]> {
    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if !(n > MIN_AXIS_NORM && n.is_finite()) {
        return None;
    }
    Some([v[0] / n, v[1] / n, v[2] / n])
}

/// Apply one imported joint to `s.model`. Returns `Ok(Err(reason))` if the joint cannot be mapped.
#[allow(clippy::too_many_arguments)]
fn apply_joint(
    s: &mut Session,
    joint: &ImportedJoint,
    anchor_m: [f64; 3],
    primary: &SideTarget,
    secondary: Option<&SideTarget>,
    dof_targets: &[Option<f64>],
    prefix: &str,
    requested_coupling: CouplingKind,
    step_kind: StepKind,
    active_bcs: &mut Vec<String>,
    report: &mut ImportReport,
) -> Result<std::result::Result<(), String>> {
    let SideTarget::MeshSet { set: set_a, is_surface: surf_a, .. } = primary else {
        return Ok(Err("primary target resolved to world ground".into()));
    };

    // Coupling-free path for ExplicitDynamic (grounded Rigid or grounded axis-aligned Slider only).
    if step_kind == StepKind::ExplicitDynamic {
        let axis = unit_vec(joint.axis_z).unwrap_or([0.0, 0.0, 1.0]);
        let bc_name = unique_name(&format!("{prefix}_{}", joint.name), |n| s.model.boundary_condition(n).is_some());
        let bc = match joint.kind {
            ImportedJointKind::Rigid => BoundaryCondition::Fixed { target: Target::Set(set_a.clone()) },
            ImportedJointKind::Slider => {
                let sym = Symmetry::from_normal(axis);
                let Some(axis_idx) = sym.and_then(Symmetry::axis) else {
                    return Ok(Err("explicit_dynamic only supports global-axis slider joints without couplings".into()));
                };
                let sign = axis[axis_idx].signum();
                let mut vals = [Some(0.0), Some(0.0), Some(0.0), None, None, None];
                vals[axis_idx] = dof_targets.first().copied().flatten().map(|d| sign * d);
                BoundaryCondition::Displacement { target: Target::Set(set_a.clone()), values: vals }
            }
            _ => {
                return Ok(Err(format!("`{}` cannot be mapped onto explicit dynamics without couplings", joint.kind.as_str())));
            }
        };
        s.model.add_boundary_condition(&bc_name, bc)?;
        report.boundary_conditions.push(bc_name.clone());
        active_bcs.push(bc_name);
        return Ok(Ok(()));
    }

    // Create ReferencePoint(s) and Coupling(s).
    let coupling_kind_a = choose_coupling_kind(requested_coupling, *surf_a, &joint.name, set_a, &mut report.warnings);

    if let Some(SideTarget::MeshSet { set: set_b, is_surface: surf_b, .. }) = secondary {
        let coupling_kind_b = choose_coupling_kind(requested_coupling, *surf_b, &joint.name, set_b, &mut report.warnings);
        return apply_two_body_joint(s, joint, anchor_m, set_a, coupling_kind_a, set_b, coupling_kind_b, dof_targets, prefix, report);
    }

    // Single-body (grounded) joint via RP + Coupling + exact BoundaryCondition(s).
    let rp_name = unique_name(&format!("{prefix}_{}_rp", joint.name), |n| s.model.reference_point(n).is_some());
    s.model.add_reference_point(&rp_name, ReferencePoint { xyz: anchor_m, label: 0 })?;
    report.reference_points.push(rp_name.clone());

    let cp_name = unique_name(&format!("{prefix}_{}_cp", joint.name), |n| s.model.coupling(n).is_some());
    s.model.add_coupling(&cp_name, Coupling { reference_point: rp_name.clone(), set: set_a.clone(), kind: coupling_kind_a, dofs: Dofs::all() })?;
    report.couplings.push(cp_name);

    let axis = unit_vec(joint.axis_z).unwrap_or([0.0, 0.0, 1.0]);
    let sym = Symmetry::from_normal(axis);
    let target_rp = Target::ReferencePoint(rp_name.clone());

    match &joint.kind {
        ImportedJointKind::Rigid => {
            add_bc(s, &format!("{prefix}_{}_fix", joint.name), BoundaryCondition::Fixed { target: target_rp.clone() }, active_bcs, report)?;
        }
        ImportedJointKind::Ball => {
            let vals = [Some(0.0), Some(0.0), Some(0.0), None, None, None];
            add_bc(
                s,
                &format!("{prefix}_{}_ball", joint.name),
                BoundaryCondition::Displacement { target: target_rp.clone(), values: vals },
                active_bcs,
                report,
            )?;
            // If study prescribes explicit ball rotations [yaw, pitch, roll] -> warn if mixed or set.
            if dof_targets.iter().any(Option::is_some) {
                report.warnings.push(format!(
                    "joint `{}` (ball): prescribed Euler angle study keys mapped onto global X/Y/Z rotation components; finite compound ball rotations are approximate",
                    joint.name
                ));
                let mut driven_vals = [Some(0.0), Some(0.0), Some(0.0), None, None, None];
                for i in 0..3 {
                    driven_vals[3 + i] = dof_targets.get(i).copied().flatten();
                }
                let last_bc = report.boundary_conditions.last().cloned();
                if let Some(name) = last_bc {
                    s.model.replace_boundary_condition(&name, BoundaryCondition::Displacement { target: target_rp.clone(), values: driven_vals })?;
                }
            }
        }
        ImportedJointKind::Planar => {
            let plane = sym.unwrap_or(Symmetry::Z);
            add_bc(
                s,
                &format!("{prefix}_{}_planar", joint.name),
                BoundaryCondition::Symmetry { target: target_rp.clone(), plane },
                active_bcs,
                report,
            )?;
            if dof_targets.iter().any(Option::is_some) {
                report.warnings.push(format!(
                    "joint `{}` (planar): study driver offsets on a planar joint are not prescribed; plane constraint keeps normal fixed",
                    joint.name
                ));
            }
        }
        ImportedJointKind::Revolute => {
            let angle = dof_targets.first().copied().flatten();
            match (sym.and_then(Symmetry::axis), angle) {
                (Some(axis_idx), driven) => {
                    let sign = axis[axis_idx].signum();
                    let mut vals = [Some(0.0); 6];
                    vals[3 + axis_idx] = driven.map(|a| sign * a);
                    add_bc(
                        s,
                        &format!("{prefix}_{}_rev", joint.name),
                        BoundaryCondition::Displacement { target: target_rp.clone(), values: vals },
                        active_bcs,
                        report,
                    )?;
                }
                (None, Some(a)) => {
                    let vals = [Some(0.0), Some(0.0), Some(0.0), Some(a * axis[0]), Some(a * axis[1]), Some(a * axis[2])];
                    add_bc(
                        s,
                        &format!("{prefix}_{}_rev", joint.name),
                        BoundaryCondition::Displacement { target: target_rp.clone(), values: vals },
                        active_bcs,
                        report,
                    )?;
                }
                (None, None) => {
                    add_bc(
                        s,
                        &format!("{prefix}_{}_rev_xyz", joint.name),
                        BoundaryCondition::Displacement { target: target_rp.clone(), values: [Some(0.0), Some(0.0), Some(0.0), None, None, None] },
                        active_bcs,
                        report,
                    )?;
                    add_bc(
                        s,
                        &format!("{prefix}_{}_rev_axis", joint.name),
                        BoundaryCondition::Symmetry { target: target_rp.clone(), plane: Symmetry::Normal(axis) },
                        active_bcs,
                        report,
                    )?;
                }
            }
        }
        ImportedJointKind::Slider => {
            let disp = dof_targets.first().copied().flatten();
            match (sym.and_then(Symmetry::axis), disp) {
                (Some(axis_idx), driven) => {
                    let sign = axis[axis_idx].signum();
                    let mut vals = [Some(0.0); 6];
                    vals[axis_idx] = driven.map(|d| sign * d);
                    add_bc(
                        s,
                        &format!("{prefix}_{}_slide", joint.name),
                        BoundaryCondition::Displacement { target: target_rp.clone(), values: vals },
                        active_bcs,
                        report,
                    )?;
                }
                (None, Some(d)) => {
                    let vals = [Some(d * axis[0]), Some(d * axis[1]), Some(d * axis[2]), Some(0.0), Some(0.0), Some(0.0)];
                    add_bc(
                        s,
                        &format!("{prefix}_{}_slide", joint.name),
                        BoundaryCondition::Displacement { target: target_rp.clone(), values: vals },
                        active_bcs,
                        report,
                    )?;
                }
                (None, None) => {
                    let Some([t1, t2]) = Symmetry::Normal(axis).in_plane() else {
                        return Ok(Err("slider joint has degenerate axis".into()));
                    };
                    add_bc(
                        s,
                        &format!("{prefix}_{}_slide_rot", joint.name),
                        BoundaryCondition::Displacement { target: target_rp.clone(), values: [None, None, None, Some(0.0), Some(0.0), Some(0.0)] },
                        active_bcs,
                        report,
                    )?;
                    add_bc(
                        s,
                        &format!("{prefix}_{}_slide_t1", joint.name),
                        BoundaryCondition::Symmetry { target: target_rp.clone(), plane: Symmetry::Normal(t1) },
                        active_bcs,
                        report,
                    )?;
                    add_bc(
                        s,
                        &format!("{prefix}_{}_slide_t2", joint.name),
                        BoundaryCondition::Symmetry { target: target_rp.clone(), plane: Symmetry::Normal(t2) },
                        active_bcs,
                        report,
                    )?;
                }
            }
        }
        ImportedJointKind::Cylindrical => {
            let angle = dof_targets.first().copied().flatten();
            let disp = dof_targets.get(1).copied().flatten();
            if let Some(axis_idx) = sym.and_then(Symmetry::axis) {
                let sign = axis[axis_idx].signum();
                let mut vals = [Some(0.0); 6];
                vals[axis_idx] = disp.map(|d| sign * d);
                vals[3 + axis_idx] = angle.map(|a| sign * a);
                add_bc(
                    s,
                    &format!("{prefix}_{}_cyl", joint.name),
                    BoundaryCondition::Displacement { target: target_rp.clone(), values: vals },
                    active_bcs,
                    report,
                )?;
            } else if let (Some(a), Some(d)) = (angle, disp) {
                let vals = [Some(d * axis[0]), Some(d * axis[1]), Some(d * axis[2]), Some(a * axis[0]), Some(a * axis[1]), Some(a * axis[2])];
                add_bc(
                    s,
                    &format!("{prefix}_{}_cyl", joint.name),
                    BoundaryCondition::Displacement { target: target_rp.clone(), values: vals },
                    active_bcs,
                    report,
                )?;
            } else {
                report.warnings.push(format!(
                    "joint `{}` (cylindrical): off-axis free cylindrical joint approximated as axial-rotation-locked slider constraint",
                    joint.name
                ));
                let Some([t1, t2]) = Symmetry::Normal(axis).in_plane() else {
                    return Ok(Err("cylindrical joint has degenerate axis".into()));
                };
                add_bc(
                    s,
                    &format!("{prefix}_{}_cyl_rot", joint.name),
                    BoundaryCondition::Displacement { target: target_rp.clone(), values: [None, None, None, Some(0.0), Some(0.0), Some(0.0)] },
                    active_bcs,
                    report,
                )?;
                add_bc(
                    s,
                    &format!("{prefix}_{}_cyl_t1", joint.name),
                    BoundaryCondition::Symmetry { target: target_rp.clone(), plane: Symmetry::Normal(t1) },
                    active_bcs,
                    report,
                )?;
                add_bc(
                    s,
                    &format!("{prefix}_{}_cyl_t2", joint.name),
                    BoundaryCondition::Symmetry { target: target_rp.clone(), plane: Symmetry::Normal(t2) },
                    active_bcs,
                    report,
                )?;
            }
        }
        other => return Ok(Err(format!("unsupported joint kind `{}`", other.as_str()))),
    }

    // Add dashpots for joint damping if present.
    add_joint_dashpots(s, joint, axis, &target_rp, None, prefix, report)?;
    Ok(Ok(()))
}

/// Apply a two-body joint (both occurrences active and ungrounded in the mesh).
#[allow(clippy::too_many_arguments)]
fn apply_two_body_joint(
    s: &mut Session,
    joint: &ImportedJoint,
    anchor_m: [f64; 3],
    set_a: &str,
    kind_a: CouplingKind,
    set_b: &str,
    kind_b: CouplingKind,
    dof_targets: &[Option<f64>],
    prefix: &str,
    report: &mut ImportReport,
) -> Result<std::result::Result<(), String>> {
    // Exact Rigid joint: both sets coupled rigidly to one shared ReferencePoint.
    if joint.kind == ImportedJointKind::Rigid {
        let rp_name = unique_name(&format!("{prefix}_{}_rp", joint.name), |n| s.model.reference_point(n).is_some());
        s.model.add_reference_point(&rp_name, ReferencePoint { xyz: anchor_m, label: 0 })?;
        report.reference_points.push(rp_name.clone());

        let cp_a = unique_name(&format!("{prefix}_{}_cp_a", joint.name), |n| s.model.coupling(n).is_some());
        s.model.add_coupling(&cp_a, Coupling { reference_point: rp_name.clone(), set: set_a.to_string(), kind: kind_a, dofs: Dofs::all() })?;
        report.couplings.push(cp_a);

        let cp_b = unique_name(&format!("{prefix}_{}_cp_b", joint.name), |n| s.model.coupling(n).is_some());
        s.model.add_coupling(&cp_b, Coupling { reference_point: rp_name, set: set_b.to_string(), kind: kind_b, dofs: Dofs::all() })?;
        report.couplings.push(cp_b);
        return Ok(Ok(()));
    }

    if dof_targets.iter().any(Option::is_some) {
        report.warnings.push(format!(
            "joint `{}` ({}): two-body relative motion-study actuation between two ungrounded bodies cannot be prescribed by global BoundaryCondition::Displacement; joint connects relative DOFs passively",
            joint.name,
            joint.kind.as_str()
        ));
    }

    let axis = unit_vec(joint.axis_z).unwrap_or([0.0, 0.0, 1.0]);
    let sym = Symmetry::from_normal(axis);
    let global_axis = sym.and_then(Symmetry::axis);
    if global_axis.is_none() && !matches!(joint.kind, ImportedJointKind::Ball) {
        return Ok(Err(format!(
            "two-body `{}` joint on an off-axis direction requires one occurrence grounded (FieldCraft rotational springs act along global X/Y/Z)",
            joint.kind.as_str()
        )));
    }

    // Two coincident reference points joined by stiff connector springs on locked relative DOFs.
    let rp_a = unique_name(&format!("{prefix}_{}_rpa", joint.name), |n| s.model.reference_point(n).is_some());
    s.model.add_reference_point(&rp_a, ReferencePoint { xyz: anchor_m, label: 0 })?;
    report.reference_points.push(rp_a.clone());
    let cp_a = unique_name(&format!("{prefix}_{}_cpa", joint.name), |n| s.model.coupling(n).is_some());
    s.model.add_coupling(&cp_a, Coupling { reference_point: rp_a.clone(), set: set_a.to_string(), kind: kind_a, dofs: Dofs::all() })?;
    report.couplings.push(cp_a);

    let rp_b = unique_name(&format!("{prefix}_{}_rpb", joint.name), |n| s.model.reference_point(n).is_some());
    s.model.add_reference_point(&rp_b, ReferencePoint { xyz: anchor_m, label: 0 })?;
    report.reference_points.push(rp_b.clone());
    let cp_b = unique_name(&format!("{prefix}_{}_cpb", joint.name), |n| s.model.coupling(n).is_some());
    s.model.add_coupling(&cp_b, Coupling { reference_point: rp_b.clone(), set: set_b.to_string(), kind: kind_b, dofs: Dofs::all() })?;
    report.couplings.push(cp_b);

    let ta = Target::ReferencePoint(rp_a);
    let tb = Target::ReferencePoint(rp_b);

    let locked_dofs: Vec<u8> = match (joint.kind.clone(), global_axis) {
        (ImportedJointKind::Ball, _) => vec![1, 2, 3],
        (ImportedJointKind::Revolute, Some(ax)) => (1..=6u8).filter(|d| *d != 4 + ax as u8).collect(),
        (ImportedJointKind::Slider, Some(ax)) => (1..=6u8).filter(|d| *d != 1 + ax as u8).collect(),
        (ImportedJointKind::Cylindrical, Some(ax)) => (1..=6u8).filter(|d| *d != 1 + ax as u8 && *d != 4 + ax as u8).collect(),
        (ImportedJointKind::Planar, Some(ax)) => vec![1 + ax as u8, 4 + ((ax as u8 + 1) % 3), 4 + ((ax as u8 + 2) % 3)],
        _ => return Ok(Err(format!("unsupported two-body joint kind `{}`", joint.kind.as_str()))),
    };

    for dof in locked_dofs {
        let sp_name = unique_name(&format!("{prefix}_{}_k{dof}", joint.name), |n| s.model.spring(n).is_some());
        let stiffness = if dof <= 3 { CONNECTOR_TRANS_STIFFNESS } else { CONNECTOR_ROT_STIFFNESS };
        s.model.add_spring(&sp_name, Spring::Spring { first: ta.clone(), second: Some(tb.clone()), direction: Direction::Dof(dof), stiffness })?;
        report.springs.push(sp_name);
    }

    report.warnings.push(format!(
        "joint `{}` ({}): two-body relative constraint modelled with stiff penalty springs ({CONNECTOR_TRANS_STIFFNESS:.0e} N/m, {CONNECTOR_ROT_STIFFNESS:.0e} N*m/rad)",
        joint.name,
        joint.kind.as_str()
    ));

    add_joint_dashpots(s, joint, axis, &ta, Some(&tb), prefix, report)?;
    Ok(Ok(()))
}

fn choose_coupling_kind(requested: CouplingKind, is_surface: bool, joint_name: &str, set_name: &str, warnings: &mut Vec<String>) -> CouplingKind {
    if requested == CouplingKind::Distributing && !is_surface {
        warnings.push(format!(
            "joint `{joint_name}`: set `{set_name}` contains solid interior/non-surface nodes, so distributing coupling fell back to kinematic"
        ));
        CouplingKind::Kinematic
    } else {
        requested
    }
}

fn add_bc(s: &mut Session, stem: &str, bc: BoundaryCondition, active_bcs: &mut Vec<String>, report: &mut ImportReport) -> Result<()> {
    let name = unique_name(stem, |n| s.model.boundary_condition(n).is_some());
    s.model.add_boundary_condition(&name, bc)?;
    report.boundary_conditions.push(name.clone());
    active_bcs.push(name);
    Ok(())
}

fn add_joint_dashpots(
    s: &mut Session,
    joint: &ImportedJoint,
    axis: [f64; 3],
    first: &Target,
    second: Option<&Target>,
    prefix: &str,
    report: &mut ImportReport,
) -> Result<()> {
    let axis_idx = Symmetry::from_normal(axis).and_then(Symmetry::axis);
    for (idx, dyn_opt) in joint.dynamics.iter().enumerate() {
        let Some(ImportedJointDynamics { damping: Some(c), .. }) = dyn_opt else {
            continue;
        };
        if !(*c > 0.0 && c.is_finite()) {
            continue;
        }
        let is_angle = joint.kind.is_angle(idx);
        let dir = if is_angle {
            let Some(ax) = axis_idx else {
                report
                    .warnings
                    .push(format!("joint `{}` DOF {idx}: rotational damping about non-global axis is unsupported and was omitted", joint.name));
                continue;
            };
            Direction::Dof(4 + ax as u8)
        } else {
            Direction::Vector(axis)
        };
        let sp_name = unique_name(&format!("{prefix}_{}_c{idx}", joint.name), |n| s.model.spring(n).is_some());
        s.model.add_spring(&sp_name, Spring::Dashpot { first: first.clone(), second: second.cloned(), direction: dir, coefficient: *c })?;
        report.springs.push(sp_name);
    }
    Ok(())
}

fn emit_unmodeled_joint_warnings(joint: &ImportedJoint, warnings: &mut Vec<String>) {
    for (idx, lim_opt) in joint.limits.iter().enumerate() {
        if let Some([lo, hi]) = lim_opt {
            warnings.push(format!("joint `{}` DOF {idx}: travel limits [{lo}, {hi}] are not enforced automatically as unilateral stops", joint.name));
        }
    }
    for (idx, dyn_opt) in joint.dynamics.iter().enumerate() {
        let Some(d) = dyn_opt else { continue };
        let mut omitted = Vec::new();
        if let Some(e) = d.effort
            && e > 0.0
        {
            omitted.push(format!("effort={e}"));
        }
        if let Some(v) = d.velocity
            && v > 0.0
        {
            omitted.push(format!("velocity={v}"));
        }
        if let Some(f) = d.friction
            && f > 0.0
        {
            omitted.push(format!("friction={f}"));
        }
        if !omitted.is_empty() {
            warnings.push(format!(
                "joint `{}` DOF {idx}: actuator/stop metadata ({}) recorded only as diagnostic and not applied as motor/friction forces",
                joint.name,
                omitted.join(", ")
            ));
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use std::io::Write;

    use fieldcraft_model::{ElementKind, GeometryRef, Procedure, Severity};
    use serde_json::{Value, json};

    use super::*;
    use crate::cmd::define::tests::defined_bar;

    struct TempFile(std::path::PathBuf);
    impl TempFile {
        fn new(name: &str, bytes: &[u8]) -> Self {
            let path = std::env::temp_dir().join(format!("fc_motion_{}_{name}.solidcraft", std::process::id()));
            std::fs::write(&path, bytes).unwrap();
            Self(path)
        }
        fn path_str(&self) -> String {
            self.0.to_string_lossy().to_string()
        }
    }
    impl Drop for TempFile {
        fn drop(&mut self) {
            let _ = std::fs::remove_file(&self.0);
        }
    }

    fn zip_solidcraft(doc: &Value) -> Vec<u8> {
        let buf = Vec::new();
        let mut zw = zip::ZipWriter::new(std::io::Cursor::new(buf));
        zw.start_file("document.json", zip::write::SimpleFileOptions::default()).unwrap();
        zw.write_all(&serde_json::to_vec(doc).unwrap()).unwrap();
        zw.finish().unwrap().into_inner()
    }

    /// Build a 2-hex8 beam along X in `[0, 0.2] x [0, 0.02] x [0, 0.02]` m, tagged on body `body`
    /// with root face `F1:root` at `x = 0` and tip face `F2:tip` at `x = 0.2`.
    fn setup_cantilever_body(s: &mut Session, body: &str, x0: f64, reduced: bool) {
        let dx = 0.1;
        let h = 0.02;
        let base_node = (s.model.nodes().keys().copied().max().unwrap_or(0)) + 1;
        let base_elem = (s.model.elements().keys().copied().max().unwrap_or(0)) + 1;
        let mut idx = 0u32;
        for ix in 0..=2 {
            for iy in 0..=1 {
                for iz in 0..=1 {
                    let label = base_node + idx;
                    idx += 1;
                    s.model.set_node(label, [x0 + (ix as f64) * dx, (iy as f64) * h, (iz as f64) * h]).unwrap();
                }
            }
        }
        // Node ordering in `ix` layer: 0:(0,0), 1:(0,1), 2:(1,0), 3:(1,1) -> hex8 bottom z=0 then top z=1:
        let node = |ix: u32, iy: u32, iz: u32| base_node + ix * 4 + iy * 2 + iz;
        for ex in 0..2u32 {
            let el = base_elem + ex;
            s.model
                .set_element(
                    el,
                    ElementKind::Hex8,
                    vec![
                        node(ex, 0, 0),
                        node(ex + 1, 0, 0),
                        node(ex + 1, 1, 0),
                        node(ex, 1, 0),
                        node(ex, 0, 1),
                        node(ex + 1, 0, 1),
                        node(ex + 1, 1, 1),
                        node(ex, 1, 1),
                    ],
                )
                .unwrap();
        }

        let tag_body = s.model.geometry_tag(&GeometryRef::body(body).unwrap()).unwrap();
        let tag_root = s.model.geometry_tag(&GeometryRef::face(body, "F1:root").unwrap()).unwrap();
        let tag_tip = s.model.geometry_tag(&GeometryRef::face(body, "F2:tip").unwrap()).unwrap();
        s.model.tag_element(base_elem, tag_body).unwrap();
        s.model.tag_element(base_elem + 1, tag_body).unwrap();
        // Hex8 face 6 is nodes 4-1-5-8 (indices 3,0,4,7 -> x = x_min); face 4 is 2-3-7-6 (x = x_max).
        s.model.tag_element_face(base_elem, 6, tag_root).unwrap();
        s.model.tag_element_face(base_elem + 1, 4, tag_tip).unwrap();

        if s.model.material("Steel").is_none() {
            s.execute(
                "model.material.create",
                &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9}),
            )
            .unwrap();
        }
        let body_set = format!("{body}_set");
        s.model.add_set(&body_set, Set::of_geometry(vec![GeometryRef::body(body).unwrap()])).unwrap();
        let sec_name = format!("{body}_sec");
        let mut sec_params = json!({"name": sec_name, "set": body_set, "material": "Steel", "kind": {"type": "solid"}});
        if reduced {
            sec_params["formulation"] = json!({"integration": "reduced"});
        }
        s.execute("model.section.create", &sec_params).unwrap();
    }

    #[test]
    fn refuses_without_open_design_or_path() {
        let mut s = Session::default();
        defined_bar(&mut s);
        let err = s.execute("model.motion.import", &json!({})).unwrap_err();
        assert!(err.to_string().contains("open a design first"), "{err}");
    }

    #[test]
    fn imports_revolute_and_study_checks_and_solves_nonlinear_static_and_frequency() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "Arm", 0.0, false);

        let doc = json!({
            "format": "solidcraft/999",
            "name": "HingeArm",
            "units": "mm",
            "components": [
                {"id": 1, "name": "Ground", "parent": null},
                {"id": 2, "name": "Arm", "parent": null}
            ],
            "occurrences": [
                {"id": 10, "component": 1, "parent": 0, "name": "ground_occ", "grounded": true},
                {"id": 20, "component": 2, "parent": 0, "name": "arm_occ", "grounded": false}
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "hinge_pin",
                    "kind": "revolute",
                    "a": {"occurrence": 10, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}},
                    "b": {"occurrence": 20, "snap": {"face_center": {"feature": 0, "face": "F1:root"}}},
                    "values": [0.0],
                    "limits": [[-1.57, 1.57]],
                    "dynamics": [{"effort": 50.0, "velocity": 2.0, "damping": 3.5, "friction": 0.1}]
                }],
                "studies": [{
                    "id": 100,
                    "name": "Swing",
                    "steps": 24,
                    "keys": [{
                        "joint": 1,
                        "index": 0,
                        "points": [[0.0, 0.0], [12.0, 0.01], [24.0, 0.02]],
                        "easings": ["ease_in_out", "ease_in_out"]
                    }]
                }]
            }
        });

        let tmp = TempFile::new("revolute_study", &zip_solidcraft(&doc));
        let res = s
            .execute(
                "model.motion.import",
                &json!({
                    "path": tmp.path_str(),
                    "prefix": "arm",
                    "step_type": "nonlinear_static",
                    "include_gravity": true,
                    "duration": 2.0
                }),
            )
            .unwrap();

        assert_eq!(res["imported_joints"].as_array().unwrap().len(), 1, "{res}");
        assert_eq!(res["skipped_joints"].as_array().unwrap().len(), 0, "{res}");
        assert_eq!(res["springs"].as_array().unwrap().len(), 1, "expected rotational dashpot: {res}");
        assert_eq!(res["loads"].as_array().unwrap().len(), 1, "expected gravity load: {res}");

        let warnings = res["warnings"].as_array().unwrap();
        assert!(warnings.iter().any(|w| w.as_str().unwrap().contains("limits")), "{res}");
        assert!(warnings.iter().any(|w| w.as_str().unwrap().contains("effort=50")), "{res}");

        let step_name = res["step"].as_str().unwrap().to_string();
        assert!(matches!(s.model.step(&step_name).unwrap().procedure, Procedure::NonlinearStatic(ref nl) if nl.load_path.is_some()));

        let diags = s.model.check();
        assert!(!diags.iter().any(|d| d.severity == Severity::Error), "unexpected model errors: {diags:?}");

        // Nonlinear static solve with gravity + eased hinge rotation (0.1 rad about +Z).
        let solved = s.execute("solve.nonlinear", &json!({"step": step_name})).unwrap();
        assert!(solved["max_displacement"]["value"].as_f64().unwrap() > 0.0, "{solved}");
        assert!((solved["load_factor"].as_f64().unwrap() - 1.0).abs() < 1e-6, "{solved}");

        // Also import with frequency step on a free hinge
        // and confirm model checks clean & solve.frequency runs cleanly with zero errors.
        let mut s_freq = Session::default();
        setup_cantilever_body(&mut s_freq, "Arm", 0.0, false);
        let mut doc_free = doc.clone();
        doc_free["assembly"]["studies"] = json!([]);
        let tmp_free = TempFile::new("revolute_free", &serde_json::to_vec(&doc_free).unwrap());
        let res_f = s_freq.execute("model.motion.import", &json!({"path": tmp_free.path_str(), "step_type": "frequency"})).unwrap();
        let diags_f = s_freq.model.check();
        assert!(!diags_f.iter().any(|d| d.severity == Severity::Error), "{diags_f:?}");
        let freq = s_freq.execute("solve.frequency", &json!({"step": res_f["step"]})).unwrap();
        assert!(!freq["modes"].as_array().unwrap().is_empty(), "{freq}");
    }

    #[test]
    fn imports_slider_and_solves_explicit_dynamic() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "Slider", 0.0, true);

        let doc = json!({
            "format": "solidcraft/999",
            "name": "LinearSlide",
            "units": "mm",
            "components": [
                {"id": 1, "name": "Base", "parent": null},
                {"id": 2, "name": "Slider", "parent": null}
            ],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Base", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "Slider", "grounded": false}
            ],
            "assembly": {
                "joints": [{
                    "id": 5,
                    "name": "rail_slide",
                    "kind": "slider",
                    "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [1.0, 0.0, 0.0], "x": [0.0, 1.0, 0.0]}}},
                    "b": {"occurrence": 2, "snap": {"face_center": {"feature": 0, "face": "F1:root"}}}
                }],
                "studies": [{
                    "id": 1,
                    "name": "Stroke",
                    "steps": 10,
                    "keys": [{"joint": 5, "index": 0, "points": [[0.0, 0.0], [10.0, 2.0]]}]
                }]
            }
        });

        let tmp = TempFile::new("slider_explicit", &serde_json::to_vec(&doc).unwrap());
        let res =
            s.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "explicit_dynamic", "duration": "0.0002 s"})).unwrap();

        assert_eq!(res["imported_joints"].as_array().unwrap().len(), 1, "{res}");
        assert!(res["couplings"].as_array().unwrap().is_empty(), "explicit mode must create no couplings: {res}");
        let diags = s.model.check();
        assert!(!diags.iter().any(|d| d.severity == Severity::Error), "{diags:?}");

        let explicit_res = s.execute("solve.explicit", &json!({"step": res["step"]})).unwrap();
        assert_eq!(explicit_res["completed"], true, "{explicit_res}");
        assert!(explicit_res["increments"].as_u64().unwrap() > 0, "{explicit_res}");
    }

    #[test]
    fn imports_two_body_rigid_and_reports_unsupported_and_missing_honestly() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "LinkA", 0.0, false);
        setup_cantilever_body(&mut s, "LinkB", 0.2, false);

        let doc = json!({
            "format": "solidcraft/999",
            "name": "TwoBody",
            "units": "mm",
            "components": [
                {"id": 1, "name": "Ground", "parent": null},
                {"id": 2, "name": "LinkA", "parent": null},
                {"id": 3, "name": "LinkB", "parent": null}
            ],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Ground", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "LinkA", "grounded": false},
                {"id": 3, "component": 3, "parent": 0, "name": "LinkB", "grounded": false},
                {"id": 4, "component": 99, "parent": 0, "name": "Ghost", "grounded": false}
            ],
            "assembly": {
                "joints": [
                    {
                        "id": 1,
                        "name": "base_mount",
                        "kind": "rigid",
                        "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}},
                        "b": {"occurrence": 2, "snap": {"frame": {"origin": [0.0, 10.0, 10.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}}
                    },
                    {
                        "id": 2,
                        "name": "weld_ab",
                        "kind": "rigid",
                        "a": {"occurrence": 2, "snap": {"frame": {"origin": [200.0, 10.0, 10.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}},
                        "b": {"occurrence": 3, "snap": {"face_center": {"feature": 0, "face": "F1:root"}}}
                    },
                    {
                        "id": 3,
                        "name": "slot_unsupported",
                        "kind": "pin_slot",
                        "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}},
                        "b": {"occurrence": 2, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}}
                    },
                    {
                        "id": 4,
                        "name": "missing_body",
                        "kind": "revolute",
                        "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}},
                        "b": {"occurrence": 4, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}}
                    }
                ],
                "links": [{"a": 1, "ia": 0, "b": 2, "ib": 0, "ratio": 2.0, "offset": 0.0, "coupling": {"type": "gear", "modulus": 1.0}}]
            }
        });

        let tmp = TempFile::new("two_body", &serde_json::to_vec(&doc).unwrap());
        let res = s.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "static", "include_gravity": true})).unwrap();

        assert_eq!(res["imported_joints"].as_array().unwrap().len(), 2, "{res}");
        assert_eq!(res["skipped_joints"].as_array().unwrap().len(), 2, "{res}");
        let warnings = res["warnings"].as_array().unwrap();
        assert!(warnings.iter().any(|w| w.as_str().unwrap().contains("pin_slot")), "{res}");
        assert!(warnings.iter().any(|w| w.as_str().unwrap().contains("Ghost")), "{res}");
        assert!(warnings.iter().any(|w| w.as_str().unwrap().contains("gear")), "{res}");

        let diags = s.model.check();
        assert!(!diags.iter().any(|d| d.severity == Severity::Error), "{diags:?}");

        let solved = s.execute("solve.static", &json!({"step": res["step"]})).unwrap();
        assert!(solved["max_displacement"]["value"].as_f64().unwrap() > 0.0, "{solved}");
    }
}
