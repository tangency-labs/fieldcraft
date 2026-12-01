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
    Design, ImportedJoint, ImportedJointDynamics, ImportedJointKind, ImportedJointSide, ImportedMotionStudy, ImportedOccurrence, ImportedStudyKey,
    MotionSpec, design_file_limit, parse_motion_spec, parse_motion_spec_for_design,
};
use fieldcraft_model::units::STANDARD_GRAVITY;
use fieldcraft_model::{
    Amplitude, AmplitudePoint, BoundaryCondition, Coupling, CouplingKind, Direction, Dofs, ElementFace, Entity, ExplicitDynamic, GeometryRef, Load,
    MAX_AMPLITUDE_POINTS, Model, NonlinearStatic, Procedure, ReferencePoint, Set, Severity, Spring, Step, Symmetry, Target, check_name,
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
    MeshSet { set: String, is_surface: bool },
}

/// Pure read-only plan for one joint side before inserting sets or claiming faces.
#[derive(Debug, Clone)]
enum PlannedSide {
    WorldGround,
    ExistingSet {
        set: String,
        is_surface: bool,
        grounded_body: bool,
    },
    NewSet {
        stem: String,
        refs: Vec<GeometryRef>,
        default_is_surface: bool,
        grounded_body: bool,
        claimed_face: Option<(String, String)>,
        warning: Option<String>,
    },
}

#[derive(Default)]
struct ImportReport {
    sets: Vec<String>,
    reference_points: Vec<String>,
    couplings: Vec<String>,
    boundary_conditions: Vec<String>,
    amplitudes: Vec<String>,
    springs: Vec<String>,
    loads: Vec<String>,
    step: Option<String>,
    imported_joints: Vec<Value>,
    skipped_joints: Vec<Value>,
    warnings: Vec<String>,
}

fn validate_duration(duration: f64) -> Result<f64> {
    if duration.is_finite() && duration > 0.0 { Ok(duration) } else { Err(EngineError::invalid("duration", "must be a positive finite number")) }
}

fn import(s: &mut Session, p: &Value) -> Result<Value> {
    let prefix_raw = opt::<String>(p, "prefix")?.unwrap_or_else(|| "motion".to_string());
    let prefix = sanitize_ident(&prefix_raw, "motion");
    let study_query = opt::<String>(p, "study")?.map(|q| q.trim().to_string()).filter(|q| !q.is_empty());
    let step_raw = opt::<String>(p, "step_type")?.unwrap_or_else(|| "nonlinear_static".to_string());
    let step_kind = StepKind::parse(&step_raw)?;
    let include_gravity = opt::<bool>(p, "include_gravity")?.unwrap_or(false);
    let duration = validate_duration(opt::<f64>(p, "duration")?.unwrap_or(1.0))?;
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
            let same_source = s.sources.design.as_ref().is_some_and(|src| src.sha256() == fieldcraft_io::sha256_hex(&bytes));
            match s.design.as_deref().filter(|_| same_source) {
                Some(design) => parse_motion_spec_for_design(&bytes, design)?,
                None => parse_motion_spec(&bytes)?,
            }
        }
        None => match s.design.as_ref() {
            Some(design) => {
                if let Some(err) = design.motion_error() {
                    return Err(err.clone().into());
                }
                design.motion().cloned().unwrap_or_else(|| MotionSpec {
                    design_name: String::new(),
                    format: None,
                    units: "mm".to_string(),
                    ..MotionSpec::default()
                })
            }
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

    // Index study keys by (joint_id, dof_index) and precompute time range once for the selected study.
    let mut study_keys: BTreeMap<(u64, usize), &ImportedStudyKey> = BTreeMap::new();
    if let Some(study) = selected_study.as_ref() {
        for key in &study.keys {
            study_keys.insert((key.joint, key.index), key);
        }
    }
    let study_range = selected_study.as_ref().map(compute_study_time_range);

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
        let rank_b_mm = if joint.b.resolved { joint.b.anchor } else { joint.anchor };
        let anchor_b_m = crate::units::geometry_point(rank_b_mm);
        let plan_a =
            plan_side(s, &joint.a, anchor_m, joint.anchor, &prefix, &joint.name, "a", &model_bodies, &face_centroids, None, &spec.occurrences)?;
        let side_a = match plan_a {
            Ok(p) => Some(p),
            Err(reason) => {
                report.warnings.push(format!("joint `{}`: {reason}", joint.name));
                report.skipped_joints.push(json!({"id": joint.id, "name": joint.name, "kind": joint.kind.as_str(), "reason": reason}));
                continue;
            }
        };
        let tentative_a = side_a.as_ref().and_then(PlannedSide::claimed_face);
        let plan_b =
            plan_side(s, &joint.b, anchor_b_m, rank_b_mm, &prefix, &joint.name, "b", &model_bodies, &face_centroids, tentative_a, &spec.occurrences)?;
        let side_b = match plan_b {
            Ok(p) => Some(p),
            Err(reason) => {
                report.warnings.push(format!("joint `{}`: {reason}", joint.name));
                report.skipped_joints.push(json!({"id": joint.id, "name": joint.name, "kind": joint.kind.as_str(), "reason": reason}));
                continue;
            }
        };

        let (primary_plan, secondary_plan, grounded_plan) = match (side_a, side_b) {
            (Some(PlannedSide::WorldGround), Some(PlannedSide::WorldGround)) => {
                let reason = "both sides refer to grounded/unmeshed occurrences; nothing to constrain in the mesh".to_string();
                report.warnings.push(format!("joint `{}`: {reason}", joint.name));
                report.skipped_joints.push(json!({"id": joint.id, "name": joint.name, "kind": joint.kind.as_str(), "reason": reason}));
                continue;
            }
            (Some(a), Some(b)) if a.is_grounded_mesh() && b.is_grounded_mesh() => {
                let mat_a = materialize_side(s, a)?;
                let mat_b = materialize_side(s, b)?;
                ensure_grounded_set_fixed(s, &mat_a.target, &prefix, &mut grounded_bodies_done, &mut active_bcs, &mut report)?;
                ensure_grounded_set_fixed(s, &mat_b.target, &prefix, &mut grounded_bodies_done, &mut active_bcs, &mut report)?;
                commit_materialized(mat_a, &mut face_centroids, &mut report);
                commit_materialized(mat_b, &mut face_centroids, &mut report);
                report.warnings.push(format!(
                    "joint `{}` ({}): both occurrences are grounded; fixed both matched sets directly",
                    joint.name,
                    joint.kind.as_str()
                ));
                emit_unmodeled_joint_warnings(joint, &mut report.warnings);
                report.imported_joints.push(json!({
                    "id": joint.id,
                    "name": joint.name,
                    "kind": joint.kind.as_str(),
                    "two_body": false,
                }));
                continue;
            }
            (Some(PlannedSide::WorldGround), Some(b)) => (b, None, None),
            (Some(a), Some(PlannedSide::WorldGround)) => (a, None, None),
            (Some(a), Some(b)) if a.is_grounded_mesh() && !b.is_grounded_mesh() => (b, None, Some(a)),
            (Some(a), Some(b)) if !a.is_grounded_mesh() && b.is_grounded_mesh() => (a, None, Some(b)),
            (Some(a), Some(b)) => (a, Some(b), None),
            _ => continue,
        };

        // Validate two-body explicit restriction honestly before creating any sets.
        if secondary_plan.is_some() && step_kind == StepKind::ExplicitDynamic {
            let reason = "explicit dynamic steps reject couplings, so two-body kinematic joints cannot be represented directly".to_string();
            report.warnings.push(format!("joint `{}`: {reason}", joint.name));
            report.skipped_joints.push(json!({"id": joint.id, "name": joint.name, "kind": joint.kind.as_str(), "reason": reason}));
            continue;
        }

        // Compute normalized study profiles and end-of-step displacement/rotation targets for each DOF.
        let dof_targets = compute_joint_dof_targets(joint, study_range, &study_keys, &mut report.warnings);

        let mat_primary = materialize_side(s, primary_plan)?;
        let mat_secondary = secondary_plan.map(|p| materialize_side(s, p)).transpose()?;
        let mut joint_profiles: Vec<(String, Vec<[f64; 2]>)> = Vec::new();

        if let Err(reason) = apply_joint(
            s,
            joint,
            anchor_m,
            &mat_primary.target,
            mat_secondary.as_ref().map(|m| &m.target),
            &dof_targets,
            duration,
            &prefix,
            requested_coupling,
            step_kind,
            &mut active_bcs,
            &mut joint_profiles,
            &mut report,
        )? {
            rollback_materialized(s, mat_primary);
            if let Some(sec) = mat_secondary {
                rollback_materialized(s, sec);
            }
            report.warnings.push(format!("joint `{}` ({}): {reason}", joint.name, joint.kind.as_str()));
            report.skipped_joints.push(json!({
                "id": joint.id,
                "name": joint.name,
                "kind": joint.kind.as_str(),
                "reason": reason,
            }));
            continue;
        }

        let two_body = mat_secondary.is_some();
        commit_materialized(mat_primary, &mut face_centroids, &mut report);
        if let Some(sec) = mat_secondary {
            commit_materialized(sec, &mut face_centroids, &mut report);
        }
        if let Some(gp) = grounded_plan {
            let mat_g = materialize_side(s, gp)?;
            ensure_grounded_set_fixed(s, &mat_g.target, &prefix, &mut grounded_bodies_done, &mut active_bcs, &mut report)?;
            commit_materialized(mat_g, &mut face_centroids, &mut report);
        }
        driven_profiles.extend(joint_profiles);

        // Report unmodeled physical limits / effort / velocity / friction honestly.
        emit_unmodeled_joint_warnings(joint, &mut report.warnings);
        report.imported_joints.push(json!({
            "id": joint.id,
            "name": joint.name,
            "kind": joint.kind.as_str(),
            "two_body": two_body,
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
        if include_gravity && step_kind != StepKind::Frequency {
            let grav_name = unique_name(&format!("{prefix}_gravity"), |n| s.model.load(n).is_some());
            s.model.add_load(&grav_name, Load::Gravity { acceleration: [0.0, 0.0, -STANDARD_GRAVITY], set: None })?;
            report.loads.push(grav_name.clone());
            step_loads.push(grav_name);
        } else if include_gravity {
            report.warnings.push("`include_gravity` was ignored because `frequency` steps extract free modes without loads".into());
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
        "amplitudes": r.amplitudes,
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

fn base_face_name(name: &str) -> &str {
    match name.rsplit_once('#') {
        Some((base, suffix)) if !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) => base,
        _ => name,
    }
}

fn face_matches(have: &str, want: &str) -> bool {
    have == want || base_face_name(have) == want
}

fn placement_root(name: &str) -> &str {
    name.split_once('/').map_or(name, |(head, _)| head)
}

fn find_exact_or_ci(name: &str, model_bodies: &BTreeMap<String, Vec<String>>) -> Option<String> {
    if model_bodies.contains_key(name) {
        return Some(name.to_string());
    }
    model_bodies.iter().find(|(b, _)| b.eq_ignore_ascii_case(name)).map(|(b, _)| b.clone())
}

fn partition_cells_for(source_name: &str, model_bodies: &BTreeMap<String, Vec<String>>, design: Option<&Design>) -> Vec<String> {
    let mut cells = Vec::new();
    for b in model_bodies.keys() {
        let is_cell_by_design = design.is_some_and(|d| d.source_of(b) == Some(source_name) && b != source_name);
        let is_cell_by_name = b.strip_prefix(source_name).is_some_and(|rest| rest.starts_with('/'));
        if (is_cell_by_design || is_cell_by_name) && !cells.contains(b) {
            cells.push(b.clone());
        }
    }
    cells
}

fn pick_best_cell(
    cells: &[String],
    want_faces: &[String],
    anchor_m: [f64; 3],
    model_bodies: &BTreeMap<String, Vec<String>>,
    face_centroids: &BTreeMap<(String, String), ([f64; 3], bool)>,
) -> Option<String> {
    if cells.is_empty() {
        return None;
    }
    if cells.len() == 1 {
        return cells.first().cloned();
    }
    let cell_face_dist = |cell: &str, only_matching: bool| -> Option<f64> {
        let mut best: Option<f64> = None;
        for ((b, f), (c, _)) in face_centroids {
            if b != cell {
                continue;
            }
            if only_matching && !want_faces.iter().any(|w| face_matches(f, w)) {
                continue;
            }
            let d = dist2(*c, anchor_m);
            best = Some(best.map_or(d, |cur| cur.min(d)));
        }
        best
    };
    if !want_faces.is_empty() {
        let matching_cells: Vec<&String> = cells
            .iter()
            .filter(|cell| {
                model_bodies.get(*cell).is_some_and(|faces| faces.iter().any(|have| want_faces.iter().any(|want| face_matches(have, want))))
            })
            .collect();
        if !matching_cells.is_empty() {
            return matching_cells
                .into_iter()
                .min_by(|a, b| {
                    let da = cell_face_dist(a, true).unwrap_or(f64::INFINITY);
                    let db = cell_face_dist(b, true).unwrap_or(f64::INFINITY);
                    da.total_cmp(&db)
                })
                .cloned();
        }
    }
    cells
        .iter()
        .min_by(|a, b| {
            let da = cell_face_dist(a, false).unwrap_or(f64::INFINITY);
            let db = cell_face_dist(b, false).unwrap_or(f64::INFINITY);
            da.total_cmp(&db)
        })
        .cloned()
}

fn match_body_name(
    side: &ImportedJointSide,
    anchor_m: [f64; 3],
    model_bodies: &BTreeMap<String, Vec<String>>,
    face_centroids: &BTreeMap<(String, String), ([f64; 3], bool)>,
    design: Option<&Design>,
    occurrences: &[ImportedOccurrence],
) -> std::result::Result<Option<String>, String> {
    let occ_name = side.occurrence_name.as_deref().filter(|s| !s.is_empty());
    let has_placement_tag = |name: &str| name.contains(" (") || name.contains("@occ[");
    let occ_sharing_count = |cand: &str| occurrences.iter().filter(|o| o.bodies.iter().any(|b| b == cand)).count();

    let resolve_direct_or_cell = |name: &str| -> Option<String> {
        if let Some(found) = find_exact_or_ci(name, model_bodies) {
            return Some(found);
        }
        let cells = partition_cells_for(name, model_bodies, design);
        pick_best_cell(&cells, &side.faces, anchor_m, model_bodies, face_centroids)
    };

    // 1. Explicit placement identities and occurrence-qualified names take precedence over bare source body names.
    for candidate in &side.bodies {
        if has_placement_tag(candidate)
            && let Some(found) = resolve_direct_or_cell(candidate)
        {
            return Ok(Some(found));
        }
        if let Some(oname) = occ_name {
            let placed = format!("{candidate} ({oname})");
            if let Some(found) = resolve_direct_or_cell(&placed) {
                return Ok(Some(found));
            }
        }
    }
    if let Some(oname) = occ_name
        && let Some(found) = resolve_direct_or_cell(oname)
    {
        return Ok(Some(found));
    }

    // 2. Source-name fallback: only accept when it uniquely identifies one placement.
    for candidate in &side.bodies {
        let roots = placement_roots_for(candidate, model_bodies, design);
        if roots.len() > 1 || (!roots.is_empty() && occ_sharing_count(candidate) > 1) {
            return Err(format!(
                "ambiguous placement for source body `{candidate}` (occurrence {:?}, candidate model placements: {})",
                occ_name.unwrap_or(""),
                roots.join(", ")
            ));
        }
        if let Some(found) = resolve_direct_or_cell(candidate) {
            return Ok(Some(found));
        }
    }

    Ok(None)
}

fn placement_roots_for(source_name: &str, model_bodies: &BTreeMap<String, Vec<String>>, design: Option<&Design>) -> Vec<String> {
    let mut roots = Vec::new();
    let prefix_paren = format!("{source_name} (");
    let prefix_occ = format!("\"{source_name}\"@occ[");
    for b in model_bodies.keys() {
        let matches_source = b.eq_ignore_ascii_case(source_name)
            || b.starts_with(&prefix_paren)
            || b.starts_with(&prefix_occ)
            || b.strip_prefix(source_name).is_some_and(|rest| rest.starts_with('/'))
            || design.is_some_and(|d| d.source_of(b) == Some(source_name));
        if matches_source {
            let root = placement_root(b).to_string();
            if !roots.contains(&root) {
                roots.push(root);
            }
        }
    }
    roots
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

impl PlannedSide {
    fn claimed_face(&self) -> Option<&(String, String)> {
        match self {
            Self::NewSet { claimed_face, .. } => claimed_face.as_ref(),
            _ => None,
        }
    }

    fn is_grounded_mesh(&self) -> bool {
        matches!(self, Self::ExistingSet { grounded_body: true, .. } | Self::NewSet { grounded_body: true, .. })
    }
}

struct MaterializedSide {
    target: SideTarget,
    created_set: Option<String>,
    claimed_face: Option<(String, String)>,
    warning: Option<String>,
}

/// Plan one joint side without mutating `s.model`, `face_centroids`, or `report`.
#[allow(clippy::too_many_arguments)]
fn plan_side(
    s: &Session,
    side: &ImportedJointSide,
    anchor_m: [f64; 3],
    anchor_mm: [f64; 3],
    prefix: &str,
    joint_name: &str,
    slot_tag: &str,
    model_bodies: &BTreeMap<String, Vec<String>>,
    face_centroids: &BTreeMap<(String, String), ([f64; 3], bool)>,
    tentative_claim: Option<&(String, String)>,
    occurrences: &[ImportedOccurrence],
) -> Result<std::result::Result<PlannedSide, String>> {
    // 1. Check classified bodies/faces in `s.model`.
    match match_body_name(side, anchor_m, model_bodies, face_centroids, s.design.as_deref(), occurrences) {
        Err(ambig_reason) => return Ok(Err(ambig_reason)),
        Ok(Some(body)) => {
            let body_faces = model_bodies.get(&body).map(Vec::as_slice).unwrap_or(&[]);
            // Exact face match first (also matching partition piece suffixes `<name>#k`).
            let mut chosen_faces: Vec<String> = Vec::new();
            for want in &side.faces {
                for have in body_faces {
                    if face_matches(have, want) && !chosen_faces.contains(have) {
                        chosen_faces.push(have.clone());
                    }
                }
            }
            let mut claimed_face = None;
            let mut warning = None;
            // If SolidCraft didn't carry persistent face tags (or resolved outside), pick nearest
            // unclaimed boundary face on `body` to avoid whole-body kinematic lockups.
            if chosen_faces.is_empty() && !body_faces.is_empty() {
                let best_face = face_centroids
                    .iter()
                    .filter(|((b, f), (_, claimed))| b == &body && !*claimed && tentative_claim != Some(&(b.clone(), f.clone())))
                    .min_by(|(_, (ca, _)), (_, (cb, _))| dist2(*ca, anchor_m).total_cmp(&dist2(*cb, anchor_m)))
                    .or_else(|| {
                        face_centroids
                            .iter()
                            .filter(|((b, _), _)| b == &body)
                            .min_by(|(_, (ca, _)), (_, (cb, _))| dist2(*ca, anchor_m).total_cmp(&dist2(*cb, anchor_m)))
                    })
                    .map(|((_, face), _)| face.clone());
                if let Some(face) = best_face {
                    claimed_face = Some((body.clone(), face.clone()));
                    chosen_faces.push(face.clone());
                    warning = Some(format!(
                        "joint `{joint_name}` side `{slot_tag}`: no matching persistent face name on body `{body}`; selected nearest boundary face `{face}`"
                    ));
                }
            }

            let refs: Vec<GeometryRef> = if chosen_faces.is_empty() {
                vec![GeometryRef::body(&body)?]
            } else {
                chosen_faces.iter().map(|f| GeometryRef::face(&body, f)).collect::<fieldcraft_model::Result<Vec<_>>>()?
            };
            return Ok(Ok(PlannedSide::NewSet {
                stem: format!("{prefix}_{joint_name}_{slot_tag}"),
                refs,
                default_is_surface: !chosen_faces.is_empty(),
                grounded_body: side.grounded,
                claimed_face,
                warning,
            }));
        }
        Ok(None) => {}
    }

    // 2. Fallback to existing user Set matching face/body/occurrence name (supports orphan meshes).
    if let Some(existing_set) = match_set_name(side, &s.model) {
        let is_surface = set_is_pure_surface(&s.model, &existing_set, false);
        return Ok(Ok(PlannedSide::ExistingSet { set: existing_set, is_surface, grounded_body: side.grounded }));
    }

    // 3. Unmeshed grounded occurrence represents the fixed world frame.
    if side.grounded {
        return Ok(Ok(PlannedSide::WorldGround));
    }

    // 4. Unmeshed design body (or live partition cell matching anchor) if open design knows it.
    if let Some(design) = s.design.as_ref() {
        for cand in &side.bodies {
            let target_body = if let Some(b) = design.body(cand) {
                Some(b.name.clone())
            } else {
                let cells: Vec<&fieldcraft_geometry::Shape> =
                    design.bodies.iter().filter(|b| design.source_of(&b.name) == Some(cand.as_str())).collect();
                pick_unmeshed_cell(&cells, &side.faces, anchor_mm)
            };
            if let Some(body_name) = target_body {
                let refs = if side.faces.is_empty() {
                    vec![GeometryRef::body(&body_name)?]
                } else {
                    side.faces.iter().map(|f| GeometryRef::face(&body_name, f)).collect::<fieldcraft_model::Result<Vec<_>>>()?
                };
                return Ok(Ok(PlannedSide::NewSet {
                    stem: format!("{prefix}_{joint_name}_{slot_tag}"),
                    refs,
                    default_is_surface: !side.faces.is_empty(),
                    grounded_body: side.grounded,
                    claimed_face: None,
                    warning: None,
                }));
            }
        }
    }

    Ok(Err(format!(
        "side `{slot_tag}` (occurrence {:?}, bodies {:?}) could not be matched to any body, face, or set in the FieldCraft model",
        side.occurrence_name.as_deref().unwrap_or(""),
        side.bodies
    )))
}

fn pick_unmeshed_cell(cells: &[&fieldcraft_geometry::Shape], want_faces: &[String], anchor_mm: [f64; 3]) -> Option<String> {
    if cells.is_empty() {
        return None;
    }
    if cells.len() == 1 {
        return cells.first().map(|c| c.name.clone());
    }
    let best_matching = cells
        .iter()
        .filter_map(|cell| {
            let mut best: Option<f64> = None;
            for f in cell.faces() {
                if want_faces.iter().any(|w| face_matches(&f.name, w))
                    && let Ok(c) = cell.face_centre(&f.name)
                {
                    let d = dist2(c, anchor_mm);
                    best = Some(best.map_or(d, |cur| cur.min(d)));
                }
            }
            best.map(|d| (cell.name.clone(), d))
        })
        .min_by(|a, b| a.1.total_cmp(&b.1));
    if let Some((name, _)) = best_matching {
        return Some(name);
    }
    cells
        .iter()
        .min_by(|a, b| {
            let da = a.measure().map_or(f64::INFINITY, |m| dist2(m.centroid, anchor_mm));
            let db = b.measure().map_or(f64::INFINITY, |m| dist2(m.centroid, anchor_mm));
            da.total_cmp(&db)
        })
        .map(|c| c.name.clone())
}

fn materialize_side(s: &mut Session, plan: PlannedSide) -> Result<MaterializedSide> {
    match plan {
        PlannedSide::WorldGround => Ok(MaterializedSide { target: SideTarget::WorldGround, created_set: None, claimed_face: None, warning: None }),
        PlannedSide::ExistingSet { set, is_surface, .. } => {
            Ok(MaterializedSide { target: SideTarget::MeshSet { set, is_surface }, created_set: None, claimed_face: None, warning: None })
        }
        PlannedSide::NewSet { stem, refs, default_is_surface, claimed_face, warning, .. } => {
            let set_name = unique_name(&stem, |n| s.model.set(n).is_some());
            s.model.add_set(&set_name, Set::of_geometry(refs))?;
            let is_surface = set_is_pure_surface(&s.model, &set_name, default_is_surface);
            Ok(MaterializedSide {
                target: SideTarget::MeshSet { set: set_name.clone(), is_surface },
                created_set: Some(set_name),
                claimed_face,
                warning,
            })
        }
    }
}

fn commit_materialized(mat: MaterializedSide, face_centroids: &mut BTreeMap<(String, String), ([f64; 3], bool)>, report: &mut ImportReport) {
    if let Some(set_name) = mat.created_set {
        report.sets.push(set_name);
    }
    if let Some(key) = mat.claimed_face
        && let Some(entry) = face_centroids.get_mut(&key)
    {
        entry.1 = true;
    }
    if let Some(w) = mat.warning {
        report.warnings.push(w);
    }
}

fn rollback_materialized(s: &mut Session, mat: MaterializedSide) {
    if let Some(set_name) = mat.created_set {
        let _ = s.model.remove_set(&set_name);
    }
}

/// Whether `set_name` resolves solely to boundary element faces (or non-collinear node set) safe for distributing coupling.
fn set_is_pure_surface(model: &Model, set_name: &str, default_if_unmeshed: bool) -> bool {
    if model.elements().is_empty() {
        return default_if_unmeshed;
    }
    let Ok(resolved) = model.resolve_set(set_name) else {
        return false;
    };
    if resolved.faces.is_empty() {
        // Distributing coupling also supports pure non-collinear node sets (>= 3 nodes without interior solid nodes).
        if !(resolved.elements.is_empty() && resolved.nodes.len() >= 3) {
            return false;
        }
        let mut xs = Vec::with_capacity(resolved.nodes.len());
        for &nl in &resolved.nodes {
            let Some(node) = model.node(nl) else { return false };
            xs.push(node.xyz);
        }
        let count = xs.len() as f64;
        let mut centroid = [0.0; 3];
        for x in &xs {
            for k in 0..3 {
                centroid[k] += x[k] / count;
            }
        }
        let mut j = [[0.0; 3]; 3];
        for x in &xs {
            let r = [x[0] - centroid[0], x[1] - centroid[1], x[2] - centroid[2]];
            let rr = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
            for a in 0..3 {
                for b in 0..3 {
                    j[a][b] += if a == b { rr } else { 0.0 } - r[a] * r[b];
                }
            }
        }
        let trace = j[0][0] + j[1][1] + j[2][2];
        return fieldcraft_fem::dense::inverse3(&j).is_some_and(|(_, det)| det > 1e-10 * trace.powi(3) / 27.0);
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

#[derive(Debug, Clone)]
struct ComputedDof {
    final_si: f64,
    ref_si: f64,
    profile_name: String,
    normalized_profile: Option<Vec<[f64; 2]>>,
    explicit_samples: Option<Vec<[f64; 2]>>,
}

impl ComputedDof {
    fn value_for(&self, step_kind: StepKind) -> f64 {
        match step_kind {
            StepKind::NonlinearStatic | StepKind::ExplicitDynamic => self.ref_si,
            StepKind::None | StepKind::Static | StepKind::Frequency => self.final_si,
        }
    }
}

fn record_used_profile(dof: Option<&ComputedDof>, used_profiles: &mut Vec<(String, Vec<[f64; 2]>)>) {
    if let Some(d) = dof
        && let Some(ref profile) = d.normalized_profile
    {
        used_profiles.push((d.profile_name.clone(), profile.clone()));
    }
}

/// Per-DOF study result: `Some(ComputedDof)` if driven by a study key, else `None` (free).
fn compute_joint_dof_targets(
    joint: &ImportedJoint,
    study_range: Option<(f64, f64)>,
    study_keys: &BTreeMap<(u64, usize), &ImportedStudyKey>,
    warnings: &mut Vec<String>,
) -> Vec<Option<ComputedDof>> {
    let dof_count = joint.kind.dofs().len();
    let mut targets = vec![None; dof_count];
    for (idx, slot) in targets.iter_mut().enumerate() {
        let Some(&key) = study_keys.get(&(joint.id, idx)) else {
            continue;
        };
        let is_angle = joint.kind.is_angle(idx);
        let to_si = |raw: f64| if is_angle { raw } else { crate::units::geometry_length(raw) };
        let time_range = study_range.unwrap_or_else(|| time_range_from_keys(std::slice::from_ref(key), 0));
        let samples = sample_study_key(key, time_range);
        if samples.is_empty() {
            continue;
        }
        let first_val = samples.first().map_or(0.0, |p| p[1]);
        if first_val.abs() > ZERO_TOL {
            warnings.push(format!(
                "joint `{}` DOF {idx}: study starts at non-zero value ({first_val}); FEA step begins from the undeformed state",
                joint.name
            ));
        }
        let max_abs = samples.iter().fold(0.0f64, |m, p| m.max(p[1].abs()));
        let end_val = samples.last().map_or(0.0, |p| p[1]);
        // Pick end value when non-zero (standard monotonic motion), or peak value for cyclic
        // return-to-zero motion so `u(t) = factor(t) * ref_val` matches everywhere; linear static
        // steps still use `final_si` from `end_val`.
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

        let final_si = to_si(end_val);
        let ref_si = to_si(ref_val_raw);
        let (normalized_profile, explicit_samples) = if ref_val_raw.abs() > ZERO_TOL {
            let explicit_norm: Vec<[f64; 2]> = samples.iter().map(|p| [p[0], p[1] / ref_val_raw]).collect();
            let mut load_path_norm = explicit_norm.clone();
            enforce_load_path_endpoints(&mut load_path_norm);
            (Some(load_path_norm), Some(explicit_norm))
        } else {
            (None, None)
        };

        *slot = Some(ComputedDof { final_si, ref_si, profile_name: format!("{} DOF {}", joint.name, idx), normalized_profile, explicit_samples });
    }
    targets
}

fn compute_study_time_range(study: &ImportedMotionStudy) -> (f64, f64) {
    time_range_from_keys(&study.keys, study.steps)
}

fn time_range_from_keys(keys: &[ImportedStudyKey], steps: u32) -> (f64, f64) {
    let mut min_t = f64::INFINITY;
    let mut max_t = f64::NEG_INFINITY;
    for k in keys {
        for p in &k.points {
            if p[0].is_finite() {
                min_t = min_t.min(p[0]);
                max_t = max_t.max(p[0]);
            }
        }
    }
    let start = if steps > 0 {
        if min_t.is_finite() { min_t.min(0.0) } else { 0.0 }
    } else if min_t.is_finite() {
        min_t
    } else {
        0.0
    };
    let end = if max_t.is_finite() { max_t.max(f64::from(steps)) } else { f64::from(steps.max(1)) };
    (start, end.max(start))
}

/// Sample a `StudyKey` over `[0.0, 1.0]` on the shared study timeline, holding endpoint values
/// outside the track's own key range and evaluating easing curves directly.
fn sample_study_key(key: &ImportedStudyKey, time_range: (f64, f64)) -> Vec<[f64; 2]> {
    let pts: Vec<[f64; 2]> = key.points.iter().copied().filter(|p| p[0].is_finite() && p[1].is_finite()).collect();
    if pts.is_empty() {
        return Vec::new();
    }
    let (start_t, end_t) = time_range;
    let span = end_t - start_t;
    if span <= ZERO_TOL {
        let first_v = pts.first().map_or(0.0, |p| p[1]);
        let last_v = pts.last().map_or(0.0, |p| p[1]);
        return vec![[0.0, first_v], [1.0, last_v]];
    }

    let first = pts[0];
    let last = pts[pts.len() - 1];
    let fa0 = ((first[0] - start_t) / span).clamp(0.0, 1.0);
    let mut out = Vec::new();
    if fa0 > ZERO_TOL {
        out.push([0.0, first[1]]);
    }
    out.push([fa0, first[1]]);

    for (seg_idx, w) in pts.windows(2).enumerate() {
        let (Some(a), Some(b)) = (w.first(), w.get(1)) else { continue };
        let fa = ((a[0] - start_t) / span).clamp(0.0, 1.0);
        let fb = ((b[0] - start_t) / span).clamp(0.0, 1.0);
        if fb - fa <= ZERO_TOL || out.last().is_some_and(|prev| fb <= prev[0] + ZERO_TOL) {
            if out.len() > 1
                && let Some(last_out) = out.last_mut()
            {
                if fb > last_out[0] {
                    last_out[0] = fb;
                }
                last_out[1] = b[1];
            }
            continue;
        }
        let easing = key.easings.get(seg_idx).copied().unwrap_or_default();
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
                    let val = a[1] + (b[1] - a[1]) * easing.apply(u);
                    out.push([frac, val]);
                }
            }
        }
        out.push([fb, b[1]]);
    }

    let fb_last = ((last[0] - start_t) / span).clamp(0.0, 1.0);
    if fb_last < 1.0 - ZERO_TOL {
        out.push([1.0, last[1]]);
    } else if let Some(last_out) = out.last_mut() {
        last_out[0] = 1.0;
        last_out[1] = last[1];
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

fn build_explicit_amplitude(samples: &[[f64; 2]], duration: f64) -> std::result::Result<Option<Amplitude>, String> {
    if is_linear_ramp(samples) {
        return Ok(None);
    }
    if samples.len() > MAX_AMPLITUDE_POINTS {
        return Err(format!("study waveform has {} points, exceeding the tabular amplitude cap of {MAX_AMPLITUDE_POINTS}", samples.len()));
    }
    let mut points: Vec<AmplitudePoint> = Vec::with_capacity(samples.len());
    for &[frac, val] in samples {
        let t = frac * duration;
        if !(t.is_finite() && val.is_finite()) {
            return Err("study waveform contains non-finite time or factor".into());
        }
        if let Some(prev) = points.last()
            && t <= prev.time
        {
            continue;
        }
        points.push(AmplitudePoint { time: t, value: val });
    }
    if points.len() < 2 {
        return Err("study waveform collapsed below 2 distinct time points after scaling by duration".into());
    }
    let amp = Amplitude::Tabular { points };
    amp.validate().map_err(|e| format!("study waveform cannot be represented as a tabular amplitude: {e}"))?;
    Ok(Some(amp))
}

/// Apply one imported joint to `s.model`. Returns `Ok(Err(reason))` if the joint cannot be mapped.
#[allow(clippy::too_many_arguments)]
fn apply_joint(
    s: &mut Session,
    joint: &ImportedJoint,
    anchor_m: [f64; 3],
    primary: &SideTarget,
    secondary: Option<&SideTarget>,
    dof_targets: &[Option<ComputedDof>],
    duration: f64,
    prefix: &str,
    requested_coupling: CouplingKind,
    step_kind: StepKind,
    active_bcs: &mut Vec<String>,
    used_profiles: &mut Vec<(String, Vec<[f64; 2]>)>,
    report: &mut ImportReport,
) -> Result<std::result::Result<(), String>> {
    let SideTarget::MeshSet { set: set_a, is_surface: surf_a, .. } = primary else {
        return Ok(Err("primary target resolved to world ground".into()));
    };

    // Coupling-free path for ExplicitDynamic (grounded Rigid or grounded axis-aligned Slider only).
    if step_kind == StepKind::ExplicitDynamic {
        let axis = unit_vec(joint.axis_z).unwrap_or([0.0, 0.0, 1.0]);
        let bc_name = unique_name(&format!("{prefix}_{}", joint.name), |n| s.model.boundary_condition(n).is_some());
        let mut amp_to_attach: Option<Amplitude> = None;
        let bc = match joint.kind {
            ImportedJointKind::Rigid => BoundaryCondition::Fixed { target: Target::Set(set_a.clone()) },
            ImportedJointKind::Slider => {
                let sym = Symmetry::from_normal(axis);
                let Some(axis_idx) = sym.and_then(Symmetry::axis) else {
                    return Ok(Err("explicit_dynamic only supports global-axis slider joints without couplings".into()));
                };
                let sign = axis[axis_idx].signum();
                let mut vals = [Some(0.0), Some(0.0), Some(0.0), None, None, None];
                vals[axis_idx] = None;
                if let Some(d) = dof_targets.first().and_then(Option::as_ref) {
                    vals[axis_idx] = Some(sign * d.value_for(step_kind));
                    if let Some(ref samples) = d.explicit_samples {
                        match build_explicit_amplitude(samples, duration) {
                            Ok(amp_opt) => amp_to_attach = amp_opt,
                            Err(reason) => return Ok(Err(reason)),
                        }
                    }
                }
                BoundaryCondition::Displacement { target: Target::Set(set_a.clone()), values: vals }
            }
            _ => {
                return Ok(Err(format!("`{}` cannot be mapped onto explicit dynamics without couplings", joint.kind.as_str())));
            }
        };
        s.model.add_boundary_condition(&bc_name, bc)?;
        if let Some(amp) = amp_to_attach {
            let amp_name = unique_name(&format!("{prefix}_{}_amp", joint.name), |n| s.model.amplitude(n).is_some());
            s.model.add_amplitude(&amp_name, amp)?;
            s.model.set_boundary_condition_amplitude(&bc_name, Some(&amp_name))?;
            report.amplitudes.push(amp_name);
        }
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

    // Validate before creating RP/coupling if a joint kind or degenerate axis would fail.
    let axis = unit_vec(joint.axis_z).unwrap_or([0.0, 0.0, 1.0]);
    let sym = Symmetry::from_normal(axis);
    match &joint.kind {
        ImportedJointKind::Rigid | ImportedJointKind::Ball | ImportedJointKind::Planar | ImportedJointKind::Revolute => {}
        ImportedJointKind::Slider => {
            if sym.and_then(Symmetry::axis).is_none()
                && dof_targets.first().and_then(Option::as_ref).is_none()
                && Symmetry::Normal(axis).in_plane().is_none()
            {
                return Ok(Err("slider joint has degenerate axis".into()));
            }
        }
        ImportedJointKind::Cylindrical => {
            if sym.and_then(Symmetry::axis).is_none()
                && !(dof_targets.first().and_then(Option::as_ref).is_some() && dof_targets.get(1).and_then(Option::as_ref).is_some())
                && Symmetry::Normal(axis).in_plane().is_none()
            {
                return Ok(Err("cylindrical joint has degenerate axis".into()));
            }
        }
        other => return Ok(Err(format!("unsupported joint kind `{}`", other.as_str()))),
    }

    // Single-body (grounded) joint via RP + Coupling + exact BoundaryCondition(s).
    let rp_name = unique_name(&format!("{prefix}_{}_rp", joint.name), |n| s.model.reference_point(n).is_some());
    s.model.add_reference_point(&rp_name, ReferencePoint { xyz: anchor_m, label: 0 })?;
    report.reference_points.push(rp_name.clone());

    let cp_name = unique_name(&format!("{prefix}_{}_cp", joint.name), |n| s.model.coupling(n).is_some());
    s.model.add_coupling(&cp_name, Coupling { reference_point: rp_name.clone(), set: set_a.clone(), kind: coupling_kind_a, dofs: Dofs::all() })?;
    report.couplings.push(cp_name);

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
                    if let Some(d) = dof_targets.get(i).and_then(Option::as_ref) {
                        driven_vals[3 + i] = Some(d.value_for(step_kind));
                        record_used_profile(Some(d), used_profiles);
                    }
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
            let angle = dof_targets.first().and_then(Option::as_ref);
            match (sym.and_then(Symmetry::axis), angle) {
                (Some(axis_idx), driven) => {
                    let sign = axis[axis_idx].signum();
                    let mut vals = [Some(0.0); 6];
                    if let Some(d) = driven {
                        vals[3 + axis_idx] = Some(sign * d.value_for(step_kind));
                        record_used_profile(Some(d), used_profiles);
                    } else {
                        vals[3 + axis_idx] = None;
                    }
                    add_bc(
                        s,
                        &format!("{prefix}_{}_rev", joint.name),
                        BoundaryCondition::Displacement { target: target_rp.clone(), values: vals },
                        active_bcs,
                        report,
                    )?;
                }
                (None, Some(d)) => {
                    let a = d.value_for(step_kind);
                    record_used_profile(Some(d), used_profiles);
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
            let disp = dof_targets.first().and_then(Option::as_ref);
            match (sym.and_then(Symmetry::axis), disp) {
                (Some(axis_idx), driven) => {
                    let sign = axis[axis_idx].signum();
                    let mut vals = [Some(0.0); 6];
                    if let Some(d) = driven {
                        vals[axis_idx] = Some(sign * d.value_for(step_kind));
                        record_used_profile(Some(d), used_profiles);
                    } else {
                        vals[axis_idx] = None;
                    }
                    add_bc(
                        s,
                        &format!("{prefix}_{}_slide", joint.name),
                        BoundaryCondition::Displacement { target: target_rp.clone(), values: vals },
                        active_bcs,
                        report,
                    )?;
                }
                (None, Some(d)) => {
                    let v = d.value_for(step_kind);
                    record_used_profile(Some(d), used_profiles);
                    let vals = [Some(v * axis[0]), Some(v * axis[1]), Some(v * axis[2]), Some(0.0), Some(0.0), Some(0.0)];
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
            let angle = dof_targets.first().and_then(Option::as_ref);
            let disp = dof_targets.get(1).and_then(Option::as_ref);
            if let Some(axis_idx) = sym.and_then(Symmetry::axis) {
                let sign = axis[axis_idx].signum();
                let mut vals = [Some(0.0); 6];
                if let Some(d) = disp {
                    vals[axis_idx] = Some(sign * d.value_for(step_kind));
                    record_used_profile(Some(d), used_profiles);
                } else {
                    vals[axis_idx] = None;
                }
                if let Some(a) = angle {
                    vals[3 + axis_idx] = Some(sign * a.value_for(step_kind));
                    record_used_profile(Some(a), used_profiles);
                } else {
                    vals[3 + axis_idx] = None;
                }
                add_bc(
                    s,
                    &format!("{prefix}_{}_cyl", joint.name),
                    BoundaryCondition::Displacement { target: target_rp.clone(), values: vals },
                    active_bcs,
                    report,
                )?;
            } else if let (Some(a), Some(d)) = (angle, disp) {
                let av = a.value_for(step_kind);
                let dv = d.value_for(step_kind);
                record_used_profile(Some(a), used_profiles);
                record_used_profile(Some(d), used_profiles);
                let vals = [Some(dv * axis[0]), Some(dv * axis[1]), Some(dv * axis[2]), Some(av * axis[0]), Some(av * axis[1]), Some(av * axis[2])];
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
    dof_targets: &[Option<ComputedDof>],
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

    let locked_dofs: Vec<u8> = match (joint.kind.clone(), global_axis) {
        (ImportedJointKind::Ball, _) => vec![1, 2, 3],
        (ImportedJointKind::Revolute, Some(ax)) => (1..=6u8).filter(|d| *d != 4 + ax as u8).collect(),
        (ImportedJointKind::Slider, Some(ax)) => (1..=6u8).filter(|d| *d != 1 + ax as u8).collect(),
        (ImportedJointKind::Cylindrical, Some(ax)) => (1..=6u8).filter(|d| *d != 1 + ax as u8 && *d != 4 + ax as u8).collect(),
        (ImportedJointKind::Planar, Some(ax)) => vec![1 + ax as u8, 4 + ((ax as u8 + 1) % 3), 4 + ((ax as u8 + 2) % 3)],
        _ => return Ok(Err(format!("unsupported two-body joint kind `{}`", joint.kind.as_str()))),
    };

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
            "joint `{joint_name}`: set `{set_name}` contains interior/non-surface or collinear nodes, so distributing coupling fell back to kinematic"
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

fn planar_axes(axis_z: [f64; 3], axis_x: [f64; 3]) -> Option<([f64; 3], [f64; 3])> {
    let d = axis_x[0] * axis_z[0] + axis_x[1] * axis_z[1] + axis_x[2] * axis_z[2];
    let vx = unit_vec([axis_x[0] - d * axis_z[0], axis_x[1] - d * axis_z[1], axis_x[2] - d * axis_z[2]])?;
    let vy = unit_vec([axis_z[1] * vx[2] - axis_z[2] * vx[1], axis_z[2] * vx[0] - axis_z[0] * vx[2], axis_z[0] * vx[1] - axis_z[1] * vx[0]])?;
    Some((vx, vy))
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
        let dir = match (&joint.kind, idx) {
            (ImportedJointKind::Revolute, 0) | (ImportedJointKind::Cylindrical, 0) | (ImportedJointKind::Planar, 2) => {
                let Some(ax) = axis_idx else {
                    report.warnings.push(format!(
                        "joint `{}` ({}) DOF {idx}: rotational damping about non-global axis is unsupported and was omitted",
                        joint.name,
                        joint.kind.as_str()
                    ));
                    continue;
                };
                Direction::Dof(4 + ax as u8)
            }
            (ImportedJointKind::Slider, 0) | (ImportedJointKind::Cylindrical, 1) => Direction::Vector(axis),
            (ImportedJointKind::Planar, 0) => {
                let Some((vx, _)) = planar_axes(axis, joint.axis_x) else {
                    report.warnings.push(format!("joint `{}` (planar) DOF {idx}: degenerate in-plane X axis; damping was omitted", joint.name));
                    continue;
                };
                Direction::Vector(vx)
            }
            (ImportedJointKind::Planar, 1) => {
                let Some((_, vy)) = planar_axes(axis, joint.axis_x) else {
                    report.warnings.push(format!("joint `{}` (planar) DOF {idx}: degenerate in-plane Y axis; damping was omitted", joint.name));
                    continue;
                };
                Direction::Vector(vy)
            }
            (ImportedJointKind::Ball, 0..=2) => {
                report.warnings.push(format!(
                    "joint `{}` (ball) DOF {idx}: coupled Euler rotational damping cannot be represented as a fixed-axis dashpot and was omitted",
                    joint.name
                ));
                continue;
            }
            _ => {
                report.warnings.push(format!(
                    "joint `{}` ({}) DOF {idx}: damping direction cannot be represented and was omitted",
                    joint.name,
                    joint.kind.as_str()
                ));
                continue;
            }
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
        let body_set = sanitize_ident(&format!("{body}_set"), "body_set");
        s.model.add_set(&body_set, Set::of_geometry(vec![GeometryRef::body(body).unwrap()])).unwrap();
        let sec_name = sanitize_ident(&format!("{body}_sec"), "body_sec");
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
        let bc_name = res["boundary_conditions"][0].as_str().unwrap();
        let bc = s.model.boundary_condition(bc_name).unwrap();
        assert!(
            matches!(bc, BoundaryCondition::Displacement { values, .. } if values[0] == Some(0.002) && values[1] == Some(0.0) && values[2] == Some(0.0)),
            "expected X-axis slider displacement 0.002 m and Y/Z fixed, got {bc:?}"
        );
        let set_name = res["sets"][0].as_str().unwrap();
        assert_eq!(s.model.set(set_name).unwrap().geometry, vec![GeometryRef::face("Slider", "F1:root").unwrap()]);
        let warnings = res["warnings"].as_array().unwrap();
        assert!(
            !warnings.iter().any(|w| w.as_str().unwrap().contains("no matching persistent face name")),
            "explicit face_center snap must resolve F1:root: {res}"
        );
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

    #[test]
    fn explicit_path_does_not_use_different_open_design_history() {
        let mut s = Session::default();
        let bytes_a = fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap();
        let tmp_a = TempFile::new("design_a", &bytes_a);
        s.execute("geometry.open", &json!({"path": tmp_a.path_str()})).unwrap();
        setup_cantilever_body(&mut s, "Arm", 0.0, false);

        let doc_b = json!({
            "format": "solidcraft/999",
            "name": "OtherAssembly",
            "units": "mm",
            "components": [
                {"id": 1, "name": "Ground", "parent": null},
                {"id": 2, "name": "Arm", "parent": null}
            ],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Ground", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "Arm", "grounded": false}
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "pin",
                    "kind": "revolute",
                    "a": {"occurrence": 1, "snap": {"frame": {"origin": [12.0, 34.0, 56.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}},
                    "b": {"occurrence": 2, "snap": {"face_center": {"face": "F1:root"}}}
                }]
            }
        });
        let tmp_b = TempFile::new("design_b", &serde_json::to_vec(&doc_b).unwrap());
        let res = s.execute("model.motion.import", &json!({"path": tmp_b.path_str(), "step_type": "none"})).unwrap();
        let rp_name = res["reference_points"][0].as_str().unwrap();
        let xyz = s.model.reference_point(rp_name).unwrap().xyz;
        assert!((xyz[0] - 0.012).abs() < 1e-9 && (xyz[1] - 0.034).abs() < 1e-9 && (xyz[2] - 0.056).abs() < 1e-9, "{xyz:?}");
    }

    #[test]
    fn keeps_both_occurrences_grounded_when_both_sides_match_mesh_sets() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "GroundA", 0.0, false);
        setup_cantilever_body(&mut s, "GroundB", 0.2, false);

        let doc = json!({
            "format": "solidcraft/999",
            "name": "BothGrounded",
            "units": "mm",
            "components": [
                {"id": 1, "name": "GroundA", "parent": null},
                {"id": 2, "name": "GroundB", "parent": null}
            ],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "GroundA", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "GroundB", "grounded": true}
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "weld_gg",
                    "kind": "rigid",
                    "a": {"occurrence": 1, "snap": {"face_center": {"face": "F2:tip"}}},
                    "b": {"occurrence": 2, "snap": {"face_center": {"face": "F1:root"}}}
                }]
            }
        });
        let tmp = TempFile::new("both_grounded", &serde_json::to_vec(&doc).unwrap());
        let res = s.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "static"})).unwrap();
        assert_eq!(res["imported_joints"].as_array().unwrap().len(), 1, "{res}");
        assert!(res["reference_points"].as_array().unwrap().is_empty(), "must not create unfixed shared RP: {res}");
        assert!(res["couplings"].as_array().unwrap().is_empty(), "must not couple both grounded sets: {res}");
        assert_eq!(res["boundary_conditions"].as_array().unwrap().len(), 2, "both grounded sets must be fixed: {res}");
        for bc_name in res["boundary_conditions"].as_array().unwrap() {
            assert!(matches!(s.model.boundary_condition(bc_name.as_str().unwrap()), Some(BoundaryCondition::Fixed { .. })));
        }
    }

    #[test]
    fn planar_joint_driven_profile_does_not_set_nonlinear_load_path() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "Plate", 0.0, false);

        let doc = json!({
            "format": "solidcraft/999",
            "name": "PlanarUnused",
            "units": "mm",
            "components": [
                {"id": 1, "name": "Ground", "parent": null},
                {"id": 2, "name": "Plate", "parent": null}
            ],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Ground", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "Plate", "grounded": false}
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "slide_plane",
                    "kind": "planar",
                    "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}},
                    "b": {"occurrence": 2, "snap": {"face_center": {"face": "F1:root"}}}
                }],
                "studies": [{
                    "id": 1,
                    "name": "PlanarStudy",
                    "steps": 10,
                    "keys": [{
                        "joint": 1,
                        "index": 0,
                        "points": [[0.0, 0.0], [5.0, 10.0], [10.0, 0.0]],
                        "easings": ["ease_in_out", "ease_in_out"]
                    }]
                }]
            }
        });
        let tmp = TempFile::new("planar_unused", &serde_json::to_vec(&doc).unwrap());
        let res = s.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "nonlinear_static"})).unwrap();
        let step_name = res["step"].as_str().unwrap();
        assert!(
            matches!(s.model.step(step_name).unwrap().procedure, Procedure::NonlinearStatic(ref nl) if nl.load_path.is_none()),
            "planar joint must not set NonlinearStatic.load_path"
        );
    }

    #[test]
    fn explicit_slider_attaches_study_waveform_amplitude() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "Slider", 0.0, true);

        let doc = json!({
            "format": "solidcraft/999",
            "name": "ExplicitAmp",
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
                    "b": {"occurrence": 2, "snap": {"face_center": {"face": "F1:root"}}}
                }],
                "studies": [{
                    "id": 1,
                    "name": "Pulse",
                    "steps": 10,
                    "keys": [{"joint": 5, "index": 0, "points": [[0.0, 0.0], [5.0, 2.0], [10.0, 0.0]], "easings": ["ease_in_out", "ease_in_out"]}]
                }]
            }
        });
        let tmp = TempFile::new("slider_amp", &serde_json::to_vec(&doc).unwrap());
        let res =
            s.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "explicit_dynamic", "duration": "0.0002 s"})).unwrap();
        let bc_name = res["boundary_conditions"][0].as_str().unwrap();
        let amp_name = s.model.boundary_condition_amplitude(bc_name).expect("explicit slider waveform must attach an amplitude");
        assert_eq!(res["amplitudes"].as_array().unwrap().len(), 1);
        let amp = s.model.amplitude(amp_name).unwrap();
        assert!((amp.value(0.0001) - 1.0).abs() < 1e-6);
        assert!(amp.value(0.0002).abs() < 1e-6);
        let explicit_res = s.execute("solve.explicit", &json!({"step": res["step"]})).unwrap();
        assert_eq!(explicit_res["completed"], true);
    }

    #[test]
    fn prefers_placement_identity_and_reports_ambiguous_source_name() {
        // 1. Exact placement disambiguation when two occurrences share source body `Link`.
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "Link (LinkLeft)", 0.0, false);
        setup_cantilever_body(&mut s, "Link (LinkRight)", 0.3, false);

        let doc = json!({
            "format": "solidcraft/999",
            "name": "SharedSource",
            "units": "mm",
            "components": [
                {"id": 1, "name": "Ground", "parent": null},
                {"id": 2, "name": "LinkComp", "parent": null}
            ],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Ground", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "LinkLeft", "grounded": false},
                {"id": 3, "component": 2, "parent": 0, "name": "LinkRight", "grounded": false}
            ],
            "features": [
                {"id": 1, "component": 2, "body_name": "Link"}
            ],
            "assembly": {
                "joints": [
                    {
                        "id": 1,
                        "name": "j_left",
                        "kind": "rigid",
                        "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}},
                        "b": {"occurrence": 2, "snap": {"face_center": {"face": "F1:root"}}}
                    },
                    {
                        "id": 2,
                        "name": "j_right",
                        "kind": "rigid",
                        "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.3, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}},
                        "b": {"occurrence": 3, "snap": {"face_center": {"face": "F1:root"}}}
                    }
                ]
            }
        });
        let tmp = TempFile::new("shared_src_ok", &serde_json::to_vec(&doc).unwrap());
        let res = s.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "none"})).unwrap();
        assert_eq!(res["imported_joints"].as_array().unwrap().len(), 2, "{res}");
        let set_left = res["sets"][0].as_str().unwrap();
        let set_right = res["sets"][1].as_str().unwrap();
        assert_eq!(s.model.set(set_left).unwrap().geometry, vec![GeometryRef::face("Link (LinkLeft)", "F1:root").unwrap()]);
        assert_eq!(s.model.set(set_right).unwrap().geometry, vec![GeometryRef::face("Link (LinkRight)", "F1:root").unwrap()]);

        // 2. Ambiguous source name when model placements don't match occurrence names.
        let mut s_ambig = Session::default();
        setup_cantilever_body(&mut s_ambig, "Link", 0.0, false);
        setup_cantilever_body(&mut s_ambig, "Link (Occ:2)", 0.3, false);
        let res_ambig = s_ambig.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "none"})).unwrap();
        assert_eq!(res_ambig["imported_joints"].as_array().unwrap().len(), 0, "{res_ambig}");
        assert_eq!(res_ambig["skipped_joints"].as_array().unwrap().len(), 2, "{res_ambig}");
        assert!(res_ambig["skipped_joints"][0]["reason"].as_str().unwrap().contains("ambiguous"), "{res_ambig}");
    }

    #[test]
    fn skipped_joint_does_not_claim_faces_or_leave_orphaned_sets() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "Arm", 0.0, false);

        let doc = json!({
            "format": "solidcraft/999",
            "name": "NoLeakOnSkip",
            "units": "mm",
            "components": [
                {"id": 1, "name": "Ground", "parent": null},
                {"id": 2, "name": "Arm", "parent": null}
            ],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Ground", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "Arm", "grounded": false},
                {"id": 3, "component": 99, "parent": 0, "name": "Missing", "grounded": false}
            ],
            "assembly": {
                "joints": [
                    {
                        "id": 1,
                        "name": "skipped_first",
                        "kind": "revolute",
                        "a": {"occurrence": 2, "snap": {"frame": {"origin": [0.0, 10.0, 10.0], "z": [0.0, 0.0, 1.0]}}},
                        "b": {"occurrence": 3, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0]}}}
                    },
                    {
                        "id": 2,
                        "name": "valid_second",
                        "kind": "rigid",
                        "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 10.0, 10.0], "z": [0.0, 0.0, 1.0]}}},
                        "b": {"occurrence": 2, "snap": {"frame": {"origin": [0.0, 10.0, 10.0], "z": [0.0, 0.0, 1.0]}}}
                    }
                ]
            }
        });
        let tmp = TempFile::new("no_leak_skip", &serde_json::to_vec(&doc).unwrap());
        let res = s.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "none"})).unwrap();
        assert_eq!(res["skipped_joints"].as_array().unwrap().len(), 1);
        assert_eq!(res["imported_joints"].as_array().unwrap().len(), 1);
        assert_eq!(res["sets"].as_array().unwrap().len(), 1, "skipped joint must leave no orphaned set: {res}");
        assert!(s.model.sets().keys().all(|n| !n.contains("skipped_first")), "{:?}", s.model.sets().keys());
        let set_name = res["sets"][0].as_str().unwrap();
        // `valid_second` must get `F1:root` (closest to x=0), NOT `F2:tip` because `skipped_first` reserved it.
        assert_eq!(s.model.set(set_name).unwrap().geometry, vec![GeometryRef::face("Arm", "F1:root").unwrap()]);
    }

    #[test]
    fn linear_static_uses_final_key_value_not_peak_excursion() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "Slider", 0.0, false);

        let doc = json!({
            "format": "solidcraft/999",
            "name": "ReturnToZero",
            "units": "mm",
            "components": [{"id": 1, "name": "Base", "parent": null}, {"id": 2, "name": "Slider", "parent": null}],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Base", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "Slider", "grounded": false}
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "slide",
                    "kind": "slider",
                    "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [1.0, 0.0, 0.0], "x": [0.0, 1.0, 0.0]}}},
                    "b": {"occurrence": 2, "snap": {"face_center": {"face": "F1:root"}}}
                }],
                "studies": [{
                    "id": 1,
                    "name": "Cycle",
                    "steps": 24,
                    "keys": [{"joint": 1, "index": 0, "points": [[0.0, 0.0], [12.0, 2.0], [24.0, 0.0]]}]
                }]
            }
        });
        let tmp = TempFile::new("return_zero", &serde_json::to_vec(&doc).unwrap());
        let res = s.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "static"})).unwrap();
        let bc_name = res["boundary_conditions"][0].as_str().unwrap();
        assert!(
            matches!(s.model.boundary_condition(bc_name), Some(BoundaryCondition::Displacement { values, .. }) if values[0] == Some(0.0)),
            "linear static must use final key value (0.0), not peak (0.002)"
        );

        let mut s_nl = Session::default();
        setup_cantilever_body(&mut s_nl, "Slider", 0.0, false);
        let res_nl = s_nl.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "nonlinear_static"})).unwrap();
        let bc_nl = res_nl["boundary_conditions"][0].as_str().unwrap();
        assert!(
            matches!(s_nl.model.boundary_condition(bc_nl), Some(BoundaryCondition::Displacement { values, .. }) if values[0] == Some(0.002)),
            "nonlinear static uses peak ref value 0.002 scaled by load_path"
        );
        let step_nl = res_nl["step"].as_str().unwrap();
        let Procedure::NonlinearStatic(nl) = &s_nl.model.step(step_nl).unwrap().procedure else { panic!() };
        let path = nl.load_path.as_ref().unwrap();
        assert!((path.last().unwrap()[1] - 0.0).abs() < 1e-12, "{path:?}");
    }

    #[test]
    fn normalizes_keyframes_against_common_study_timeline_and_holds_endpoints() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "Arm", 0.0, false);

        let doc = json!({
            "format": "solidcraft/999",
            "name": "TimelineNorm",
            "units": "mm",
            "components": [{"id": 1, "name": "Ground", "parent": null}, {"id": 2, "name": "Arm", "parent": null}],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Ground", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "Arm", "grounded": false}
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "hinge",
                    "kind": "revolute",
                    "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}},
                    "b": {"occurrence": 2, "snap": {"face_center": {"face": "F1:root"}}}
                }],
                "studies": [{
                    "id": 1,
                    "name": "Delayed",
                    "steps": 24,
                    "keys": [{
                        "joint": 1,
                        "index": 0,
                        "points": [[6.0, 0.0], [18.0, 0.1]],
                        "easings": ["ease_in_out"]
                    }]
                }]
            }
        });
        let tmp = TempFile::new("timeline_norm", &serde_json::to_vec(&doc).unwrap());
        let res = s.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "nonlinear_static"})).unwrap();
        let step_name = res["step"].as_str().unwrap();
        let Procedure::NonlinearStatic(nl) = &s.model.step(step_name).unwrap().procedure else { panic!() };
        let path = nl.load_path.as_ref().unwrap();
        // Holds 0.0 from 0.0 to 0.25 (= 6/24), eases from 0.25 to 0.75 (= 18/24), holds 1.0 from 0.75 to 1.0.
        assert!(path.iter().any(|p| (p[0] - 0.25).abs() < 1e-9 && p[1].abs() < 1e-9), "{path:?}");
        assert!(path.iter().any(|p| (p[0] - 0.35).abs() < 1e-9 && (p[1] - 0.104).abs() < 1e-9), "{path:?}");
        assert!(path.iter().any(|p| (p[0] - 0.65).abs() < 1e-9 && (p[1] - 0.896).abs() < 1e-9), "{path:?}");
        assert!(path.iter().any(|p| (p[0] - 0.75).abs() < 1e-9 && (p[1] - 1.0).abs() < 1e-9), "{path:?}");
        assert!((path.last().unwrap()[0] - 1.0).abs() < 1e-9 && (path.last().unwrap()[1] - 1.0).abs() < 1e-9, "{path:?}");
    }

    #[test]
    fn damping_direction_respects_joint_kind_and_reports_unsupported() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "Plate", 0.0, false);
        setup_cantilever_body(&mut s, "BallArm", 0.3, false);

        let doc = json!({
            "format": "solidcraft/999",
            "name": "DampingCheck",
            "units": "mm",
            "components": [
                {"id": 1, "name": "Ground", "parent": null},
                {"id": 2, "name": "Plate", "parent": null},
                {"id": 3, "name": "BallArm", "parent": null}
            ],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Ground", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "Plate", "grounded": false},
                {"id": 3, "component": 3, "parent": 0, "name": "BallArm", "grounded": false}
            ],
            "assembly": {
                "joints": [
                    {
                        "id": 1,
                        "name": "plane_j",
                        "kind": "planar",
                        "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}},
                        "b": {"occurrence": 2, "snap": {"face_center": {"face": "F1:root"}}},
                        "dynamics": [{"damping": 1.5}, {"damping": 2.5}, {"damping": 3.5}]
                    },
                    {
                        "id": 2,
                        "name": "ball_j",
                        "kind": "ball",
                        "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.3, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}},
                        "b": {"occurrence": 3, "snap": {"face_center": {"face": "F1:root"}}},
                        "dynamics": [{"damping": 4.0}, {"damping": 5.0}]
                    }
                ]
            }
        });
        let tmp = TempFile::new("damping_check", &serde_json::to_vec(&doc).unwrap());
        let res = s.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "none"})).unwrap();
        let springs = res["springs"].as_array().unwrap();
        assert_eq!(springs.len(), 3, "only planar x, y, angle dashpots should be created: {res}");
        assert_eq!(s.model.spring(springs[0].as_str().unwrap()).unwrap().direction(), Direction::Vector([1.0, 0.0, 0.0]));
        assert_eq!(s.model.spring(springs[1].as_str().unwrap()).unwrap().direction(), Direction::Vector([0.0, 1.0, 0.0]));
        assert_eq!(s.model.spring(springs[2].as_str().unwrap()).unwrap().direction(), Direction::Dof(6));
        let warnings = res["warnings"].as_array().unwrap();
        assert!(warnings.iter().any(|w| w.as_str().unwrap().contains("ball")), "{res}");
    }

    #[test]
    fn imports_joint_on_partitioned_body_cells() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "Arm/a", 0.0, false);
        setup_cantilever_body(&mut s, "Arm/b", 0.2, false);

        let doc = json!({
            "format": "solidcraft/999",
            "name": "PartitionedMesh",
            "units": "mm",
            "components": [{"id": 1, "name": "Ground", "parent": null}, {"id": 2, "name": "Arm", "parent": null}],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Ground", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "Arm", "grounded": false}
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "tip_mount",
                    "kind": "rigid",
                    "a": {"occurrence": 1, "snap": {"frame": {"origin": [400.0, 10.0, 10.0], "z": [0.0, 0.0, 1.0]}}},
                    "b": {"occurrence": 2, "snap": {"face_center": {"face": "F2:tip"}}}
                }]
            }
        });
        let tmp = TempFile::new("part_cells", &serde_json::to_vec(&doc).unwrap());
        let res = s.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "none"})).unwrap();
        assert_eq!(res["imported_joints"].as_array().unwrap().len(), 1, "{res}");
        let set_name = res["sets"][0].as_str().unwrap();
        assert_eq!(s.model.set(set_name).unwrap().geometry, vec![GeometryRef::face("Arm/b", "F2:tip").unwrap()]);
    }

    #[test]
    fn frequency_step_ignores_gravity_cleanly() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "Arm", 0.0, false);
        let doc = json!({
            "format": "solidcraft/999",
            "name": "FreqGrav",
            "units": "mm",
            "components": [{"id": 1, "name": "Ground", "parent": null}, {"id": 2, "name": "Arm", "parent": null}],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Ground", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "Arm", "grounded": false}
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "pin",
                    "kind": "revolute",
                    "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0]}}},
                    "b": {"occurrence": 2, "snap": {"face_center": {"face": "F1:root"}}}
                }]
            }
        });
        let tmp = TempFile::new("freq_grav", &serde_json::to_vec(&doc).unwrap());
        let res = s.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "frequency", "include_gravity": true})).unwrap();
        assert!(res["loads"].as_array().unwrap().is_empty(), "{res}");
        assert!(res["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap().contains("include_gravity")));
        let diags = s.model.check();
        assert!(!diags.iter().any(|d| d.message.contains("loads have no effect")), "{diags:?}");
    }

    #[test]
    fn collinear_node_set_falls_back_to_kinematic_coupling() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "Beam", 0.0, false);
        // Add an existing collinear node set named "CollinearPin" (x = 0, 0.1, 0.2 along y=0, z=0).
        let n1 = s
            .model
            .nodes()
            .iter()
            .find(|(_, n)| (n.xyz[0] - 0.0).abs() < 1e-9 && n.xyz[1].abs() < 1e-9 && n.xyz[2].abs() < 1e-9)
            .map(|(l, _)| *l)
            .unwrap();
        let n2 = s
            .model
            .nodes()
            .iter()
            .find(|(_, n)| (n.xyz[0] - 0.1).abs() < 1e-9 && n.xyz[1].abs() < 1e-9 && n.xyz[2].abs() < 1e-9)
            .map(|(l, _)| *l)
            .unwrap();
        let n3 = s
            .model
            .nodes()
            .iter()
            .find(|(_, n)| (n.xyz[0] - 0.2).abs() < 1e-9 && n.xyz[1].abs() < 1e-9 && n.xyz[2].abs() < 1e-9)
            .map(|(l, _)| *l)
            .unwrap();
        s.model.add_set("CollinearPin", Set { nodes: vec![n1, n2, n3], ..Set::default() }).unwrap();
        // Hold one off-line node in Z so the beam cannot spin freely about the collinear X axis.
        let n_off = s
            .model
            .nodes()
            .iter()
            .find(|(_, n)| n.xyz[0].abs() < 1e-9 && (n.xyz[1] - 0.02).abs() < 1e-9 && n.xyz[2].abs() < 1e-9)
            .map(|(l, _)| *l)
            .unwrap();
        s.model.add_set("AntiRoll", Set { nodes: vec![n_off], ..Set::default() }).unwrap();
        s.model
            .add_boundary_condition(
                "anti_roll",
                BoundaryCondition::Displacement { target: Target::Set("AntiRoll".into()), values: [None, None, Some(0.0), None, None, None] },
            )
            .unwrap();

        let doc = json!({
            "format": "solidcraft/999",
            "name": "Collinear",
            "units": "mm",
            "components": [{"id": 1, "name": "Ground", "parent": null}, {"id": 2, "name": "CollinearPin", "parent": null}],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Ground", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "CollinearPin", "grounded": false}
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "col_fix",
                    "kind": "rigid",
                    "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0]}}},
                    "b": {"occurrence": 2, "snap": {"point": [0.0, 0.0, 0.0]}}
                }]
            }
        });
        let tmp = TempFile::new("collinear_fallback", &serde_json::to_vec(&doc).unwrap());
        let res = s
            .execute(
                "model.motion.import",
                &json!({"path": tmp.path_str(), "step_type": "static", "include_gravity": true, "coupling": "distributing"}),
            )
            .unwrap();
        let cp_name = res["couplings"][0].as_str().unwrap();
        assert_eq!(s.model.coupling(cp_name).unwrap().kind, CouplingKind::Kinematic);
        let step_name = res["step"].as_str().unwrap();
        s.execute("model.step.activate", &json!({"step": step_name, "boundary_conditions": ["anti_roll"]})).unwrap();
        let solved = s.execute("solve.static", &json!({"step": step_name})).unwrap();
        assert!(solved["max_displacement"]["value"].as_f64().unwrap() > 0.0, "{solved}");
    }

    #[test]
    fn refuses_invalid_motion_duration_leaving_model_unchanged() {
        let mut s = Session::default();
        let plate_bytes = fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap();
        let tmp_plate = TempFile::new("duration_plate", &plate_bytes);
        s.execute("geometry.open", &json!({"path": tmp_plate.path_str()})).unwrap();

        // A valid duration succeeds against the open design.
        let ok = s.execute("model.motion.import", &json!({"duration": "0.5 s", "step_type": "none"})).unwrap();
        assert_eq!(ok["design_name"], "Plate");

        let before = s.model.clone();
        for bad in [json!(0), json!(-1.0), json!(-1.5), json!("0 s"), json!("-2 s"), json!("NaN"), json!("inf")] {
            let err = s.execute("model.motion.import", &json!({"duration": bad})).unwrap_err();
            let msg = err.to_string().to_ascii_lowercase();
            assert!(msg.contains("duration"), "expected duration error for {bad}, got: {err}");
            assert_eq!(s.model, before, "model must stay unchanged for invalid duration {bad}");
        }
        // Direct numeric validator checks for non-finite and non-positive f64 values:
        assert_eq!(validate_duration(0.5).unwrap(), 0.5);
        for non_finite in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 0.0, -1.0] {
            let err = validate_duration(non_finite).unwrap_err();
            assert!(err.to_string().to_ascii_lowercase().contains("duration"), "expected duration error for {non_finite}, got: {err}");
        }
    }

    #[test]
    fn pathless_import_surfaces_motion_parse_error_from_open_design() {
        let container = fieldcraft_geometry::sample::plate_design(&fieldcraft_geometry::sample::Plate::default()).unwrap();
        let mut zip = zip::ZipArchive::new(std::io::Cursor::new(&container)).unwrap();
        let mut doc_bytes = Vec::new();
        std::io::Read::read_to_end(&mut zip.by_name("document.json").unwrap(), &mut doc_bytes).unwrap();
        let mut json_val: Value = serde_json::from_slice(&doc_bytes).unwrap();
        json_val["assembly"]["studies"] = json!([{
            "id": 1,
            "name": "Broken",
            "steps": 10,
            "keys": [{
                "joint": 1,
                "index": 0,
                "points": [[0.0, 0.0], [10.0, 1.0]],
                "easings": ["bad_easing"]
            }]
        }]);
        let design = fieldcraft_geometry::open_design(&serde_json::to_vec(&json_val).unwrap()).unwrap();

        let mut s = Session { design: Some(std::sync::Arc::new(design)), ..Session::default() };
        let err = s.execute("model.motion.import", &json!({})).unwrap_err();
        assert!(err.to_string().contains("not a readable SolidCraft document") || err.to_string().contains("invalid"), "{err}");
    }

    #[test]
    fn separated_frame_joint_ranks_side_b_using_side_b_anchor_and_places_rp_at_joint_anchor() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "Arm/a", 0.0, false);
        setup_cantilever_body(&mut s, "Arm/b", 0.2, false);

        // Side A is grounded at [0, 0, 0], while side B's snap sits on Arm/b around x=350 mm.
        let doc = json!({
            "format": "solidcraft/999",
            "name": "SeparatedSlider",
            "units": "mm",
            "components": [{"id": 1, "name": "Ground", "parent": null}, {"id": 2, "name": "Arm", "parent": null}],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Ground", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "Arm", "grounded": false}
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "rail",
                    "kind": "slider",
                    "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [1.0, 0.0, 0.0], "x": [0.0, 1.0, 0.0]}}},
                    "b": {"occurrence": 2, "snap": {"frame": {"origin": [350.0, 10.0, 10.0], "z": [1.0, 0.0, 0.0], "x": [0.0, 1.0, 0.0]}}}
                }]
            }
        });
        let tmp = TempFile::new("separated_slider", &serde_json::to_vec(&doc).unwrap());
        let res = s.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "none"})).unwrap();
        assert_eq!(res["imported_joints"].as_array().unwrap().len(), 1, "{res}");
        let set_name = res["sets"][0].as_str().unwrap();
        assert_eq!(s.model.set(set_name).unwrap().geometry, vec![GeometryRef::face("Arm/b", "F2:tip").unwrap()]);
        let rp_name = res["reference_points"][0].as_str().unwrap();
        assert_eq!(s.model.reference_point(rp_name).unwrap().xyz, [0.0, 0.0, 0.0]);
    }

    #[test]
    fn occurrence_qualified_body_beats_bare_source_name_even_when_single_occ_shares_source() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "Link", 0.0, false);
        setup_cantilever_body(&mut s, "Link (LinkRight)", 0.3, false);

        // Only one occurrence (`LinkRight`) lists source body `Link`, while the model has both
        // `Link` and `Link (LinkRight)`. Must select `Link (LinkRight)`, not bare `Link`.
        let doc = json!({
            "format": "solidcraft/999",
            "name": "QualifiedVsBare",
            "units": "mm",
            "components": [
                {"id": 1, "name": "Ground", "parent": null},
                {"id": 2, "name": "LinkComp", "parent": null}
            ],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Ground", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "LinkRight", "grounded": false}
            ],
            "features": [{"id": 1, "component": 2, "body_name": "Link"}],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "j_right",
                    "kind": "rigid",
                    "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.3, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}},
                    "b": {"occurrence": 2, "snap": {"face_center": {"face": "F1:root"}}}
                }]
            }
        });
        let tmp = TempFile::new("qual_vs_bare", &serde_json::to_vec(&doc).unwrap());
        let res = s.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "none"})).unwrap();
        assert_eq!(res["imported_joints"].as_array().unwrap().len(), 1, "{res}");
        let set_name = res["sets"][0].as_str().unwrap();
        assert_eq!(s.model.set(set_name).unwrap().geometry, vec![GeometryRef::face("Link (LinkRight)", "F1:root").unwrap()]);

        // And when occurrence name is `LinkLeft` (no `Link (LinkLeft)` in model, but `Link (LinkRight)` exists),
        // it must report ambiguity rather than silently picking bare `Link`.
        let mut s_ambig = Session::default();
        setup_cantilever_body(&mut s_ambig, "Link", 0.0, false);
        setup_cantilever_body(&mut s_ambig, "Link (LinkRight)", 0.3, false);
        let doc_left = json!({
            "format": "solidcraft/999",
            "name": "AmbigBareVsQual",
            "units": "mm",
            "components": [
                {"id": 1, "name": "Ground", "parent": null},
                {"id": 2, "name": "LinkComp", "parent": null}
            ],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Ground", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "LinkLeft", "grounded": false}
            ],
            "features": [{"id": 1, "component": 2, "body_name": "Link"}],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "j_left",
                    "kind": "rigid",
                    "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}},
                    "b": {"occurrence": 2, "snap": {"face_center": {"face": "F1:root"}}}
                }]
            }
        });
        let tmp_left = TempFile::new("ambig_bare_qual", &serde_json::to_vec(&doc_left).unwrap());
        let res_left = s_ambig.execute("model.motion.import", &json!({"path": tmp_left.path_str(), "step_type": "none"})).unwrap();
        assert_eq!(res_left["imported_joints"].as_array().unwrap().len(), 0, "{res_left}");
        assert!(res_left["skipped_joints"][0]["reason"].as_str().unwrap().contains("ambiguous"), "{res_left}");
    }

    #[test]
    fn undriven_explicit_slider_leaves_axial_dof_free_and_fixes_transverse_dofs() {
        let mut s = Session::default();
        setup_cantilever_body(&mut s, "Slider", 0.0, true);

        let doc = json!({
            "format": "solidcraft/999",
            "name": "UndrivenExplicitSlider",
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
                    "name": "z_rail",
                    "kind": "slider",
                    "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}}},
                    "b": {"occurrence": 2, "snap": {"face_center": {"face": "F1:root"}}}
                }]
            }
        });
        let tmp = TempFile::new("undriven_explicit_slider", &serde_json::to_vec(&doc).unwrap());
        let res = s
            .execute(
                "model.motion.import",
                &json!({"path": tmp.path_str(), "step_type": "explicit_dynamic", "include_gravity": true, "duration": "0.0002 s"}),
            )
            .unwrap();
        let bc_name = res["boundary_conditions"][0].as_str().unwrap();
        assert_eq!(
            s.model.boundary_condition(bc_name),
            Some(&BoundaryCondition::Displacement {
                target: Target::Set(res["sets"][0].as_str().unwrap().into()),
                values: [Some(0.0), Some(0.0), None, None, None, None],
            })
        );
        let explicit_res = s.execute("solve.explicit", &json!({"step": res["step"]})).unwrap();
        assert_eq!(explicit_res["completed"], true, "{explicit_res}");
        assert!(explicit_res["increments"].as_u64().unwrap() > 0, "{explicit_res}");
    }

    #[test]
    fn trailing_keyframes_within_zero_tol_preserve_final_value_across_all_steps() {
        let doc = json!({
            "format": "solidcraft/999",
            "name": "CloseTrailingKeys",
            "units": "mm",
            "components": [{"id": 1, "name": "Base", "parent": null}, {"id": 2, "name": "Slider", "parent": null}],
            "occurrences": [
                {"id": 1, "component": 1, "parent": 0, "name": "Base", "grounded": true},
                {"id": 2, "component": 2, "parent": 0, "name": "Slider", "grounded": false}
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "slide",
                    "kind": "slider",
                    "a": {"occurrence": 1, "snap": {"frame": {"origin": [0.0, 0.0, 0.0], "z": [1.0, 0.0, 0.0], "x": [0.0, 1.0, 0.0]}}},
                    "b": {"occurrence": 2, "snap": {"face_center": {"face": "F1:root"}}}
                }],
                "studies": [{
                    "id": 1,
                    "name": "EndJump",
                    "steps": 10,
                    "keys": [{
                        "joint": 1,
                        "index": 0,
                        "points": [[0.0, 0.0], [5.0, 1.0], [10.0 - 5e-13, 2.0], [10.0, 4.0]]
                    }]
                }]
            }
        });
        let tmp = TempFile::new("trailing_zero_tol", &serde_json::to_vec(&doc).unwrap());

        // Static: final_si must equal 4.0 mm = 0.004 m.
        let mut s_static = Session::default();
        setup_cantilever_body(&mut s_static, "Slider", 0.0, false);
        let res_static = s_static.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "static"})).unwrap();
        let bc_static = res_static["boundary_conditions"][0].as_str().unwrap();
        assert!(
            matches!(s_static.model.boundary_condition(bc_static), Some(BoundaryCondition::Displacement { values, .. }) if (values[0].unwrap() - 0.004).abs() < 1e-12),
            "static target must reach final key 0.004: {:?}",
            s_static.model.boundary_condition(bc_static)
        );

        // NonlinearStatic: load_path must be strictly monotonic and reach [1.0, 1.0].
        let mut s_nl = Session::default();
        setup_cantilever_body(&mut s_nl, "Slider", 0.0, false);
        let res_nl = s_nl.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "nonlinear_static"})).unwrap();
        let step_nl = res_nl["step"].as_str().unwrap();
        let Procedure::NonlinearStatic(nl) = &s_nl.model.step(step_nl).unwrap().procedure else { panic!() };
        let path = nl.load_path.as_ref().unwrap();
        assert!(path.windows(2).all(|w| w[1][0] > w[0][0]), "load_path times must be strictly monotonic: {path:?}");
        assert!((path.last().unwrap()[0] - 1.0).abs() < 1e-12 && (path.last().unwrap()[1] - 1.0).abs() < 1e-12, "{path:?}");

        // ExplicitDynamic: tabular amplitude must be strictly monotonic and reach 1.0 at duration.
        let mut s_exp = Session::default();
        setup_cantilever_body(&mut s_exp, "Slider", 0.0, true);
        let res_exp =
            s_exp.execute("model.motion.import", &json!({"path": tmp.path_str(), "step_type": "explicit_dynamic", "duration": "0.5 s"})).unwrap();
        let bc_exp = res_exp["boundary_conditions"][0].as_str().unwrap();
        assert!(
            matches!(s_exp.model.boundary_condition(bc_exp), Some(BoundaryCondition::Displacement { values, .. }) if (values[0].unwrap() - 0.004).abs() < 1e-12),
            "{:?}",
            s_exp.model.boundary_condition(bc_exp)
        );
        let amp_name = s_exp.model.boundary_condition_amplitude(bc_exp).unwrap();
        let Amplitude::Tabular { points } = s_exp.model.amplitude(amp_name).unwrap() else { panic!() };
        assert!(points.windows(2).all(|w| w[1].time > w[0].time), "amplitude times must be strictly monotonic: {points:?}");
        assert!((points.last().unwrap().time - 0.5).abs() < 1e-12 && (points.last().unwrap().value - 1.0).abs() < 1e-12, "{points:?}");
    }
}
