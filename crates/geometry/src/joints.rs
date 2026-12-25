//! SolidCraft assembly joints read from a rebuilt [`Design`].
//!
//! Resolves active mechanical joints (`rigid`, `revolute`, `slider`, `ball`) via SolidCraft's own
//! [`OriginResolver`] inside [`guard`], returning each joint's world pivot (mm), orthonormal joint
//! frame (`axis_z`, `axis_x`), and target bodies/faces identified by SolidCraft occurrence path and
//! persistent face/body identity. Unresolvable active joints fail strictly without fallback frames;
//! suppressed joints are counted and unsupported joint kinds produce named warnings.

use std::collections::{BTreeMap, BTreeSet};

use solidcore_record::Vec3;
use solidcraft_doc::joints::{Joint, JointDynamics, JointKind, JointOrigin, OriginResolver, Snap};
use solidcraft_doc::{Document, Mat, ModelState, Occurrence, apply_point};
use solidcraft_kernel::{KernelError, guard};

/// SolidCraft assembly conflict tolerances (`solidcraft_doc::joints`: `CONFLICT_MM`, `CONFLICT_RAD`):
/// side B origins farther than this on a constrained DOF emit a named misalignment warning.
pub const ORIGIN_POSITION_TOL_MM: f64 = 1e-4;
pub const ORIGIN_AXIS_TOL_RAD: f64 = 1e-6; // unit-factors: angular misalignment tolerance in radians (matches CONFLICT_RAD)

use crate::design::split_base;
use crate::{Design, Result, Shape};

/// Supported assembly joint kinds imported from SolidCraft.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AssemblyJointKind {
    Rigid,
    Revolute,
    Slider,
    Ball,
}

/// Target attachment for one side of an [`AssemblyJoint`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum AssemblyJointSide {
    /// Root component with no root bodies attached (ground).
    Ground,
    /// Active placed or root bodies (and persistent faces when the snap names specific faces).
    Bodies {
        /// Persistent instance identifier (`PartInstance::id`), or `None` for root-component bodies.
        instance_id: Option<String>,
        /// Target body names in [`Design::bodies`], always non-empty.
        bodies: Vec<String>,
        /// Persistent `(body, face)` pairs when the snap resolves to specific faces; empty when the
        /// whole body set is attached (for example, a datum plane, frame, or sketch point).
        faces: Vec<(String, String)>,
    },
}

/// Active assembly joint resolved from a SolidCraft design.
///
/// `pivot_mm` is in geometry coordinates (millimetres); `axis_z` (joint rotation/translation axis)
/// and `axis_x` (secondary in-plane axis) are unit vectors in world coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct AssemblyJoint {
    pub id: u64,
    pub name: String,
    pub kind: AssemblyJointKind,
    pub first: AssemblyJointSide,
    pub second: AssemblyJointSide,
    pub pivot_mm: [f64; 3],
    pub axis_z: [f64; 3],
    pub axis_x: [f64; 3],
}

/// Result of inspecting a design's assembly joints.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct AssemblyJointReport {
    pub joints: Vec<AssemblyJoint>,
    pub skipped_suppressed: usize,
    pub omitted_rigid_groups: usize,
    pub omitted_motion_links: usize,
    pub omitted_grounded_occurrences: usize,
    pub warnings: Vec<String>,
}

struct BodyFrame {
    world_name: String,
    source_name: String,
    path: Vec<u64>,
}

impl Design {
    /// Read and resolve active assembly joints from this design's SolidCraft timeline.
    ///
    /// Suppressed joints are skipped and counted in [`AssemblyJointReport::skipped_suppressed`];
    /// unsupported joint kinds emit a named warning and are skipped. Broken or unresolvable active
    /// joints return an error rather than inventing a fallback frame or matching bodies by name.
    pub fn assembly_joints(&self) -> Result<AssemblyJointReport> {
        let Some(history) = &self.history else {
            return Ok(AssemblyJointReport {
                warnings: vec!["the open design has no SolidCraft assembly timeline; only SolidCraft assemblies define assembly joints".into()],
                ..AssemblyJointReport::default()
            });
        };
        guard("read assembly joints", || resolve_joints(self, &history.doc, &history.state)).map_err(Into::into)
    }
}

#[cfg(feature = "scripts")]
#[doc(hidden)]
pub fn mutate_doc_for_tests(bytes: &[u8], edit: impl FnOnce(&mut Document)) -> Option<Vec<u8>> {
    let mut doc = solidcraft_io::read_design(bytes).ok()?;
    edit(&mut doc);
    solidcraft_io::write_design(&doc).ok()
}

fn resolve_joints(design: &Design, doc: &Document, state: &ModelState) -> solidcraft_kernel::Result<AssemblyJointReport> {
    let active = doc.active_assembly();
    let mut report = AssemblyJointReport {
        omitted_rigid_groups: active.assembly.rigid_groups.len(),
        omitted_motion_links: active.assembly.links.len(),
        omitted_grounded_occurrences: active.occurrences.iter().filter(|o| o.grounded).count(),
        ..AssemblyJointReport::default()
    };
    if report.omitted_rigid_groups > 0 || report.omitted_motion_links > 0 || report.omitted_grounded_occurrences > 0 {
        report.warnings.push(format!(
            "assembly records not imported: {} rigid group(s), {} motion link(s), {} grounded occurrence(s)",
            report.omitted_rigid_groups, report.omitted_motion_links, report.omitted_grounded_occurrences
        ));
    }
    if active.assembly.joints.is_empty() {
        return Ok(report);
    }
    let origins = OriginResolver::new(&active, state);
    let occ_by_id: BTreeMap<u64, &Occurrence> = active.occurrences.iter().map(|o| (o.id, o)).collect();
    let inactive = active.inactive_pattern_occurrences();
    let frames: Vec<BodyFrame> = active
        .body_frames_with_source(state)
        .into_iter()
        .map(|(world_name, source_name, _, path, _)| BodyFrame { world_name, source_name, path })
        .collect();
    let root_bodies = find_root_bodies(design, &frames);
    for joint in &active.assembly.joints {
        if joint.suppressed {
            report.skipped_suppressed += 1;
            continue;
        }
        let Some(kind) = map_joint_kind(joint.kind) else {
            report.warnings.push(format!("joint `{}` ({}) uses unsupported kind `{}`; skipped", joint.name, joint.id, joint_kind_label(joint.kind),));
            continue;
        };

        let path_a = origin_occ_path(&active, &occ_by_id, &inactive, &joint.name, joint.id, "side A", &joint.a)?;
        let path_b = origin_occ_path(&active, &occ_by_id, &inactive, &joint.name, joint.id, "side B", &joint.b)?;

        origins.resolve(&joint.a).map_err(|e| KernelError::Invalid(format!("joint `{}` ({}) side A: {e}", joint.name, joint.id)))?;
        origins.resolve(&joint.b).map_err(|e| KernelError::Invalid(format!("joint `{}` ({}) side B: {e}", joint.name, joint.id)))?;
        let wa = origins.world(&joint.a).map_err(|e| KernelError::Invalid(format!("joint `{}` ({}) world A: {e}", joint.name, joint.id)))?;
        let wb = origins.world(&joint.b).map_err(|e| KernelError::Invalid(format!("joint `{}` ({}) world B: {e}", joint.name, joint.id)))?;

        let frame = joint.offset_frame_a(wa);
        let (pivot_mm, axis_z, axis_x) = extract_frame(&frame, &joint.name, joint.id)?;
        check_origin_alignment(joint, kind, &frame, axis_z, &wb, &mut report.warnings)?;
        warn_omitted_joint_settings(joint, &mut report.warnings);

        let first = resolve_side(design, state, &frames, &root_bodies, &path_a, &joint.a, &joint.name, joint.id, "side A")?;
        let second = resolve_side(design, state, &frames, &root_bodies, &path_b, &joint.b, &joint.name, joint.id, "side B")?;

        report.joints.push(AssemblyJoint { id: joint.id, name: joint.name.clone(), kind, first, second, pivot_mm, axis_z, axis_x });
    }
    Ok(report)
}

fn check_origin_alignment(
    joint: &Joint,
    kind: AssemblyJointKind,
    frame_a: &Mat,
    z_a: [f64; 3],
    wb: &Mat,
    warnings: &mut Vec<String>,
) -> solidcraft_kernel::Result<()> {
    let pb = apply_point(wb, Vec3::ZERO);
    let pa = apply_point(frame_a, Vec3::ZERO);
    // `flip_of` shifts B along A's +z by `joint.offset`.
    let target = [pa.x + z_a[0] * joint.offset, pa.y + z_a[1] * joint.offset, pa.z + z_a[2] * joint.offset];
    let diff = [pb.x - target[0], pb.y - target[1], pb.z - target[2]];
    let pos_gap = match kind {
        AssemblyJointKind::Rigid | AssemblyJointKind::Revolute | AssemblyJointKind::Ball => {
            (diff[0] * diff[0] + diff[1] * diff[1] + diff[2] * diff[2]).sqrt()
        }
        AssemblyJointKind::Slider => {
            let raw = [pb.x - pa.x, pb.y - pa.y, pb.z - pa.z];
            let along = raw[0] * z_a[0] + raw[1] * z_a[1] + raw[2] * z_a[2];
            let perp = [raw[0] - along * z_a[0], raw[1] - along * z_a[1], raw[2] - along * z_a[2]];
            (perp[0] * perp[0] + perp[1] * perp[1] + perp[2] * perp[2]).sqrt()
        }
    };
    let z_gap_rad = if kind == AssemblyJointKind::Ball {
        0.0
    } else {
        let zb = normalize([wb[2][0], wb[2][1], wb[2][2]])
            .ok_or_else(|| KernelError::Invalid(format!("joint `{}` ({}) side B resolved to a degenerate Z axis", joint.name, joint.id)))?;
        let datums = matches!(joint.a.snap, Snap::Plane { .. } | Snap::Axis { .. }) && matches!(joint.b.snap, Snap::Plane { .. } | Snap::Axis { .. });
        let sign = if datums == joint.flip { -1.0 } else { 1.0 };
        let dot = (zb[0] * sign * z_a[0] + zb[1] * sign * z_a[1] + zb[2] * sign * z_a[2]).clamp(-1.0, 1.0);
        dot.acos()
    };
    let x_gap_rad = if matches!(kind, AssemblyJointKind::Rigid | AssemblyJointKind::Slider) {
        let xb = normalize([wb[0][0], wb[0][1], wb[0][2]])
            .ok_or_else(|| KernelError::Invalid(format!("joint `{}` ({}) side B resolved to a degenerate X axis", joint.name, joint.id)))?;
        let proj = |v: [f64; 3]| {
            let vz = v[0] * z_a[0] + v[1] * z_a[1] + v[2] * z_a[2];
            normalize([v[0] - vz * z_a[0], v[1] - vz * z_a[1], v[2] - vz * z_a[2]])
        };
        let (s, c) = joint.angle.sin_cos();
        let x_expected = [c * frame_a[0][0] + s * frame_a[1][0], c * frame_a[0][1] + s * frame_a[1][1], c * frame_a[0][2] + s * frame_a[1][2]];
        match (proj(x_expected), proj(xb)) {
            (Some(xa), Some(xb_p)) => (xa[0] * xb_p[0] + xa[1] * xb_p[1] + xa[2] * xb_p[2]).clamp(-1.0, 1.0).acos(),
            _ => 0.0,
        }
    } else {
        0.0
    };
    let axis_gap_rad = z_gap_rad.max(x_gap_rad);
    if pos_gap > ORIGIN_POSITION_TOL_MM || axis_gap_rad > ORIGIN_AXIS_TOL_RAD {
        warnings.push(format!(
            "joint `{}` ({}) origins A and B do not align on constrained DOFs (offset {pos_gap:.4} in geometry units, axis {:.4}°); connector uses side A frame",
            joint.name,
            joint.id,
            axis_gap_rad.to_degrees()
        ));
    }
    Ok(())
}

fn warn_omitted_joint_settings(joint: &Joint, warnings: &mut Vec<String>) {
    let has_limits = joint.limits.iter().any(Option::is_some) || joint.exprs.limits.iter().any(|l| l[0].is_some() || l[1].is_some());
    if has_limits {
        warnings.push(format!("joint `{}` ({}) has DOF limits/stops that are not imported", joint.name, joint.id));
    }
    let has_dynamics = joint.dynamics.iter().any(|d| d.is_some_and(|v| v != JointDynamics::default()));
    if has_dynamics {
        warnings.push(format!("joint `{}` ({}) has joint dynamics (effort/velocity/damping/friction) that are not imported", joint.name, joint.id));
    }
}

fn map_joint_kind(kind: JointKind) -> Option<AssemblyJointKind> {
    match kind {
        JointKind::Rigid => Some(AssemblyJointKind::Rigid),
        JointKind::Revolute => Some(AssemblyJointKind::Revolute),
        JointKind::Slider => Some(AssemblyJointKind::Slider),
        JointKind::Ball => Some(AssemblyJointKind::Ball),
        JointKind::Cylindrical
        | JointKind::PinSlot
        | JointKind::Planar
        | JointKind::Parallel
        | JointKind::Perpendicular
        | JointKind::Angle
        | JointKind::PointOnPlane
        | JointKind::PointOnLine
        | JointKind::LineOnPlane => None,
    }
}

fn joint_kind_label(kind: JointKind) -> &'static str {
    match kind {
        JointKind::Rigid => "rigid",
        JointKind::Revolute => "revolute",
        JointKind::Slider => "slider",
        JointKind::Cylindrical => "cylindrical",
        JointKind::PinSlot => "pin_slot",
        JointKind::Planar => "planar",
        JointKind::Ball => "ball",
        JointKind::Parallel => "parallel",
        JointKind::Perpendicular => "perpendicular",
        JointKind::Angle => "angle",
        JointKind::PointOnPlane => "point_on_plane",
        JointKind::PointOnLine => "point_on_line",
        JointKind::LineOnPlane => "line_on_plane",
    }
}

fn extract_frame(frame: &Mat, joint_name: &str, joint_id: u64) -> solidcraft_kernel::Result<([f64; 3], [f64; 3], [f64; 3])> {
    let pivot = apply_point(frame, Vec3::ZERO);
    let pivot_mm = [pivot.x, pivot.y, pivot.z];
    let axis_z_raw = [frame[2][0], frame[2][1], frame[2][2]];
    let axis_x_raw = [frame[0][0], frame[0][1], frame[0][2]];
    if !pivot_mm.iter().all(|v| v.is_finite()) {
        return Err(KernelError::Invalid(format!("joint `{joint_name}` ({joint_id}) resolved to a non-finite pivot")));
    }
    let axis_z =
        normalize(axis_z_raw).ok_or_else(|| KernelError::Invalid(format!("joint `{joint_name}` ({joint_id}) resolved to a degenerate Z axis")))?;
    let axis_x =
        normalize(axis_x_raw).ok_or_else(|| KernelError::Invalid(format!("joint `{joint_name}` ({joint_id}) resolved to a degenerate X axis")))?;
    Ok((pivot_mm, axis_z, axis_x))
}

fn normalize(v: [f64; 3]) -> Option<[f64; 3]> {
    let norm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    (norm.is_finite() && norm > f64::EPSILON.sqrt()).then(|| [v[0] / norm, v[1] / norm, v[2] / norm])
}

fn origin_occ_path(
    doc: &Document,
    occ_by_id: &BTreeMap<u64, &Occurrence>,
    inactive: &BTreeSet<u64>,
    joint_name: &str,
    joint_id: u64,
    side_label: &str,
    origin: &JointOrigin,
) -> solidcraft_kernel::Result<Vec<u64>> {
    for id in origin.occurrences().filter(|id| *id != 0) {
        if !occ_by_id.contains_key(&id) {
            return Err(KernelError::Invalid(format!("joint `{joint_name}` ({joint_id}) {side_label} references missing occurrence {id}")));
        }
        if inactive.contains(&id) {
            return Err(KernelError::Invalid(format!("joint `{joint_name}` ({joint_id}) {side_label} references inactive occurrence {id}")));
        }
    }
    let path = if origin.occurrence == 0 {
        origin.inside.clone()
    } else {
        let occ = occ_by_id.get(&origin.occurrence).ok_or_else(|| {
            KernelError::Invalid(format!("joint `{joint_name}` ({joint_id}) {side_label} references missing occurrence {}", origin.occurrence))
        })?;
        let mut full = doc.first_path(occ.parent);
        full.push(origin.occurrence);
        full.extend_from_slice(&origin.inside);
        full
    };
    if let Some(id) = path.iter().find(|id| inactive.contains(id)) {
        return Err(KernelError::Invalid(format!("joint `{joint_name}` ({joint_id}) {side_label} sits under inactive occurrence {id}")));
    }
    Ok(path)
}

fn find_root_bodies(design: &Design, frames: &[BodyFrame]) -> Vec<String> {
    let owned: BTreeSet<&str> = design.instances.iter().flat_map(|i| i.bodies.iter().map(String::as_str)).collect();
    let renamed = design.history.as_deref().map_or(&[][..], |h| h.renamed.as_slice());
    let root_world_names: Vec<&str> = frames
        .iter()
        .filter(|f| f.path.is_empty())
        .map(|f| renamed.iter().find(|(old, _)| old == &f.world_name).map_or(f.world_name.as_str(), |(_, new)| new.as_str()))
        .collect();
    if root_world_names.is_empty() {
        return Vec::new();
    }
    design
        .bodies
        .iter()
        .filter(|b| !owned.contains(b.name.as_str()))
        .filter(|b| {
            let source = design.source_of(&b.name).unwrap_or(&b.name);
            root_world_names.contains(&b.name.as_str())
                || root_world_names.contains(&source)
                || root_world_names.iter().any(|w| split_base(source) == split_base(w))
        })
        .map(|b| b.name.clone())
        .collect()
}

#[allow(clippy::too_many_arguments)]
fn resolve_side(
    design: &Design,
    state: &ModelState,
    frames: &[BodyFrame],
    root_bodies: &[String],
    occ_path: &[u64],
    origin: &JointOrigin,
    joint_name: &str,
    joint_id: u64,
    side_label: &str,
) -> solidcraft_kernel::Result<AssemblyJointSide> {
    let (instance_id, candidates): (Option<String>, Vec<String>) = if occ_path.is_empty() {
        if root_bodies.is_empty() {
            return Ok(AssemblyJointSide::Ground);
        }
        (None, root_bodies.to_vec())
    } else {
        let inst = design.instances.iter().find(|i| i.occurrence_path == occ_path).ok_or_else(|| {
            KernelError::Invalid(format!("joint `{joint_name}` ({joint_id}) {side_label}: occurrence path {occ_path:?} has no active instance"))
        })?;
        if inst.suppressed {
            return Err(KernelError::Invalid(format!(
                "joint `{joint_name}` ({joint_id}) {side_label}: instance `{}` ({}) is suppressed",
                inst.name, inst.id
            )));
        }
        let bodies: Vec<String> = if !inst.bodies.is_empty() {
            inst.bodies.iter().filter(|b| design.body(b).is_some()).cloned().collect()
        } else {
            design
                .instance_subtree(&inst.id)
                .into_iter()
                .filter(|child| !child.suppressed)
                .flat_map(|child| child.bodies.iter())
                .filter(|b| design.body(b).is_some())
                .cloned()
                .collect()
        };
        if bodies.is_empty() {
            return Err(KernelError::Invalid(format!(
                "joint `{joint_name}` ({joint_id}) {side_label}: instance `{}` ({}) has no active bodies",
                inst.name, inst.id
            )));
        }
        (Some(inst.id.clone()), bodies)
    };

    let snap_faces = snap_face_names(&origin.snap);
    if !snap_faces.is_empty() {
        let faces = match_snap_faces(design, &candidates, &snap_faces);
        if faces.is_empty() {
            return Err(KernelError::Invalid(format!(
                "joint `{joint_name}` ({joint_id}) {side_label}: persistent face(s) {:?} not found on instance body set {:?}",
                snap_faces, candidates
            )));
        }
        let mut matched_bodies = Vec::new();
        for (body, _) in &faces {
            if !matched_bodies.contains(body) {
                matched_bodies.push(body.clone());
            }
        }
        return Ok(AssemblyJointSide::Bodies { instance_id, bodies: matched_bodies, faces });
    }

    if candidates.len() > 1 {
        let src_names = state.origin_bodies(origin);
        if !src_names.is_empty() {
            let narrowed = narrow_by_source_bodies(design, frames, occ_path, &candidates, &src_names);
            if !narrowed.is_empty() {
                return Ok(AssemblyJointSide::Bodies { instance_id, bodies: narrowed, faces: Vec::new() });
            }
        }
    }

    Ok(AssemblyJointSide::Bodies { instance_id, bodies: candidates, faces: Vec::new() })
}

fn snap_face_names(snap: &Snap) -> Vec<&str> {
    let mut out = Vec::new();
    match snap {
        Snap::FaceCenter { face: Some(f), .. } | Snap::CircleCenter { face: Some(f), .. } | Snap::Edge { face: Some(f), .. } => {
            out.push(f.as_str());
        }
        Snap::BetweenFaces { a, b, snap } => {
            out.push(a.face.as_str());
            out.push(b.face.as_str());
            if let Some(inner) = snap.as_deref() {
                out.extend(snap_face_names(inner));
            }
        }
        Snap::FaceCenter { face: None, .. }
        | Snap::CircleCenter { face: None, .. }
        | Snap::Edge { face: None, .. }
        | Snap::Frame { .. }
        | Snap::Point { .. }
        | Snap::Plane { .. }
        | Snap::Axis { .. }
        | Snap::SketchPoint { .. } => {}
    }
    out
}

fn face_matches(shape_face: &str, target: &str) -> bool {
    shape_face == target || shape_face.split('#').next() == Some(target)
}

fn match_snap_faces(design: &Design, candidates: &[String], targets: &[&str]) -> Vec<(String, String)> {
    let mut matched = Vec::new();
    for target in targets {
        let mut per_target = Vec::new();
        for body_name in candidates {
            let Some(shape) = design.body(body_name) else { continue };
            let exact: Vec<&str> =
                shape.faces().iter().filter(|f| f.name == *target || f.members.iter().any(|m| m == target)).map(|f| f.name.as_str()).collect();
            if !exact.is_empty() {
                for face_name in exact {
                    per_target.push((body_name.clone(), face_name.to_string()));
                }
            } else {
                for f in shape.faces() {
                    if face_matches(&f.name, target) || f.members.iter().any(|m| face_matches(m, target)) {
                        per_target.push((body_name.clone(), f.name.clone()));
                    }
                }
            }
        }
        for pair in per_target {
            if !matched.contains(&pair) {
                matched.push(pair);
            }
        }
    }
    matched
}

fn narrow_by_source_bodies(design: &Design, frames: &[BodyFrame], occ_path: &[u64], candidates: &[String], source_names: &[&str]) -> Vec<String> {
    let renamed = design.history.as_deref().map_or(&[][..], |h| h.renamed.as_slice());
    let world_matches: BTreeSet<&str> = frames
        .iter()
        .filter(|f| {
            (f.path.as_slice() == occ_path || (!occ_path.is_empty() && f.path.starts_with(occ_path)))
                && source_names.contains(&f.source_name.as_str())
        })
        .map(|f| renamed.iter().find(|(old, _)| old == &f.world_name).map_or(f.world_name.as_str(), |(_, new)| new.as_str()))
        .collect();
    if world_matches.is_empty() {
        return Vec::new();
    }
    let matches_world = |shape_name: &str| {
        let orig = design.source_of(shape_name).unwrap_or(shape_name);
        world_matches.contains(orig)
            || world_matches.iter().any(|w| {
                let s = split_base(orig);
                let ws = split_base(w);
                s == ws && s != orig && w.starts_with(s)
            })
    };
    candidates.iter().filter(|b| design.body(b).is_some_and(|s: &Shape| matches_world(&s.name))).cloned().collect()
}

#[cfg(test)]
mod tests {
    #[cfg(feature = "scripts")]
    use super::*;
    #[cfg(feature = "scripts")]
    use solidcraft_doc::joints::Joint;

    #[cfg(feature = "scripts")]
    fn mutate_doc(bytes: &[u8], f: impl FnOnce(&mut Document)) -> Design {
        let mut doc = solidcraft_io::read_design(bytes).unwrap();
        f(&mut doc);
        let rewritten = solidcraft_io::write_design(&doc).unwrap();
        crate::open_design(&rewritten).unwrap()
    }

    #[test]
    fn non_timeline_design_has_no_assembly_joints() {
        let bytes = crate::sample::step_assembly(10.0).unwrap();
        let (design, _) = crate::open_geometry("pair.step", &bytes).unwrap();
        let report = design.assembly_joints().unwrap();
        assert!(report.joints.is_empty());
        assert_eq!(report.skipped_suppressed, 0);
        assert!(report.warnings.is_empty());
    }

    #[cfg(feature = "scripts")]
    #[test]
    fn resolves_moved_nested_repeated_suppressed_and_unsupported_joints() {
        // Two copies of a subassembly (`SubAsm:1`, `SubAsm:2`), each containing a `Pin` moved locally
        // by `[0, 5, 0]`, plus a moved `Arm:1` rotated 90 deg about Z and translated to `[10, 20, 0]`.
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "SubAsm"}},
            {"command": "component.create", "params": {"name": "Pin", "parent": "SubAsm"}},
            {"command": "solid.box", "params": {"length": 4, "width": 4, "height": 10, "body_name": "P"}},
            {"command": "occurrence.ground", "params": {"occurrence": "Pin:1", "grounded": false}},
            {"command": "occurrence.move", "params": {"occurrence": "Pin:1", "translate": [0, 5, 0]}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.copy", "params": {"component": "SubAsm", "translate": [200, 10, 0]}},
            {"command": "component.create", "params": {"name": "Arm"}},
            {"command": "solid.box", "params": {"length": 20, "width": 6, "height": 4, "body_name": "A"}},
            {"command": "occurrence.ground", "params": {"occurrence": "Arm:1", "grounded": false}},
            {"command": "occurrence.move", "params": {"occurrence": "Arm:1", "axis": [0, 0, 1], "angle": "90 deg", "translate": [10, 20, 0]}}
        ]}"#;
        let bytes = crate::script_design(script).unwrap();

        let design = mutate_doc(&bytes, |doc| {
            let comp_id = |name: &str| doc.components.iter().find(|c| c.name == name).unwrap().id;
            let (sub_comp, pin_comp, arm_comp) = (comp_id("SubAsm"), comp_id("Pin"), comp_id("Arm"));
            let sub1 = doc.occurrences.iter().find(|o| o.component == sub_comp && o.transform[3][0].abs() < 1.0).unwrap().id;
            let sub2 = doc.occurrences.iter().find(|o| o.component == sub_comp && o.transform[3][0] > 100.0).unwrap().id;
            let pin_inner = doc.occurrences.iter().find(|o| o.component == pin_comp).unwrap().id;
            let arm = doc.occurrences.iter().find(|o| o.component == arm_comp).unwrap().id;

            let snap_x = Snap::Frame { origin: Vec3::new(0.0, 0.0, 10.0), z: Vec3::new(1.0, 0.0, 0.0), x: Some(Vec3::new(0.0, 1.0, 0.0)) };
            let snap_z = Snap::Frame { origin: Vec3::new(0.0, 0.0, 0.0), z: Vec3::new(0.0, 0.0, 1.0), x: Some(Vec3::new(1.0, 0.0, 0.0)) };

            let mut j1_a = JointOrigin::new(sub2, snap_x.clone());
            j1_a.inside = vec![pin_inner];
            let j1_b = JointOrigin::new(arm, snap_z.clone());
            doc.assembly.joints.push(Joint {
                id: 101,
                name: "Sub2PinToArm".into(),
                kind: JointKind::Revolute,
                a: j1_a,
                b: j1_b,
                values: Vec::new(),
                limits: Vec::new(),
                flip: false,
                offset: 0.0,
                offset_xy: [0.0; 2],
                angle: 0.0,
                suppressed: false,
                exprs: Default::default(),
                captured: None,
                base_values: None,
                base_exprs: Vec::new(),
                starts_at: None,
                constraint: None,
                center_faces: false,
                dynamics: Vec::new(),
            });

            // Second joint on first copy of SubAsm -> ground (root has no bodies).
            let mut j2_a = JointOrigin::new(sub1, snap_z.clone());
            j2_a.inside = vec![pin_inner];
            let j2_b = JointOrigin::new(0, snap_z.clone());
            doc.assembly.joints.push(Joint {
                id: 102,
                name: "Sub1PinGround".into(),
                kind: JointKind::Slider,
                a: j2_a,
                b: j2_b,
                values: Vec::new(),
                limits: Vec::new(),
                flip: false,
                offset: 0.0,
                offset_xy: [1.5, -2.5],
                angle: 0.0,
                suppressed: false,
                exprs: Default::default(),
                captured: None,
                base_values: None,
                base_exprs: Vec::new(),
                starts_at: None,
                constraint: None,
                center_faces: false,
                dynamics: Vec::new(),
            });

            // Suppressed joint: must be counted and ignored even with unsupported kind.
            doc.assembly.joints.push(Joint {
                id: 103,
                name: "SuppressedJoint".into(),
                kind: JointKind::Cylindrical,
                a: JointOrigin::new(arm, snap_z.clone()),
                b: JointOrigin::new(0, snap_z.clone()),
                values: Vec::new(),
                limits: Vec::new(),
                flip: false,
                offset: 0.0,
                offset_xy: [0.0; 2],
                angle: 0.0,
                suppressed: true,
                exprs: Default::default(),
                captured: None,
                base_values: None,
                base_exprs: Vec::new(),
                starts_at: None,
                constraint: None,
                center_faces: false,
                dynamics: Vec::new(),
            });

            // Active unsupported joint: must warn by name and kind without guessing a frame.
            doc.assembly.joints.push(Joint {
                id: 104,
                name: "UnsupportedPinSlot".into(),
                kind: JointKind::PinSlot,
                a: JointOrigin::new(arm, snap_z),
                b: JointOrigin::new(0, snap_x),
                values: Vec::new(),
                limits: Vec::new(),
                flip: false,
                offset: 0.0,
                offset_xy: [0.0; 2],
                angle: 0.0,
                suppressed: false,
                exprs: Default::default(),
                captured: None,
                base_values: None,
                base_exprs: Vec::new(),
                starts_at: None,
                constraint: None,
                center_faces: false,
                dynamics: Vec::new(),
            });
        });

        let report = design.assembly_joints().unwrap();
        assert_eq!(report.skipped_suppressed, 1);
        assert_eq!(report.omitted_grounded_occurrences, 1);
        assert!(report.warnings.iter().any(|w| w.contains("UnsupportedPinSlot") && w.contains("pin_slot")), "{:?}", report.warnings);
        assert!(report.warnings.iter().any(|w| w.contains("1 grounded occurrence")), "{:?}", report.warnings);
        assert_eq!(report.joints.len(), 2);

        let pin1 = design.instance("SubAsm:1/Pin:1").unwrap();
        let pin2 = design.instance("SubAsm:2/Pin:1").unwrap();
        let arm = design.instance("Arm:1").unwrap();

        let close = |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-6);

        let j1 = &report.joints[0];
        assert_eq!(j1.name, "Sub2PinToArm");
        assert_eq!(j1.kind, AssemblyJointKind::Revolute);
        // SubAsm:2/Pin:1 sits at [200, 15, 0], snap origin [0, 0, 10] -> [200, 15, 10].
        assert!(close(j1.pivot_mm, [200.0, 15.0, 10.0]), "{:?}", j1.pivot_mm);
        assert!(close(j1.axis_z, [1.0, 0.0, 0.0]), "{:?}", j1.axis_z);
        assert!(close(j1.axis_x, [0.0, 1.0, 0.0]), "{:?}", j1.axis_x);
        assert_eq!(j1.first, AssemblyJointSide::Bodies { instance_id: Some(pin2.id.clone()), bodies: pin2.bodies.clone(), faces: Vec::new() });
        assert_eq!(j1.second, AssemblyJointSide::Bodies { instance_id: Some(arm.id.clone()), bodies: arm.bodies.clone(), faces: Vec::new() });

        let j2 = &report.joints[1];
        assert_eq!(j2.name, "Sub1PinGround");
        assert_eq!(j2.kind, AssemblyJointKind::Slider);
        assert!(close(j2.pivot_mm, [1.5, 2.5, 0.0]), "{:?}", j2.pivot_mm);
        assert!(close(j2.axis_z, [0.0, 0.0, 1.0]), "{:?}", j2.axis_z);
        assert_eq!(j2.first, AssemblyJointSide::Bodies { instance_id: Some(pin1.id.clone()), bodies: pin1.bodies.clone(), faces: Vec::new() });
        assert_eq!(j2.second, AssemblyJointSide::Ground);
    }

    #[cfg(feature = "scripts")]
    #[test]
    fn broken_active_joint_origin_errors_strictly_without_fallback() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Arm"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 2, "body_name": "A"}}
        ]}"#;
        let bytes = crate::script_design(script).unwrap();
        let design = mutate_doc(&bytes, |doc| {
            let arm = doc.occurrences[0].id;
            doc.assembly.joints.push(Joint {
                id: 7,
                name: "MissingFaceJoint".into(),
                kind: JointKind::Revolute,
                a: JointOrigin::new(arm, Snap::FaceCenter { pick: Vec3::ZERO, face: Some("NonExistentFace".into()), x: None }),
                b: JointOrigin::new(0, Snap::Frame { origin: Vec3::ZERO, z: Vec3::new(0.0, 0.0, 1.0), x: None }),
                values: Vec::new(),
                limits: Vec::new(),
                flip: false,
                offset: 0.0,
                offset_xy: [0.0; 2],
                angle: 0.0,
                suppressed: false,
                exprs: Default::default(),
                captured: None,
                base_values: None,
                base_exprs: Vec::new(),
                starts_at: None,
                constraint: None,
                center_faces: false,
                dynamics: Vec::new(),
            });
        });
        let err = design.assembly_joints().unwrap_err().to_string();
        assert!(err.contains("MissingFaceJoint"), "{err}");
    }

    #[cfg(feature = "scripts")]
    #[test]
    fn warns_on_omitted_limits_dynamics_assembly_records_and_misaligned_origins() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Base"}},
            {"command": "solid.box", "params": {"length": 10, "width": 10, "height": 10, "body_name": "B"}},
            {"command": "occurrence.ground", "params": {"occurrence": "Base:1", "grounded": true}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "component.create", "params": {"name": "Arm"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 4, "body_name": "A"}}
        ]}"#;
        let bytes = crate::script_design(script).unwrap();
        let design = mutate_doc(&bytes, |doc| {
            let comp_id = |name: &str| doc.components.iter().find(|c| c.name == name).unwrap().id;
            let (base_comp, arm_comp) = (comp_id("Base"), comp_id("Arm"));
            let base = doc.occurrences.iter().find(|o| o.component == base_comp).unwrap().id;
            let arm = doc.occurrences.iter().find(|o| o.component == arm_comp).unwrap().id;
            doc.assembly.joints.push(Joint {
                id: 55,
                name: "LimitedHinge".into(),
                kind: JointKind::Revolute,
                a: JointOrigin::new(base, Snap::Frame { origin: Vec3::ZERO, z: Vec3::new(0.0, 0.0, 1.0), x: Some(Vec3::new(1.0, 0.0, 0.0)) }),
                // Displaced 3.5 mm in X on side B: origins do not align on constrained DOFs.
                b: JointOrigin::new(arm, Snap::Frame { origin: Vec3::new(3.5, 0.0, 0.0), z: Vec3::new(0.0, 0.0, -1.0), x: None }),
                values: Vec::new(),
                limits: vec![Some((-30f64.to_radians(), 30f64.to_radians()))],
                flip: false,
                offset: 0.0,
                offset_xy: [0.0; 2],
                angle: 0.0,
                suppressed: false,
                exprs: Default::default(),
                captured: None,
                base_values: None,
                base_exprs: Vec::new(),
                starts_at: None,
                constraint: None,
                center_faces: false,
                dynamics: vec![Some(JointDynamics { damping: Some(0.5), ..Default::default() })],
            });
            doc.assembly.links.push(solidcraft_doc::joints::MotionLink {
                a: 55,
                ia: 0,
                b: 55,
                ib: 0,
                ratio: 2.0,
                offset: 0.0,
                offset_expr: None,
                coupling: None,
                lift: Vec::new(),
                carried_cam: false,
            });
            doc.assembly.rigid_groups.push(solidcraft_doc::joints::RigidGroup { id: 9, name: "RG".into(), component: arm_comp, members: vec![arm] });
        });

        let report = design.assembly_joints().unwrap();
        assert_eq!(report.omitted_rigid_groups, 1);
        assert_eq!(report.omitted_motion_links, 1);
        assert_eq!(report.omitted_grounded_occurrences, 1);
        assert!(
            report.warnings.iter().any(|w| w.contains("1 rigid group") && w.contains("1 motion link") && w.contains("1 grounded")),
            "{:?}",
            report.warnings
        );
        assert!(report.warnings.iter().any(|w| w.contains("LimitedHinge") && w.contains("3.5000 in geometry units")), "{:?}", report.warnings);
        assert!(report.warnings.iter().any(|w| w.contains("LimitedHinge") && w.contains("limits/stops")), "{:?}", report.warnings);
        assert!(report.warnings.iter().any(|w| w.contains("LimitedHinge") && w.contains("dynamics")), "{:?}", report.warnings);

        // Omitted assembly records still warn even when there are zero joints.
        let no_joints = mutate_doc(&bytes, |doc| {
            let arm_comp = doc.components.iter().find(|c| c.name == "Arm").unwrap().id;
            let arm = doc.occurrences.iter().find(|o| o.component == arm_comp).unwrap().id;
            doc.assembly.joints.clear();
            doc.assembly.rigid_groups.push(solidcraft_doc::joints::RigidGroup { id: 9, name: "RG".into(), component: arm_comp, members: vec![arm] });
        });
        let empty_rep = no_joints.assembly_joints().unwrap();
        assert_eq!(empty_rep.omitted_rigid_groups, 1);
        assert_eq!(empty_rep.omitted_grounded_occurrences, 1);
        assert!(empty_rep.warnings.iter().any(|w| w.contains("1 rigid group") && w.contains("1 grounded")));

        // Twisted side B about Z on Rigid/Slider warns against ORIGIN_AXIS_TOL_RAD.
        let twisted = mutate_doc(&bytes, |doc| {
            let comp_id = |name: &str| doc.components.iter().find(|c| c.name == name).unwrap().id;
            let (base_comp, arm_comp) = (comp_id("Base"), comp_id("Arm"));
            let base = doc.occurrences.iter().find(|o| o.component == base_comp).unwrap().id;
            let arm = doc.occurrences.iter().find(|o| o.component == arm_comp).unwrap().id;
            doc.assembly.joints.clear();
            doc.assembly.joints.push(Joint {
                id: 56,
                name: "TwistedRigid".into(),
                kind: JointKind::Rigid,
                a: JointOrigin::new(base, Snap::Frame { origin: Vec3::ZERO, z: Vec3::new(0.0, 0.0, 1.0), x: Some(Vec3::new(1.0, 0.0, 0.0)) }),
                b: JointOrigin::new(arm, Snap::Frame { origin: Vec3::ZERO, z: Vec3::new(0.0, 0.0, -1.0), x: Some(Vec3::new(0.0, 1.0, 0.0)) }),
                values: Vec::new(),
                limits: Vec::new(),
                flip: false,
                offset: 0.0,
                offset_xy: [0.0; 2],
                angle: 0.0,
                suppressed: false,
                exprs: Default::default(),
                captured: None,
                base_values: None,
                base_exprs: Vec::new(),
                starts_at: None,
                constraint: None,
                center_faces: false,
                dynamics: Vec::new(),
            });
        });
        let tw_rep = twisted.assembly_joints().unwrap();
        assert!(tw_rep.warnings.iter().any(|w| w.contains("TwistedRigid") && w.contains("do not align")), "{:?}", tw_rep.warnings);

        // Snap targeting an original member face inside a merged virtual face (`merge:*`) maps to that virtual face.
        let base_design = crate::open_design(&bytes).unwrap();
        let base_body = base_design.instance("Base:1").unwrap().bodies[0].clone();
        let real_face = base_design.body(&base_body).unwrap().faces()[0].name.clone();
        let mut merged_design = mutate_doc(&bytes, |doc| {
            let comp_id = |name: &str| doc.components.iter().find(|c| c.name == name).unwrap().id;
            let base_comp = comp_id("Base");
            let base = doc.occurrences.iter().find(|o| o.component == base_comp).unwrap().id;
            doc.assembly.joints.clear();
            doc.assembly.joints.push(Joint {
                id: 57,
                name: "MergedFaceJoint".into(),
                kind: JointKind::Revolute,
                a: JointOrigin::new(base, Snap::FaceCenter { pick: Vec3::ZERO, face: Some(real_face.clone()), x: None }),
                b: JointOrigin::new(0, Snap::Frame { origin: Vec3::ZERO, z: Vec3::new(0.0, 0.0, 1.0), x: None }),
                values: Vec::new(),
                limits: Vec::new(),
                flip: false,
                offset: 0.0,
                offset_xy: [0.0; 2],
                angle: 0.0,
                suppressed: false,
                exprs: Default::default(),
                captured: None,
                base_values: None,
                base_exprs: Vec::new(),
                starts_at: None,
                constraint: None,
                center_faces: false,
                dynamics: Vec::new(),
            });
        });
        let base_body = merged_design.instance("Base:1").unwrap().bodies[0].clone();
        if let Some(shape) = merged_design.bodies.iter_mut().find(|s| s.name == base_body)
            && let Some(first) = shape.faces.first_mut()
        {
            first.name = "merge:CompositeTop".into();
            first.members = vec![real_face];
        }
        let m_rep = merged_design.assembly_joints().unwrap();
        assert!(
            matches!(&m_rep.joints[0].first, AssemblyJointSide::Bodies { faces, .. } if faces.iter().any(|(_, f)| f == "merge:CompositeTop")),
            "{:?}",
            m_rep.joints[0].first
        );

        // Split root body renamed `<base>.1` / `<base>.2` via `history.renamed` still resolves as root body, not Ground.
        let split_root_script = r#"{"commands": [
            {"command": "sketch.create", "params": {"plane": "XY", "name": "RootProfile"}},
            {"command": "sketch.line", "params": {"points": [[0, 0], [20, 0], [20, 10], [0, 10]], "closed": true}},
            {"command": "sketch.finish", "params": {}},
            {"command": "solid.extrude", "params": {"distance": 10, "body_name": "RootBlock"}},
            {"command": "solid.split_body", "params": {"body": "RootBlock", "plane": {"origin": [10, 0, 0], "normal": [1, 0, 0]}}},
            {"command": "component.create", "params": {"name": "Arm"}},
            {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 4, "body_name": "ArmBody"}},
            {"command": "component.activate", "params": {"component": "root"}}
        ]}"#;
        let split_bytes = crate::script_design(split_root_script).unwrap();
        let split_design = mutate_doc(&split_bytes, |doc| {
            let arm_comp = doc.components.iter().find(|c| c.name == "Arm").unwrap().id;
            let arm = doc.occurrences.iter().find(|o| o.component == arm_comp).unwrap().id;
            doc.assembly.joints.push(Joint {
                id: 58,
                name: "ToSplitRoot".into(),
                kind: JointKind::Revolute,
                a: JointOrigin::new(arm, Snap::Frame { origin: Vec3::ZERO, z: Vec3::new(0.0, 0.0, 1.0), x: None }),
                b: JointOrigin::new(0, Snap::Frame { origin: Vec3::new(4.0, 5.0, 5.0), z: Vec3::new(0.0, 0.0, 1.0), x: None }),
                values: Vec::new(),
                limits: Vec::new(),
                flip: false,
                offset: 0.0,
                offset_xy: [0.0; 2],
                angle: 0.0,
                suppressed: false,
                exprs: Default::default(),
                captured: None,
                base_values: None,
                base_exprs: Vec::new(),
                starts_at: None,
                constraint: None,
                center_faces: false,
                dynamics: Vec::new(),
            });
        });
        assert!(split_design.bodies.iter().any(|b| b.name == "RootBlock.1"), "{:?}", split_design.bodies.iter().map(|b| &b.name).collect::<Vec<_>>());
        assert!(split_design.bodies.iter().any(|b| b.name == "RootBlock.2"));
        let sr_rep = split_design.assembly_joints().unwrap();
        assert!(
            matches!(&sr_rep.joints[0].second, AssemblyJointSide::Bodies { bodies, .. } if bodies.iter().any(|b| b == "RootBlock.1")),
            "split root body must not collapse to Ground: {:?}",
            sr_rep.joints[0].second
        );
        // `narrow_by_source_bodies` also maps `world_name` through `history.renamed` so axis
        // attachments on one piece of a split body narrow to that piece rather than falling back.
        let narrowed = narrow_by_source_bodies(
            &split_design,
            &[BodyFrame { world_name: "RootBlock".into(), source_name: "RootBlock".into(), path: Vec::new() }],
            &[],
            &["RootBlock.1".into(), "RootBlock.2".into()],
            &["RootBlock"],
        );
        assert_eq!(narrowed.len(), 1);
        assert!(narrowed[0] == "RootBlock.1" || narrowed[0] == "RootBlock.2", "{narrowed:?}");
    }
}
