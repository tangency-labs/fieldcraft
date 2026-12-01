//! Version-resilient SolidCraft motion & joint parser.
//!
//! Reads `.solidcraft` designs (raw JSON or zip containers containing `document.json`) into plain
//! FieldCraft [`MotionSpec`] records with no SolidCraft types in the public API. Designed to read
//! joints, motion links, joint dynamics (`effort`, `velocity`, `damping`, `friction`), limits, and
//! motion studies (including keyframes, parameter expressions, easing curves, and formula segments)
//! across SolidCraft format versions without bumping the `solidcraft-*` crate pin.
//!
//! Lengths are millimetres, angles are radians, and [`ImportedJointDynamics`] values are in SI.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;

use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::{Design, Error, FaceSurface, MAX_DESIGN_BYTES, Result, Shape};

/// Minimum vector length before normalization fails.
const MIN_NORM: f64 = 1e-12; // unit-factors: minimum vector norm for normalization
/// Minimum linear determinant before 4x4 affine matrix inversion fails.
const MIN_DET: f64 = 1e-14;
/// Maximum parent-chain depth walked in an occurrence tree.
const MAX_TREE_DEPTH: usize = 64;

type Mat4 = [[f64; 4]; 4];

const IDENTITY_MAT4: Mat4 = [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]];

/// Complete motion specification extracted from a `.solidcraft` design.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct MotionSpec {
    pub design_name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub format: Option<u32>,
    pub units: String,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub occurrences: Vec<ImportedOccurrence>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub joints: Vec<ImportedJoint>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub links: Vec<ImportedMotionLink>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub studies: Vec<ImportedMotionStudy>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<String>,
}

impl MotionSpec {
    /// Whether the design contains no joints, motion links, or motion studies.
    pub fn is_empty(&self) -> bool {
        self.joints.is_empty() && self.links.is_empty() && self.studies.is_empty()
    }

    /// Look up a motion study by numeric id (as decimal text) or by exact name.
    pub fn study(&self, key: &str) -> Option<&ImportedMotionStudy> {
        if let Ok(id) = key.trim().parse::<u64>()
            && let Some(found) = self.studies.iter().find(|s| s.id == id)
        {
            return Some(found);
        }
        self.studies.iter().find(|s| s.name == key)
    }
}

/// An assembly occurrence resolved to world coordinates and body names.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ImportedOccurrence {
    pub id: u64,
    pub name: String,
    pub component: u64,
    pub parent: u64,
    pub grounded: bool,
    /// World origin in millimetres.
    pub world_origin: [f64; 3],
    /// Orthonormal world axes `[x, y, z]`.
    pub world_axes: [[f64; 3]; 3],
    /// Placed body names associated with this occurrence.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub bodies: Vec<String>,
}

/// Joint kinematic kind from SolidCraft (`JointKind`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ImportedJointKind {
    Rigid,
    Revolute,
    Slider,
    Cylindrical,
    PinSlot,
    Planar,
    Ball,
    Parallel,
    Perpendicular,
    Angle,
    PointOnPlane,
    PointOnLine,
    LineOnPlane,
    Unsupported(String),
}

impl ImportedJointKind {
    /// Parse a SolidCraft joint kind string (`snake_case` or human spelling).
    pub fn parse(s: &str) -> Self {
        match s.to_ascii_lowercase().replace([' ', '_', '-'], "").as_str() {
            "rigid" => Self::Rigid,
            "revolute" | "rotate" => Self::Revolute,
            "slider" | "slide" => Self::Slider,
            "cylindrical" => Self::Cylindrical,
            "pinslot" => Self::PinSlot,
            "planar" => Self::Planar,
            "ball" => Self::Ball,
            "parallel" => Self::Parallel,
            "perpendicular" | "square" => Self::Perpendicular,
            "angle" => Self::Angle,
            "pointonplane" | "pointonface" => Self::PointOnPlane,
            "pointonline" | "pointonaxis" => Self::PointOnLine,
            "lineonplane" | "lineonface" => Self::LineOnPlane,
            _ => Self::Unsupported(s.to_string()),
        }
    }

    /// Canonical snake_case identifier.
    pub fn as_str(&self) -> &str {
        match self {
            Self::Rigid => "rigid",
            Self::Revolute => "revolute",
            Self::Slider => "slider",
            Self::Cylindrical => "cylindrical",
            Self::PinSlot => "pin_slot",
            Self::Planar => "planar",
            Self::Ball => "ball",
            Self::Parallel => "parallel",
            Self::Perpendicular => "perpendicular",
            Self::Angle => "angle",
            Self::PointOnPlane => "point_on_plane",
            Self::PointOnLine => "point_on_line",
            Self::LineOnPlane => "line_on_plane",
            Self::Unsupported(other) => other.as_str(),
        }
    }

    /// Ordered degree-of-freedom names matching SolidCraft's `JointKind::dofs`.
    pub fn dofs(&self) -> &'static [&'static str] {
        match self {
            Self::Rigid | Self::Unsupported(_) => &[],
            Self::Revolute => &["angle"],
            Self::Slider => &["distance"],
            Self::Cylindrical => &["angle", "distance"],
            Self::PinSlot => &["angle", "slide"],
            Self::Planar => &["x", "y", "angle"],
            Self::Ball => &["yaw", "pitch", "roll"],
            Self::Parallel => &["x", "y", "z", "angle"],
            Self::Perpendicular | Self::Angle => &["x", "y", "z", "turn", "spin"],
            Self::PointOnPlane => &["x", "y", "yaw", "pitch", "roll"],
            Self::PointOnLine => &["slide", "yaw", "pitch", "roll"],
            Self::LineOnPlane => &["x", "y", "turn", "spin"],
        }
    }

    /// Whether degree of freedom `index` is an angle (radians) rather than a length (mm).
    pub fn is_angle(&self, index: usize) -> bool {
        matches!(self.dofs().get(index), Some(&("angle" | "yaw" | "pitch" | "roll" | "turn" | "spin")))
    }

    /// Whether this joint is an assembly orientation/incidence relation rather than a classic kinematic joint.
    pub fn is_relation(&self) -> bool {
        matches!(self, Self::Parallel | Self::Perpendicular | Self::Angle | Self::PointOnPlane | Self::PointOnLine | Self::LineOnPlane)
    }
}

impl Serialize for ImportedJointKind {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> std::result::Result<S::Ok, S::Error> {
        serializer.serialize_str(self.as_str())
    }
}

impl<'de> Deserialize<'de> for ImportedJointKind {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> std::result::Result<Self, D::Error> {
        let s = String::deserialize(deserializer)?;
        Ok(Self::parse(&s))
    }
}

/// Actuator/damping/friction properties on one joint DOF, in SI (`N` / `N·m`, `m/s` / `rad/s`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct ImportedJointDynamics {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub effort: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub velocity: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub damping: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub friction: Option<f64>,
}

/// One attachment side (`a` or `b`) of an imported joint, resolved to world coordinates (mm).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ImportedJointSide {
    pub occurrence: u64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub occurrence_name: Option<String>,
    pub part_occurrence: u64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub bodies: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub faces: Vec<String>,
    pub grounded: bool,
    /// Anchor position in world millimetres.
    pub anchor: [f64; 3],
    /// Primary joint axis (unit vector in world space).
    pub axis_z: [f64; 3],
    /// Secondary frame axis perpendicular to `axis_z` (unit vector in world space).
    pub axis_x: [f64; 3],
    pub resolved: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub note: Option<String>,
}

/// A joint imported from a SolidCraft design.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ImportedJoint {
    pub id: u64,
    pub name: String,
    pub kind: ImportedJointKind,
    pub suppressed: bool,
    pub a: ImportedJointSide,
    pub b: ImportedJointSide,
    /// Joint anchor in world millimetres (side A's frame after `offset_xy`).
    pub anchor: [f64; 3],
    /// Primary joint axis in world coordinates (unit vector).
    pub axis_z: [f64; 3],
    /// Secondary joint axis in world coordinates (unit vector).
    pub axis_x: [f64; 3],
    /// Current DOF values (radians for angles, millimetres for lengths).
    #[serde(default)]
    pub values: Vec<f64>,
    /// Per-DOF `[min, max]` limits (radians / millimetres).
    #[serde(default)]
    pub limits: Vec<Option<[f64; 2]>>,
    /// Per-DOF dynamics metadata in SI.
    #[serde(default)]
    pub dynamics: Vec<Option<ImportedJointDynamics>>,
    #[serde(default)]
    pub flip: bool,
    #[serde(default)]
    pub offset: f64,
    #[serde(default)]
    pub offset_xy: [f64; 2],
    #[serde(default)]
    pub angle: f64,
}

/// A kinematic motion link coupling two joint DOFs (`b = ratio * a + offset`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ImportedMotionLink {
    pub a: u64,
    pub ia: usize,
    pub b: u64,
    pub ib: usize,
    pub ratio: f64,
    pub offset: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coupling_kind: Option<String>,
}

/// Interpolation easing across a segment in a motion study key.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ImportedStudyEasing {
    #[default]
    Linear,
    EaseIn,
    EaseOut,
    EaseInOut,
    Step,
}

impl ImportedStudyEasing {
    /// Evaluate the normalized easing shape on `t` in `[0, 1]`.
    pub fn apply(self, t: f64) -> f64 {
        let t = t.clamp(0.0, 1.0);
        match self {
            Self::Linear => t,
            Self::EaseIn => t * t,
            Self::EaseOut => 1.0 - (1.0 - t) * (1.0 - t),
            Self::EaseInOut => t * t * (3.0 - 2.0 * t),
            Self::Step => {
                if t >= 1.0 {
                    1.0
                } else {
                    0.0
                }
            }
        }
    }
}

/// One driven joint DOF track inside an [`ImportedMotionStudy`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ImportedStudyKey {
    pub joint: u64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub joint_name: Option<String>,
    pub index: usize,
    /// `[step, value]` points (radians for angles, millimetres for lengths).
    pub points: Vec<[f64; 2]>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub easings: Vec<ImportedStudyEasing>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub curves: Vec<Option<String>>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub exprs: Vec<Option<String>>,
}

impl ImportedStudyKey {
    /// Evaluate the keyframe waveform at `step`, holding outside endpoints.
    pub fn value_at(&self, step: f64) -> Option<f64> {
        let first = self.points.first()?;
        let last = self.points.last()?;
        if step <= first[0] {
            return Some(first[1]);
        }
        if step >= last[0] {
            return Some(last[1]);
        }
        for (seg_idx, w) in self.points.windows(2).enumerate() {
            let (Some(a), Some(b)) = (w.first(), w.get(1)) else { continue };
            if step >= a[0] && step <= b[0] {
                let dt = b[0] - a[0];
                if dt < MIN_NORM {
                    return Some(b[1]);
                }
                let u = (step - a[0]) / dt;
                let easing = self.easings.get(seg_idx).copied().unwrap_or_default();
                return Some(a[1] + (b[1] - a[1]) * easing.apply(u));
            }
        }
        Some(last[1])
    }
}

/// A timeline motion study imported from SolidCraft.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ImportedMotionStudy {
    pub id: u64,
    pub name: String,
    pub steps: u32,
    pub keys: Vec<ImportedStudyKey>,
}

// ---- Private JSON mirror structs (version-resilient, no deny_unknown_fields) ----

#[derive(Debug, Deserialize)]
struct RawDocument {
    #[serde(default)]
    format: Option<String>,
    #[serde(default)]
    name: String,
    #[serde(default = "default_units")]
    units: String,
    #[serde(default)]
    components: Vec<RawComponent>,
    #[serde(default)]
    occurrences: Vec<RawOccurrence>,
    #[serde(default)]
    features: Vec<RawFeature>,
    #[serde(default)]
    assembly: RawAssembly,
}

fn default_units() -> String {
    "mm".to_string()
}

#[derive(Debug, Deserialize)]
struct RawComponent {
    id: u64,
    #[serde(default)]
    name: String,
}

#[derive(Debug, Deserialize)]
struct RawOccurrence {
    id: u64,
    component: u64,
    #[serde(default)]
    parent: u64,
    #[serde(default)]
    name: String,
    #[serde(default = "identity_mat4")]
    transform: Mat4,
    #[serde(default)]
    grounded: bool,
}

fn identity_mat4() -> Mat4 {
    IDENTITY_MAT4
}

#[derive(Debug, Deserialize)]
struct RawFeature {
    #[serde(default)]
    component: u64,
    #[serde(default)]
    body_name: Option<String>,
    #[serde(default)]
    body_names: Vec<String>,
    #[serde(default)]
    creates: Vec<String>,
    #[serde(default)]
    suppressed: bool,
}

#[derive(Debug, Default, Deserialize)]
struct RawAssembly {
    #[serde(default)]
    joints: Vec<RawJoint>,
    #[serde(default)]
    links: Vec<RawMotionLink>,
    #[serde(default)]
    studies: Vec<RawMotionStudy>,
}

#[derive(Debug, Deserialize)]
struct RawJoint {
    id: u64,
    #[serde(default)]
    name: String,
    kind: ImportedJointKind,
    a: RawJointOrigin,
    b: RawJointOrigin,
    #[serde(default)]
    values: Vec<f64>,
    #[serde(default)]
    limits: Vec<Option<[f64; 2]>>,
    #[serde(default)]
    flip: bool,
    #[serde(default)]
    offset: f64,
    #[serde(default)]
    offset_xy: [f64; 2],
    #[serde(default)]
    angle: f64,
    #[serde(default)]
    suppressed: bool,
    #[serde(default)]
    dynamics: Vec<Option<ImportedJointDynamics>>,
}

#[derive(Debug, Deserialize)]
struct RawJointOrigin {
    occurrence: u64,
    #[serde(default)]
    inside: Vec<u64>,
    #[serde(default)]
    snap: Value,
}

#[derive(Debug, Deserialize)]
struct RawMotionLink {
    a: u64,
    #[serde(default)]
    ia: usize,
    b: u64,
    #[serde(default)]
    ib: usize,
    ratio: f64,
    #[serde(default)]
    offset: f64,
    #[serde(default)]
    coupling: Option<Value>,
    #[serde(default)]
    carried_cam: bool,
}

#[derive(Debug, Deserialize)]
struct RawMotionStudy {
    id: u64,
    #[serde(default)]
    name: String,
    steps: u32,
    #[serde(default)]
    keys: Vec<RawStudyKey>,
}

#[derive(Debug, Deserialize)]
struct RawStudyKey {
    joint: u64,
    #[serde(default)]
    index: usize,
    #[serde(default)]
    points: Vec<[f64; 2]>,
    #[serde(default)]
    exprs: Vec<Option<String>>,
    #[serde(default)]
    easings: Vec<ImportedStudyEasing>,
    #[serde(default)]
    curves: Vec<Option<String>>,
}

/// Extract `document.json` from a `.solidcraft` zip container or return raw JSON bytes.
fn extract_document_json(bytes: &[u8]) -> Result<Vec<u8>> {
    if bytes.is_empty() {
        return Err(Error::Invalid("design payload is empty".into()));
    }
    if bytes.len() > MAX_DESIGN_BYTES {
        return Err(Error::Invalid(format!("design payload exceeds {MAX_DESIGN_BYTES} bytes")));
    }
    if solidcraft_io::is_design_container(bytes) || bytes.starts_with(b"PK\x03\x04") {
        let mut archive =
            zip::ZipArchive::new(std::io::Cursor::new(bytes)).map_err(|e| Error::Invalid(format!("invalid .solidcraft container: {e}")))?;
        let doc = archive.by_name("document.json").map_err(|e| Error::Invalid(format!("container missing document.json: {e}")))?;
        let mut out = Vec::new();
        doc.take((MAX_DESIGN_BYTES as u64).saturating_add(1))
            .read_to_end(&mut out)
            .map_err(|e| Error::Invalid(format!("cannot read document.json: {e}")))?;
        if out.len() > MAX_DESIGN_BYTES {
            return Err(Error::Invalid(format!("document.json exceeds {MAX_DESIGN_BYTES} bytes")));
        }
        Ok(out)
    } else {
        Ok(bytes.to_vec())
    }
}

/// Parse SolidCraft motion and joint data from raw `.solidcraft` bytes (zip container or JSON).
///
/// This parser does not require SolidCraft's B-rep timeline rebuild and works across format
/// versions (including `#24718` and `#24209` extensions).
pub fn parse_motion_spec(bytes: &[u8]) -> Result<MotionSpec> {
    parse_motion_spec_internal(bytes, &[], None)
}

/// Parse SolidCraft motion and joint data, resolving body and face references against an open [`Design`].
pub fn parse_motion_spec_for_design(bytes: &[u8], design: &Design) -> Result<MotionSpec> {
    let mut spec = parse_motion_spec_internal(bytes, &design.opened, design.history.as_deref())?;
    if !design.cuts.is_empty() {
        crate::partition::retarget_motion_to_cells(&mut spec, &design.bodies);
    }
    Ok(spec)
}

pub(crate) fn parse_motion_spec_internal(bytes: &[u8], bodies: &[Shape], history: Option<&crate::features::History>) -> Result<MotionSpec> {
    let json_bytes = extract_document_json(bytes)?;
    let raw: RawDocument = serde_json::from_slice(&json_bytes).map_err(|e| Error::Invalid(format!("not a readable SolidCraft document: {e}")))?;

    let format = raw.format.as_deref().and_then(solidcraft_doc::format::version_of);
    let occ_map: BTreeMap<u64, &RawOccurrence> = raw.occurrences.iter().map(|o| (o.id, o)).collect();
    let comp_map: BTreeMap<u64, &RawComponent> = raw.components.iter().map(|c| (c.id, c)).collect();
    let mut first_occ_of_comp: BTreeMap<u64, u64> = BTreeMap::new();
    for occ in &raw.occurrences {
        first_occ_of_comp.entry(occ.component).or_insert(occ.id);
    }
    let mut warnings = Vec::new();

    // Map occurrence id -> world transform (column-major 4x4) and grounded flag.
    let mut occ_world_map: BTreeMap<u64, Mat4> = BTreeMap::from([(0, IDENTITY_MAT4)]);
    let mut occ_grounded_map: BTreeMap<u64, bool> = BTreeMap::from([(0, true)]);
    let mut occ_path_map: BTreeMap<u64, Vec<u64>> = BTreeMap::from([(0, Vec::new())]);
    let mut occ_incomplete_map: BTreeMap<u64, String> = BTreeMap::new();
    for occ in &raw.occurrences {
        let (world, grounded, path, issue) = walk_occurrence(&occ_map, &first_occ_of_comp, occ.id);
        occ_world_map.insert(occ.id, world);
        occ_grounded_map.insert(occ.id, grounded);
        occ_path_map.insert(occ.id, path);
        if let Some(reason) = issue {
            warnings.push(reason.clone());
            occ_incomplete_map.insert(occ.id, reason);
        }
    }

    // Build occurrence -> body names map from History (exact), else from Design bodies / features.
    let mut occ_bodies: BTreeMap<u64, Vec<String>> = BTreeMap::new();
    let mut occ_bodies_by_path: BTreeMap<Vec<u64>, Vec<String>> = BTreeMap::new();
    if let Some(h) = history {
        let frames = h.doc.body_frames_with_source(&h.state);
        for (world_name, _source_name, _comp, path, _m) in frames {
            let target_occ = path.last().copied().unwrap_or(0);
            let resolved_name = resolve_shape_name(bodies, &world_name, &h.body_renames);
            let list = occ_bodies.entry(target_occ).or_default();
            if !list.contains(&resolved_name) {
                list.push(resolved_name.clone());
            }
            let path_list = occ_bodies_by_path.entry(path).or_default();
            if !path_list.contains(&resolved_name) {
                path_list.push(resolved_name);
            }
        }
    }
    let occ_children = build_children_map(&raw.occurrences);
    if occ_bodies.is_empty() {
        let comp_bodies = feature_body_names(&raw.features);
        for occ in &raw.occurrences {
            let mut found = Vec::new();
            if let Some(names) = comp_bodies.get(&occ.component) {
                for src in names {
                    let matched = match_design_body(bodies, src, &occ.name);
                    for m in matched {
                        if !found.contains(&m) {
                            found.push(m);
                        }
                    }
                    if bodies.is_empty() && !found.contains(src) {
                        found.push(src.clone());
                    }
                }
            }
            if found.is_empty() && !bodies.is_empty() {
                for b in bodies {
                    if b.name == occ.name || b.name.ends_with(&format!("({})", occ.name)) {
                        found.push(b.name.clone());
                    }
                }
            }
            if found.is_empty()
                && bodies.is_empty()
                && !occ_children.contains_key(&occ.component)
                && let Some(comp) = comp_map.get(&occ.component)
                && !comp.name.is_empty()
            {
                found.push(comp.name.clone());
            }
            if !found.is_empty() {
                occ_bodies.insert(occ.id, found);
            }
        }
        if let Some(root_names) = comp_bodies.get(&0) {
            let list = occ_bodies.entry(0).or_default();
            for src in root_names {
                for m in match_design_body(bodies, src, "") {
                    if !list.contains(&m) {
                        list.push(m);
                    }
                }
                if bodies.is_empty() && !list.contains(src) {
                    list.push(src.clone());
                }
            }
        }
    }

    // Collect descendant bodies for sub-assembly occurrences that have no direct body of their own.
    let occurrences: Vec<ImportedOccurrence> = raw
        .occurrences
        .iter()
        .map(|o| {
            let world = occ_world_map.get(&o.id).copied().unwrap_or(IDENTITY_MAT4);
            let grounded = occ_grounded_map.get(&o.id).copied().unwrap_or(o.grounded);
            let direct = occ_bodies.get(&o.id).cloned().unwrap_or_default();
            ImportedOccurrence {
                id: o.id,
                name: o.name.clone(),
                component: o.component,
                parent: o.parent,
                grounded,
                world_origin: [world[3][0], world[3][1], world[3][2]],
                world_axes: [col3(&world, 0), col3(&world, 1), col3(&world, 2)],
                bodies: direct,
            }
        })
        .collect();

    let mut joint_names: BTreeMap<u64, String> = BTreeMap::new();
    for j in &raw.assembly.joints {
        joint_names.insert(j.id, j.name.clone());
    }

    let mut joints = Vec::with_capacity(raw.assembly.joints.len());
    for j in &raw.assembly.joints {
        let side_a = resolve_joint_side(
            &j.name,
            "a",
            &j.a,
            &occ_map,
            &occ_world_map,
            &occ_grounded_map,
            &occ_path_map,
            &occ_incomplete_map,
            &occ_bodies,
            &occ_bodies_by_path,
            &occ_children,
            bodies,
            history,
        );
        let side_b = resolve_joint_side(
            &j.name,
            "b",
            &j.b,
            &occ_map,
            &occ_world_map,
            &occ_grounded_map,
            &occ_path_map,
            &occ_incomplete_map,
            &occ_bodies,
            &occ_bodies_by_path,
            &occ_children,
            bodies,
            history,
        );
        if let Some(note) = &side_a.note {
            warnings.push(format!("joint `{}` side A: {note}", j.name));
        }
        if let Some(note) = &side_b.note {
            warnings.push(format!("joint `{}` side B: {note}", j.name));
        }

        // Joint anchor = side A's frame shifted by `offset_xy` in A's local frame.
        let anchor = add3(side_a.anchor, add3(scale3(side_a.axis_x, j.offset_xy[0]), scale3(side_a.axis_y(), j.offset_xy[1])));
        joints.push(ImportedJoint {
            id: j.id,
            name: j.name.clone(),
            kind: j.kind.clone(),
            suppressed: j.suppressed,
            a: side_a.clone(),
            b: side_b,
            anchor,
            axis_z: side_a.axis_z,
            axis_x: side_a.axis_x,
            values: j.values.clone(),
            limits: j.limits.clone(),
            dynamics: j.dynamics.clone(),
            flip: j.flip,
            offset: j.offset,
            offset_xy: j.offset_xy,
            angle: j.angle,
        });
    }

    let links: Vec<ImportedMotionLink> = raw
        .assembly
        .links
        .iter()
        .map(|l| {
            let coupling_kind = if l.carried_cam {
                Some("cam".to_string())
            } else {
                l.coupling.as_ref().and_then(|c| c.get("type").and_then(Value::as_str)).map(str::to_string)
            };
            ImportedMotionLink { a: l.a, ia: l.ia, b: l.b, ib: l.ib, ratio: l.ratio, offset: l.offset, coupling_kind }
        })
        .collect();

    let studies: Vec<ImportedMotionStudy> = raw
        .assembly
        .studies
        .iter()
        .map(|st| ImportedMotionStudy {
            id: st.id,
            name: st.name.clone(),
            steps: st.steps,
            keys: st
                .keys
                .iter()
                .map(|k| ImportedStudyKey {
                    joint: k.joint,
                    joint_name: joint_names.get(&k.joint).cloned(),
                    index: k.index,
                    points: k.points.clone(),
                    easings: k.easings.clone(),
                    curves: k.curves.clone(),
                    exprs: k.exprs.clone(),
                })
                .collect(),
        })
        .collect();

    Ok(MotionSpec { design_name: raw.name, format, units: raw.units, occurrences, joints, links, studies, warnings })
}

impl ImportedJointSide {
    fn axis_y(&self) -> [f64; 3] {
        normalize3(cross3(self.axis_z, self.axis_x)).unwrap_or([0.0, 1.0, 0.0])
    }
}

fn walk_occurrence(
    occ_map: &BTreeMap<u64, &RawOccurrence>,
    first_occ_of_comp: &BTreeMap<u64, u64>,
    occ_id: u64,
) -> (Mat4, bool, Vec<u64>, Option<String>) {
    let mut world = IDENTITY_MAT4;
    let mut grounded = false;
    let mut path = Vec::new();
    let mut visited = BTreeSet::new();
    let mut cur_id = occ_id;
    let mut issue: Option<String> = None;
    let mut reached_root = cur_id == 0;
    for _ in 0..MAX_TREE_DEPTH {
        if cur_id == 0 {
            reached_root = true;
            break;
        }
        if !visited.insert(cur_id) {
            issue = Some(format!("occurrence {occ_id} parent transform incomplete: cycle detected at occurrence {cur_id}"));
            break;
        }
        let Some(occ) = occ_map.get(&cur_id) else {
            issue = Some(format!("occurrence {occ_id} parent transform incomplete: missing occurrence {cur_id}"));
            break;
        };
        world = mat4_mul(&occ.transform, &world);
        grounded |= occ.grounded;
        path.push(occ.id);
        if occ.parent == 0 {
            reached_root = true;
            break;
        }
        // `Occurrence.parent` is the parent component ID (matching `solidcraft_doc::Document::occurrence_of`).
        let Some(&parent_occ_id) = first_occ_of_comp.get(&occ.parent) else {
            issue = Some(format!("occurrence {occ_id} parent transform incomplete: missing parent component {}", occ.parent));
            break;
        };
        cur_id = parent_occ_id;
    }
    if !reached_root && issue.is_none() {
        issue = Some(format!("occurrence {occ_id} parent transform incomplete: exceeded max tree depth {MAX_TREE_DEPTH}"));
    }
    path.reverse();
    (world, grounded, path, issue)
}

fn build_children_map(occurrences: &[RawOccurrence]) -> BTreeMap<u64, Vec<u64>> {
    let mut out: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
    for occ in occurrences {
        out.entry(occ.parent).or_default().push(occ.id);
    }
    out
}

fn feature_body_names(features: &[RawFeature]) -> BTreeMap<u64, Vec<String>> {
    let mut out: BTreeMap<u64, Vec<String>> = BTreeMap::new();
    for f in features.iter().filter(|f| !f.suppressed) {
        let list = out.entry(f.component).or_default();
        for name in f.body_name.iter().chain(&f.body_names).chain(&f.creates) {
            if !name.is_empty() && !list.contains(name) {
                list.push(name.clone());
            }
        }
    }
    out
}

fn resolve_shape_name(bodies: &[Shape], world_name: &str, body_renames: &BTreeMap<String, String>) -> String {
    if bodies.iter().any(|b| b.name == world_name) {
        return world_name.to_string();
    }
    if let Some(renamed) = body_renames.get(world_name) {
        return renamed.clone();
    }
    world_name.to_string()
}

fn match_design_body(bodies: &[Shape], source_name: &str, occ_name: &str) -> Vec<String> {
    if bodies.is_empty() {
        return Vec::new();
    }
    if !occ_name.is_empty() {
        let suffixed = format!("{source_name} ({occ_name})");
        if let Some(b) = bodies.iter().find(|b| b.name == suffixed) {
            return vec![b.name.clone()];
        }
    }
    if let Some(b) = bodies.iter().find(|b| b.name == source_name) {
        return vec![b.name.clone()];
    }
    bodies
        .iter()
        .filter(|b| b.name.starts_with(&format!("{source_name}.")) || b.name.starts_with(&format!("{source_name} (")))
        .map(|b| b.name.clone())
        .collect()
}

#[allow(clippy::too_many_arguments)]
fn collect_side_bodies(
    occ_id: u64,
    part_occ: u64,
    full_path: &[u64],
    occ_bodies: &BTreeMap<u64, Vec<String>>,
    occ_bodies_by_path: &BTreeMap<Vec<u64>, Vec<String>>,
    occ_map: &BTreeMap<u64, &RawOccurrence>,
    occ_children: &BTreeMap<u64, Vec<u64>>,
) -> Vec<String> {
    if !full_path.is_empty()
        && let Some(direct) = occ_bodies_by_path.get(full_path)
        && !direct.is_empty()
    {
        return direct.clone();
    }
    if let Some(direct) = occ_bodies.get(&part_occ)
        && !direct.is_empty()
    {
        return direct.clone();
    }
    if let Some(direct) = occ_bodies.get(&occ_id)
        && !direct.is_empty()
    {
        return direct.clone();
    }
    // Sub-assembly occurrence: gather bodies from descendant occurrences.
    let mut out = Vec::new();
    let mut stack = vec![occ_id];
    let mut seen = BTreeSet::new();
    while let Some(id) = stack.pop() {
        if !seen.insert(id) {
            continue;
        }
        if let Some(b) = occ_bodies.get(&id) {
            for name in b {
                if !out.contains(name) {
                    out.push(name.clone());
                }
            }
        }
        let comp_id = if id == 0 {
            0
        } else if let Some(occ) = occ_map.get(&id) {
            occ.component
        } else {
            continue;
        };
        if let Some(children) = occ_children.get(&comp_id) {
            stack.extend(children.iter().copied());
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn resolve_joint_side(
    joint_name: &str,
    side_label: &str,
    origin: &RawJointOrigin,
    occ_map: &BTreeMap<u64, &RawOccurrence>,
    occ_world_map: &BTreeMap<u64, Mat4>,
    occ_grounded_map: &BTreeMap<u64, bool>,
    occ_path_map: &BTreeMap<u64, Vec<u64>>,
    occ_incomplete_map: &BTreeMap<u64, String>,
    occ_bodies: &BTreeMap<u64, Vec<String>>,
    occ_bodies_by_path: &BTreeMap<Vec<u64>, Vec<String>>,
    occ_children: &BTreeMap<u64, Vec<u64>>,
    design_bodies: &[Shape],
    history: Option<&crate::features::History>,
) -> ImportedJointSide {
    let part_occ = origin.inside.last().copied().unwrap_or(origin.occurrence);
    let occ_name = occ_map.get(&origin.occurrence).map(|o| o.name.clone());
    let grounded = occ_grounded_map.get(&origin.occurrence).copied().unwrap_or(origin.occurrence == 0);
    let mut full_path = occ_path_map.get(&origin.occurrence).cloned().unwrap_or_default();
    full_path.extend_from_slice(&origin.inside);
    let bodies = collect_side_bodies(origin.occurrence, part_occ, &full_path, occ_bodies, occ_bodies_by_path, occ_map, occ_children);
    let faces = extract_snap_faces(&origin.snap);

    // 1. Primary path when SolidCraft History is present: let solidcraft_doc resolve any snap kind.
    if let Some(h) = history {
        let sc_json = serde_json::json!({
            "occurrence": origin.occurrence,
            "inside": origin.inside,
            "snap": origin.snap,
        });
        if let Ok(sc_origin) = serde_json::from_value::<solidcraft_doc::joints::JointOrigin>(sc_json)
            && let Ok(local_mat) = solidcraft_doc::joints::resolve_origin(&h.doc, &h.state, &sc_origin)
        {
            let world_occ = if origin.occurrence == 0 { IDENTITY_MAT4 } else { solidcraft_doc::joints::occurrence_world(&h.doc, origin.occurrence) };
            let world_mat = mat4_mul(&world_occ, &local_mat);
            let (anchor, axis_x, axis_z) = frame_parts(&world_mat);
            return ImportedJointSide {
                occurrence: origin.occurrence,
                occurrence_name: occ_name,
                part_occurrence: part_occ,
                bodies,
                faces,
                grounded,
                anchor,
                axis_z,
                axis_x,
                resolved: true,
                note: None,
            };
        }
    }

    // 2. Version-resilient pure-Rust resolver using raw document transforms + Design shapes.
    let world_occ = occ_world_map.get(&origin.occurrence).copied().unwrap_or(IDENTITY_MAT4);
    let (inside_mat, missing_inside) = resolve_inside_transform(&origin.inside, occ_map);
    let base_world = mat4_mul(&world_occ, &inside_mat);
    let shapes: Vec<&Shape> = bodies.iter().filter_map(|name| design_bodies.iter().find(|s| &s.name == name)).collect();

    let (world_mat, mut resolved, mut note) = resolve_snap_json(&origin.snap, &shapes, &base_world, joint_name, side_label);
    let mut append_note = |msg: String| {
        resolved = false;
        note = Some(match note.take() {
            Some(existing) => format!("{existing}; {msg}"),
            None => msg,
        });
    };
    if let Some(walk_issue) = occ_incomplete_map.get(&origin.occurrence) {
        append_note(walk_issue.clone());
    } else if origin.occurrence != 0 && !occ_map.contains_key(&origin.occurrence) {
        append_note(format!("occurrence {} not found in document", origin.occurrence));
    }
    if !missing_inside.is_empty() {
        let missing_list = missing_inside.iter().map(u64::to_string).collect::<Vec<_>>().join(", ");
        append_note(format!("missing inside occurrence(s) [{missing_list}] in document"));
    }
    let (anchor, axis_x, axis_z) = frame_parts(&world_mat);

    ImportedJointSide {
        occurrence: origin.occurrence,
        occurrence_name: occ_name,
        part_occurrence: part_occ,
        bodies,
        faces,
        grounded,
        anchor,
        axis_z,
        axis_x,
        resolved,
        note,
    }
}

fn resolve_inside_transform(inside: &[u64], occ_map: &BTreeMap<u64, &RawOccurrence>) -> (Mat4, Vec<u64>) {
    let mut m = IDENTITY_MAT4;
    let mut missing = Vec::new();
    for id in inside {
        if let Some(occ) = occ_map.get(id) {
            m = mat4_mul(&m, &occ.transform);
        } else if !missing.contains(id) {
            missing.push(*id);
        }
    }
    (m, missing)
}

/// Unpack either an internally tagged (`{"type": "frame", ...}`) or externally tagged (`{"frame": {...}}`) JSON enum.
fn unpack_snap(snap: &Value) -> (&str, &Value) {
    if let Some(kind) = snap.get("type").and_then(Value::as_str) {
        return (kind, snap);
    }
    if let Some(obj) = snap.as_object()
        && obj.len() == 1
        && let Some((kind, inner)) = obj.iter().next()
        && inner.is_object()
    {
        return (kind.as_str(), inner);
    }
    ("", snap)
}

fn extract_snap_faces(snap: &Value) -> Vec<String> {
    let mut faces = Vec::new();
    let mut push = |name: &str| {
        if !name.is_empty() && !faces.iter().any(|f| f == name) {
            faces.push(name.to_string());
        }
    };
    let (kind, payload) = unpack_snap(snap);
    match kind {
        "face_center" | "circle_center" => {
            if let Some(f) = payload.get("face").and_then(Value::as_str) {
                push(f);
            }
        }
        "edge" => {
            if let Some(f) = payload.get("face").and_then(Value::as_str) {
                push(f);
            }
        }
        "between_faces" => {
            for side in ["a", "b"] {
                if let Some(f) = payload.get(side).and_then(|s| s.get("face")).and_then(Value::as_str) {
                    push(f);
                }
            }
            if let Some(inner) = payload.get("snap") {
                for f in extract_snap_faces(inner) {
                    push(&f);
                }
            }
        }
        _ => {}
    }
    faces
}

fn resolve_snap_json(snap: &Value, shapes: &[&Shape], base_world: &Mat4, _joint_name: &str, _side_label: &str) -> (Mat4, bool, Option<String>) {
    let (kind, payload) = unpack_snap(snap);
    match kind {
        "frame" => {
            let origin = match parse_optional_vec3(payload, "origin", false) {
                Ok(v) => v.unwrap_or([0.0; 3]),
                Err(why) => return (*base_world, false, Some(format!("frame snap has {why}"))),
            };
            let z = match parse_optional_vec3(payload, "z", true) {
                Ok(v) => v.unwrap_or([0.0, 0.0, 1.0]),
                Err(why) => return (*base_world, false, Some(format!("frame snap has {why}"))),
            };
            let x = match parse_optional_vec3(payload, "x", true) {
                Ok(v) => v,
                Err(why) => return (*base_world, false, Some(format!("frame snap has {why}"))),
            };
            match frame_mat4(origin, z, x) {
                Some(m) => (mat4_mul(base_world, &m), true, None),
                None => (*base_world, false, Some("frame snap has degenerate axes".into())),
            }
        }
        "point" => {
            let origin = match parse_optional_vec3(payload, "point", false) {
                Ok(v) => v.unwrap_or([0.0; 3]),
                Err(why) => return (*base_world, false, Some(format!("point snap has {why}"))),
            };
            let z = match parse_optional_vec3(payload, "z", true) {
                Ok(v) => v.unwrap_or([0.0, 0.0, 1.0]),
                Err(why) => return (*base_world, false, Some(format!("point snap has {why}"))),
            };
            let x = match parse_optional_vec3(payload, "x", true) {
                Ok(v) => v,
                Err(why) => return (*base_world, false, Some(format!("point snap has {why}"))),
            };
            match frame_mat4(origin, z, x) {
                Some(m) => (mat4_mul(base_world, &m), true, None),
                None => (*base_world, false, Some("point snap has degenerate axes".into())),
            }
        }
        "face_center" => {
            let pick = vec3_json(payload.get("pick")).unwrap_or([0.0; 3]);
            let x = xref_dir(payload.get("x"));
            // `shapes` come from `Design::bodies` which are already placed in world coordinates.
            if let Some(face_name) = payload.get("face").and_then(Value::as_str)
                && let Some((c_world, n_world)) = find_face_center_and_normal(shapes, face_name)
                && let Some(m) = frame_mat4(c_world, n_world, x.map(|xv| apply_vector(base_world, xv)))
            {
                return (m, true, None);
            }
            let local = frame_mat4(pick, [0.0, 0.0, 1.0], x).unwrap_or(IDENTITY_MAT4);
            (mat4_mul(base_world, &local), false, Some("face_center snap resolved from pick coordinates without B-rep face geometry".into()))
        }
        "circle_center" => {
            let pick = vec3_json(payload.get("pick")).unwrap_or([0.0; 3]);
            let x = xref_dir(payload.get("x"));
            // `shapes` come from `Design::bodies` in world coordinates; transform `pick` and `x` into world frame too.
            if let Some(face_name) = payload.get("face").and_then(Value::as_str)
                && let Some((axis_origin_world, axis_dir_world)) = find_cylinder_axis(shapes, face_name)
            {
                let pick_world = apply_point(base_world, pick);
                let mut origin_world = project_onto_line(pick_world, axis_origin_world, axis_dir_world);
                let mut end_warning: Option<String> = None;
                if let Some(end_val) = payload.get("end").filter(|v| !v.is_null()) {
                    if let Some(end_name) = end_val.as_str() {
                        if let Some((plane_pt_world, plane_n_world)) = find_plane_surface(shapes, end_name) {
                            let denom = dot3(axis_dir_world, plane_n_world);
                            if denom.abs() > MIN_NORM {
                                let t = dot3(sub3(plane_pt_world, axis_origin_world), plane_n_world) / denom;
                                origin_world = add3(axis_origin_world, scale3(axis_dir_world, t));
                            } else {
                                end_warning = Some(format!(
                                    "circle_center snap end face `{end_name}` is parallel to cylinder axis; approximated from pick projection"
                                ));
                            }
                        } else {
                            end_warning = Some(format!(
                                "circle_center snap end face `{end_name}` was not found or is not planar; approximated from pick projection"
                            ));
                        }
                    } else {
                        end_warning = Some("circle_center snap has malformed `end` reference; approximated from pick projection".into());
                    }
                }
                if let Some(m) = frame_mat4(origin_world, axis_dir_world, x.map(|xv| apply_vector(base_world, xv))) {
                    let resolved = end_warning.is_none();
                    return (m, resolved, end_warning);
                }
            }
            let local = frame_mat4(pick, [0.0, 0.0, 1.0], x).unwrap_or(IDENTITY_MAT4);
            (mat4_mul(base_world, &local), false, Some("circle_center snap resolved from pick coordinates without B-rep cylinder geometry".into()))
        }
        "edge" => {
            let pick = vec3_json(payload.get("pick")).unwrap_or([0.0; 3]);
            let axis_dir = payload.get("axis").and_then(|a| vec3_json(a.get("along")).or_else(|| vec3_json(a.get("fixed"))));
            if let Some(z) = axis_dir
                && let Some(m) = frame_mat4(pick, z, None)
            {
                return (mat4_mul(base_world, &m), true, None);
            }
            if let Some(face_name) = payload.get("face").and_then(Value::as_str)
                && let Some((_, n_world)) = find_plane_surface(shapes, face_name)
                && let Some(m) = frame_mat4(apply_point(base_world, pick), n_world, None)
            {
                return (m, true, None);
            }
            let local = frame_mat4(pick, [0.0, 0.0, 1.0], None).unwrap_or(IDENTITY_MAT4);
            (mat4_mul(base_world, &local), false, Some("edge snap fell back to pick position and +Z".into()))
        }
        "axis" => {
            let pick = payload.get("pick").and_then(|v| vec3_json(Some(v))).unwrap_or([0.0; 3]);
            let x = xref_dir(payload.get("x"));
            if let Some(dir) = resolve_axis_ref_dir(payload.get("axis")) {
                let origin = project_onto_line(pick, [0.0; 3], dir);
                if let Some(m) = frame_mat4(origin, dir, x) {
                    return (mat4_mul(base_world, &m), true, None);
                }
            }
            let local = frame_mat4(pick, [0.0, 0.0, 1.0], x).unwrap_or(IDENTITY_MAT4);
            (mat4_mul(base_world, &local), false, Some("axis snap could not resolve axis reference without full document evaluation".into()))
        }
        "plane" => {
            let pick = payload.get("pick").and_then(|v| vec3_json(Some(v))).unwrap_or([0.0; 3]);
            let x = xref_dir(payload.get("x"));
            if let Some(n) = resolve_origin_plane_normal(payload.get("plane")) {
                let d = dot3(pick, n);
                let origin = sub3(pick, scale3(n, d));
                if let Some(m) = frame_mat4(origin, n, x) {
                    return (mat4_mul(base_world, &m), true, None);
                }
            }
            let local = frame_mat4(pick, [0.0, 0.0, 1.0], x).unwrap_or(IDENTITY_MAT4);
            (mat4_mul(base_world, &local), false, Some("plane snap could not resolve plane reference without full document evaluation".into()))
        }
        "between_faces" => {
            let pa = payload.get("a").and_then(|s| vec3_json(s.get("pick"))).unwrap_or([0.0; 3]);
            let pb = payload.get("b").and_then(|s| vec3_json(s.get("pick"))).unwrap_or([0.0; 3]);
            let pa_world = apply_point(base_world, pa);
            let pb_world = apply_point(base_world, pb);
            let mid_world = scale3(add3(pa_world, pb_world), 0.5);
            let z_world = payload
                .get("a")
                .and_then(|s| s.get("face"))
                .and_then(Value::as_str)
                .and_then(|f| find_plane_surface(shapes, f).map(|(_, n)| n))
                .or_else(|| normalize3(sub3(pa_world, pb_world)))
                .unwrap_or([0.0, 0.0, 1.0]);
            (frame_mat4(mid_world, z_world, None).unwrap_or(*base_world), false, Some("between_faces snap approximated from face picks".into()))
        }
        other => (*base_world, false, Some(format!("unsupported joint origin snap `{other}` without rebuilt timeline"))),
    }
}

fn find_face_center_and_normal(shapes: &[&Shape], face_name: &str) -> Option<([f64; 3], [f64; 3])> {
    for shape in shapes {
        if let Some(idx) = shape.face_index(face_name)
            && let Ok(surfaces) = shape.face_surfaces()
            && let Some(Some(surface)) = surfaces.get(idx as usize)
        {
            match *surface {
                FaceSurface::Plane { normal, point } => {
                    let centre = shape.face_centre(face_name).unwrap_or(point);
                    return Some((centre, normal));
                }
                FaceSurface::Cylinder { origin, axis, .. } => {
                    let centre = shape.face_centre(face_name).unwrap_or(origin);
                    return Some((centre, axis));
                }
                _ => {}
            }
        }
    }
    None
}

fn find_plane_surface(shapes: &[&Shape], face_name: &str) -> Option<([f64; 3], [f64; 3])> {
    for shape in shapes {
        if let Some(idx) = shape.face_index(face_name)
            && let Ok(surfaces) = shape.face_surfaces()
            && let Some(Some(FaceSurface::Plane { normal, point })) = surfaces.get(idx as usize)
        {
            return Some((*point, *normal));
        }
    }
    None
}

fn find_cylinder_axis(shapes: &[&Shape], face_name: &str) -> Option<([f64; 3], [f64; 3])> {
    for shape in shapes {
        if let Some(idx) = shape.face_index(face_name)
            && let Ok(surfaces) = shape.face_surfaces()
            && let Some(Some(FaceSurface::Cylinder { origin, axis, .. })) = surfaces.get(idx as usize)
        {
            return Some((*origin, *axis));
        }
    }
    None
}

fn resolve_axis_ref_dir(axis: Option<&Value>) -> Option<[f64; 3]> {
    let axis = axis?;
    let name = if let Some(s) = axis.as_str() {
        s
    } else {
        let (kind, payload) = unpack_snap(axis);
        if kind == "origin" {
            payload.get("axis").and_then(Value::as_str)?
        } else {
            return None;
        }
    };
    match name.to_ascii_uppercase().as_str() {
        "X" => Some([1.0, 0.0, 0.0]),
        "Y" => Some([0.0, 1.0, 0.0]),
        "Z" => Some([0.0, 0.0, 1.0]),
        _ => None,
    }
}

fn resolve_origin_plane_normal(plane: Option<&Value>) -> Option<[f64; 3]> {
    let plane = plane?;
    let (kind, payload) = unpack_snap(plane);
    if kind != "origin" {
        return None;
    }
    match payload.get("name").and_then(Value::as_str)?.to_ascii_uppercase().as_str() {
        "XY" => Some([0.0, 0.0, 1.0]),
        "XZ" => Some([0.0, 1.0, 0.0]),
        "YZ" => Some([1.0, 0.0, 0.0]),
        _ => None,
    }
}

fn is_valid_vec3(v: [f64; 3]) -> bool {
    v.iter().all(|c| c.is_finite())
}

fn is_valid_axis_vec3(v: [f64; 3]) -> bool {
    is_valid_vec3(v) && dot3(v, v).sqrt() > MIN_NORM
}

fn parse_optional_vec3(payload: &Value, key: &str, axis: bool) -> std::result::Result<Option<[f64; 3]>, String> {
    let Some(v) = payload.get(key) else {
        return Ok(None);
    };
    if v.is_null() {
        return Ok(None);
    }
    let Some(parsed) = vec3_json(Some(v)) else {
        return Err(format!("malformed `{key}` vector"));
    };
    let valid = if axis { is_valid_axis_vec3(parsed) } else { is_valid_vec3(parsed) };
    if !valid {
        return Err(format!("invalid `{key}` vector"));
    }
    Ok(Some(parsed))
}

fn vec3_json(v: Option<&Value>) -> Option<[f64; 3]> {
    let v = v?;
    if let Some(arr) = v.as_array()
        && let [x, y, z] = arr.as_slice()
    {
        return Some([x.as_f64()?, y.as_f64()?, z.as_f64()?]);
    }
    if let Some(obj) = v.as_object() {
        return Some([obj.get("x")?.as_f64()?, obj.get("y")?.as_f64()?, obj.get("z")?.as_f64()?]);
    }
    None
}

fn xref_dir(xref: Option<&Value>) -> Option<[f64; 3]> {
    let xref = xref?;
    vec3_json(Some(xref))
}

// ---- Linear algebra helpers (pure f64, mm/unit vectors) ----

fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale3(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn normalize3(v: [f64; 3]) -> Option<[f64; 3]> {
    if !v.iter().all(|c| c.is_finite()) {
        return None;
    }
    let len = dot3(v, v).sqrt();
    if len <= MIN_NORM { None } else { Some(scale3(v, 1.0 / len)) }
}

fn any_perp(z: [f64; 3]) -> [f64; 3] {
    let seed = if z[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    normalize3(cross3(z, seed)).unwrap_or([1.0, 0.0, 0.0])
}

fn project_onto_line(p: [f64; 3], line_origin: [f64; 3], line_dir: [f64; 3]) -> [f64; 3] {
    let Some(d) = normalize3(line_dir) else {
        return p;
    };
    let t = dot3(sub3(p, line_origin), d);
    add3(line_origin, scale3(d, t))
}

fn frame_mat4(origin: [f64; 3], z: [f64; 3], x: Option<[f64; 3]>) -> Option<Mat4> {
    if !origin.iter().all(|c| c.is_finite()) {
        return None;
    }
    let z = normalize3(z)?;
    let x = x.and_then(|xv| normalize3(sub3(xv, scale3(z, dot3(xv, z))))).unwrap_or_else(|| any_perp(z));
    let y = normalize3(cross3(z, x))?;
    Some([[x[0], x[1], x[2], 0.0], [y[0], y[1], y[2], 0.0], [z[0], z[1], z[2], 0.0], [origin[0], origin[1], origin[2], 1.0]])
}

fn col3(m: &Mat4, col: usize) -> [f64; 3] {
    let c = m.get(col).copied().unwrap_or([0.0; 4]);
    [c[0], c[1], c[2]]
}

fn frame_parts(m: &Mat4) -> ([f64; 3], [f64; 3], [f64; 3]) {
    let origin = col3(m, 3);
    let x = normalize3(col3(m, 0)).unwrap_or([1.0, 0.0, 0.0]);
    let z = normalize3(col3(m, 2)).unwrap_or([0.0, 0.0, 1.0]);
    (origin, x, z)
}

fn apply_point(m: &Mat4, p: [f64; 3]) -> [f64; 3] {
    [
        m[0][0] * p[0] + m[1][0] * p[1] + m[2][0] * p[2] + m[3][0],
        m[0][1] * p[0] + m[1][1] * p[1] + m[2][1] * p[2] + m[3][1],
        m[0][2] * p[0] + m[1][2] * p[1] + m[2][2] * p[2] + m[3][2],
    ]
}

fn apply_vector(m: &Mat4, v: [f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[1][0] * v[1] + m[2][0] * v[2],
        m[0][1] * v[0] + m[1][1] * v[1] + m[2][1] * v[2],
        m[0][2] * v[0] + m[1][2] * v[1] + m[2][2] * v[2],
    ]
}

fn mat4_mul(a: &Mat4, b: &Mat4) -> Mat4 {
    let mut r = [[0.0; 4]; 4];
    for (c, col) in r.iter_mut().enumerate() {
        for (row, cell) in col.iter_mut().enumerate() {
            let mut sum = 0.0;
            for k in 0..4 {
                let ak = a.get(k).and_then(|v| v.get(row)).copied().unwrap_or(0.0);
                let bk = b.get(c).and_then(|v| v.get(k)).copied().unwrap_or(0.0);
                sum += ak * bk;
            }
            *cell = sum;
        }
    }
    r
}

#[allow(dead_code)]
fn mat4_det(m: &Mat4) -> f64 {
    let a = |r: usize, c: usize| m.get(c).and_then(|v| v.get(r)).copied().unwrap_or(0.0);
    a(0, 0) * (a(1, 1) * a(2, 2) - a(1, 2) * a(2, 1)) - a(0, 1) * (a(1, 0) * a(2, 2) - a(1, 2) * a(2, 0))
        + a(0, 2) * (a(1, 0) * a(2, 1) - a(1, 1) * a(2, 0))
}

#[allow(dead_code)]
fn is_invertible(m: &Mat4) -> bool {
    let d = mat4_det(m);
    d.is_finite() && d.abs() >= MIN_DET
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn parses_pr24718_motion_bundle_json_and_zip_resiliently() {
        let doc = serde_json::json!({
            "format": "solidcraft/999",
            "name": "RobotArm",
            "units": "mm",
            "components": [
                {"id": 1, "name": "Base", "parent": 0, "physical_override": {"mass": 2.5}},
                {"id": 2, "name": "Link1", "parent": 0}
            ],
            "occurrences": [
                {"id": 10, "component": 1, "parent": 0, "name": "Base:1", "grounded": true},
                {
                    "id": 11,
                    "component": 2,
                    "parent": 0,
                    "name": "Link1:1",
                    "transform": [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [100.0, 0.0, 0.0, 1.0]],
                    "grounded": false
                }
            ],
            "features": [
                {"id": 1, "name": "Box1", "type": "box", "component": 1, "body_name": "BaseBody"},
                {"id": 2, "name": "Box2", "type": "box", "component": 2, "body_name": "ArmBody"}
            ],
            "assembly": {
                "joints": [
                    {
                        "id": 100,
                        "name": "Shoulder Hinge",
                        "kind": "revolute",
                        "a": {"occurrence": 10, "snap": {"type": "frame", "origin": [50.0, 0.0, 10.0], "z": [0.0, 0.0, 1.0], "x": [1.0, 0.0, 0.0]}},
                        "b": {"occurrence": 11, "snap": {"type": "frame", "origin": [-50.0, 0.0, 10.0], "z": [0.0, 0.0, 1.0]}},
                        "values": [0.25],
                        "limits": [[-1.57, 1.57]],
                        "offset_xy": [2.0, -1.0],
                        "dynamics": [{"effort": 15.0, "velocity": 3.0, "damping": 0.4, "friction": 0.2}]
                    },
                    {
                        "id": 101,
                        "name": "Future Cardan",
                        "kind": "universal",
                        "a": {"occurrence": 10, "snap": {"type": "point", "point": [0.0, 0.0, 0.0]}},
                        "b": {"occurrence": 11, "snap": {"type": "point", "point": [0.0, 0.0, 0.0]}}
                    }
                ],
                "links": [
                    {"a": 100, "ia": 0, "b": 101, "ib": 0, "ratio": 2.0, "offset": 0.0, "coupling": {"type": "gear", "ra": 20.0, "rb": 10.0}}
                ],
                "studies": [
                    {
                        "id": 200,
                        "name": "Sweep",
                        "steps": 100,
                        "keys": [
                            {
                                "joint": 100,
                                "index": 0,
                                "points": [[0.0, 0.0], [50.0, 0.5], [100.0, 1.0]],
                                "easings": ["ease_in", "ease_out"],
                                "exprs": [null, "half_turn", null],
                                "curves": [null, null]
                            }
                        ]
                    }
                ]
            }
        });

        let raw_bytes = serde_json::to_vec(&doc).unwrap();
        let spec = parse_motion_spec(&raw_bytes).unwrap();
        assert_eq!(spec.design_name, "RobotArm");
        assert_eq!(spec.format, Some(999));
        assert_eq!(spec.joints.len(), 2);
        assert_eq!(spec.links.len(), 1);
        assert_eq!(spec.studies.len(), 1);

        let j0 = &spec.joints[0];
        assert_eq!(j0.kind, ImportedJointKind::Revolute);
        assert!(j0.a.grounded);
        assert!(!j0.b.grounded);
        assert_eq!(j0.a.bodies, ["BaseBody"]);
        assert_eq!(j0.b.bodies, ["ArmBody"]);
        assert!((j0.anchor[0] - 52.0).abs() < 1e-12 && (j0.anchor[1] + 1.0).abs() < 1e-12 && (j0.anchor[2] - 10.0).abs() < 1e-12);
        assert!((j0.b.anchor[0] - 50.0).abs() < 1e-12);
        assert_eq!(j0.dynamics[0].as_ref().and_then(|d| d.damping), Some(0.4));
        assert_eq!(j0.dynamics[0].as_ref().and_then(|d| d.friction), Some(0.2));

        let j1 = &spec.joints[1];
        assert_eq!(j1.kind, ImportedJointKind::Unsupported("universal".into()));

        assert_eq!(spec.links[0].coupling_kind.as_deref(), Some("gear"));

        let key = &spec.studies[0].keys[0];
        assert_eq!(key.joint_name.as_deref(), Some("Shoulder Hinge"));
        assert!((key.value_at(25.0).unwrap() - 0.125).abs() < 1e-12);
        assert!((key.value_at(75.0).unwrap() - 0.875).abs() < 1e-12);

        // Also round-trip from a .solidcraft zip container.
        let mut zip_buf = Vec::new();
        {
            let mut zw = zip::ZipWriter::new(std::io::Cursor::new(&mut zip_buf));
            zw.start_file("document.json", zip::write::SimpleFileOptions::default()).unwrap();
            zw.write_all(&raw_bytes).unwrap();
            zw.finish().unwrap();
        }
        let zip_spec = parse_motion_spec(&zip_buf).unwrap();
        assert_eq!(zip_spec, spec);
    }

    #[test]
    fn rejects_empty_or_invalid_payloads() {
        assert!(parse_motion_spec(b"").is_err());
        assert!(parse_motion_spec(b"{bad").is_err());
        assert!(parse_motion_spec(b"PK\x03\x04broken").is_err());
    }

    #[test]
    fn resolves_split_body_renames_and_preserves_exact_world_names() {
        let b1 = crate::block([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]).unwrap();
        let mut s1 = b1.clone();
        s1.name = "Bracket.1".into();
        let mut s2 = b1.clone();
        s2.name = "Bracket.2".into();
        let mut exact = b1;
        exact.name = "Mount".into();
        let bodies = [s1, s2, exact];
        let renames = BTreeMap::from([("Bracket (1)".to_string(), "Bracket.1".to_string()), ("Bracket (1)'".to_string(), "Bracket.2".to_string())]);
        assert_eq!(resolve_shape_name(&bodies, "Bracket (1)", &renames), "Bracket.1");
        assert_eq!(resolve_shape_name(&bodies, "Bracket (1)'", &renames), "Bracket.2");
        assert_eq!(resolve_shape_name(&bodies, "Mount", &renames), "Mount");
        // Does not blindly fall back to an unrelated source name.
        assert_eq!(resolve_shape_name(&bodies, "Unmatched (2)", &renames), "Unmatched (2)");
    }

    #[cfg(feature = "scripts")]
    #[test]
    fn resolves_history_split_body_renames_end_to_end() {
        let recipe = r#"{"commands":[
            {"command":"solid.box","params":{"length":40,"width":20,"height":10,"corner":[0,0,0],"body_name":"Bracket"}},
            {"command":"solid.split_body","params":{"body":"Bracket","plane":{"origin":[20,0,0],"normal":[1,0,0]}}}
        ]}"#;
        let bytes = crate::script_design(recipe).unwrap();
        let mut doc = solidcraft_io::read_design(&bytes).unwrap();
        let joint: solidcraft_doc::joints::Joint = serde_json::from_value(serde_json::json!({
            "id": 1,
            "name": "mount",
            "kind": "rigid",
            "a": {"occurrence": 0, "snap": {"type": "frame", "origin": [5.0, 10.0, 5.0], "z": [0.0, 0.0, 1.0]}},
            "b": {"occurrence": 0, "snap": {"type": "frame", "origin": [35.0, 10.0, 5.0], "z": [0.0, 0.0, 1.0]}}
        }))
        .unwrap();
        doc.assembly.joints.push(joint);
        let updated_bytes = solidcraft_io::write_design(&doc).unwrap();
        let design = crate::open_design(&updated_bytes).unwrap();
        assert!(design.bodies.iter().any(|b| b.name == "Bracket.1"));
        assert!(design.bodies.iter().any(|b| b.name == "Bracket.2"));
        let motion = design.motion().unwrap();
        let mut bodies = motion.joints[0].a.bodies.clone();
        bodies.sort();
        assert_eq!(bodies, ["Bracket.1", "Bracket.2"]);
    }

    #[test]
    fn nested_occurrences_with_id_not_equal_component_resolve_transforms_and_child_bodies() {
        let doc = serde_json::json!({
            "format": "solidcraft/999",
            "name": "NestedAsm",
            "units": "mm",
            "components": [
                {"id": 1, "name": "SubAsm", "parent": 0},
                {"id": 2, "name": "ChildPart", "parent": 1}
            ],
            "occurrences": [
                {
                    "id": 10,
                    "component": 1,
                    "parent": 0,
                    "name": "SubAsm:1",
                    "transform": [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [100.0, 0.0, 0.0, 1.0]],
                    "grounded": true
                },
                {
                    "id": 25,
                    "component": 2,
                    "parent": 1,
                    "name": "ChildPart:1",
                    "transform": [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 50.0, 0.0, 1.0]],
                    "grounded": false
                }
            ],
            "features": [
                {"id": 1, "name": "Box", "type": "box", "component": 2, "body_name": "ChildBody"}
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "sub_joint",
                    "kind": "revolute",
                    "a": {"occurrence": 10, "snap": {"type": "point", "point": [1.0, 2.0, 3.0]}},
                    "b": {"occurrence": 25, "snap": {"type": "point", "point": [4.0, 5.0, 6.0]}}
                }]
            }
        });
        let spec = parse_motion_spec(&serde_json::to_vec(&doc).unwrap()).unwrap();
        let occ25 = spec.occurrences.iter().find(|o| o.id == 25).unwrap();
        assert!(occ25.grounded, "child occurrence must inherit grounded from parent occurrence id=10");
        assert!((occ25.world_origin[0] - 100.0).abs() < 1e-12 && (occ25.world_origin[1] - 50.0).abs() < 1e-12, "{occ25:?}");

        let j = &spec.joints[0];
        assert_eq!(j.a.bodies, ["ChildBody"], "sub-assembly occurrence must gather child bodies");
        assert!(j.b.grounded);
        assert!((j.b.anchor[0] - 104.0).abs() < 1e-12 && (j.b.anchor[1] - 55.0).abs() < 1e-12 && (j.b.anchor[2] - 6.0).abs() < 1e-12);
    }

    #[test]
    fn fallback_face_and_circle_center_snaps_do_not_double_apply_occurrence_transform() {
        // Placed block at [100..120, 20..40, 0..10] (already in world coordinates as in Design::bodies).
        let mut block = crate::block([100.0, 20.0, 0.0], [120.0, 40.0, 10.0]).unwrap();
        block.name = "PlacedBox".into();
        let block_m = solidcraft_kernel::measure(&block.body).unwrap();
        block.faces =
            (0..block_m.faces).map(|i| crate::Face { name: format!("box:{i}"), exact: true, members: Vec::new(), kept_surface: None }).collect();
        let top_face = block
            .faces()
            .iter()
            .zip(block.face_surfaces().unwrap())
            .find_map(|(f, s)| matches!(s, Some(FaceSurface::Plane { normal, .. }) if normal[2] > 0.9).then(|| f.name.clone()))
            .unwrap();

        // Placed cylinder centred along Z at (x=110, y=30), z in [0, 10] in world coordinates.
        let cyl_body = solidcraft_kernel::cylinder(solidcore_record::Vec3::new(110.0, 30.0, 0.0), solidcore_record::Vec3::Z, 5.0, 10.0).unwrap();
        let cyl_m = solidcraft_kernel::measure(&cyl_body).unwrap();
        let mut cyl = Shape {
            name: "PlacedCyl".into(),
            body: cyl_body,
            faces: (0..cyl_m.faces).map(|i| crate::Face { name: format!("F{i}"), exact: true, members: Vec::new(), kept_surface: None }).collect(),
            face_map: Vec::new(),
            cuts: Vec::new(),
            color: None,
        };
        let cyl_face = cyl
            .faces()
            .iter()
            .zip(cyl.face_surfaces().unwrap())
            .find_map(|(f, s)| matches!(s, Some(FaceSurface::Cylinder { .. })).then(|| f.name.clone()))
            .unwrap();
        cyl.faces.iter_mut().find(|f| f.name == cyl_face).unwrap().name = "F_cyl".into();

        let doc = serde_json::json!({
            "format": "solidcraft/999",
            "name": "WorldBodyTest",
            "units": "mm",
            "components": [
                {"id": 1, "name": "BoxComp", "parent": 0},
                {"id": 2, "name": "CylComp", "parent": 0}
            ],
            "occurrences": [
                {
                    "id": 10,
                    "component": 1,
                    "parent": 0,
                    "name": "BoxOcc",
                    "transform": [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [100.0, 20.0, 0.0, 1.0]]
                },
                {
                    "id": 20,
                    "component": 2,
                    "parent": 0,
                    "name": "CylOcc",
                    "transform": [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [100.0, 20.0, 0.0, 1.0]]
                }
            ],
            "features": [
                {"id": 1, "component": 1, "body_name": "PlacedBox"},
                {"id": 2, "component": 2, "body_name": "PlacedCyl"}
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "pin",
                    "kind": "revolute",
                    "a": {"occurrence": 10, "snap": {"type": "face_center", "pick": [10.0, 10.0, 10.0], "face": top_face}},
                    "b": {"occurrence": 20, "snap": {"type": "circle_center", "pick": [15.0, 10.0, 7.0], "face": "F_cyl"}}
                }]
            }
        });
        let spec = parse_motion_spec_internal(&serde_json::to_vec(&doc).unwrap(), &[block, cyl], None).unwrap();
        let j = &spec.joints[0];
        assert!(j.a.resolved && j.b.resolved);
        // Must stay at [110, 30, 10], NOT double-shifted to [210, 50, 10].
        assert!(
            (j.a.anchor[0] - 110.0).abs() < 1e-6 && (j.a.anchor[1] - 30.0).abs() < 1e-6 && (j.a.anchor[2] - 10.0).abs() < 1e-6,
            "{:?}",
            j.a.anchor
        );
        // Local pick z=7 + occurrence z=0 -> world z=7 on cylinder axis (110, 30, 7).
        assert!(
            (j.b.anchor[0] - 110.0).abs() < 1e-6 && (j.b.anchor[1] - 30.0).abs() < 1e-6 && (j.b.anchor[2] - 7.0).abs() < 1e-6,
            "{:?}",
            j.b.anchor
        );
    }

    #[test]
    fn decodes_both_internally_and_externally_tagged_snaps() {
        let make_doc = |snap_a: Value, snap_b: Value| {
            serde_json::json!({
                "format": "solidcraft/999",
                "name": "Tagged",
                "units": "mm",
                "components": [{"id": 1, "name": "A", "parent": 0}, {"id": 2, "name": "B", "parent": 0}],
                "occurrences": [{"id": 1, "component": 1, "parent": 0, "name": "A"}, {"id": 2, "component": 2, "parent": 0, "name": "B"}],
                "assembly": {
                    "joints": [{
                        "id": 1,
                        "name": "j",
                        "kind": "slider",
                        "a": {"occurrence": 1, "snap": snap_a},
                        "b": {"occurrence": 2, "snap": snap_b}
                    }]
                }
            })
        };

        let internal = parse_motion_spec(
            &serde_json::to_vec(&make_doc(
                serde_json::json!({"type": "frame", "origin": [1.0, 2.0, 3.0], "z": [1.0, 0.0, 0.0], "x": [0.0, 1.0, 0.0]}),
                serde_json::json!({"type": "face_center", "pick": [4.0, 5.0, 6.0], "face": "F1:root"}),
            ))
            .unwrap(),
        )
        .unwrap();

        let external = parse_motion_spec(
            &serde_json::to_vec(&make_doc(
                serde_json::json!({"frame": {"origin": [1.0, 2.0, 3.0], "z": [1.0, 0.0, 0.0], "x": [0.0, 1.0, 0.0]}}),
                serde_json::json!({"face_center": {"pick": [4.0, 5.0, 6.0], "face": "F1:root"}}),
            ))
            .unwrap(),
        )
        .unwrap();

        assert_eq!(internal.joints[0].anchor, [1.0, 2.0, 3.0]);
        assert_eq!(external.joints[0].anchor, internal.joints[0].anchor);
        assert_eq!(external.joints[0].axis_z, [1.0, 0.0, 0.0]);
        assert_eq!(external.joints[0].axis_x, [0.0, 1.0, 0.0]);
        assert_eq!(external.joints[0].b.faces, ["F1:root"]);
        assert_eq!(external.joints[0].b.anchor, internal.joints[0].b.anchor);
    }

    #[test]
    fn rejects_malformed_frame_axes_instead_of_silently_defaulting() {
        let doc = serde_json::json!({
            "format": "solidcraft/999",
            "name": "MalformedFrame",
            "units": "mm",
            "components": [{"id": 1, "name": "A", "parent": 0}, {"id": 2, "name": "B", "parent": 0}],
            "occurrences": [{"id": 1, "component": 1, "parent": 0, "name": "A"}, {"id": 2, "component": 2, "parent": 0, "name": "B"}],
            "assembly": {
                "joints": [
                    {
                        "id": 1,
                        "name": "bad_z",
                        "kind": "revolute",
                        "a": {"occurrence": 1, "snap": {"type": "frame", "origin": [0.0, 0.0, 0.0], "z": [1.0, 0.0]}},
                        "b": {"occurrence": 2, "snap": {"type": "frame", "origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0], "x": "bad"}}
                    },
                    {
                        "id": 2,
                        "name": "omitted_axes",
                        "kind": "revolute",
                        "a": {"occurrence": 1, "snap": {"type": "frame", "origin": [1.0, 2.0, 3.0]}},
                        "b": {"occurrence": 2, "snap": {"type": "frame", "origin": [1.0, 2.0, 3.0], "z": null, "x": null}}
                    }
                ]
            }
        });
        let spec = parse_motion_spec(&serde_json::to_vec(&doc).unwrap()).unwrap();
        let bad = &spec.joints[0];
        assert!(!bad.a.resolved, "malformed z must not resolve: {:?}", bad.a);
        assert!(bad.a.note.as_deref().unwrap_or("").contains("`z`"), "{:?}", bad.a.note);
        assert!(!bad.b.resolved, "malformed x must not resolve: {:?}", bad.b);
        assert!(bad.b.note.as_deref().unwrap_or("").contains("`x`"), "{:?}", bad.b.note);

        let omitted = &spec.joints[1];
        assert!(omitted.a.resolved && omitted.b.resolved, "omitted/null axes should default cleanly");
    }

    #[test]
    fn circle_center_with_missing_or_parallel_end_face_marks_unresolved_with_warning() {
        let cyl_body = solidcraft_kernel::cylinder(solidcore_record::Vec3::new(0.0, 0.0, 0.0), solidcore_record::Vec3::Z, 5.0, 10.0).unwrap();
        let cyl_m = solidcraft_kernel::measure(&cyl_body).unwrap();
        let mut cyl = Shape {
            name: "Cyl".into(),
            body: cyl_body,
            faces: (0..cyl_m.faces).map(|i| crate::Face { name: format!("F{i}"), exact: true, members: Vec::new(), kept_surface: None }).collect(),
            face_map: Vec::new(),
            cuts: Vec::new(),
            color: None,
        };
        let cyl_face = cyl
            .faces()
            .iter()
            .zip(cyl.face_surfaces().unwrap())
            .find_map(|(f, s)| matches!(s, Some(FaceSurface::Cylinder { .. })).then(|| f.name.clone()))
            .unwrap();
        cyl.faces.iter_mut().find(|f| f.name == cyl_face).unwrap().name = "F_cyl".into();

        // Also add a block whose planar face at x=0 has normal X (parallel to cylinder Z axis).
        let mut box_shape = crate::block([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]).unwrap();
        box_shape.name = "SideBox".into();
        let box_m = solidcraft_kernel::measure(&box_shape.body).unwrap();
        box_shape.faces =
            (0..box_m.faces).map(|i| crate::Face { name: format!("B{i}"), exact: true, members: Vec::new(), kept_surface: None }).collect();
        let parallel_face = box_shape
            .faces()
            .iter()
            .zip(box_shape.face_surfaces().unwrap())
            .find_map(|(f, s)| matches!(s, Some(FaceSurface::Plane { normal, .. }) if normal[0].abs() > 0.9).then(|| f.name.clone()))
            .unwrap();

        let doc = serde_json::json!({
            "format": "solidcraft/999",
            "name": "CircleEndTest",
            "units": "mm",
            "components": [{"id": 1, "name": "C", "parent": 0}],
            "occurrences": [{"id": 10, "component": 1, "parent": 0, "name": "COcc"}],
            "features": [
                {"id": 1, "component": 1, "body_name": "Cyl"},
                {"id": 2, "component": 1, "body_name": "SideBox"}
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "pin",
                    "kind": "revolute",
                    "a": {"occurrence": 10, "snap": {"type": "circle_center", "pick": [0.0, 0.0, 3.0], "face": "F_cyl", "end": "MissingEnd"}},
                    "b": {"occurrence": 10, "snap": {"type": "circle_center", "pick": [0.0, 0.0, 3.0], "face": "F_cyl", "end": parallel_face}}
                }]
            }
        });
        let spec = parse_motion_spec_internal(&serde_json::to_vec(&doc).unwrap(), &[cyl, box_shape], None).unwrap();
        let j = &spec.joints[0];
        assert!(!j.a.resolved, "missing end face must not return resolved=true: {:?}", j.a);
        assert!(j.a.note.as_deref().unwrap_or("").contains("MissingEnd"), "{:?}", j.a.note);
        assert!(!j.b.resolved, "parallel end face must not return resolved=true: {:?}", j.b);
        assert!(j.b.note.as_deref().unwrap_or("").contains("parallel"), "{:?}", j.b.note);
        assert!(spec.warnings.iter().any(|w| w.contains("MissingEnd")));
        assert!(spec.warnings.iter().any(|w| w.contains("parallel")));
    }

    #[test]
    fn incomplete_occurrence_tree_warns_and_marks_history_free_frame_unresolved() {
        // 1. Missing parent component & cycle.
        let doc = serde_json::json!({
            "format": "solidcraft/999",
            "name": "BrokenTree",
            "units": "mm",
            "components": [
                {"id": 1, "name": "A", "parent": 2},
                {"id": 2, "name": "B", "parent": 1},
                {"id": 3, "name": "Orphan", "parent": 999}
            ],
            "occurrences": [
                {"id": 10, "component": 1, "parent": 2, "name": "A:1"},
                {"id": 20, "component": 2, "parent": 1, "name": "B:1"},
                {"id": 30, "component": 3, "parent": 999, "name": "Orphan:1"}
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "j",
                    "kind": "rigid",
                    "a": {"occurrence": 10, "snap": {"type": "frame", "origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0]}},
                    "b": {"occurrence": 30, "snap": {"type": "frame", "origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0]}}
                }]
            }
        });
        let spec = parse_motion_spec(&serde_json::to_vec(&doc).unwrap()).unwrap();
        assert!(!spec.joints[0].a.resolved, "cyclic parent must not mark frame resolved");
        assert!(spec.joints[0].a.note.as_deref().unwrap_or("").contains("cycle"), "{:?}", spec.joints[0].a.note);
        assert!(!spec.joints[0].b.resolved, "missing parent must not mark frame resolved");
        assert!(spec.joints[0].b.note.as_deref().unwrap_or("").contains("missing parent"), "{:?}", spec.joints[0].b.note);
        assert!(spec.warnings.iter().any(|w| w.contains("cycle")));
        assert!(spec.warnings.iter().any(|w| w.contains("missing parent")));

        // 2. Chain exceeding MAX_TREE_DEPTH.
        let count = MAX_TREE_DEPTH + 2;
        let comps: Vec<_> = (1..=count).map(|i| serde_json::json!({"id": i, "name": format!("C{i}"), "parent": i - 1})).collect();
        let occs: Vec<_> = (1..=count).map(|i| serde_json::json!({"id": i, "component": i, "parent": i - 1, "name": format!("O{i}")})).collect();
        let deep_doc = serde_json::json!({
            "format": "solidcraft/999",
            "name": "DeepTree",
            "units": "mm",
            "components": comps,
            "occurrences": occs,
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "deep_j",
                    "kind": "rigid",
                    "a": {"occurrence": count, "snap": {"type": "frame", "origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0]}},
                    "b": {"occurrence": 0, "snap": {"type": "frame", "origin": [0.0, 0.0, 0.0], "z": [0.0, 0.0, 1.0]}}
                }]
            }
        });
        let deep_spec = parse_motion_spec(&serde_json::to_vec(&deep_doc).unwrap()).unwrap();
        assert!(!deep_spec.joints[0].a.resolved);
        assert!(deep_spec.joints[0].a.note.as_deref().unwrap_or("").contains("max tree depth"), "{:?}", deep_spec.joints[0].a.note);
        assert!(deep_spec.joints[0].b.resolved);
    }

    #[test]
    fn missing_inside_occurrence_marks_side_unresolved_with_warning() {
        let doc = serde_json::json!({
            "format": "solidcraft/999",
            "name": "MissingInside",
            "units": "mm",
            "components": [
                {"id": 1, "name": "Asm", "parent": 0},
                {"id": 2, "name": "Part", "parent": 1}
            ],
            "occurrences": [
                {
                    "id": 10,
                    "component": 1,
                    "parent": 0,
                    "name": "Asm:1",
                    "transform": [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [100.0, 0.0, 0.0, 1.0]]
                },
                {
                    "id": 20,
                    "component": 2,
                    "parent": 1,
                    "name": "Part:1",
                    "transform": [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 25.0, 0.0, 1.0]]
                }
            ],
            "assembly": {
                "joints": [{
                    "id": 1,
                    "name": "sub_pin",
                    "kind": "revolute",
                    "a": {"occurrence": 10, "inside": [999], "snap": {"type": "frame", "origin": [1.0, 2.0, 3.0], "z": [0.0, 0.0, 1.0]}},
                    "b": {"occurrence": 10, "inside": [20], "snap": {"type": "frame", "origin": [1.0, 2.0, 3.0], "z": [0.0, 0.0, 1.0]}}
                }]
            }
        });
        let spec = parse_motion_spec(&serde_json::to_vec(&doc).unwrap()).unwrap();
        let j = &spec.joints[0];
        assert!(!j.a.resolved, "missing inside occurrence must mark side unresolved: {:?}", j.a);
        assert!(j.a.note.as_deref().unwrap_or("").contains("999"), "{:?}", j.a.note);
        assert!(spec.warnings.iter().any(|w| w.contains("inside") && w.contains("999")), "{:?}", spec.warnings);
        assert!(j.b.resolved, "valid inside path must remain resolved: {:?}", j.b);
        assert!(j.b.note.is_none(), "{:?}", j.b.note);
        assert!((j.b.anchor[0] - 101.0).abs() < 1e-12 && (j.b.anchor[1] - 27.0).abs() < 1e-12 && (j.b.anchor[2] - 3.0).abs() < 1e-12);
    }
}
