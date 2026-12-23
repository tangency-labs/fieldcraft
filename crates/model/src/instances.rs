//! Part instance metadata: placed component occurrences from an assembly design.
//!
//! Instances are stored with translations in SI metres (matching [`Model`]), converted to the
//! geometry or display unit system by [`crate::convert`] and serialized with `#[serde(default)]`
//! so older `.fieldcraft` files with no `instances` field open unchanged.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use serde::{Deserialize, Serialize};

use crate::geometry::MAX_GEOMETRY_NAME_LEN;
use crate::{
    BoundaryCondition, Connector, ConnectorKind, Error, GeometryRef, InitialField, Load, MAX_COORD, MAX_DEFINITIONS, Model, Result, SectionKind, Set,
    Symmetry, Target, check_coordinates, context,
};

fn default_true() -> bool {
    true
}

fn is_true(v: &bool) -> bool {
    *v
}

fn check_text(what: &str, s: &str, allow_empty: bool) -> Result<()> {
    if (!allow_empty && s.is_empty()) || s.len() > MAX_GEOMETRY_NAME_LEN || s.chars().any(char::is_control) {
        let shown: String = s.chars().take(64).filter(|c| !c.is_control()).collect();
        return Err(Error::Invalid(format!("{what} `{shown}` must be non-empty, <= {MAX_GEOMETRY_NAME_LEN} bytes, with no control characters")));
    }
    Ok(())
}

/// Build a 4×4 row-major rigid transform: rotate by `angle_rad` about `axis` through `origin`,
/// then translate by `translate`. Uses `libm` so placements are bit-identical across platforms.
pub fn rigid_transform(translate: [f64; 3], origin: [f64; 3], axis: [f64; 3], angle_rad: f64) -> Result<[f64; 16]> {
    if !translate.iter().chain(&origin).chain(&axis).all(|v| v.is_finite()) || !angle_rad.is_finite() {
        return Err(Error::Invalid("transform contains non-finite numbers".into()));
    }
    let ax2 = axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2];
    let len = libm::sqrt(ax2);
    if !(len > 0.0 && len.is_finite()) {
        return Err(Error::Invalid("rotation axis must be finite and non-zero".into()));
    }
    if angle_rad == 0.0 {
        for v in translate {
            if v.abs() > MAX_COORD {
                return Err(Error::Invalid(format!("translation {v} exceeds coordinate limit")));
            }
        }
        return Ok([1.0, 0.0, 0.0, translate[0], 0.0, 1.0, 0.0, translate[1], 0.0, 0.0, 1.0, translate[2], 0.0, 0.0, 0.0, 1.0]);
    }
    let [ux, uy, uz] = axis.map(|c| c / len);
    let (s, c) = libm::sincos(angle_rad);
    let omc = 1.0 - c;
    let r00 = c + ux * ux * omc;
    let r01 = ux * uy * omc - uz * s;
    let r02 = ux * uz * omc + uy * s;
    let r10 = uy * ux * omc + uz * s;
    let r11 = c + uy * uy * omc;
    let r12 = uy * uz * omc - ux * s;
    let r20 = uz * ux * omc - uy * s;
    let r21 = uz * uy * omc + ux * s;
    let r22 = c + uz * uz * omc;
    let tx = origin[0] + translate[0] - (r00 * origin[0] + r01 * origin[1] + r02 * origin[2]);
    let ty = origin[1] + translate[1] - (r10 * origin[0] + r11 * origin[1] + r12 * origin[2]);
    let tz = origin[2] + translate[2] - (r20 * origin[0] + r21 * origin[1] + r22 * origin[2]);
    for v in [tx, ty, tz] {
        if v.abs() > MAX_COORD {
            return Err(Error::Invalid(format!("translation {v} exceeds coordinate limit")));
        }
    }
    let mut m = [r00, r01, r02, tx, r10, r11, r12, ty, r20, r21, r22, tz, 0.0, 0.0, 0.0, 1.0];
    orthonormalize_if_needed(&mut m)?;
    Ok(m)
}

/// Compose two 4×4 row-major transforms (`a * b`).
pub fn compose_transform(a: &[f64; 16], b: &[f64; 16]) -> [f64; 16] {
    let mut out = [0.0; 16];
    for row in 0..4 {
        for col in 0..4 {
            out[4 * row + col] = (0..4).map(|k| a[4 * row + k] * b[4 * k + col]).sum();
        }
    }
    out[12] = 0.0;
    out[13] = 0.0;
    out[14] = 0.0;
    out[15] = 1.0;
    out
}

/// Exact inverse of a 4×4 row-major rigid transform (`[R^T | -R^T t]`).
pub fn invert_rigid_transform(t: &[f64; 16]) -> [f64; 16] {
    let (tx, ty, tz) = (t[3], t[7], t[11]);
    let itx = -(t[0] * tx + t[4] * ty + t[8] * tz);
    let ity = -(t[1] * tx + t[5] * ty + t[9] * tz);
    let itz = -(t[2] * tx + t[6] * ty + t[10] * tz);
    [t[0], t[4], t[8], itx, t[1], t[5], t[9], ity, t[2], t[6], t[10], itz, 0.0, 0.0, 0.0, 1.0]
}

/// Rigid delta mapping `from` to `to` (`to * inv(from)`), returning an exact pure translation
/// when the 3×3 rotation blocks are identical.
pub fn rigid_delta(to: &[f64; 16], from: &[f64; 16]) -> [f64; 16] {
    if to[0] == from[0]
        && to[1] == from[1]
        && to[2] == from[2]
        && to[4] == from[4]
        && to[5] == from[5]
        && to[6] == from[6]
        && to[8] == from[8]
        && to[9] == from[9]
        && to[10] == from[10]
    {
        return [1.0, 0.0, 0.0, to[3] - from[3], 0.0, 1.0, 0.0, to[7] - from[7], 0.0, 0.0, 1.0, to[11] - from[11], 0.0, 0.0, 0.0, 1.0];
    }
    compose_transform(to, &invert_rigid_transform(from))
}

/// Apply a 4×4 row-major transform to a 3D point.
pub fn transform_point_with(t: &[f64; 16], p: [f64; 3]) -> [f64; 3] {
    [t[0] * p[0] + t[1] * p[1] + t[2] * p[2] + t[3], t[4] * p[0] + t[5] * p[1] + t[6] * p[2] + t[7], t[8] * p[0] + t[9] * p[1] + t[10] * p[2] + t[11]]
}

/// Apply the linear 3×3 part of a 4×4 row-major transform to a 3D direction vector.
pub fn transform_vector_with(t: &[f64; 16], v: [f64; 3]) -> [f64; 3] {
    [t[0] * v[0] + t[1] * v[1] + t[2] * v[2], t[4] * v[0] + t[5] * v[1] + t[6] * v[2], t[8] * v[0] + t[9] * v[1] + t[10] * v[2]]
}

/// Rotate a symmetric 3×3 tensor stored as `[xx, yy, zz, xy, xz, yz]` by the linear 3×3 part
/// `R` of a 4×4 row-major rigid transform `t`: `S' = R · S · Rᵀ`. Pure translations return `s`
/// unchanged bit-for-bit.
pub fn rotate_symmetric_tensor_with(t: &[f64; 16], s: [f64; 6]) -> [f64; 6] {
    if is_identity_rotation(t) {
        return s;
    }
    let r = [[t[0], t[1], t[2]], [t[4], t[5], t[6]], [t[8], t[9], t[10]]];
    let m = [[s[0], s[3], s[4]], [s[3], s[1], s[5]], [s[4], s[5], s[2]]];
    let tmp: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| r[i][0] * m[0][j] + r[i][1] * m[1][j] + r[i][2] * m[2][j]));
    let entry = |i: usize, j: usize| tmp[i][0] * r[j][0] + tmp[i][1] * r[j][1] + tmp[i][2] * r[j][2];
    let sym = |i: usize, j: usize| 0.5 * (entry(i, j) + entry(j, i));
    [entry(0, 0), entry(1, 1), entry(2, 2), sym(0, 1), sym(0, 2), sym(1, 2)]
}

fn values_anisotropic_23(v: Option<[f64; 6]>) -> bool {
    v.is_some_and(|a| a[1] != a[2])
}

fn values_anisotropic_rot(v: Option<[f64; 6]>) -> bool {
    v.is_some_and(|a| a[3] != a[4] || a[4] != a[5])
}

fn values_anisotropic_trans(v: Option<[f64; 6]>) -> bool {
    v.is_some_and(|a| a[0] != a[1] || a[1] != a[2])
}

fn connector_needs_full_frame(c: &Connector) -> bool {
    if c.axis2.is_some() {
        return true;
    }
    match c.kind {
        ConnectorKind::Rigid | ConnectorKind::Hinge | ConnectorKind::Slider | ConnectorKind::Cylindrical => false,
        ConnectorKind::Planar => values_anisotropic_23(c.stiffness) || values_anisotropic_23(c.damping),
        ConnectorKind::Spherical => values_anisotropic_rot(c.stiffness) || values_anisotropic_rot(c.damping),
        ConnectorKind::Bushing => {
            values_anisotropic_trans(c.stiffness)
                || values_anisotropic_rot(c.stiffness)
                || values_anisotropic_trans(c.damping)
                || values_anisotropic_rot(c.damping)
        }
    }
}

fn connector_needs_primary_axis(c: &Connector) -> bool {
    c.axis.is_some() || matches!(c.kind, ConnectorKind::Hinge | ConnectorKind::Slider | ConnectorKind::Cylindrical | ConnectorKind::Planar)
}

/// Rotate a connector's `(axis, axis2)` rigidly by the 3×3 rotation part of `delta`. Pure
/// translations return `(c.axis, c.axis2)` unchanged bit-for-bit.
pub fn rotate_connector_axes(c: &Connector, delta: &[f64; 16]) -> Result<(Option<[f64; 3]>, Option<[f64; 3]>)> {
    if is_identity_rotation(delta) {
        return Ok((c.axis, c.axis2));
    }
    if connector_needs_full_frame(c) {
        let (a1, a2) = match (c.axis, c.axis2) {
            (Some(a1), Some(a2)) => (a1, a2),
            _ => {
                let frame = c.frame()?;
                (frame[0], frame[1])
            }
        };
        return Ok((Some(transform_vector_with(delta, a1)), Some(transform_vector_with(delta, a2))));
    }
    if connector_needs_primary_axis(c) {
        let a1 = c.axis.unwrap_or([1.0, 0.0, 0.0]);
        return Ok((Some(transform_vector_with(delta, a1)), None));
    }
    Ok((None, None))
}

/// Project a slightly drifted composed rotation back onto `SO(3)` when `check_rigid_transform`
/// would reject accumulated rounding; exact matrices stay untouched.
fn orthonormalize_if_needed(t: &mut [f64; 16]) -> Result<()> {
    if check_rigid_transform(t).is_ok() {
        return Ok(());
    }
    if !t.iter().all(|v| v.is_finite()) {
        return Err(Error::Invalid("transform contains non-finite numbers".into()));
    }
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let norm = |a: [f64; 3]| libm::sqrt(dot(a, a));
    let x = [t[0], t[4], t[8]];
    let nx = norm(x);
    if !(nx > 0.0 && nx.is_finite()) {
        return Err(Error::Invalid("transform rotation is degenerate".into()));
    }
    let x = x.map(|c| c / nx);
    let y_raw = [t[1], t[5], t[9]];
    let dxy = dot(x, y_raw);
    let y = [y_raw[0] - dxy * x[0], y_raw[1] - dxy * x[1], y_raw[2] - dxy * x[2]];
    let ny = norm(y);
    if !(ny > 0.0 && ny.is_finite()) {
        return Err(Error::Invalid("transform rotation is degenerate".into()));
    }
    let y = y.map(|c| c / ny);
    let z = [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]];
    if dot(z, [t[2], t[6], t[10]]) <= 0.0 {
        return Err(Error::Invalid("transform must be a proper rigid rotation and translation".into()));
    }
    t[0] = x[0];
    t[4] = x[1];
    t[8] = x[2];
    t[1] = y[0];
    t[5] = y[1];
    t[9] = y[2];
    t[2] = z[0];
    t[6] = z[1];
    t[10] = z[2];
    t[12] = 0.0;
    t[13] = 0.0;
    t[14] = 0.0;
    t[15] = 1.0;
    check_rigid_transform(t).map_err(|why| Error::Invalid(why.into()))
}

/// How to move a part or sub-assembly instance ([`Model::move_instance`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum InstanceMove {
    /// Translate and/or rotate about `axis` through `origin` by `angle_rad`, relative to the
    /// instance's current placement (when `from_initial` is false) or its opened placement.
    Motion { translate: [f64; 3], origin: [f64; 3], axis: [f64; 3], angle_rad: f64, from_initial: bool },
    /// Place at an explicit 4×4 row-major rigid world transform.
    Transform([f64; 16]),
    /// Return the instance and its subtree to their opened placements.
    Reset,
}

/// A world-frame model item moved rigidly alongside its owning instance.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub enum MovedWorldItem {
    ReferencePoint(String),
    Section(String),
    ElementBeamOrientation(u32),
    Connector(String),
    PointMass(String),
    InitialStress { field: String, instance_id: String },
    BoundaryCondition(String),
    Load(String),
}

/// What [`Model::move_instance`] updated.
#[derive(Debug, Clone, PartialEq)]
pub struct MovedInstance {
    pub id: String,
    pub name: String,
    pub path: String,
    pub moved_instances: Vec<String>,
    pub moved_bodies: Vec<String>,
    pub moved_nodes: usize,
    pub moved_world_items: Vec<(MovedWorldItem, String)>,
    /// Node labels rotated per `(initial_field_name, instance_id)` so callers can capture exact
    /// pre-move base stress tensors per moved instance.
    pub moved_stress_nodes: BTreeMap<(String, String), Vec<u32>>,
    pub changed: bool,
    pub previous_transform: [f64; 16],
    pub transform: [f64; 16],
}

fn is_identity_rotation(t: &[f64; 16]) -> bool {
    t[0] == 1.0 && t[1] == 0.0 && t[2] == 0.0 && t[4] == 0.0 && t[5] == 1.0 && t[6] == 0.0 && t[8] == 0.0 && t[9] == 0.0 && t[10] == 1.0
}

fn deltas_match(a: &[f64; 16], b: &[f64; 16]) -> bool {
    if a == b {
        return true;
    }
    let rot_idx = [0, 1, 2, 4, 5, 6, 8, 9, 10];
    if rot_idx.iter().any(|&i| (a[i] - b[i]).abs() > ORTHO_TOL) {
        return false;
    }
    let trans_idx = [3, 7, 11];
    let scale = trans_idx.iter().fold(1.0_f64, |m, &i| m.max(a[i].abs()).max(b[i].abs()));
    trans_idx.iter().all(|&i| (a[i] - b[i]).abs() <= ORTHO_TOL * scale)
}

#[derive(Clone, Copy)]
enum MotionScope<'a> {
    Unmoved,
    Moved { instance_id: &'a str, delta: [f64; 16] },
    Mixed(&'static str),
}

fn merge_scope<'a>(acc: &mut Option<MotionScope<'a>>, next: MotionScope<'a>) {
    *acc = Some(match (*acc, next) {
        (None, x) => x,
        (Some(MotionScope::Mixed(why)), _) | (_, MotionScope::Mixed(why)) => MotionScope::Mixed(why),
        (Some(MotionScope::Unmoved), MotionScope::Unmoved) => MotionScope::Unmoved,
        (Some(MotionScope::Unmoved), MotionScope::Moved { .. }) | (Some(MotionScope::Moved { .. }), MotionScope::Unmoved) => {
            MotionScope::Mixed("spans both moved and unmoved geometry")
        }
        (Some(MotionScope::Moved { instance_id, delta: d1 }), MotionScope::Moved { delta: d2, .. }) => {
            if deltas_match(&d1, &d2) {
                MotionScope::Moved { instance_id, delta: d1 }
            } else {
                MotionScope::Mixed("spans moved bodies under different motions")
            }
        }
    });
}

/// Composed 3x3 rotation entries carry at most ~3 epsilon of rounding per product, over at most
/// 64 nested placements, and a squared norm or dot of two rows doubles it: 3 * 64 * 2.
const ORTHO_ULPS: f64 = 384.0;
const ORTHO_TOL: f64 = ORTHO_ULPS * f64::EPSILON;

/// Whether a 4x4 row-major placement `t` is a proper rigid transform: a bottom row of exactly
/// `[0, 0, 0, 1]` (placements are built with it and products keep it), an orthonormal rotation
/// within [`ORTHO_TOL`], and a positive determinant. Returns why not.
pub fn check_rigid_transform(t: &[f64; 16]) -> std::result::Result<(), &'static str> {
    if !t.iter().all(|v| v.is_finite()) {
        return Err("transform contains non-finite numbers");
    }
    if t[12] != 0.0 || t[13] != 0.0 || t[14] != 0.0 || t[15] != 1.0 {
        return Err("transform bottom row must be [0, 0, 0, 1]");
    }
    let x = [t[0], t[4], t[8]];
    let y = [t[1], t[5], t[9]];
    let z = [t[2], t[6], t[10]];
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let cross = [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]];
    if [x, y, z].iter().any(|v| (dot(*v, *v) - 1.0).abs() > ORTHO_TOL)
        || dot(x, y).abs() > ORTHO_TOL
        || dot(x, z).abs() > ORTHO_TOL
        || dot(y, z).abs() > ORTHO_TOL
        || dot(cross, z) <= 0.0
    {
        return Err("transform must be a proper rigid rotation and translation");
    }
    Ok(())
}

/// One placed part or sub-assembly instance in the model's geometry.
///
/// The rigid transform is a 4×4 row-major matrix in SI metres:
/// `[r00, r01, r02, tx, r10, r11, r12, ty, r20, r21, r22, tz, 0.0, 0.0, 0.0, 1.0]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PartInstance {
    /// Unique stable identifier within the assembly (occurrence ID path joined by `/`).
    pub id: String,
    /// Occurrence ID path from the root.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub occurrence_path: Vec<u64>,
    /// Display name of this occurrence (e.g. `"Block:1"`).
    pub name: String,
    /// Hierarchical display path from the root (e.g. `"SubAsm:1/Block:2"`).
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub path: String,
    /// Component or source part definition name.
    pub component: String,
    /// Parent instance `id` (`None` for top-level occurrences).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub parent: Option<String>,
    /// Rigid placement transform in world coordinates (4×4 row-major, translations in metres).
    pub transform: [f64; 16],
    /// Rigid placement as opened from the design (`None` when not moved from it).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial_transform: Option<[f64; 16]>,
    /// Body names in the geometry/mesh belonging to this instance.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub bodies: Vec<String>,
    /// Whether this instance is visible in the source design.
    #[serde(default = "default_true", skip_serializing_if = "is_true")]
    pub visible: bool,
    /// Whether this instance is suppressed in the source design.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub suppressed: bool,
}

impl PartInstance {
    /// Identity placement transform.
    pub const IDENTITY_TRANSFORM: [f64; 16] = [1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0];

    /// World origin `[tx, ty, tz]` in SI metres (or the model's current unit frame).
    pub fn origin(&self) -> [f64; 3] {
        [self.transform[3], self.transform[7], self.transform[11]]
    }

    /// Local unit axes `[x_axis, y_axis, z_axis]` in world coordinates.
    pub fn axes(&self) -> [[f64; 3]; 3] {
        [
            [self.transform[0], self.transform[4], self.transform[8]],
            [self.transform[1], self.transform[5], self.transform[9]],
            [self.transform[2], self.transform[6], self.transform[10]],
        ]
    }

    /// Map a local point into world coordinates.
    pub fn transform_point(&self, p: [f64; 3]) -> [f64; 3] {
        let t = &self.transform;
        [
            t[0] * p[0] + t[1] * p[1] + t[2] * p[2] + t[3],
            t[4] * p[0] + t[5] * p[1] + t[6] * p[2] + t[7],
            t[8] * p[0] + t[9] * p[1] + t[10] * p[2] + t[11],
        ]
    }

    /// Validate identifiers, body names, and rigidness of [`Self::transform`].
    pub fn check(&self) -> Result<()> {
        check_text("instance id", &self.id, false)?;
        check_text("instance name", &self.name, false)?;
        check_text("instance path", &self.path, true)?;
        check_text("instance component", &self.component, false)?;
        if let Some(p) = &self.parent {
            check_text("instance parent", p, false)?;
            if p == &self.id {
                return Err(Error::Invalid(format!("instance `{}` cannot be its own parent", self.id)));
            }
        }
        for b in &self.bodies {
            check_text("instance body", b, false)?;
        }
        if !self.transform.iter().all(|v| v.is_finite()) {
            return Err(Error::Invalid(format!("instance `{}` transform contains non-finite numbers", self.id)));
        }
        for v in self.origin() {
            if v.abs() > MAX_COORD {
                return Err(Error::Invalid(format!("instance `{}` translation {v} exceeds coordinate limit", self.id)));
            }
        }
        check_rigid_transform(&self.transform).map_err(|why| Error::Invalid(format!("instance `{}` {why}", self.id)))?;
        if let Some(init) = &self.initial_transform {
            if !init.iter().all(|v| v.is_finite()) {
                return Err(Error::Invalid(format!("instance `{}` initial transform contains non-finite numbers", self.id)));
            }
            for v in [init[3], init[7], init[11]] {
                if v.abs() > MAX_COORD {
                    return Err(Error::Invalid(format!("instance `{}` initial translation {v} exceeds coordinate limit", self.id)));
                }
            }
            check_rigid_transform(init).map_err(|why| Error::Invalid(format!("instance `{}` initial {why}", self.id)))?;
        }
        Ok(())
    }
}

impl Model {
    /// All part and sub-assembly instances stored on the model.
    pub fn instances(&self) -> &[PartInstance] {
        &self.instances
    }

    /// Look up an instance by unique [`PartInstance::id`], else unique [`PartInstance::path`],
    /// else unique [`PartInstance::name`].
    pub fn instance(&self, key: &str) -> Option<&PartInstance> {
        if let Some(inst) = self.instances.iter().find(|i| i.id == key) {
            return Some(inst);
        }
        let mut by_path = self.instances.iter().filter(|i| i.path == key);
        if let (Some(first), None) = (by_path.next(), by_path.next()) {
            return Some(first);
        }
        let mut by_name = self.instances.iter().filter(|i| i.name == key);
        match (by_name.next(), by_name.next()) {
            (Some(first), None) => Some(first),
            _ => None,
        }
    }

    /// The instance whose [`PartInstance::bodies`] lists `body`.
    pub fn instance_of_body(&self, body: &str) -> Option<&PartInstance> {
        self.instances.iter().find(|i| i.bodies.iter().any(|b| b == body))
    }

    fn hierarchy_index(&self) -> (HashMap<&str, usize>, Vec<Option<usize>>, Vec<Vec<usize>>) {
        let id_to_idx: HashMap<&str, usize> = self.instances.iter().enumerate().map(|(i, inst)| (inst.id.as_str(), i)).collect();
        let mut parents = vec![None; self.instances.len()];
        let mut children = vec![Vec::new(); self.instances.len()];
        for (i, inst) in self.instances.iter().enumerate() {
            if let Some(p) = inst.parent.as_deref()
                && let Some(&parent_idx) = id_to_idx.get(p)
            {
                parents[i] = Some(parent_idx);
                children[parent_idx].push(i);
            }
        }
        (id_to_idx, parents, children)
    }

    fn effective_suppressed(&self, parents: &[Option<usize>]) -> Vec<bool> {
        let mut memo: Vec<Option<bool>> = vec![None; self.instances.len()];
        for i in 0..self.instances.len() {
            if memo[i].is_some() {
                continue;
            }
            let mut chain = Vec::new();
            let mut cur = Some(i);
            let mut sup = false;
            let mut steps = 0usize;
            while let Some(idx) = cur {
                if let Some(known) = memo[idx] {
                    sup = known;
                    break;
                }
                chain.push(idx);
                if self.instances[idx].suppressed {
                    sup = true;
                    break;
                }
                steps += 1;
                if steps > self.instances.len() {
                    break;
                }
                cur = parents[idx];
            }
            for &node in &chain {
                memo[node] = Some(sup);
            }
        }
        memo.into_iter().map(|v| v.unwrap_or(false)).collect()
    }

    fn select_active_bodies(&self, root_indices: &[usize], include_children: bool, include_hidden: bool) -> (Vec<String>, Vec<String>) {
        let (_, parents, children) = self.hierarchy_index();
        let suppressed = self.effective_suppressed(&parents);
        let mut selected = vec![false; self.instances.len()];
        let mut stack: Vec<usize> = root_indices.iter().copied().filter(|&i| !suppressed[i]).collect();
        while let Some(idx) = stack.pop() {
            if selected[idx] || suppressed[idx] {
                continue;
            }
            selected[idx] = true;
            if include_children {
                stack.extend(children[idx].iter().copied().filter(|&c| !suppressed[c]));
            }
        }
        let mut matched_ids = Vec::new();
        let mut bodies = Vec::new();
        let mut seen = BTreeSet::new();
        for (i, inst) in self.instances.iter().enumerate() {
            if !selected[i] || (!include_hidden && !inst.visible) {
                continue;
            }
            matched_ids.push(inst.id.clone());
            for b in &inst.bodies {
                if seen.insert(b.as_str()) {
                    bodies.push(b.clone());
                }
            }
        }
        (matched_ids, bodies)
    }

    /// `id` and all descendant instances in its sub-assembly subtree.
    pub fn instance_subtree(&self, id: &str) -> Vec<&PartInstance> {
        let (id_to_idx, _, children) = self.hierarchy_index();
        let Some(&root_idx) = id_to_idx.get(id) else {
            return Vec::new();
        };
        let mut selected = vec![false; self.instances.len()];
        let mut stack = vec![root_idx];
        while let Some(idx) = stack.pop() {
            if selected[idx] {
                continue;
            }
            selected[idx] = true;
            stack.extend(children[idx].iter().copied());
        }
        self.instances.iter().enumerate().filter(|(i, _)| selected[*i]).map(|(_, inst)| inst).collect()
    }

    /// Replace the model's instance metadata after validating IDs, transforms and parent links.
    pub fn set_instances(&mut self, instances: Vec<PartInstance>) -> Result<()> {
        if instances.len() > MAX_DEFINITIONS {
            return Err(Error::Limit(format!("a model holds at most {MAX_DEFINITIONS} instances")));
        }
        let mut id_to_idx = HashMap::with_capacity(instances.len());
        let mut body_owner: HashMap<&str, &str> = HashMap::new();
        for (i, inst) in instances.iter().enumerate() {
            inst.check()?;
            if id_to_idx.insert(inst.id.as_str(), i).is_some() {
                return Err(Error::Invalid(format!("duplicate instance id `{}`", inst.id)));
            }
            for body in &inst.bodies {
                if let Some(other) = body_owner.insert(body.as_str(), inst.id.as_str())
                    && other != inst.id
                {
                    return Err(Error::Invalid(format!("body `{body}` is owned by both instance `{other}` and `{}`", inst.id)));
                }
            }
        }
        let mut parents = Vec::with_capacity(instances.len());
        for inst in &instances {
            let parent_idx = match inst.parent.as_deref() {
                None => None,
                Some(p) => {
                    let &idx = id_to_idx.get(p).ok_or_else(|| Error::NotFound(format!("parent instance `{p}` for `{}`", inst.id)))?;
                    Some(idx)
                }
            };
            parents.push(parent_idx);
        }
        // Reject any cycle in parent links in O(N) using 0 = unvisited, 1 = visiting, 2 = clean.
        let mut state = vec![0u8; instances.len()];
        let mut trail = Vec::new();
        for start in 0..instances.len() {
            if state[start] != 0 {
                continue;
            }
            trail.clear();
            let mut cur = Some(start);
            while let Some(idx) = cur {
                match state[idx] {
                    2 => break,
                    1 => return Err(Error::Invalid(format!("instance `{}` has a cyclic parent chain", instances[idx].id))),
                    _ => {
                        state[idx] = 1;
                        trail.push(idx);
                        cur = parents[idx];
                    }
                }
            }
            for &idx in &trail {
                state[idx] = 2;
            }
        }
        // Enforce suppression inheritance: an active child cannot sit under a suppressed parent.
        for (i, inst) in instances.iter().enumerate() {
            if !inst.suppressed
                && let Some(p) = parents[i]
                && instances[p].suppressed
            {
                return Err(Error::Invalid(format!("instance `{}` cannot be active while its parent `{}` is suppressed", inst.id, instances[p].id)));
            }
        }
        self.instances = instances;
        Ok(())
    }

    /// Rename the display name of instance `key` (id, path or unique name) to `to`, and the
    /// hierarchical `path` of it and its descendants (by parent links: another instance with the
    /// same path keeps its own). The id never changes. Refuses a name another instance already
    /// has; the model is unchanged on error.
    pub fn rename_instance(&mut self, key: &str, to: &str) -> Result<()> {
        check_text("instance name", to, false)?;
        if to.contains('/') {
            return Err(Error::Invalid("an instance name cannot contain `/`".into()));
        }
        let target = self.instance(key).ok_or_else(|| Error::NotFound(format!("instance `{key}`")))?;
        let (id, old_name, old_path) = (target.id.clone(), target.name.clone(), target.path.clone());
        if self.instances.iter().any(|i| i.id != id && i.name == to) {
            return Err(Error::Invalid(format!("an instance named `{to}` already exists")));
        }
        let new_path = old_path.strip_suffix(old_name.as_str()).map(|prefix| format!("{prefix}{to}"));
        let subtree: BTreeSet<&str> = self.instance_subtree(&id).into_iter().map(|i| i.id.as_str()).collect();
        let mut next = self.instances.clone();
        for inst in next.iter_mut().filter(|i| subtree.contains(i.id.as_str())) {
            if inst.id == id {
                inst.name = to.to_string();
            }
            let Some(new_path) = &new_path else { continue };
            if inst.path == old_path {
                inst.path = new_path.clone();
            } else if let Some(rest) = inst.path.strip_prefix(old_path.as_str()).and_then(|r| r.strip_prefix('/')) {
                inst.path = format!("{new_path}/{rest}");
            }
        }
        for inst in &next {
            inst.check()?;
        }
        self.instances = next;
        Ok(())
    }

    /// Rename component `from` to `to` on every instance placed from it. Refuses a component
    /// name other instances already use; the model is unchanged on error.
    pub fn rename_component(&mut self, from: &str, to: &str) -> Result<()> {
        check_text("component name", to, false)?;
        if !self.instances.iter().any(|i| i.component == from) {
            return Err(Error::NotFound(format!("component `{from}`")));
        }
        if from != to && self.instances.iter().any(|i| i.component == to) {
            return Err(Error::Invalid(format!("a component named `{to}` already exists")));
        }
        for inst in &mut self.instances {
            if inst.component == from {
                inst.component = to.to_string();
            }
        }
        Ok(())
    }

    /// Build a geometry [`Set`] selecting the active bodies of instance `key` (and its descendants
    /// when `include_children` is true). Returns `(matched_instance_ids, body_names, set)`.
    pub fn body_set_for_instance(&self, key: &str, include_children: bool, include_hidden: bool) -> Result<(Vec<String>, Vec<String>, Set)> {
        let root = self.instance(key).ok_or_else(|| Error::NotFound(format!("instance `{key}`")))?;
        let root_idx = self.instances.iter().position(|i| i.id == root.id).ok_or_else(|| Error::NotFound(format!("instance `{key}`")))?;
        let (matched_ids, bodies) = self.select_active_bodies(&[root_idx], include_children, include_hidden);
        if bodies.is_empty() {
            return Err(Error::Invalid(format!("instance `{}` has no active visible bodies", root.path)));
        }
        let refs = bodies.iter().map(|b| GeometryRef::body(b.as_str())).collect::<Result<Vec<_>>>()?;
        Ok((matched_ids, bodies, Set::of_geometry(refs)))
    }

    /// Build a geometry [`Set`] selecting the active bodies of every instance of `component`
    /// (and their descendants when `include_children` is true).
    pub fn body_set_for_component(&self, component: &str, include_children: bool, include_hidden: bool) -> Result<(Vec<String>, Vec<String>, Set)> {
        let root_indices: Vec<usize> = self.instances.iter().enumerate().filter(|(_, i)| i.component == component).map(|(idx, _)| idx).collect();
        if root_indices.is_empty() {
            return Err(Error::NotFound(format!("component `{component}`")));
        }
        let (matched_ids, bodies) = self.select_active_bodies(&root_indices, include_children, include_hidden);
        if bodies.is_empty() {
            return Err(Error::Invalid(format!("component `{component}` has no active visible bodies")));
        }
        let refs = bodies.iter().map(|b| GeometryRef::body(b.as_str())).collect::<Result<Vec<_>>>()?;
        Ok((matched_ids, bodies, Set::of_geometry(refs)))
    }

    /// Move `key` (by id, path or unique name) and its descendant subtree rigidly according to
    /// `spec`, updating instance world transforms and any unshared mesh nodes of their bodies.
    pub fn move_instance(&mut self, key: &str, spec: InstanceMove) -> Result<MovedInstance> {
        let root = self.instance(key).ok_or_else(|| Error::NotFound(format!("instance `{key}`")))?;
        let root_id = root.id.clone();
        let root_name = root.name.clone();
        let root_path = root.path.clone();
        let root_current = root.transform;
        let root_initial = root.initial_transform.unwrap_or(root_current);

        let subtree: Vec<String> = self.instance_subtree(&root_id).into_iter().map(|i| i.id.clone()).collect();
        let subtree_set: BTreeSet<&str> = subtree.iter().map(String::as_str).collect();

        // Compute the target world transform per instance in the subtree before mutating anything.
        let (from_initial, motion_or_delta) = match spec {
            InstanceMove::Reset => (true, None),
            InstanceMove::Transform(target) => {
                if !target.iter().all(|v| v.is_finite()) {
                    return Err(Error::Invalid("transform contains non-finite numbers".into()));
                }
                for v in [target[3], target[7], target[11]] {
                    if v.abs() > MAX_COORD {
                        return Err(Error::Invalid(format!("translation {v} exceeds coordinate limit")));
                    }
                }
                check_rigid_transform(&target).map_err(|why| Error::Invalid(why.into()))?;
                (false, Some((target, rigid_delta(&target, &root_current))))
            }
            InstanceMove::Motion { translate, origin, axis, angle_rad, from_initial } => {
                let motion = rigid_transform(translate, origin, axis, angle_rad)?;
                let base = if from_initial { root_initial } else { root_current };
                let mut target = compose_transform(&motion, &base);
                orthonormalize_if_needed(&mut target)?;
                for v in [target[3], target[7], target[11]] {
                    if v.abs() > MAX_COORD {
                        return Err(Error::Invalid(format!("translation {v} exceeds coordinate limit")));
                    }
                }
                (from_initial, Some((target, motion)))
            }
        };

        let mut next_instances = self.instances.clone();
        let mut instance_deltas: HashMap<String, [f64; 16]> = HashMap::new();
        let mut moved_bodies = Vec::new();
        let mut seen_bodies = BTreeSet::new();
        let mut root_next = root_current;

        for inst in &mut next_instances {
            if !subtree_set.contains(inst.id.as_str()) {
                continue;
            }
            let inst_prev = inst.transform;
            let inst_initial = inst.initial_transform.unwrap_or(inst_prev);
            let mut inst_next = match (&spec, &motion_or_delta) {
                (InstanceMove::Reset, _) => inst_initial,
                (InstanceMove::Transform(target), Some((_, delta))) => {
                    if inst.id == root_id {
                        *target
                    } else {
                        compose_transform(delta, &inst_prev)
                    }
                }
                (InstanceMove::Motion { .. }, Some((target, motion))) => {
                    if inst.id == root_id {
                        *target
                    } else if from_initial {
                        compose_transform(motion, &inst_initial)
                    } else {
                        compose_transform(motion, &inst_prev)
                    }
                }
                _ => inst_prev,
            };
            orthonormalize_if_needed(&mut inst_next)?;
            for v in [inst_next[3], inst_next[7], inst_next[11]] {
                if v.abs() > MAX_COORD {
                    return Err(Error::Invalid(format!("instance `{}` translation {v} exceeds coordinate limit", inst.path)));
                }
            }
            inst.transform = inst_next;
            inst.initial_transform = if inst_next == inst_initial { None } else { Some(inst_initial) };
            inst.check()?;
            if inst.id == root_id {
                root_next = inst_next;
            }
            if inst_next != inst_prev {
                let delta = rigid_delta(&inst_next, &inst_prev);
                instance_deltas.insert(inst.id.clone(), delta);
            }
            for b in &inst.bodies {
                if seen_bodies.insert(b.clone()) {
                    moved_bodies.push(b.clone());
                }
            }
        }

        // Move exclusive mesh nodes and world-frame definitions belonging to the moved bodies.
        let mut node_updates: BTreeMap<u32, [f64; 3]> = BTreeMap::new();
        let mut beam_orientation_updates: Vec<(u32, [f64; 3], String)> = Vec::new();
        let mut rp_updates: Vec<(String, [f64; 3], String)> = Vec::new();
        let mut section_updates: Vec<(String, SectionKind, String)> = Vec::new();
        let mut connector_updates: Vec<(String, Option<[f64; 3]>, Option<[f64; 3]>, String)> = Vec::new();
        let mut mass_updates: Vec<(String, [f64; 6], String)> = Vec::new();
        let mut initial_stress_updates: BTreeMap<(String, String), Vec<(u32, [f64; 6])>> = BTreeMap::new();
        let mut bc_updates: Vec<(String, BoundaryCondition, String)> = Vec::new();
        let mut load_updates: Vec<(String, Load, String)> = Vec::new();

        let mut body_delta: HashMap<&str, (&str, [f64; 16])> = HashMap::new();
        for inst in &next_instances {
            if let Some(&delta) = instance_deltas.get(&inst.id) {
                for b in &inst.bodies {
                    body_delta.insert(b.as_str(), (inst.id.as_str(), delta));
                }
            }
        }

        if !body_delta.is_empty() {
            let c = self.classification();
            let mut body_of_tag: HashMap<u32, &str> = HashMap::new();
            for (t, r) in c.entities().iter().enumerate() {
                if let Ok(tag) = u32::try_from(t) {
                    body_of_tag.insert(tag, r.body.as_str());
                }
            }
            let mut node_owner: HashMap<u32, (&str, [f64; 16])> = HashMap::new();
            let mut unmoved_element_nodes: BTreeSet<u32> = BTreeSet::new();
            let collect_unmoved_nodes =
                self.sets.values().any(|s| !s.nodes.is_empty()) || self.initial_fields.values().any(|f| matches!(f, InitialField::Stress { .. }));

            if !self.elements.is_empty() {
                let mut moved_elements: BTreeSet<u32> = BTreeSet::new();
                for (&el_label, el) in &self.elements {
                    let body = c.elements().get(&el_label).and_then(|t| t.region).and_then(|r| body_of_tag.get(&r)).copied();
                    let Some(body) = body else { continue };
                    let Some(&(instance_id, delta)) = body_delta.get(body) else { continue };
                    moved_elements.insert(el_label);
                    if let Some(orientation) = el.beam_orientation {
                        let next_orientation = if is_identity_rotation(&delta) { orientation } else { transform_vector_with(&delta, orientation) };
                        if !next_orientation.iter().all(|v| v.is_finite()) || next_orientation == [0.0; 3] {
                            return Err(Error::Invalid(format!("element {el_label}: a beam orientation must be finite and nonzero")));
                        }
                        beam_orientation_updates.push((el_label, next_orientation, instance_id.to_string()));
                    }
                    for &n in &el.nodes {
                        if let Some((other_body, other_delta)) = node_owner.get(&n) {
                            let same = matches!(
                                (spec, from_initial),
                                (InstanceMove::Motion { from_initial: false, .. }, _) | (InstanceMove::Transform(_), _)
                            ) || deltas_match(other_delta, &delta);
                            if !same && !deltas_match(other_delta, &delta) {
                                return Err(Error::Invalid(format!(
                                    "cannot move instance `{root_path}`: body `{body}` shares mesh node {n} with `{other_body}` under a different motion"
                                )));
                            }
                        } else {
                            node_owner.insert(n, (body, delta));
                        }
                    }
                }
                for (&el_label, el) in &self.elements {
                    if moved_elements.contains(&el_label) {
                        continue;
                    }
                    let other_body = c.elements().get(&el_label).and_then(|t| t.region).and_then(|r| body_of_tag.get(&r)).copied();
                    for &n in &el.nodes {
                        if let Some((moved_body, _)) = node_owner.get(&n) {
                            let with = other_body.map_or_else(|| "an untagged element".to_string(), |b| format!("unmoved body `{b}`"));
                            return Err(Error::Invalid(format!(
                                "cannot move instance `{root_path}`: body `{moved_body}` shares mesh node {n} with {with}"
                            )));
                        }
                        if collect_unmoved_nodes {
                            unmoved_element_nodes.insert(n);
                        }
                    }
                }
                for (&n, &(_, delta)) in &node_owner {
                    if let Some(node) = self.nodes.get(&n) {
                        let mut xyz = transform_point_with(&delta, node.xyz);
                        if matches!(spec, InstanceMove::Reset) {
                            for c in &mut xyz {
                                if c.is_finite() && c.abs() > MAX_COORD && c.abs() <= MAX_COORD * (1.0 + ORTHO_TOL) {
                                    *c = MAX_COORD.copysign(*c);
                                }
                            }
                        }
                        check_coordinates(&xyz).map_err(|e| match e {
                            Error::Invalid(m) => Error::Invalid(format!("node {n}: {m}")),
                            e => e,
                        })?;
                        node_updates.insert(n, xyz);
                    }
                }
            }

            let element_body = |el_label: u32| -> Option<&str> {
                let tags = c.elements().get(&el_label)?;
                tags.region
                    .or_else(|| tags.faces.values().next().copied())
                    .or_else(|| tags.edges.values().next().copied())
                    .and_then(|r| body_of_tag.get(&r))
                    .copied()
            };
            let body_scope = |body: Option<&str>| -> MotionScope<'_> {
                match body.and_then(|b| body_delta.get(b)) {
                    Some(&(instance_id, delta)) => MotionScope::Moved { instance_id, delta },
                    None => MotionScope::Unmoved,
                }
            };
            let node_motion = |n: u32| -> MotionScope<'_> {
                if let Some(&(body, _)) = node_owner.get(&n) {
                    body_scope(Some(body))
                } else if unmoved_element_nodes.contains(&n) {
                    MotionScope::Unmoved
                } else {
                    let vertex_body = c.nodes().get(&n).and_then(|t| body_of_tag.get(t)).copied();
                    body_scope(vertex_body)
                }
            };
            let mut set_scopes: HashMap<&str, MotionScope<'_>> = HashMap::with_capacity(self.sets.len());
            let mut set_rotated_map: HashMap<&str, bool> = HashMap::with_capacity(self.sets.len());
            for (set_name, set) in &self.sets {
                let mut acc: Option<MotionScope<'_>> = None;
                let mut rotated = false;
                let mut observe = |scope| {
                    if let MotionScope::Moved { delta, .. } = scope
                        && !is_identity_rotation(&delta)
                    {
                        rotated = true;
                    }
                    merge_scope(&mut acc, scope);
                };
                for g in &set.geometry {
                    observe(body_scope(Some(g.body.as_str())));
                }
                for &el in &set.elements {
                    observe(body_scope(element_body(el)));
                }
                for f in &set.faces {
                    let body = c
                        .elements()
                        .get(&f.element)
                        .and_then(|t| t.faces.get(&f.face).or(t.region.as_ref()))
                        .and_then(|r| body_of_tag.get(r))
                        .copied();
                    observe(body_scope(body));
                }
                for e in &set.edges {
                    let body = c
                        .elements()
                        .get(&e.element)
                        .and_then(|t| t.edges.get(&e.edge).or(t.region.as_ref()))
                        .and_then(|r| body_of_tag.get(r))
                        .copied();
                    observe(body_scope(body));
                }
                for &n in &set.nodes {
                    observe(node_motion(n));
                }
                set_scopes.insert(set_name.as_str(), acc.unwrap_or(MotionScope::Unmoved));
                set_rotated_map.insert(set_name.as_str(), rotated);
            }
            let set_motion = |set_name: &str| set_scopes.get(set_name).copied().unwrap_or(MotionScope::Unmoved);
            let set_rotated = |set_name: &str| set_rotated_map.get(set_name).copied().unwrap_or(false);

            let mut rp_acc: HashMap<&str, Option<MotionScope<'_>>> = HashMap::new();
            for coupling in self.couplings.values() {
                merge_scope(rp_acc.entry(coupling.reference_point.as_str()).or_insert(None), set_motion(&coupling.set));
            }
            for section in self.sections.values() {
                if let Some(rp_name) = section.reference_point.as_deref() {
                    merge_scope(rp_acc.entry(rp_name).or_insert(None), set_motion(&section.set));
                }
            }
            let rp_motion = |rp_name: &str| rp_acc.get(rp_name).copied().flatten().unwrap_or(MotionScope::Unmoved);
            let target_motion = |target: &Target| match target {
                Target::Set(s) => set_motion(s),
                Target::ReferencePoint(r) => rp_motion(r),
            };

            for (name, cyc) in &self.cyclic_symmetries {
                if !matches!(set_motion(&cyc.low), MotionScope::Unmoved) || !matches!(set_motion(&cyc.high), MotionScope::Unmoved) {
                    return Err(Error::Invalid(format!("cannot move instance `{root_path}`: cyclic symmetry `{name}` references moved geometry")));
                }
            }

            for (name, sec) in &self.sections {
                if let Some(mat) = self.material(&sec.material)
                    && set_rotated(&sec.set)
                {
                    if mat.is_orthotropic() {
                        return Err(Error::Invalid(format!(
                            "cannot move instance `{root_path}`: section `{name}` uses orthotropic material `{}` whose material axes are fixed in global coordinates",
                            sec.material
                        )));
                    }
                    if mat.electromagnetic.as_ref().is_some_and(|em| em.magnetization != [0.0, 0.0]) {
                        return Err(Error::Invalid(format!(
                            "cannot move instance `{root_path}`: section `{name}` uses magnetized material `{}` whose magnetization vector is fixed in global axes",
                            sec.material
                        )));
                    }
                }
            }

            for (name, rp) in &self.reference_points {
                match rp_motion(name) {
                    MotionScope::Unmoved => {}
                    MotionScope::Moved { instance_id, delta } => {
                        let xyz = transform_point_with(&delta, rp.xyz);
                        check_coordinates(&xyz).map_err(|e| context("reference point", name, e))?;
                        rp_updates.push((name.clone(), xyz, instance_id.to_string()));
                    }
                    MotionScope::Mixed(why) => {
                        return Err(Error::Invalid(format!("cannot move instance `{root_path}`: reference point `{name}` {why}")));
                    }
                }
            }

            for (name, sec) in &self.sections {
                let SectionKind::Beam { profile, orientation } = sec.kind else {
                    continue;
                };
                match set_motion(&sec.set) {
                    MotionScope::Unmoved => {}
                    MotionScope::Moved { instance_id, delta } => {
                        let next_orientation = if is_identity_rotation(&delta) { orientation } else { transform_vector_with(&delta, orientation) };
                        let next_kind = SectionKind::Beam { profile, orientation: next_orientation };
                        next_kind.validate().map_err(|e| context("section", name, e))?;
                        section_updates.push((name.clone(), next_kind, instance_id.to_string()));
                    }
                    MotionScope::Mixed(why) => {
                        return Err(Error::Invalid(format!("cannot move instance `{root_path}`: beam section `{name}` {why}")));
                    }
                }
            }

            for (name, conn) in &self.connectors {
                let first_scope = target_motion(&conn.first);
                match &conn.second {
                    None => match first_scope {
                        MotionScope::Unmoved => {}
                        MotionScope::Moved { .. } => {
                            return Err(Error::Invalid(format!(
                                "cannot move instance `{root_path}`: grounded connector `{name}` acts on moved geometry"
                            )));
                        }
                        MotionScope::Mixed(why) => {
                            return Err(Error::Invalid(format!("cannot move instance `{root_path}`: connector `{name}` {why}")));
                        }
                    },
                    Some(second) => {
                        let second_scope = target_motion(second);
                        match (first_scope, second_scope) {
                            (MotionScope::Unmoved, MotionScope::Unmoved) => {}
                            (MotionScope::Moved { instance_id, delta: d1 }, MotionScope::Moved { delta: d2, .. }) => {
                                if !deltas_match(&d1, &d2) {
                                    return Err(Error::Invalid(format!(
                                        "cannot move instance `{root_path}`: connector `{name}` spans moved bodies under different motions"
                                    )));
                                }
                                let (next_axis, next_axis2) = rotate_connector_axes(conn, &d1).map_err(|e| context("connector", name, e))?;
                                let mut next_conn = conn.clone();
                                next_conn.axis = next_axis;
                                next_conn.axis2 = next_axis2;
                                next_conn.validate().map_err(|e| context("connector", name, e))?;
                                connector_updates.push((name.clone(), next_axis, next_axis2, instance_id.to_string()));
                            }
                            (MotionScope::Mixed(why), _) | (_, MotionScope::Mixed(why)) => {
                                return Err(Error::Invalid(format!("cannot move instance `{root_path}`: connector `{name}` {why}")));
                            }
                            (MotionScope::Moved { .. }, MotionScope::Unmoved) | (MotionScope::Unmoved, MotionScope::Moved { .. }) => {
                                return Err(Error::Invalid(format!(
                                    "cannot move instance `{root_path}`: connector `{name}` spans both moved and unmoved geometry"
                                )));
                            }
                        }
                    }
                }
            }

            for (name, pm) in &self.masses {
                let Some(inertia) = pm.inertia else {
                    continue;
                };
                match target_motion(&pm.target) {
                    MotionScope::Unmoved => {}
                    MotionScope::Moved { instance_id, delta } => {
                        let next_inertia = rotate_symmetric_tensor_with(&delta, inertia);
                        let mut next_pm = pm.clone();
                        next_pm.inertia = Some(next_inertia);
                        next_pm.validate().map_err(|e| context("point mass", name, e))?;
                        mass_updates.push((name.clone(), next_inertia, instance_id.to_string()));
                    }
                    MotionScope::Mixed(why) => {
                        return Err(Error::Invalid(format!("cannot move instance `{root_path}`: point mass `{name}` {why}")));
                    }
                }
            }

            for (name, field) in &self.initial_fields {
                let InitialField::Stress { values, .. } = field else {
                    continue;
                };
                for (&node, &sigma) in values {
                    match node_motion(node) {
                        MotionScope::Unmoved => {}
                        MotionScope::Moved { instance_id, delta } => {
                            let next_sigma = rotate_symmetric_tensor_with(&delta, sigma);
                            if !next_sigma.iter().all(|v| v.is_finite()) {
                                return Err(context("initial field", name, Error::Invalid(format!("node {node}: the stress must be finite"))));
                            }
                            initial_stress_updates.entry((name.clone(), instance_id.to_string())).or_default().push((node, next_sigma));
                        }
                        MotionScope::Mixed(why) => {
                            return Err(Error::Invalid(format!("cannot move instance `{root_path}`: initial field `{name}` {why}")));
                        }
                    }
                }
            }

            for (name, bc) in &self.boundary_conditions {
                match bc {
                    BoundaryCondition::Cylindrical { target, origin, axis, radial, axial, tangential } => match target_motion(target) {
                        MotionScope::Unmoved => {}
                        MotionScope::Moved { instance_id, delta } => {
                            let next_origin = transform_point_with(&delta, *origin);
                            check_coordinates(&next_origin).map_err(|e| context("boundary condition", name, e))?;
                            let next_axis = if is_identity_rotation(&delta) { *axis } else { transform_vector_with(&delta, *axis) };
                            let next_bc = BoundaryCondition::Cylindrical {
                                target: target.clone(),
                                origin: next_origin,
                                axis: next_axis,
                                radial: *radial,
                                axial: *axial,
                                tangential: *tangential,
                            };
                            next_bc.validate().map_err(|e| context("boundary condition", name, e))?;
                            bc_updates.push((name.clone(), next_bc, instance_id.to_string()));
                        }
                        MotionScope::Mixed(why) => {
                            return Err(Error::Invalid(format!("cannot move instance `{root_path}`: cylindrical boundary condition `{name}` {why}")));
                        }
                    },
                    BoundaryCondition::Symmetry { target, plane } => match target_motion(target) {
                        MotionScope::Unmoved => {}
                        MotionScope::Moved { instance_id, delta } => {
                            let next_plane = if is_identity_rotation(&delta) {
                                *plane
                            } else if let Some(n) = plane.unit_normal() {
                                Symmetry::from_normal(transform_vector_with(&delta, n)).unwrap_or(*plane)
                            } else {
                                *plane
                            };
                            let next_bc = BoundaryCondition::Symmetry { target: target.clone(), plane: next_plane };
                            next_bc.validate().map_err(|e| context("boundary condition", name, e))?;
                            bc_updates.push((name.clone(), next_bc, instance_id.to_string()));
                        }
                        MotionScope::Mixed(why) => {
                            return Err(Error::Invalid(format!("cannot move instance `{root_path}`: symmetry boundary condition `{name}` {why}")));
                        }
                    },
                    _ => {}
                }
            }

            for (name, load) in &self.loads {
                match load {
                    Load::BearingLoad { set, origin, axis, force } => match set_motion(set) {
                        MotionScope::Unmoved => {}
                        MotionScope::Moved { instance_id, delta } => {
                            let next_origin = transform_point_with(&delta, *origin);
                            check_coordinates(&next_origin).map_err(|e| context("load", name, e))?;
                            let next_axis = if is_identity_rotation(&delta) { *axis } else { transform_vector_with(&delta, *axis) };
                            let next_force = if is_identity_rotation(&delta) { *force } else { transform_vector_with(&delta, *force) };
                            let next_load = Load::BearingLoad { set: set.clone(), origin: next_origin, axis: next_axis, force: next_force };
                            next_load.validate().map_err(|e| context("load", name, e))?;
                            load_updates.push((name.clone(), next_load, instance_id.to_string()));
                        }
                        MotionScope::Mixed(why) => {
                            return Err(Error::Invalid(format!("cannot move instance `{root_path}`: bearing load `{name}` {why}")));
                        }
                    },
                    Load::RemoteLoad { set, point, force, moment } => match set_motion(set) {
                        MotionScope::Unmoved => {}
                        MotionScope::Moved { instance_id, delta } => {
                            let next_point = transform_point_with(&delta, *point);
                            check_coordinates(&next_point).map_err(|e| context("load", name, e))?;
                            let next_force = if is_identity_rotation(&delta) { *force } else { transform_vector_with(&delta, *force) };
                            let next_moment = if is_identity_rotation(&delta) { *moment } else { transform_vector_with(&delta, *moment) };
                            let next_load = Load::RemoteLoad { set: set.clone(), point: next_point, force: next_force, moment: next_moment };
                            next_load.validate().map_err(|e| context("load", name, e))?;
                            load_updates.push((name.clone(), next_load, instance_id.to_string()));
                        }
                        MotionScope::Mixed(why) => {
                            return Err(Error::Invalid(format!("cannot move instance `{root_path}`: remote load `{name}` {why}")));
                        }
                    },
                    Load::Centrifugal { set: Some(set), angular_velocity, point, axis } => match set_motion(set) {
                        MotionScope::Unmoved => {}
                        MotionScope::Moved { instance_id, delta } => {
                            let next_point = transform_point_with(&delta, *point);
                            check_coordinates(&next_point).map_err(|e| context("load", name, e))?;
                            let next_axis = if is_identity_rotation(&delta) { *axis } else { transform_vector_with(&delta, *axis) };
                            let next_load =
                                Load::Centrifugal { angular_velocity: *angular_velocity, point: next_point, axis: next_axis, set: Some(set.clone()) };
                            next_load.validate().map_err(|e| context("load", name, e))?;
                            load_updates.push((name.clone(), next_load, instance_id.to_string()));
                        }
                        MotionScope::Mixed(why) => {
                            return Err(Error::Invalid(format!("cannot move instance `{root_path}`: centrifugal load `{name}` {why}")));
                        }
                    },
                    _ => {}
                }
            }
        }

        let changed = next_instances != self.instances
            || !node_updates.is_empty()
            || !beam_orientation_updates.is_empty()
            || !rp_updates.is_empty()
            || !section_updates.is_empty()
            || !connector_updates.is_empty()
            || !mass_updates.is_empty()
            || !initial_stress_updates.is_empty()
            || !bc_updates.is_empty()
            || !load_updates.is_empty();
        let moved_nodes = node_updates.len();
        let mut moved_world_items = Vec::with_capacity(
            beam_orientation_updates.len()
                + rp_updates.len()
                + section_updates.len()
                + connector_updates.len()
                + mass_updates.len()
                + initial_stress_updates.len()
                + bc_updates.len()
                + load_updates.len(),
        );
        self.instances = next_instances;
        for (n, xyz) in node_updates {
            if let Some(node) = self.nodes.get_mut(&n) {
                node.xyz = xyz;
            }
        }
        for (el_label, orientation, instance_id) in beam_orientation_updates {
            if let Some(el) = self.elements.get_mut(&el_label) {
                el.beam_orientation = Some(orientation);
                moved_world_items.push((MovedWorldItem::ElementBeamOrientation(el_label), instance_id));
            }
        }
        for (name, xyz, instance_id) in rp_updates {
            if let Some(rp) = self.reference_points.get_mut(&name) {
                rp.xyz = xyz;
                moved_world_items.push((MovedWorldItem::ReferencePoint(name), instance_id));
            }
        }
        for (name, kind, instance_id) in section_updates {
            if let Some(sec) = self.sections.get_mut(&name) {
                sec.kind = kind;
                moved_world_items.push((MovedWorldItem::Section(name), instance_id));
            }
        }
        for (name, axis, axis2, instance_id) in connector_updates {
            if let Some(conn) = self.connectors.get_mut(&name) {
                conn.axis = axis;
                conn.axis2 = axis2;
                moved_world_items.push((MovedWorldItem::Connector(name), instance_id));
            }
        }
        for (name, inertia, instance_id) in mass_updates {
            if let Some(pm) = self.masses.get_mut(&name) {
                pm.inertia = Some(inertia);
                moved_world_items.push((MovedWorldItem::PointMass(name), instance_id));
            }
        }
        let mut moved_stress_nodes: BTreeMap<(String, String), Vec<u32>> = BTreeMap::new();
        for ((field_name, instance_id), updates) in initial_stress_updates {
            if let Some(InitialField::Stress { values, .. }) = self.initial_fields.get_mut(&field_name) {
                let mut nodes = Vec::with_capacity(updates.len());
                for (node, sigma) in updates {
                    if let Some(slot) = values.get_mut(&node) {
                        *slot = sigma;
                        nodes.push(node);
                    }
                }
                if !nodes.is_empty() {
                    moved_stress_nodes.insert((field_name.clone(), instance_id.clone()), nodes);
                    moved_world_items.push((MovedWorldItem::InitialStress { field: field_name, instance_id: instance_id.clone() }, instance_id));
                }
            }
        }
        for (name, bc, instance_id) in bc_updates {
            if let Some(slot) = self.boundary_conditions.get_mut(&name) {
                *slot = bc;
                moved_world_items.push((MovedWorldItem::BoundaryCondition(name), instance_id));
            }
        }
        for (name, load, instance_id) in load_updates {
            if let Some(slot) = self.loads.get_mut(&name) {
                *slot = load;
                moved_world_items.push((MovedWorldItem::Load(name), instance_id));
            }
        }

        Ok(MovedInstance {
            id: root_id,
            name: root_name,
            path: root_path,
            moved_instances: subtree,
            moved_bodies,
            moved_nodes,
            moved_world_items,
            moved_stress_nodes,
            changed,
            previous_transform: root_current,
            transform: root_next,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Material;
    use crate::units::Quantity as Q;

    fn rigid_x(tx: f64) -> [f64; 16] {
        [1.0, 0.0, 0.0, tx, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0]
    }

    fn inst(id: &str, name: &str, parent: Option<&str>, tx: f64, bodies: &[&str]) -> PartInstance {
        PartInstance {
            id: id.into(),
            occurrence_path: vec![1],
            name: name.into(),
            path: name.into(),
            component: "Block".into(),
            parent: parent.map(str::to_string),
            transform: rigid_x(tx),
            initial_transform: None,
            bodies: bodies.iter().map(|s| (*s).into()).collect(),
            visible: true,
            suppressed: false,
        }
    }

    #[test]
    fn part_instance_validates_rigid_transforms_and_hierarchy() {
        let mut m = Model::default();
        let parent = inst("1", "Sub:1", None, 0.1, &[]);
        let child = inst("1/2", "Pin:1", Some("1"), 0.2, &["P"]);
        m.set_instances(vec![parent, child]).unwrap();
        assert_eq!(m.instances().len(), 2);
        assert_eq!(m.instance("Pin:1").unwrap().id, "1/2");
        assert_eq!(m.instance_of_body("P").unwrap().id, "1/2");

        // Reject reflection (det < 0).
        let mut bad = inst("1", "Bad:1", None, 0.0, &["B"]);
        bad.transform[0] = -1.0;
        assert!(m.set_instances(vec![bad]).is_err());

        // Reject non-orthogonal transform.
        let mut shear = inst("1", "Shear:1", None, 0.0, &["B"]);
        shear.transform[1] = 0.5;
        assert!(m.set_instances(vec![shear]).is_err());

        // Reject duplicate ids, body ownership conflicts, missing parent, and cycles.
        assert!(m.set_instances(vec![inst("1", "A", None, 0.0, &[]), inst("1", "B", None, 0.0, &[])]).is_err());
        assert!(
            m.set_instances(vec![inst("1", "A", None, 0.0, &["shared"]), inst("2", "B", None, 0.1, &["shared"])]).is_err(),
            "body claimed by two distinct instances must be rejected"
        );
        assert!(m.set_instances(vec![inst("1", "A", Some("99"), 0.0, &[])]).is_err());
        assert!(
            m.set_instances(vec![inst("1", "A", Some("2"), 0.0, &[]), inst("2", "B", Some("1"), 0.0, &[])]).is_err(),
            "parent cycle must be rejected"
        );
        assert!(
            m.set_instances(vec![inst("1", "A", Some("3"), 0.0, &[]), inst("2", "B", Some("1"), 0.0, &[]), inst("3", "C", Some("2"), 0.0, &[])])
                .is_err(),
            "3-node parent cycle must be rejected"
        );

        // Shared clean ancestors (multi-branch tree) validate and preserve subtree queries.
        let root = inst("r", "Root:1", None, 0.0, &[]);
        let b1 = inst("r/1", "B1:1", Some("r"), 0.1, &["B1"]);
        let b2 = inst("r/2", "B2:1", Some("r"), 0.2, &[]);
        let leaf = inst("r/2/1", "Leaf:1", Some("r/2"), 0.3, &["L"]);
        m.set_instances(vec![root, b1, b2, leaf]).unwrap();
        let sub_ids: Vec<&str> = m.instance_subtree("r/2").into_iter().map(|i| i.id.as_str()).collect();
        assert_eq!(sub_ids, vec!["r/2", "r/2/1"]);
    }

    /// Two instances saved with one path: a rename by id renames that instance's path only.
    #[test]
    fn a_rename_by_id_leaves_another_instance_on_the_same_path() {
        let mut m = Model::default();
        m.set_instances(vec![inst("1/2", "Jaw:1", None, 0.0, &["J1"]), inst("1/3", "Jaw:1", None, 0.1, &["J2"])]).unwrap();
        m.rename_instance("1/2", "Left").unwrap();
        let paths: Vec<(&str, &str)> = m.instances().iter().map(|i| (i.id.as_str(), i.path.as_str())).collect();
        assert_eq!(paths, vec![("1/2", "Left"), ("1/3", "Jaw:1")]);
    }

    /// The bottom row is exact, and rotation rounding of a deep placement chain stays accepted while a 1e-9 drift does not.
    #[test]
    fn rigid_check_takes_the_bottom_row_exactly_and_rounding_of_composed_rotations() {
        let mut off = rigid_x(0.0);
        off[15] = 1.0 + f64::EPSILON;
        assert!(check_rigid_transform(&off).is_err());
        off[15] = 1.0;
        off[12] = 1e-12;
        assert!(check_rigid_transform(&off).is_err());

        // 64 compositions of a 0.1 rad turn about z, as a placement chain builds it.
        let (c, s) = (0.1f64.cos(), 0.1f64.sin());
        let step = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
        let mut acc = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        for _ in 0..64 {
            let mut next = [[0.0; 3]; 3];
            for (i, row) in next.iter_mut().enumerate() {
                for (j, v) in row.iter_mut().enumerate() {
                    *v = (0..3).map(|k| acc[i][k] * step[k][j]).sum();
                }
            }
            acc = next;
        }
        let t =
            [acc[0][0], acc[0][1], acc[0][2], 0.0, acc[1][0], acc[1][1], acc[1][2], 0.0, acc[2][0], acc[2][1], acc[2][2], 0.0, 0.0, 0.0, 0.0, 1.0];
        assert!(check_rigid_transform(&t).is_ok());
        let mut drift = t;
        drift[0] += 1e-9;
        assert!(check_rigid_transform(&drift).is_err());
    }

    #[test]
    fn suppression_inherits_across_hierarchy_validation_and_selection() {
        let mut m = Model::default();
        let mut parent = inst("1", "Sub:1", None, 0.0, &[]);
        parent.suppressed = true;
        let active_child = inst("1/1", "Pin:1", Some("1"), 0.01, &["P1"]);
        assert!(m.set_instances(vec![parent.clone(), active_child]).is_err(), "active child under suppressed parent must fail validation");

        let mut suppressed_child = inst("1/1", "Pin:1", Some("1"), 0.01, &["P1"]);
        suppressed_child.suppressed = true;
        let active_grandchild = inst("1/1/1", "Bolt:1", Some("1/1"), 0.02, &["B1"]);
        assert!(
            m.set_instances(vec![parent.clone(), suppressed_child.clone(), active_grandchild]).is_err(),
            "active grandchild under suppressed subtree must fail validation"
        );

        let mut suppressed_grandchild = inst("1/1/1", "Bolt:1", Some("1/1"), 0.02, &["B1"]);
        suppressed_grandchild.suppressed = true;
        m.set_instances(vec![parent, suppressed_child, suppressed_grandchild]).unwrap();
        assert!(m.body_set_for_instance("1", true, true).is_err());
        assert!(m.body_set_for_instance("1/1/1", false, true).is_err());
        assert!(m.body_set_for_component("Block", true, true).is_err());
    }

    #[test]
    fn model_backward_compatible_without_instances_and_converts_lengths() {
        // Older model JSON without `instances` deserializes cleanly.
        let old_json = serde_json::json!({
            "display_units": "mm-t-s-N-MPa",
            "sets": {},
            "materials": {},
            "sections": {},
            "reference_points": {},
            "couplings": {},
            "boundary_conditions": {},
            "loads": {},
            "steps": []
        });
        let m: Model = serde_json::from_value(old_json).unwrap();
        assert!(m.instances().is_empty());
        // Serializing an empty-instances model omits `instances` to preserve existing files.
        let saved = serde_json::to_value(m.without_mesh()).unwrap();
        assert!(saved.get("instances").is_none());

        // Model with instances converts translations in metres <-> mm cleanly.
        let mut with = Model::default();
        with.set_instances(vec![inst("1", "Block:1", None, 0.125, &["B"])]).unwrap();
        let mm = with.converted(&|q, v| Some(if q == Q::Length { v * 1000.0 } else { v })).unwrap();
        assert!((mm.instances()[0].origin()[0] - 125.0).abs() < 1e-12);
        let back = mm.from_converted(&mm, &with, &|q, v| Some(if q == Q::Length { v / 1000.0 } else { v })).unwrap();
        assert_eq!(back.instances(), with.instances());

        let roundtrip: Model = serde_json::from_value(serde_json::to_value(&with).unwrap()).unwrap();
        assert_eq!(roundtrip.instances(), with.instances());
    }

    #[test]
    fn body_set_for_instance_respects_children_visibility_and_suppression() {
        let mut m = Model::default();
        let sub = inst("1", "Sub:1", None, 0.0, &[]);
        let p1 = inst("1/1", "Pin:1", Some("1"), 0.01, &["P1"]);
        let mut p2 = inst("1/2", "Pin:2", Some("1"), 0.02, &["P2"]);
        p2.visible = false;
        let mut p3 = inst("1/3", "Pin:3", Some("1"), 0.03, &["P3"]);
        p3.suppressed = true;
        m.set_instances(vec![sub, p1, p2, p3]).unwrap();

        let (ids, bodies, set) = m.body_set_for_instance("Sub:1", true, false).unwrap();
        assert_eq!(ids, vec!["1", "1/1"]);
        assert_eq!(bodies, vec!["P1"]);
        assert_eq!(set.geometry, vec![GeometryRef::body("P1").unwrap()]);

        let (_, bodies_vis, _) = m.body_set_for_instance("Sub:1", true, true).unwrap();
        assert_eq!(bodies_vis, vec!["P1", "P2"]);

        assert!(m.body_set_for_instance("1/3", false, true).is_err());
    }

    #[test]
    fn move_instance_updates_subtree_transforms_and_exclusive_mesh_nodes() {
        let mut m = Model::default();
        let sub = inst("1", "Sub:1", None, 0.0, &[]);
        let arm = inst("1/1", "Arm:1", Some("1"), 0.1, &["Arm"]);
        let base = inst("2", "Base:1", None, 0.0, &["Base"]);
        m.set_instances(vec![sub, arm, base]).unwrap();

        for (i, xyz) in [
            (1, [0.1, 0.0, 0.0]),
            (2, [0.2, 0.0, 0.0]),
            (3, [0.1, 0.1, 0.0]),
            (4, [0.1, 0.0, 0.1]),
            (5, [0.0, 0.0, 0.0]),
            (6, [0.05, 0.0, 0.0]),
            (7, [0.0, 0.05, 0.0]),
            (8, [0.0, 0.0, 0.05]),
        ] {
            m.set_node(i, xyz).unwrap();
        }
        m.set_element(1, crate::ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
        m.set_element(2, crate::ElementKind::Tet4, vec![5, 6, 7, 8]).unwrap();
        let t_arm = m.geometry_tag(&GeometryRef::body("Arm").unwrap()).unwrap();
        let t_base = m.geometry_tag(&GeometryRef::body("Base").unwrap()).unwrap();
        m.tag_element(1, t_arm).unwrap();
        m.tag_element(2, t_base).unwrap();

        let moved = m
            .move_instance(
                "Sub:1",
                InstanceMove::Motion {
                    translate: [0.0, 0.0, 0.05],
                    origin: [0.0, 0.0, 0.0],
                    axis: [0.0, 0.0, 1.0],
                    angle_rad: std::f64::consts::FRAC_PI_2,
                    from_initial: false,
                },
            )
            .unwrap();
        assert!(moved.changed);
        assert_eq!(moved.moved_instances, vec!["1", "1/1"]);
        assert_eq!(moved.moved_bodies, vec!["Arm"]);
        assert_eq!(moved.moved_nodes, 4);

        let arm_after = m.instance("1/1").unwrap();
        assert!(arm_after.initial_transform.is_some());
        assert!((arm_after.origin()[0]).abs() < 1e-12);
        assert!((arm_after.origin()[1] - 0.1).abs() < 1e-12);
        assert!((arm_after.origin()[2] - 0.05).abs() < 1e-12);
        assert!((m.node(1).unwrap().xyz[1] - 0.1).abs() < 1e-12);
        assert!((m.node(1).unwrap().xyz[2] - 0.05).abs() < 1e-12);
        // Unmoved body nodes stay untouched.
        assert_eq!(m.node(5).unwrap().xyz, [0.0, 0.0, 0.0]);
        assert_eq!(m.node(6).unwrap().xyz, [0.05, 0.0, 0.0]);

        // Reset restores initial transform and clears initial_transform.
        let reset = m.move_instance("Sub:1", InstanceMove::Reset).unwrap();
        assert!(reset.changed);
        assert_eq!(m.instance("1").unwrap().initial_transform, None);
        assert_eq!(m.instance("1/1").unwrap().initial_transform, None);
        assert!((m.instance("1/1").unwrap().origin()[0] - 0.1).abs() < 1e-12);
        assert!((m.node(1).unwrap().xyz[0] - 0.1).abs() < 1e-12);
        assert!(m.node(1).unwrap().xyz[1].abs() < 1e-12);
        assert!(m.node(1).unwrap().xyz[2].abs() < 1e-12);
    }

    #[test]
    fn move_instance_refuses_shared_nodes_and_hostile_inputs() {
        let mut m = Model::default();
        m.set_instances(vec![inst("1", "A:1", None, 0.0, &["A"]), inst("2", "B:1", None, 0.1, &["B"])]).unwrap();
        for (i, xyz) in [
            (1, [0.0, 0.0, 0.0]),
            (2, [0.1, 0.0, 0.0]),
            (3, [0.0, 0.1, 0.0]),
            (4, [0.0, 0.0, 0.1]),
            (5, [0.2, 0.0, 0.0]),
            (6, [0.2, 0.1, 0.0]),
            (7, [0.2, 0.0, 0.1]),
        ] {
            m.set_node(i, xyz).unwrap();
        }
        // Elements share node 2 across bodies A and B.
        m.set_element(1, crate::ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
        m.set_element(2, crate::ElementKind::Tet4, vec![2, 5, 6, 7]).unwrap();
        let ta = m.geometry_tag(&GeometryRef::body("A").unwrap()).unwrap();
        let tb = m.geometry_tag(&GeometryRef::body("B").unwrap()).unwrap();
        m.tag_element(1, ta).unwrap();
        m.tag_element(2, tb).unwrap();

        let snapshot = m.clone();
        assert!(
            m.move_instance(
                "A:1",
                InstanceMove::Motion { translate: [0.1, 0.0, 0.0], origin: [0.0; 3], axis: [0.0, 0.0, 1.0], angle_rad: 0.0, from_initial: false },
            )
            .is_err()
        );
        assert_eq!(m, snapshot);

        for bad in [
            InstanceMove::Motion { translate: [f64::NAN, 0.0, 0.0], origin: [0.0; 3], axis: [0.0, 0.0, 1.0], angle_rad: 0.0, from_initial: false },
            InstanceMove::Motion { translate: [0.0; 3], origin: [0.0; 3], axis: [0.0, 0.0, 0.0], angle_rad: 1.0, from_initial: false },
            InstanceMove::Motion { translate: [2e9, 0.0, 0.0], origin: [0.0; 3], axis: [0.0, 0.0, 1.0], angle_rad: 0.0, from_initial: false },
            InstanceMove::Transform([-1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0]),
        ] {
            assert!(m.move_instance("A:1", bad).is_err());
            assert_eq!(m, snapshot);
        }
        assert!(m.move_instance("Missing", InstanceMove::Reset).is_err());
    }

    #[test]
    fn move_instance_transforms_exclusive_world_frame_data_and_resets() {
        use crate::{
            BeamProfile, BoundaryCondition, Coupling, CouplingKind, Elastic, Load, Material, ReferencePoint, Section, SectionKind, Set, Symmetry,
            Target,
        };

        let mut m = Model::default();
        m.set_instances(vec![
            inst("1", "Jaw:1", None, 0.0, &["J1"]),
            inst("2", "Jaw:2", None, 0.1, &["J2"]),
            inst("3", "Beam:1", None, 0.0, &["B1"]),
        ])
        .unwrap();
        m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210e9, poisson: 0.3 }), ..Material::default() }).unwrap();
        m.add_set("J1Set", Set::of_geometry(vec![GeometryRef::body("J1").unwrap()])).unwrap();
        m.add_set("J2Face", Set::of_geometry(vec![GeometryRef::face("J2", "F1").unwrap()])).unwrap();
        m.add_set("BeamSet", Set::of_geometry(vec![GeometryRef::body("B1").unwrap()])).unwrap();

        m.add_reference_point("Pin", ReferencePoint { xyz: [0.1, 0.0, 0.0], label: 0 }).unwrap();
        m.add_reference_point("BaseRP", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 0 }).unwrap();
        m.add_reference_point("FreeRP", ReferencePoint { xyz: [0.5, 0.0, 0.0], label: 0 }).unwrap();
        m.add_coupling(
            "PinCouple",
            Coupling { reference_point: "Pin".into(), set: "J2Face".into(), kind: CouplingKind::Kinematic, dofs: crate::Dofs::all() },
        )
        .unwrap();
        m.add_coupling(
            "BaseCouple",
            Coupling { reference_point: "BaseRP".into(), set: "J1Set".into(), kind: CouplingKind::Kinematic, dofs: crate::Dofs::all() },
        )
        .unwrap();

        m.add_section(
            "BeamSec",
            Section {
                set: "BeamSet".into(),
                material: "Steel".into(),
                kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.01, height: 0.02 }, orientation: [0.0, 1.0, 0.0] },
                formulation: Default::default(),
                reference_point: None,
            },
        )
        .unwrap();

        m.add_boundary_condition(
            "PinCyl",
            BoundaryCondition::Cylindrical {
                target: Target::Set("J2Face".into()),
                origin: [0.1, 0.0, 0.0],
                axis: [0.0, 0.0, 1.0],
                radial: Some(0.0),
                axial: Some(0.0),
                tangential: None,
            },
        )
        .unwrap();
        m.add_boundary_condition("J2Sym", BoundaryCondition::Symmetry { target: Target::Set("J2Face".into()), plane: Symmetry::X }).unwrap();
        m.add_load("J2Bearing", Load::BearingLoad { set: "J2Face".into(), origin: [0.1, 0.0, 0.0], axis: [0.0, 0.0, 1.0], force: [100.0, 0.0, 0.0] })
            .unwrap();
        m.add_load("J2Remote", Load::RemoteLoad { set: "J2Face".into(), point: [0.1, 0.02, 0.0], force: [0.0, 0.0, -50.0], moment: [0.0; 3] })
            .unwrap();
        m.add_load("J2Spin", Load::Centrifugal { angular_velocity: 10.0, point: [0.1, 0.0, 0.0], axis: [0.0, 0.0, 1.0], set: Some("J2Face".into()) })
            .unwrap();

        // Rotate Jaw:2 by 90 deg about Z through origin.
        m.move_instance(
            "Jaw:2",
            InstanceMove::Motion {
                translate: [0.0; 3],
                origin: [0.0; 3],
                axis: [0.0, 0.0, 1.0],
                angle_rad: std::f64::consts::FRAC_PI_2,
                from_initial: false,
            },
        )
        .unwrap();

        let close3 = |a: [f64; 3], b: [f64; 3]| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-12);
        assert!(close3(m.reference_point("Pin").unwrap().xyz, [0.0, 0.1, 0.0]));
        assert_eq!(m.reference_point("BaseRP").unwrap().xyz, [0.0, 0.0, 0.0]);
        assert_eq!(m.reference_point("FreeRP").unwrap().xyz, [0.5, 0.0, 0.0]);

        let BoundaryCondition::Cylindrical { origin, axis, .. } = m.boundary_condition("PinCyl").unwrap() else {
            panic!("expected cylindrical");
        };
        assert!(close3(*origin, [0.0, 0.1, 0.0]));
        assert!(close3(*axis, [0.0, 0.0, 1.0]));
        assert_eq!(m.boundary_condition("J2Sym"), Some(&BoundaryCondition::Symmetry { target: Target::Set("J2Face".into()), plane: Symmetry::Y }));

        let Load::BearingLoad { origin, .. } = m.load("J2Bearing").unwrap() else { panic!("expected bearing") };
        assert!(close3(*origin, [0.0, 0.1, 0.0]));
        let Load::RemoteLoad { point, .. } = m.load("J2Remote").unwrap() else { panic!("expected remote") };
        assert!(close3(*point, [-0.02, 0.1, 0.0]));
        let Load::Centrifugal { point, .. } = m.load("J2Spin").unwrap() else { panic!("expected centrifugal") };
        assert!(close3(*point, [0.0, 0.1, 0.0]));

        // Rotate Beam:1 by 90 deg about X (its own axis).
        m.move_instance(
            "Beam:1",
            InstanceMove::Motion {
                translate: [0.0; 3],
                origin: [0.0; 3],
                axis: [1.0, 0.0, 0.0],
                angle_rad: std::f64::consts::FRAC_PI_2,
                from_initial: false,
            },
        )
        .unwrap();
        let SectionKind::Beam { orientation, .. } = m.section("BeamSec").unwrap().kind else { panic!("expected beam") };
        assert!(close3(orientation, [0.0, 0.0, 1.0]), "{orientation:?}");

        // Reset restores positions and orientations.
        m.move_instance("Jaw:2", InstanceMove::Reset).unwrap();
        m.move_instance("Beam:1", InstanceMove::Reset).unwrap();
        assert!(close3(m.reference_point("Pin").unwrap().xyz, [0.1, 0.0, 0.0]));
        let SectionKind::Beam { orientation, .. } = m.section("BeamSec").unwrap().kind else { panic!("expected beam") };
        assert!(close3(orientation, [0.0, 1.0, 0.0]), "{orientation:?}");
    }

    #[test]
    fn move_instance_refuses_shared_world_frame_data_by_name() {
        use crate::{
            BeamProfile, BoundaryCondition, Coupling, CouplingKind, Elastic, Load, Material, ReferencePoint, Section, SectionKind, Symmetry, Target,
        };

        let base_model = || {
            let mut m = Model::default();
            m.set_instances(vec![inst("1", "Jaw:1", None, 0.0, &["J1"]), inst("2", "Jaw:2", None, 0.1, &["J2"])]).unwrap();
            m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210e9, poisson: 0.3 }), ..Material::default() }).unwrap();
            m.add_set("Both", Set::of_geometry(vec![GeometryRef::body("J1").unwrap(), GeometryRef::body("J2").unwrap()])).unwrap();
            m.add_set("Only1", Set::of_geometry(vec![GeometryRef::body("J1").unwrap()])).unwrap();
            m.add_set("Only2", Set::of_geometry(vec![GeometryRef::body("J2").unwrap()])).unwrap();
            m
        };
        let motion = InstanceMove::Motion {
            translate: [0.0; 3],
            origin: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
            angle_rad: std::f64::consts::FRAC_PI_2,
            from_initial: false,
        };

        // 1. Reference point coupled to a shared set.
        let mut m = base_model();
        m.add_reference_point("SharedPin", ReferencePoint { xyz: [0.05, 0.0, 0.0], label: 0 }).unwrap();
        m.add_coupling(
            "C",
            Coupling { reference_point: "SharedPin".into(), set: "Both".into(), kind: CouplingKind::Kinematic, dofs: crate::Dofs::all() },
        )
        .unwrap();
        let snap = m.clone();
        let err = m.move_instance("Jaw:2", motion).unwrap_err().to_string();
        assert!(err.contains("SharedPin"), "{err}");
        assert_eq!(m, snap);

        // 2. Reference point coupled via two separate couplings to J1 and J2.
        let mut m = base_model();
        m.add_reference_point("BridgePin", ReferencePoint { xyz: [0.05, 0.0, 0.0], label: 0 }).unwrap();
        m.add_coupling(
            "C1",
            Coupling { reference_point: "BridgePin".into(), set: "Only1".into(), kind: CouplingKind::Kinematic, dofs: crate::Dofs::all() },
        )
        .unwrap();
        m.add_coupling(
            "C2",
            Coupling { reference_point: "BridgePin".into(), set: "Only2".into(), kind: CouplingKind::Kinematic, dofs: crate::Dofs::all() },
        )
        .unwrap();
        let snap = m.clone();
        let err = m.move_instance("Jaw:2", motion).unwrap_err().to_string();
        assert!(err.contains("BridgePin"), "{err}");
        assert_eq!(m, snap);

        // 3. Beam section spanning J1 and J2.
        let mut m = base_model();
        m.add_section(
            "SharedBeam",
            Section {
                set: "Both".into(),
                material: "Steel".into(),
                kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.01, height: 0.02 }, orientation: [0.0, 1.0, 0.0] },
                formulation: Default::default(),
                reference_point: None,
            },
        )
        .unwrap();
        let snap = m.clone();
        let err = m.move_instance("Jaw:2", motion).unwrap_err().to_string();
        assert!(err.contains("SharedBeam"), "{err}");
        assert_eq!(m, snap);

        // 4. Cylindrical BC spanning J1 and J2.
        let mut m = base_model();
        m.add_boundary_condition(
            "SharedCyl",
            BoundaryCondition::Cylindrical {
                target: Target::Set("Both".into()),
                origin: [0.0; 3],
                axis: [0.0, 0.0, 1.0],
                radial: Some(0.0),
                axial: None,
                tangential: None,
            },
        )
        .unwrap();
        let snap = m.clone();
        let err = m.move_instance("Jaw:2", motion).unwrap_err().to_string();
        assert!(err.contains("SharedCyl"), "{err}");
        assert_eq!(m, snap);

        // 5. Symmetry BC and assembly loads spanning J1 and J2.
        let mut m = base_model();
        m.add_boundary_condition("SharedSym", BoundaryCondition::Symmetry { target: Target::Set("Both".into()), plane: Symmetry::X }).unwrap();
        let snap = m.clone();
        assert!(m.move_instance("Jaw:2", motion).unwrap_err().to_string().contains("SharedSym"));
        assert_eq!(m, snap);

        let mut m = base_model();
        m.add_load("SharedBearing", Load::BearingLoad { set: "Both".into(), origin: [0.0; 3], axis: [0.0, 0.0, 1.0], force: [1.0, 0.0, 0.0] })
            .unwrap();
        let snap = m.clone();
        assert!(m.move_instance("Jaw:2", motion).unwrap_err().to_string().contains("SharedBearing"));
        assert_eq!(m, snap);
    }

    #[test]
    fn move_instance_rotates_per_element_beam_orientation_and_resets() {
        use crate::{ElementKind, Entity};

        let mut m = Model::default();
        m.set_instances(vec![inst("1", "Beam:1", None, 0.0, &["B1"]), inst("2", "Beam:2", None, 0.0, &["B2"])]).unwrap();
        for (l, p) in [(1, [0.0, 0.0, 0.0]), (2, [0.1, 0.0, 0.0]), (3, [0.0, 0.5, 0.0]), (4, [0.1, 0.5, 0.0])] {
            m.set_node(l, p).unwrap();
        }
        let t1 = m.geometry_tag(&GeometryRef::new("B1", Entity::Edge("E1".into())).unwrap()).unwrap();
        let t2 = m.geometry_tag(&GeometryRef::new("B2", Entity::Edge("E1".into())).unwrap()).unwrap();
        m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
        m.set_element(2, ElementKind::Beam2, vec![3, 4]).unwrap();
        m.tag_element(1, t1).unwrap();
        m.tag_element(2, t2).unwrap();
        m.set_beam_orientation(1, [0.0, 1.0, 0.0]).unwrap();
        m.set_beam_orientation(2, [0.0, 1.0, 0.0]).unwrap();

        // Pure translation leaves per-element beam_orientation bit-exact.
        m.move_instance(
            "Beam:1",
            InstanceMove::Motion { translate: [0.0, 0.0, 0.05], origin: [0.0; 3], axis: [1.0, 0.0, 0.0], angle_rad: 0.0, from_initial: false },
        )
        .unwrap();
        assert_eq!(m.beam_orientation(1), Some([0.0, 1.0, 0.0]));

        // Rotate Beam:1 90 deg about X: [0, 1, 0] -> [0, 0, 1]; unmoved Beam:2 stays untouched.
        m.move_instance(
            "Beam:1",
            InstanceMove::Motion {
                translate: [0.0; 3],
                origin: [0.0; 3],
                axis: [1.0, 0.0, 0.0],
                angle_rad: std::f64::consts::FRAC_PI_2,
                from_initial: false,
            },
        )
        .unwrap();
        let o1 = m.beam_orientation(1).unwrap();
        assert!(o1[0].abs() < 1e-12 && o1[1].abs() < 1e-12 && (o1[2] - 1.0).abs() < 1e-12, "{o1:?}");
        assert_eq!(m.beam_orientation(2), Some([0.0, 1.0, 0.0]));

        // Reset restores original direction.
        m.move_instance("Beam:1", InstanceMove::Reset).unwrap();
        let o1 = m.beam_orientation(1).unwrap();
        assert!(o1[0].abs() < 1e-12 && (o1[1] - 1.0).abs() < 1e-12 && o1[2].abs() < 1e-12, "{o1:?}");
    }

    #[test]
    fn move_instance_rotates_connectors_and_refuses_single_side_or_mixed_moves() {
        use crate::{Coupling, CouplingKind, ReferencePoint};

        let mut m = Model::default();
        m.set_instances(vec![
            inst("1", "Sub:1", None, 0.0, &[]),
            inst("1/1", "ArmA:1", Some("1"), 0.0, &["A"]),
            inst("1/2", "ArmB:1", Some("1"), 0.1, &["B"]),
            inst("2", "Base:1", None, -0.1, &["Base"]),
        ])
        .unwrap();
        m.add_set("SetA", Set::of_geometry(vec![GeometryRef::body("A").unwrap()])).unwrap();
        m.add_set("SetB", Set::of_geometry(vec![GeometryRef::body("B").unwrap()])).unwrap();
        m.add_set("SetBase", Set::of_geometry(vec![GeometryRef::body("Base").unwrap()])).unwrap();
        m.add_reference_point("RpA", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 0 }).unwrap();
        m.add_reference_point("RpB", ReferencePoint { xyz: [0.1, 0.0, 0.0], label: 0 }).unwrap();
        m.add_reference_point("RpBase", ReferencePoint { xyz: [-0.1, 0.0, 0.0], label: 0 }).unwrap();
        for (c, rp, set) in [("CA", "RpA", "SetA"), ("CB", "RpB", "SetB"), ("CBase", "RpBase", "SetBase")] {
            m.add_coupling(c, Coupling { reference_point: rp.into(), set: set.into(), kind: CouplingKind::Kinematic, dofs: crate::Dofs::all() })
                .unwrap();
        }

        // Hinge + anisotropic bushing between ArmA and ArmB inside Sub:1.
        m.add_connector(
            "HingeAB",
            Connector {
                kind: ConnectorKind::Hinge,
                first: Target::ReferencePoint("RpA".into()),
                second: Some(Target::ReferencePoint("RpB".into())),
                axis: Some([0.0, 0.0, 1.0]),
                axis2: None,
                stiffness: None,
                damping: None,
            },
        )
        .unwrap();
        m.add_connector(
            "BushAB",
            Connector::bushing(
                Target::ReferencePoint("RpA".into()),
                Some(Target::ReferencePoint("RpB".into())),
                [100.0, 200.0, 300.0, 0.0, 0.0, 0.0],
                None,
            ),
        )
        .unwrap();

        let rot_x_90 = InstanceMove::Motion {
            translate: [0.0; 3],
            origin: [0.0; 3],
            axis: [1.0, 0.0, 0.0],
            angle_rad: std::f64::consts::FRAC_PI_2,
            from_initial: false,
        };
        let close3 = |a: [f64; 3], b: [f64; 3]| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-12);

        // Moving the whole sub-assembly moves both ends under the same rigid motion: axes rotate cleanly.
        m.move_instance("Sub:1", rot_x_90).unwrap();
        assert!(close3(m.connector("HingeAB").unwrap().axis.unwrap(), [0.0, -1.0, 0.0]));
        let bush_frame = m.connector("BushAB").unwrap().frame().unwrap();
        assert!(close3(bush_frame[0], [1.0, 0.0, 0.0]), "{bush_frame:?}");
        assert!(close3(bush_frame[1], [0.0, 0.0, 1.0]), "{bush_frame:?}");
        assert!(close3(bush_frame[2], [0.0, -1.0, 0.0]), "{bush_frame:?}");

        // Reset restores the hinge axis and returns ArmA/ArmB to initial placement.
        m.move_instance("Sub:1", InstanceMove::Reset).unwrap();
        assert!(close3(m.connector("HingeAB").unwrap().axis.unwrap(), [0.0, 0.0, 1.0]));

        // Moving only ArmA:1 refuses by connector name without mutating the model.
        let snap = m.clone();
        let err = m.move_instance("ArmA:1", rot_x_90).unwrap_err().to_string();
        assert!(err.contains("HingeAB") || err.contains("BushAB"), "{err}");
        assert_eq!(m, snap);

        // Grounded connector on a moved body is refused by name.
        m.remove_connector("HingeAB").unwrap();
        m.remove_connector("BushAB").unwrap();
        m.add_connector("GroundA", Connector::rigid(Target::ReferencePoint("RpA".into()), None)).unwrap();
        let snap = m.clone();
        let err = m.move_instance("Sub:1", rot_x_90).unwrap_err().to_string();
        assert!(err.contains("GroundA"), "{err}");
        assert_eq!(m, snap);

        // Connector spanning moved Sub:1 and unmoved Base:1 is refused by name.
        m.remove_connector("GroundA").unwrap();
        m.add_connector("LinkBase", Connector::rigid(Target::ReferencePoint("RpA".into()), Some(Target::ReferencePoint("RpBase".into())))).unwrap();
        let snap = m.clone();
        let err = m.move_instance("Sub:1", rot_x_90).unwrap_err().to_string();
        assert!(err.contains("LinkBase"), "{err}");
        assert_eq!(m, snap);

        // Two moved ends under different motions (children shifted oppositely, then Sub:1 reset) refuse by name.
        m.remove_connector("LinkBase").unwrap();
        m.move_instance(
            "ArmA:1",
            InstanceMove::Motion { translate: [0.02, 0.0, 0.0], origin: [0.0; 3], axis: [0.0, 0.0, 1.0], angle_rad: 0.0, from_initial: false },
        )
        .unwrap();
        m.move_instance(
            "ArmB:1",
            InstanceMove::Motion { translate: [-0.02, 0.0, 0.0], origin: [0.0; 3], axis: [0.0, 0.0, 1.0], angle_rad: 0.0, from_initial: false },
        )
        .unwrap();
        m.add_connector("DiffMotion", Connector::rigid(Target::ReferencePoint("RpA".into()), Some(Target::ReferencePoint("RpB".into())))).unwrap();
        let snap = m.clone();
        let err = m.move_instance("Sub:1", InstanceMove::Reset).unwrap_err().to_string();
        assert!(err.contains("DiffMotion"), "{err}");
        assert_eq!(m, snap);
    }

    #[test]
    fn move_instance_rotates_point_mass_inertia_and_refuses_mixed_target() {
        use crate::{Coupling, CouplingKind, Mass, PointMass, ReferencePoint};

        let mut m = Model::default();
        m.set_instances(vec![inst("1", "Jaw:1", None, 0.0, &["J1"]), inst("2", "Jaw:2", None, 0.1, &["J2"])]).unwrap();
        m.add_set("Only2", Set::of_geometry(vec![GeometryRef::body("J2").unwrap()])).unwrap();
        m.add_set("Both", Set::of_geometry(vec![GeometryRef::body("J1").unwrap(), GeometryRef::body("J2").unwrap()])).unwrap();
        m.add_reference_point("Pin", ReferencePoint { xyz: [0.1, 0.0, 0.0], label: 0 }).unwrap();
        m.add_coupling(
            "PinCouple",
            Coupling { reference_point: "Pin".into(), set: "Only2".into(), kind: CouplingKind::Kinematic, dofs: crate::Dofs::all() },
        )
        .unwrap();
        let j0 = [10.0, 25.0, 40.0, 3.0, 4.0, 5.0];
        m.add_mass("Flywheel", PointMass { target: Target::ReferencePoint("Pin".into()), mass: Some(Mass::Isotropic(2.0)), inertia: Some(j0) })
            .unwrap();

        // Pure translation leaves inertia bit-exact.
        m.move_instance(
            "Jaw:2",
            InstanceMove::Motion { translate: [0.05, 0.0, 0.0], origin: [0.0; 3], axis: [0.0, 0.0, 1.0], angle_rad: 0.0, from_initial: false },
        )
        .unwrap();
        assert_eq!(m.mass("Flywheel").unwrap().inertia, Some(j0));

        // 90 deg rotation about +Z: Ixx <-> Iyy, Ixy -> -Ixy, Ixz -> -Iyz, Iyz -> +Ixz.
        m.move_instance(
            "Jaw:2",
            InstanceMove::Motion {
                translate: [0.0; 3],
                origin: [0.0; 3],
                axis: [0.0, 0.0, 1.0],
                angle_rad: std::f64::consts::FRAC_PI_2,
                from_initial: false,
            },
        )
        .unwrap();
        let j90 = m.mass("Flywheel").unwrap().inertia.unwrap();
        let want = [25.0, 10.0, 40.0, -3.0, -5.0, 4.0];
        for (k, (&got, &exp)) in j90.iter().zip(&want).enumerate() {
            assert!((got - exp).abs() < 1e-12, "component {k}: {j90:?} vs {want:?}");
        }

        // Reset restores initial inertia.
        m.move_instance("Jaw:2", InstanceMove::Reset).unwrap();
        let j_back = m.mass("Flywheel").unwrap().inertia.unwrap();
        for (k, (&got, &exp)) in j_back.iter().zip(&j0).enumerate() {
            assert!((got - exp).abs() < 1e-12, "component {k}: {j_back:?} vs {j0:?}");
        }

        // Mixed target spanning J1 and J2 refuses by point-mass name without mutating the model.
        m.add_mass("MixedMass", PointMass { target: Target::Set("Both".into()), mass: None, inertia: Some([10.0, 20.0, 30.0, 0.0, 0.0, 0.0]) })
            .unwrap();
        let snap = m.clone();
        let err = m
            .move_instance(
                "Jaw:2",
                InstanceMove::Motion {
                    translate: [0.0; 3],
                    origin: [0.0; 3],
                    axis: [0.0, 0.0, 1.0],
                    angle_rad: std::f64::consts::FRAC_PI_2,
                    from_initial: false,
                },
            )
            .unwrap_err()
            .to_string();
        assert!(err.contains("MixedMass"), "{err}");
        assert_eq!(m, snap);
    }

    #[test]
    fn move_instance_rotates_initial_stress_and_keeps_initial_temperature() {
        use crate::ElementKind;

        let mut m = Model::default();
        m.set_instances(vec![inst("1", "Jaw:1", None, 0.0, &["J1"]), inst("2", "Jaw:2", None, 0.1, &["J2"])]).unwrap();
        for (i, xyz) in [
            (1, [0.0, 0.0, 0.0]),
            (2, [0.05, 0.0, 0.0]),
            (3, [0.0, 0.05, 0.0]),
            (4, [0.0, 0.0, 0.05]),
            (5, [0.1, 0.0, 0.0]),
            (6, [0.15, 0.0, 0.0]),
            (7, [0.1, 0.05, 0.0]),
            (8, [0.1, 0.0, 0.05]),
        ] {
            m.set_node(i, xyz).unwrap();
        }
        m.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
        m.set_element(2, ElementKind::Tet4, vec![5, 6, 7, 8]).unwrap();
        let t1 = m.geometry_tag(&GeometryRef::body("J1").unwrap()).unwrap();
        let t2 = m.geometry_tag(&GeometryRef::body("J2").unwrap()).unwrap();
        m.tag_element(1, t1).unwrap();
        m.tag_element(2, t2).unwrap();

        let s1 = [80e6, 20e6, 10e6, 5e6, 2e6, 1e6];
        let s5 = [100e6, 10e6, 30e6, 25e6, 10e6, 5e6];
        m.set_initial_field("Residual", InitialField::Stress { values: BTreeMap::from([(1, s1), (5, s5)]), source: "test".into() }).unwrap();
        m.set_initial_field("Hot", InitialField::Temperature { values: BTreeMap::from([(1, 400.0), (5, 450.0)]), source: "test".into() }).unwrap();

        m.move_instance(
            "Jaw:2",
            InstanceMove::Motion {
                translate: [0.0; 3],
                origin: [0.0; 3],
                axis: [0.0, 0.0, 1.0],
                angle_rad: std::f64::consts::FRAC_PI_2,
                from_initial: false,
            },
        )
        .unwrap();

        let InitialField::Stress { values: stresses, .. } = m.initial_field("Residual").unwrap() else {
            panic!("expected stress field");
        };
        assert_eq!(stresses[&1], s1, "unmoved body stress must stay bit-exact");
        let want5 = [10e6, 100e6, 30e6, -25e6, -5e6, 10e6];
        for (k, (&got, &exp)) in stresses[&5].iter().zip(&want5).enumerate() {
            assert!((got - exp).abs() < 1e-6, "component {k}: {:?} vs {want5:?}", stresses[&5]);
        }
        let InitialField::Temperature { values: temps, .. } = m.initial_field("Hot").unwrap() else {
            panic!("expected temperature field");
        };
        assert_eq!(temps[&1], 400.0);
        assert_eq!(temps[&5], 450.0);

        m.move_instance("Jaw:2", InstanceMove::Reset).unwrap();
        let InitialField::Stress { values: back, .. } = m.initial_field("Residual").unwrap() else {
            panic!("expected stress field");
        };
        for (k, (&got, &exp)) in back[&5].iter().zip(&s5).enumerate() {
            assert!((got - exp).abs() < 1e-6, "component {k}: {:?} vs {s5:?}", back[&5]);
        }
    }

    #[test]
    fn move_instance_refuses_rotating_orthotropic_material_but_allows_translation() {
        use crate::{Directional, Elastic, Section, Thermal};

        let mut m = Model::default();
        let mut rotated_j2 = inst("2", "Jaw:2", None, 0.1, &["J2"]);
        rotated_j2.transform = rigid_transform([0.1, 0.0, 0.0], [0.0; 3], [0.0, 0.0, 1.0], std::f64::consts::FRAC_PI_4).unwrap();
        m.set_instances(vec![inst("1", "Jaw:1", None, 0.0, &["J1"]), rotated_j2, inst("3", "Jaw:3", None, 0.2, &["J3"])]).unwrap();

        m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210e9, poisson: 0.3 }), ..Material::default() }).unwrap();
        m.add_material(
            "Carbon",
            Material {
                elastic: Some(Elastic::EngineeringConstants { young: [140e9, 10e9, 10e9], poisson: [0.3, 0.3, 0.4], shear: [5e9, 5e9, 3.8e9] }),
                ..Material::default()
            },
        )
        .unwrap();
        m.add_material(
            "ThermalOrtho",
            Material {
                thermal: Some(Thermal {
                    conductivity: Some(Directional::Orthotropic([45.0, 10.0, 10.0])),
                    expansion: Some(Directional::Orthotropic([1e-6, 2e-5, 2e-5])),
                    ..Thermal::default()
                }),
                ..Material::default()
            },
        )
        .unwrap();
        for (set, body) in [("S1", "J1"), ("S2", "J2"), ("S3", "J3")] {
            m.add_set(set, Set::of_geometry(vec![GeometryRef::body(body).unwrap()])).unwrap();
        }
        for (sec, set, mat) in [("IsoSec", "S1", "Steel"), ("OrthoSec", "S2", "Carbon"), ("ThermalSec", "S3", "ThermalOrtho")] {
            m.add_section(
                sec,
                Section {
                    set: set.into(),
                    material: mat.into(),
                    kind: SectionKind::Solid {},
                    formulation: Default::default(),
                    reference_point: None,
                },
            )
            .unwrap();
        }

        let rot_z = InstanceMove::Motion {
            translate: [0.0; 3],
            origin: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
            angle_rad: std::f64::consts::FRAC_PI_2,
            from_initial: false,
        };
        let shift_x =
            InstanceMove::Motion { translate: [0.05, 0.0, 0.0], origin: [0.0; 3], axis: [0.0, 0.0, 1.0], angle_rad: 0.0, from_initial: false };

        // Rotation of orthotropic elastic or thermal bodies is refused by section & material name.
        let snap = m.clone();
        let err = m.move_instance("Jaw:2", rot_z).unwrap_err().to_string();
        assert!(err.contains("Carbon") && err.contains("OrthoSec"), "{err}");
        assert_eq!(m, snap);

        let err = m.move_instance("Jaw:3", rot_z).unwrap_err().to_string();
        assert!(err.contains("ThermalOrtho") && err.contains("ThermalSec"), "{err}");
        assert_eq!(m, snap);

        // Pure translation succeeds even on an already-rotated orthotropic instance, and reset succeeds.
        m.move_instance("Jaw:2", shift_x).unwrap();
        assert!((m.instance("Jaw:2").unwrap().origin()[0] - 0.15).abs() < 1e-12);
        m.move_instance("Jaw:2", InstanceMove::Reset).unwrap();
        m.move_instance("Jaw:3", shift_x).unwrap();

        // Rotating an isotropic body in the same model stays allowed.
        m.move_instance("Jaw:1", rot_z).unwrap();

        // Orthotropic section spanning both unmoved J1 and moved J2 still refuses rotation of J2.
        m.add_set("Both12", Set::of_geometry(vec![GeometryRef::body("J1").unwrap(), GeometryRef::body("J2").unwrap()])).unwrap();
        m.remove_section("OrthoSec").unwrap();
        m.add_section(
            "SharedOrtho",
            Section {
                set: "Both12".into(),
                material: "Carbon".into(),
                kind: SectionKind::Solid {},
                formulation: Default::default(),
                reference_point: None,
            },
        )
        .unwrap();
        let snap = m.clone();
        let err = m.move_instance("Jaw:2", rot_z).unwrap_err().to_string();
        assert!(err.contains("Carbon") && err.contains("SharedOrtho"), "{err}");
        assert_eq!(m, snap);
    }

    #[test]
    fn move_instance_refuses_cyclic_symmetry_on_moved_body() {
        use crate::CyclicSymmetry;

        let mut m = Model::default();
        m.set_instances(vec![inst("1", "Sector:1", None, 0.0, &["Sector"]), inst("2", "Housing:1", None, 0.2, &["Housing"])]).unwrap();
        m.add_set("LowCut", Set::of_geometry(vec![GeometryRef::face("Sector", "Low").unwrap()])).unwrap();
        m.add_set("HighCut", Set::of_geometry(vec![GeometryRef::face("Sector", "High").unwrap()])).unwrap();
        m.add_cyclic_symmetry(
            "Impeller",
            CyclicSymmetry {
                axis_origin: [0.0; 3],
                axis_direction: [0.0, 0.0, 1.0],
                sectors: 6,
                low: "LowCut".into(),
                high: "HighCut".into(),
                tolerance: None,
            },
        )
        .unwrap();

        let snap = m.clone();
        for spec in [
            InstanceMove::Motion { translate: [0.05, 0.0, 0.0], origin: [0.0; 3], axis: [0.0, 0.0, 1.0], angle_rad: 0.0, from_initial: false },
            InstanceMove::Motion {
                translate: [0.0; 3],
                origin: [0.0; 3],
                axis: [0.0, 0.0, 1.0],
                angle_rad: std::f64::consts::FRAC_PI_2,
                from_initial: false,
            },
        ] {
            let err = m.move_instance("Sector:1", spec).unwrap_err().to_string();
            assert!(err.contains("Impeller"), "{err}");
            assert_eq!(m, snap);
        }

        // Moving an unrelated body not referenced by the cyclic symmetry succeeds.
        m.move_instance(
            "Housing:1",
            InstanceMove::Motion { translate: [0.0, 0.05, 0.0], origin: [0.0; 3], axis: [0.0, 0.0, 1.0], angle_rad: 0.0, from_initial: false },
        )
        .unwrap();
        assert!((m.instance("Housing:1").unwrap().origin()[1] - 0.05).abs() < 1e-12);
    }

    #[test]
    fn bearing_load_force_rotates_and_magnetized_rotation_is_refused() {
        use crate::materials::Electromagnetic;
        use crate::{Formulation, Material, Section};
        // 1. Bearing load force rotates cleanly alongside axis under 90-degree Y rotation.
        let mut m = Model::default();
        m.set_instances(vec![inst("1", "Shaft:1", None, 0.0, &["Shaft"])]).unwrap();
        m.add_set("hole", Set::of_geometry(vec![GeometryRef::face("Shaft", "F1").unwrap()])).unwrap();
        m.add_load("Brg", Load::BearingLoad { set: "hole".into(), origin: [0.0, 0.0, 0.0], axis: [0.0, 0.0, 1.0], force: [100.0, 0.0, 0.0] })
            .unwrap();
        m.move_instance(
            "Shaft:1",
            InstanceMove::Motion {
                translate: [0.0; 3],
                origin: [0.0; 3],
                axis: [0.0, 1.0, 0.0],
                angle_rad: std::f64::consts::FRAC_PI_2,
                from_initial: false,
            },
        )
        .unwrap();
        let Some(Load::BearingLoad { axis, force, .. }) = m.load("Brg") else { panic!("bearing load") };
        assert!((axis[0] - 1.0).abs() < 1e-12 && axis[2].abs() < 1e-12, "{axis:?}");
        assert!(force[0].abs() < 1e-12 && (force[2] + 100.0).abs() < 1e-12, "{force:?}");

        // 2. Magnetized body rotation is refused by name because magnetization is global XY.
        let mut mag = Model::default();
        mag.set_instances(vec![inst("1", "Mag:1", None, 0.0, &["Mag"])]).unwrap();
        mag.add_set("mag_body", Set::of_geometry(vec![GeometryRef::body("Mag").unwrap()])).unwrap();
        mag.add_material(
            "NdFeB",
            Material {
                electromagnetic: Some(Electromagnetic { permittivity: 1.0, permeability: 1.05, magnetization: [9.0e5, 0.0] }),
                ..Material::default()
            },
        )
        .unwrap();
        mag.add_section(
            "MagSec",
            Section {
                set: "mag_body".into(),
                material: "NdFeB".into(),
                kind: SectionKind::PlaneStrain { thickness: 0.001 },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        let err = mag
            .move_instance(
                "Mag:1",
                InstanceMove::Motion {
                    translate: [0.0; 3],
                    origin: [0.0; 3],
                    axis: [0.0, 0.0, 1.0],
                    angle_rad: std::f64::consts::FRAC_PI_2,
                    from_initial: false,
                },
            )
            .unwrap_err()
            .to_string();
        assert!(err.contains("magnetization"), "{err}");
    }
}
