//! Import SolidCraft `motion.load_case` JSON or CSV files as balanced static steps.
//!
//! Each selected instant becomes one linear static step (`Procedure::Static`) carrying:
//! - One `Load::RemoteLoad` per active interface at the interface's origin on its `"near"`
//!   persistent faces (or user-mapped set/faces), applying the force `F` and moment `M` that the
//!   neighbour puts on the part.
//! - One `Load::Gravity` with `g − a_com` (for JSON) or `(weight + inertial_force) / m_mesh` (for
//!   CSV), representing the part's weight and translational D'Alembert inertial body force
//!   `ρ (g − a_com)`.
//! - One or two `Load::Centrifugal` loads about the part's centre of mass for the rotational
//!   D'Alembert body force `ρ (ω² r⊥ − α × (x − c))` (JSON), or the equivalent angular
//!   acceleration `α_eff = −I_mesh⁻¹ M_inertial` (CSV; because CSV omits `ω`, every CSV step warns
//!   that centrifugal/spin body forces `ρ ω² r` are not reproduced and points to the JSON export).
//!
//! Because SolidCraft expresses `motion.load_case` vectors and points in the part's own frame,
//! when a matching `PartInstance` is resolved (unless `local_frame: true`), points and vectors are
//! rotated and translated into FieldCraft's world frame by `PartInstance::transform`.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use fieldcraft_fem::DofKind;
use fieldcraft_geometry::{Design, Shape};
use fieldcraft_io::roots::Access;
use fieldcraft_model::units::Quantity;
use fieldcraft_model::{GeometryRef, Load, MAX_NAME_LEN, Model, PartInstance, Procedure, Set, Step, check_name, suggest_name};
use fieldcraft_solver::system::{Mesh, loads as assemble_loads};
use serde::Deserialize;
use serde_json::{Value, json};

use super::file_param;
use super::names::{FaceNames, bodies_for};
use crate::units::{geometry as geometry_units, geometry_point};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const IMPORT: CommandSpec = CommandSpec {
    id: "model.load_case.import",
    label: "Import Load Case",
    params: r#"{"path": "part-load-case.json" | "part-load-case.csv", "format"?: "json"|"csv", "prefix"?: "LC", "instance"?: "Crank:1", "body"?: "Crank", "local_frame"?: false, "select"?: "peaks"|"all", "times"?: [0.1, 0.5], "indices"?: [0, 10], "boundary_conditions"?: ["Hold"], "interfaces"?: [{"interface": "Hinge", "set"?: "hinge_set", "faces"?: ["F1"], "body"?: "Crank", "point"?: [0, 0, 0]}]} — reads a SolidCraft motion.load_case file and creates interface face sets, remote loads, gravity and rotational inertia loads, and one static step per selected instant (default: peak instants). Any missing face or body is refused with a named error."#,
    form: Some(super::forms::LOAD_CASE_IMPORT),
    kind: CommandKind::Model,
    requires: &[],
    run: import,
};

/// Maximum input file size accepted (64 MiB).
const MAX_INPUT_BYTES: u64 = 64 * 1024 * 1024;
/// Maximum instants in one load case file.
pub(crate) const MAX_INSTANTS: usize = 100_000;
/// Maximum interfaces in one load case file or override list.
pub(crate) const MAX_INTERFACES: usize = 1_000;
/// Maximum static steps created in a single import.
pub(crate) const MAX_SELECTED_STEPS: usize = 200;
/// Maximum CSV rows parsed from one file.
const MAX_CSV_ROWS: usize = 1_000_000;
/// Maximum text length of a single CSV field or JSON identifier.
const MAX_FIELD_LEN: usize = 64 * 1024;
/// Maximum face references on one interface.
const MAX_FACES_PER_IFACE: usize = 1_000;
/// Exact half-spacing Voronoi criterion for unambiguous nearest-sample matching: on an ordered
/// sample grid `t_{i-1} < t_i < t_{i+1}`, every query time within `0.5 * Δt` of `t_i` lies in
/// `t_i`'s Voronoi cell (strictly closer to `t_i`, or on the midpoint where ties break
/// deterministically to the earlier sample).
const TIME_MATCH_FRAC: f64 = 0.5;
/// Relative floating-point tolerance for comparing two representations of the same timestamp
/// across file series, decimal formatting, and unit conversions (`ms ↔ s`): with IEEE-754 unit
/// roundoff `u = f64::EPSILON / 2` (N. J. Higham, *Accuracy and Stability of Numerical
/// Algorithms*, 2nd ed., SIAM 2002, §2.2 & §3.1), 16 `f64::EPSILON` (32 roundings) absorbs
/// conversion and decimal round-trip rounding while staying strictly scale-relative.
const TIME_REL_TOL: f64 = 16.0 * f64::EPSILON;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "snake_case")]
enum ImportFormat {
    Json,
    Csv,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "snake_case")]
enum SelectMode {
    Peaks,
    All,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct InterfaceOverride {
    interface: String,
    #[serde(default)]
    set: Option<String>,
    #[serde(default)]
    faces: Option<Vec<String>>,
    #[serde(default)]
    body: Option<String>,
    #[serde(default)]
    point: Option<[f64; 3]>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct ImportParams {
    #[allow(dead_code)]
    path: String,
    #[serde(default)]
    format: Option<ImportFormat>,
    #[serde(default)]
    prefix: Option<String>,
    #[serde(default)]
    instance: Option<String>,
    #[serde(default)]
    body: Option<String>,
    #[serde(default)]
    local_frame: Option<bool>,
    #[serde(default)]
    select: Option<SelectMode>,
    #[serde(default)]
    times: Option<Vec<f64>>,
    #[serde(default)]
    indices: Option<Vec<usize>>,
    #[serde(default)]
    boundary_conditions: Option<Vec<String>>,
    #[serde(default)]
    interfaces: Option<Vec<InterfaceOverride>>,
}

#[derive(Debug, Deserialize)]
struct JsonBalance {
    #[serde(default)]
    complete: Option<bool>,
}

#[derive(Debug, Deserialize)]
struct JsonLoadCase {
    #[serde(default)]
    occurrence: Option<u64>,
    name: String,
    center_of_mass: [f64; 3],
    interfaces: Vec<JsonInterface>,
    inertial: JsonInertial,
    #[serde(default)]
    balance: Option<JsonBalance>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "snake_case")]
enum InterfaceKind {
    MovingJoint,
    RigidCut,
    AppliedLoad,
}

impl InterfaceKind {
    fn as_str(self) -> &'static str {
        match self {
            InterfaceKind::MovingJoint => "moving_joint",
            InterfaceKind::RigidCut => "rigid_cut",
            InterfaceKind::AppliedLoad => "applied_load",
        }
    }
}

#[derive(Debug, Deserialize)]
struct JsonInterface {
    name: String,
    kind: InterfaceKind,
    frame: JsonFrame,
    #[serde(default)]
    faces: Vec<JsonFaceRef>,
    #[serde(default)]
    samples: Vec<JsonWrenchSample>,
}

#[derive(Debug, Deserialize)]
struct JsonFrame {
    origin: [f64; 3],
}

#[derive(Debug, Deserialize)]
struct JsonFaceRef {
    side: String,
    face: String,
}

#[derive(Debug, Deserialize)]
struct JsonWrenchSample {
    time: f64,
    force: [f64; 3],
    moment: [f64; 3],
}

#[derive(Debug, Deserialize)]
struct JsonInertial {
    #[serde(default)]
    samples: Vec<JsonInertialSample>,
}

#[derive(Debug, Deserialize)]
struct JsonInertialSample {
    time: f64,
    gravity: [f64; 3],
    acceleration: [f64; 3],
    angular_velocity: [f64; 3],
    angular_acceleration: [f64; 3],
    weight: [f64; 3],
    inertial_force: [f64; 3],
    inertial_moment: [f64; 3],
}

#[derive(Debug, Clone)]
struct ParsedInterface {
    name: String,
    kind: InterfaceKind,
    /// Origin in part coordinates (metres), when supplied by JSON.
    origin_part_m: Option<[f64; 3]>,
    /// Persistent face names on the part (`side == "near"`), when supplied by JSON.
    near_faces: Vec<String>,
    /// `(force [N], moment [N·m])` per instant in part axes.
    samples: Vec<([f64; 3], [f64; 3])>,
}

#[derive(Debug, Clone)]
struct ParsedInertial {
    /// Acceleration `(gravity - a_com)` in m/s² (part axes) if directly present (JSON).
    linear_accel_part: Option<[f64; 3]>,
    /// Angular velocity `ω` in rad/s (part axes), if present (JSON).
    omega_part: Option<[f64; 3]>,
    /// Angular acceleration `α` in rad/s² (part axes), if present (JSON).
    alpha_part: Option<[f64; 3]>,
    /// `weight` (N), `inertial_force` (N), `inertial_moment` (N·m) in part axes.
    weight_n: [f64; 3],
    inertial_force_n: [f64; 3],
    inertial_moment_nm: [f64; 3],
}

struct ParsedLoadCase {
    format: ImportFormat,
    occurrence: Option<u64>,
    part_name: String,
    /// Centre of mass in part coordinates (metres), when present (JSON).
    center_of_mass_part_m: Option<[f64; 3]>,
    /// Source completeness declared by `balance.complete` in JSON, or `None` when unknown (CSV or absent).
    source_complete: Option<bool>,
    times: Vec<f64>,
    interfaces: Vec<ParsedInterface>,
    inertial: Vec<ParsedInertial>,
}

#[derive(Debug, Clone)]
enum TargetSet {
    Existing(String),
    NewFaces(Vec<GeometryRef>),
}

#[derive(Debug, Clone)]
struct ResolvedInterface {
    name: String,
    kind: InterfaceKind,
    target: TargetSet,
    /// Application point in FieldCraft world coordinates (metres), or `None` to take set centroid.
    point_world_m: Option<[f64; 3]>,
}

struct MeshMassProperties {
    mass: f64,
    center_of_mass: [f64; 3],
    /// Inertia tensor about `center_of_mass` in world axes (kg·m²).
    inertia: [[f64; 3]; 3],
}

fn check_finite_vec3(what: &str, v: [f64; 3]) -> Result<[f64; 3]> {
    if v.iter().all(|c| c.is_finite()) { Ok(v) } else { Err(EngineError::invalid("path", format!("{what} contains non-finite numbers"))) }
}

/// Scale-relative tolerance for checking whether timestamps `a` and `b` denote the same instant
/// within a series of total duration `span`.
fn same_time_tol(a: f64, b: f64, span: f64) -> f64 {
    TIME_REL_TOL * a.abs().max(b.abs()).max(span)
}

fn mm_s2_to_m_s2(v: [f64; 3]) -> Result<[f64; 3]> {
    let frame = geometry_units();
    Ok([
        frame.to_si(Quantity::Acceleration, v[0]).map_err(|e| EngineError::Params(e.to_string()))?,
        frame.to_si(Quantity::Acceleration, v[1]).map_err(|e| EngineError::Params(e.to_string()))?,
        frame.to_si(Quantity::Acceleration, v[2]).map_err(|e| EngineError::Params(e.to_string()))?,
    ])
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn transform_point(t: &[f64; 16], p: [f64; 3]) -> [f64; 3] {
    [t[0] * p[0] + t[1] * p[1] + t[2] * p[2] + t[3], t[4] * p[0] + t[5] * p[1] + t[6] * p[2] + t[7], t[8] * p[0] + t[9] * p[1] + t[10] * p[2] + t[11]]
}

fn rotate_vec(t: &[f64; 16], v: [f64; 3]) -> [f64; 3] {
    [t[0] * v[0] + t[1] * v[1] + t[2] * v[2], t[4] * v[0] + t[5] * v[1] + t[6] * v[2], t[8] * v[0] + t[9] * v[1] + t[10] * v[2]]
}

fn detect_format(path: &str, given: Option<ImportFormat>) -> Result<ImportFormat> {
    if let Some(f) = given {
        return Ok(f);
    }
    match Path::new(path).extension().and_then(|e| e.to_str()).map(str::to_ascii_lowercase).as_deref() {
        Some("json") => Ok(ImportFormat::Json),
        Some("csv") => Ok(ImportFormat::Csv),
        _ => Err(EngineError::invalid("format", "cannot infer format from extension; pass `format`: \"json\" or \"csv\"")),
    }
}

fn parse_json(text: &str) -> Result<ParsedLoadCase> {
    let raw: JsonLoadCase = serde_json::from_str(text).map_err(|e| EngineError::invalid("path", format!("invalid load case JSON: {e}")))?;
    if raw.name.trim().is_empty() || raw.name.len() > MAX_FIELD_LEN {
        return Err(EngineError::invalid("path", "invalid part `name` in load case JSON"));
    }
    if raw.interfaces.len() > MAX_INTERFACES {
        return Err(EngineError::invalid("path", format!("too many interfaces (at most {MAX_INTERFACES})")));
    }
    if raw.inertial.samples.is_empty() {
        return Err(EngineError::invalid(
            "path",
            "load case JSON contains no inertial `samples`; export with `output_path` or `include_samples: true`",
        ));
    }
    if raw.inertial.samples.len() > MAX_INSTANTS {
        return Err(EngineError::invalid("path", format!("too many instants (at most {MAX_INSTANTS})")));
    }
    let com_mm = check_finite_vec3("center_of_mass", raw.center_of_mass)?;
    let com_m = geometry_point(com_mm);

    let mut times = Vec::with_capacity(raw.inertial.samples.len());
    let mut inertial = Vec::with_capacity(raw.inertial.samples.len());
    for (idx, smp) in raw.inertial.samples.iter().enumerate() {
        if !smp.time.is_finite() {
            return Err(EngineError::invalid("path", format!("inertial sample {idx} has non-finite time")));
        }
        if let Some(&prev) = times.last()
            && smp.time < prev
        {
            return Err(EngineError::invalid("path", format!("inertial sample {idx} time {} precedes {prev}", smp.time)));
        }
        let g = mm_s2_to_m_s2(check_finite_vec3("gravity", smp.gravity)?)?;
        let a = mm_s2_to_m_s2(check_finite_vec3("acceleration", smp.acceleration)?)?;
        let omega = check_finite_vec3("angular_velocity", smp.angular_velocity)?;
        let alpha = check_finite_vec3("angular_acceleration", smp.angular_acceleration)?;
        let weight_n = check_finite_vec3("weight", smp.weight)?;
        let inertial_force_n = check_finite_vec3("inertial_force", smp.inertial_force)?;
        let inertial_moment_nm = check_finite_vec3("inertial_moment", smp.inertial_moment)?;
        times.push(smp.time);
        inertial.push(ParsedInertial {
            linear_accel_part: Some([g[0] - a[0], g[1] - a[1], g[2] - a[2]]),
            omega_part: Some(omega),
            alpha_part: Some(alpha),
            weight_n,
            inertial_force_n,
            inertial_moment_nm,
        });
    }

    let time_span = times.last().zip(times.first()).map_or(0.0, |(last, first)| (last - first).abs());
    let mut interfaces = Vec::with_capacity(raw.interfaces.len());
    let mut seen_names = BTreeSet::new();
    for iface in raw.interfaces {
        if iface.name.trim().is_empty() || iface.name.len() > MAX_FIELD_LEN {
            return Err(EngineError::invalid("path", "invalid interface `name` in load case JSON"));
        }
        if !seen_names.insert(iface.name.clone()) {
            return Err(EngineError::invalid("path", format!("duplicate interface `{}` in load case JSON", iface.name)));
        }
        if iface.faces.len() > MAX_FACES_PER_IFACE {
            return Err(EngineError::invalid("path", format!("interface `{}` lists too many faces", iface.name)));
        }
        if iface.samples.len() != times.len() {
            return Err(EngineError::invalid(
                "path",
                format!("interface `{}` has {} samples, expected {}", iface.name, iface.samples.len(), times.len()),
            ));
        }
        let origin_mm = check_finite_vec3(&format!("interface `{}` origin", iface.name), iface.frame.origin)?;
        let origin_part_m = Some(geometry_point(origin_mm));
        let mut near_faces = Vec::new();
        for f in iface.faces {
            if f.side == "near" {
                if f.face.trim().is_empty() || f.face.len() > MAX_FIELD_LEN {
                    return Err(EngineError::invalid("path", format!("interface `{}` has invalid face name", iface.name)));
                }
                if !near_faces.contains(&f.face) {
                    near_faces.push(f.face);
                }
            }
        }
        let mut samples = Vec::with_capacity(iface.samples.len());
        for (idx, (ws, &t)) in iface.samples.iter().zip(&times).enumerate() {
            if !ws.time.is_finite() || (ws.time - t).abs() > same_time_tol(ws.time, t, time_span) {
                return Err(EngineError::invalid("path", format!("interface `{}` sample {idx} time mismatch", iface.name)));
            }
            let force = check_finite_vec3(&format!("interface `{}` force", iface.name), ws.force)?;
            let moment = check_finite_vec3(&format!("interface `{}` moment", iface.name), ws.moment)?;
            samples.push((force, moment));
        }
        interfaces.push(ParsedInterface { name: iface.name, kind: iface.kind, origin_part_m, near_faces, samples });
    }

    Ok(ParsedLoadCase {
        format: ImportFormat::Json,
        occurrence: raw.occurrence,
        part_name: raw.name,
        center_of_mass_part_m: Some(com_m),
        source_complete: raw.balance.and_then(|b| b.complete),
        times,
        interfaces,
        inertial,
    })
}

/// Parse one RFC-4180 CSV logical record from `bytes` starting at `*pos`.
fn next_csv_record(text: &str, pos: &mut usize) -> Result<Option<Vec<String>>> {
    let bytes = text.as_bytes();
    while *pos < bytes.len() && matches!(bytes.get(*pos), Some(b'\r' | b'\n')) {
        *pos += 1;
    }
    if *pos >= bytes.len() {
        return Ok(None);
    }
    let mut fields = Vec::new();
    loop {
        let mut field = String::new();
        if bytes.get(*pos) == Some(&b'"') {
            *pos += 1;
            loop {
                match bytes.get(*pos) {
                    Some(&b'"') => {
                        *pos += 1;
                        if bytes.get(*pos) == Some(&b'"') {
                            field.push('"');
                            *pos += 1;
                        } else {
                            break;
                        }
                    }
                    Some(&b) => {
                        let ch_start = *pos;
                        let s = text
                            .get(ch_start..)
                            .and_then(|rest| rest.chars().next())
                            .ok_or_else(|| EngineError::invalid("path", "invalid UTF-8 in CSV"))?;
                        field.push(s);
                        *pos += s.len_utf8();
                        let _ = b;
                    }
                    None => return Err(EngineError::invalid("path", "unterminated quoted CSV field")),
                }
                if field.len() > MAX_FIELD_LEN {
                    return Err(EngineError::invalid("path", "CSV field exceeds maximum length"));
                }
            }
            while matches!(bytes.get(*pos), Some(b' ' | b'\t')) {
                *pos += 1;
            }
        } else {
            let start = *pos;
            while let Some(&b) = bytes.get(*pos) {
                if b == b',' || b == b'\r' || b == b'\n' {
                    break;
                }
                *pos += 1;
            }
            let slice = text.get(start..*pos).ok_or_else(|| EngineError::invalid("path", "invalid UTF-8 in CSV"))?;
            if slice.len() > MAX_FIELD_LEN {
                return Err(EngineError::invalid("path", "CSV field exceeds maximum length"));
            }
            field.push_str(slice);
        }
        fields.push(field);
        match bytes.get(*pos) {
            Some(&b',') => {
                *pos += 1;
            }
            Some(&b'\r') => {
                *pos += 1;
                if bytes.get(*pos) == Some(&b'\n') {
                    *pos += 1;
                }
                break;
            }
            Some(&b'\n') | None => {
                if bytes.get(*pos) == Some(&b'\n') {
                    *pos += 1;
                }
                break;
            }
            Some(_) => return Err(EngineError::invalid("path", "unexpected character after quoted CSV field")),
        }
        if fields.len() > 32 {
            return Err(EngineError::invalid("path", "too many columns in CSV row"));
        }
    }
    Ok(Some(fields))
}

/// Undo SolidCraft's OWASP spreadsheet formula prefix (`'` before `=`, `+`, `-`, `@`, `\t`, `\r`).
fn unescape_csv_name(raw: &str) -> &str {
    raw.strip_prefix('\'').filter(|rest| rest.starts_with(['=', '+', '-', '@', '\t', '\r'])).unwrap_or(raw)
}

fn parse_csv_f64(s: &str, col: &str, row_num: usize) -> Result<f64> {
    let v: f64 = s.trim().parse().map_err(|_| EngineError::invalid("path", format!("CSV row {row_num}: invalid `{col}` value `{s}`")))?;
    if !v.is_finite() {
        return Err(EngineError::invalid("path", format!("CSV row {row_num}: `{col}` is not finite")));
    }
    Ok(v)
}

fn parse_csv(text: &str) -> Result<ParsedLoadCase> {
    let mut pos = 0usize;
    let header = next_csv_record(text, &mut pos)?.ok_or_else(|| EngineError::invalid("path", "load case CSV is empty"))?;
    let expected = ["time_s", "source", "name", "fx_n", "fy_n", "fz_n", "mx_nm", "my_nm", "mz_nm"];
    if header.iter().map(String::as_str).collect::<Vec<_>>() != expected {
        return Err(EngineError::invalid("path", format!("unexpected CSV header; expected `{}`", expected.join(","))));
    }

    #[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
    enum CsvSource {
        Interface(u8), // 0 = moving_joint, 1 = rigid_cut, 2 = applied_load
        Weight,
        Inertial,
    }

    type SeriesKey = (CsvSource, String);
    let mut series_order: Vec<SeriesKey> = Vec::new();
    let mut series_data: BTreeMap<SeriesKey, Vec<(f64, [f64; 3], [f64; 3])>> = BTreeMap::new();
    let mut row_num = 1usize;

    while let Some(cols) = next_csv_record(text, &mut pos)? {
        row_num += 1;
        if row_num > MAX_CSV_ROWS {
            return Err(EngineError::invalid("path", format!("CSV exceeds {MAX_CSV_ROWS} rows")));
        }
        if cols.len() != 9 {
            return Err(EngineError::invalid("path", format!("CSV row {row_num}: expected 9 columns, got {}", cols.len())));
        }
        let time = parse_csv_f64(cols.first().map(String::as_str).unwrap_or_default(), "time_s", row_num)?;
        let source_str = cols.get(1).map(String::as_str).unwrap_or_default();
        let raw_name = cols.get(2).map(String::as_str).unwrap_or_default();
        let name = unescape_csv_name(raw_name).to_string();

        if source_str == "bolt" {
            continue;
        }
        let src = match source_str {
            "moving_joint" => CsvSource::Interface(0),
            "rigid_cut" => CsvSource::Interface(1),
            "applied_load" => CsvSource::Interface(2),
            "weight" => CsvSource::Weight,
            "inertial" => CsvSource::Inertial,
            other => return Err(EngineError::invalid("path", format!("CSV row {row_num}: unknown source `{other}`"))),
        };
        if matches!(src, CsvSource::Interface(_)) && name.trim().is_empty() {
            return Err(EngineError::invalid("path", format!("CSV row {row_num}: empty interface name")));
        }
        let fx = parse_csv_f64(cols.get(3).map(String::as_str).unwrap_or_default(), "fx_n", row_num)?;
        let fy = parse_csv_f64(cols.get(4).map(String::as_str).unwrap_or_default(), "fy_n", row_num)?;
        let fz = parse_csv_f64(cols.get(5).map(String::as_str).unwrap_or_default(), "fz_n", row_num)?;
        let moment = if src == CsvSource::Weight {
            let opt_m = |idx: usize, col: &str| -> Result<f64> {
                let s = cols.get(idx).map(String::as_str).unwrap_or_default().trim();
                if s.is_empty() { Ok(0.0) } else { parse_csv_f64(s, col, row_num) }
            };
            [opt_m(6, "mx_nm")?, opt_m(7, "my_nm")?, opt_m(8, "mz_nm")?]
        } else {
            [
                parse_csv_f64(cols.get(6).map(String::as_str).unwrap_or_default(), "mx_nm", row_num)?,
                parse_csv_f64(cols.get(7).map(String::as_str).unwrap_or_default(), "my_nm", row_num)?,
                parse_csv_f64(cols.get(8).map(String::as_str).unwrap_or_default(), "mz_nm", row_num)?,
            ]
        };

        let key = match src {
            CsvSource::Weight => (CsvSource::Weight, "weight".to_string()),
            CsvSource::Inertial => (CsvSource::Inertial, "inertial".to_string()),
            CsvSource::Interface(k) => (CsvSource::Interface(k), name),
        };
        if !series_data.contains_key(&key) {
            if series_data.len() >= MAX_INTERFACES + 2 {
                return Err(EngineError::invalid("path", format!("too many interfaces in CSV (at most {MAX_INTERFACES})")));
            }
            series_order.push(key.clone());
        }
        let entries = series_data.entry(key).or_default();
        if entries.len() >= MAX_INSTANTS {
            return Err(EngineError::invalid("path", format!("too many instants in CSV (at most {MAX_INSTANTS})")));
        }
        if let Some(last) = entries.last()
            && time <= last.0
        {
            return Err(EngineError::invalid("path", format!("CSV row {row_num}: times must strictly increase within each source")));
        }
        entries.push((time, [fx, fy, fz], moment));
    }

    let weight_series = series_data
        .get(&(CsvSource::Weight, "weight".to_string()))
        .ok_or_else(|| EngineError::invalid("path", "load case CSV is missing `weight` rows"))?;
    let inertial_series = series_data
        .get(&(CsvSource::Inertial, "inertial".to_string()))
        .ok_or_else(|| EngineError::invalid("path", "load case CSV is missing `inertial` rows"))?;
    if weight_series.is_empty() {
        return Err(EngineError::invalid("path", "load case CSV contains no instants"));
    }
    if weight_series.len() != inertial_series.len() {
        return Err(EngineError::invalid("path", "CSV `weight` and `inertial` row counts do not match"));
    }
    let times: Vec<f64> = weight_series.iter().map(|s| s.0).collect();
    let time_span = times.last().zip(times.first()).map_or(0.0, |(last, first)| (last - first).abs());
    let mut inertial = Vec::with_capacity(times.len());
    for (idx, ((w, i), &t)) in weight_series.iter().zip(inertial_series).zip(&times).enumerate() {
        if (i.0 - t).abs() > same_time_tol(i.0, t, time_span) {
            return Err(EngineError::invalid("path", format!("CSV `inertial` time mismatch at sample {idx}")));
        }
        inertial.push(ParsedInertial {
            linear_accel_part: None,
            omega_part: None,
            alpha_part: None,
            weight_n: w.1,
            inertial_force_n: i.1,
            inertial_moment_nm: i.2,
        });
    }

    let mut interfaces = Vec::new();
    let mut seen_iface_names = BTreeSet::new();
    for key in series_order {
        let CsvSource::Interface(kind_code) = key.0 else { continue };
        let kind = match kind_code {
            0 => InterfaceKind::MovingJoint,
            1 => InterfaceKind::RigidCut,
            _ => InterfaceKind::AppliedLoad,
        };
        if !seen_iface_names.insert(key.1.clone()) {
            return Err(EngineError::invalid("path", format!("duplicate interface `{}` in CSV", key.1)));
        }
        let rows = series_data.get(&key).map(Vec::as_slice).unwrap_or_default();
        if rows.len() != times.len() {
            return Err(EngineError::invalid("path", format!("CSV interface `{}` has {} rows, expected {}", key.1, rows.len(), times.len())));
        }
        let mut samples = Vec::with_capacity(rows.len());
        for (idx, (row, &t)) in rows.iter().zip(&times).enumerate() {
            if (row.0 - t).abs() > same_time_tol(row.0, t, time_span) {
                return Err(EngineError::invalid("path", format!("CSV interface `{}` time mismatch at sample {idx}", key.1)));
            }
            samples.push((row.1, row.2));
        }
        interfaces.push(ParsedInterface { name: key.1, kind, origin_part_m: None, near_faces: Vec::new(), samples });
    }

    Ok(ParsedLoadCase {
        format: ImportFormat::Csv,
        occurrence: None,
        part_name: "LoadCase".to_string(),
        center_of_mass_part_m: None,
        source_complete: None,
        times,
        interfaces,
        inertial,
    })
}

fn select_instants(lc: &ParsedLoadCase, params: &ImportParams) -> Result<Vec<(usize, Vec<String>)>> {
    if params.times.is_some() && params.indices.is_some() {
        return Err(EngineError::invalid("times", "give `times` or `indices`, not both"));
    }
    if params.select.is_some() && (params.times.is_some() || params.indices.is_some()) {
        return Err(EngineError::invalid("select", "cannot combine `select` with `times` or `indices`"));
    }

    if let Some(indices) = &params.indices {
        if indices.is_empty() {
            return Err(EngineError::invalid("indices", "give at least one sample index"));
        }
        if indices.len() > MAX_SELECTED_STEPS {
            return Err(EngineError::invalid("indices", format!("at most {MAX_SELECTED_STEPS} steps may be selected")));
        }
        let mut out = Vec::new();
        let mut seen = BTreeSet::new();
        for &idx in indices {
            if idx >= lc.times.len() {
                return Err(EngineError::invalid("indices", format!("sample index {idx} out of range (0..{})", lc.times.len())));
            }
            if seen.insert(idx) {
                out.push((idx, vec![format!("index {idx}")]));
            }
        }
        return Ok(out);
    }

    if let Some(times) = &params.times {
        if times.is_empty() {
            return Err(EngineError::invalid("times", "give at least one time"));
        }
        if times.len() > MAX_SELECTED_STEPS {
            return Err(EngineError::invalid("times", format!("at most {MAX_SELECTED_STEPS} steps may be selected")));
        }
        let mut out = Vec::new();
        let mut seen = BTreeSet::new();
        let span = lc.times.last().zip(lc.times.first()).map_or(0.0, |(last, first)| (last - first).abs());
        for &want in times {
            if !want.is_finite() {
                return Err(EngineError::invalid("times", "time must be finite"));
            }
            let Some((best_idx, &best_t)) = lc.times.iter().enumerate().min_by(|(_, a), (_, b)| (*a - want).abs().total_cmp(&(*b - want).abs()))
            else {
                return Err(EngineError::invalid("path", "load case has no instants"));
            };
            let tol = if lc.times.len() == 1 {
                same_time_tol(best_t, want, 0.0)
            } else {
                let prev = best_idx.checked_sub(1).and_then(|i| lc.times.get(i)).map_or(0.0, |t| (best_t - *t).abs());
                let next = lc.times.get(best_idx + 1).map_or(0.0, |t| (*t - best_t).abs());
                let spacing = if want < best_t && prev > 0.0 {
                    prev
                } else if want > best_t && next > 0.0 {
                    next
                } else {
                    prev.max(next)
                };
                TIME_MATCH_FRAC * spacing + same_time_tol(best_t, want, span)
            };
            if (best_t - want).abs() > tol {
                let first = lc.times.first().copied().unwrap_or(0.0);
                let last = lc.times.last().copied().unwrap_or(0.0);
                return Err(EngineError::invalid("times", format!("time {want} s not found in load case ({first}..{last} s)")));
            }
            if seen.insert(best_idx) {
                out.push((best_idx, vec![format!("time {best_t} s")]));
            }
        }
        return Ok(out);
    }

    match params.select.unwrap_or(SelectMode::Peaks) {
        SelectMode::All => {
            if lc.times.len() > MAX_SELECTED_STEPS {
                return Err(EngineError::invalid(
                    "select",
                    format!("load case has {} instants (max {MAX_SELECTED_STEPS} for `all`); use `peaks`, `times`, or `indices`", lc.times.len()),
                ));
            }
            Ok((0..lc.times.len()).map(|i| (i, vec![format!("instant {i}")])).collect())
        }
        SelectMode::Peaks => {
            let mut chosen: BTreeMap<usize, Vec<String>> = BTreeMap::new();
            for iface in &lc.interfaces {
                let (mut idx_f, mut max_f) = (0usize, -1.0_f64);
                let (mut idx_m, mut max_m) = (0usize, -1.0_f64);
                for (i, (f, m)) in iface.samples.iter().enumerate() {
                    let fnm = norm(*f);
                    let mnm = norm(*m);
                    if fnm > max_f {
                        max_f = fnm;
                        idx_f = i;
                    }
                    if mnm > max_m {
                        max_m = mnm;
                        idx_m = i;
                    }
                }
                let (mut idx_c, mut max_c) = (0usize, -1.0_f64);
                for (i, (f, m)) in iface.samples.iter().enumerate() {
                    let sf = if max_f > 0.0 { norm(*f) / max_f } else { 0.0 };
                    let sm = if max_m > 0.0 { norm(*m) / max_m } else { 0.0 };
                    if sf + sm > max_c {
                        max_c = sf + sm;
                        idx_c = i;
                    }
                }
                chosen.entry(idx_f).or_default().push(format!("{}: max_force", iface.name));
                chosen.entry(idx_m).or_default().push(format!("{}: max_moment", iface.name));
                chosen.entry(idx_c).or_default().push(format!("{}: combined", iface.name));
            }
            let (mut idx_if, mut max_if) = (0usize, -1.0_f64);
            let (mut idx_im, mut max_im) = (0usize, -1.0_f64);
            let (mut idx_w, mut max_w) = (0usize, -1.0_f64);
            for (i, s) in lc.inertial.iter().enumerate() {
                let fi = norm(s.inertial_force_n);
                let mi = norm(s.inertial_moment_nm);
                let wi = s.omega_part.map(norm).unwrap_or(0.0);
                if fi > max_if {
                    max_if = fi;
                    idx_if = i;
                }
                if mi > max_im {
                    max_im = mi;
                    idx_im = i;
                }
                if wi > max_w {
                    max_w = wi;
                    idx_w = i;
                }
            }
            if max_if > 0.0 {
                chosen.entry(idx_if).or_default().push("inertial: max_inertial_force".to_string());
            }
            if max_im > 0.0 {
                chosen.entry(idx_im).or_default().push("inertial: max_inertial_moment".to_string());
            }
            if max_w > 0.0 {
                chosen.entry(idx_w).or_default().push("inertial: max_angular_velocity".to_string());
            }
            if chosen.is_empty() {
                chosen.entry(0).or_default().push("initial instant".to_string());
            }
            if chosen.len() > MAX_SELECTED_STEPS {
                return Err(EngineError::invalid(
                    "select",
                    format!("{} peak instants exceed cap ({MAX_SELECTED_STEPS}); pass `times` or `indices`", chosen.len()),
                ));
            }
            Ok(chosen.into_iter().collect())
        }
    }
}

fn find_instance_by_occurrence<'a>(instances: &'a [PartInstance], occ: Option<u64>, name: &str) -> Option<&'a PartInstance> {
    if let Some(id) = occ {
        let mut by_occ = instances.iter().filter(|i| i.occurrence_path.last().copied() == Some(id));
        if let (Some(first), None) = (by_occ.next(), by_occ.next()) {
            return Some(first);
        }
    }
    let mut by_name = instances.iter().filter(|i| i.name == name);
    match (by_name.next(), by_name.next()) {
        (Some(first), None) => Some(first),
        _ => None,
    }
}

fn all_model_bodies(design: Option<&Design>, model: &Model) -> Vec<String> {
    if let Some(d) = design {
        let mut out = Vec::new();
        for s in &d.bodies {
            let name = d.cell_source(&s.name).unwrap_or(&s.name).to_string();
            if !out.contains(&name) {
                out.push(name);
            }
        }
        return out;
    }
    let mut out = Vec::new();
    for e in model.classification().entities() {
        if !out.contains(&e.body) {
            out.push(e.body.clone());
        }
    }
    out
}

fn body_exists(design: Option<&Design>, model: &Model, body: &str) -> bool {
    let in_design = design.is_some_and(|d| !bodies_for(d, body).is_empty());
    let in_mesh = model.classification().entities().iter().any(|e| e.body == body);
    in_design || in_mesh
}

fn resolve_target_part(s: &Session, params: &ImportParams, lc: &ParsedLoadCase) -> Result<(Vec<String>, [f64; 16])> {
    if params.instance.is_some() && params.body.is_some() {
        return Err(EngineError::invalid("instance", "give `instance` or `body`, not both"));
    }
    let local_frame = params.local_frame.unwrap_or(false);
    let design = s.design.as_deref();

    let instance_transform = |body: &str| {
        if local_frame {
            PartInstance::IDENTITY_TRANSFORM
        } else {
            s.model.instance_of_body(body).map_or(PartInstance::IDENTITY_TRANSFORM, |i| i.transform)
        }
    };

    if let Some(key) = &params.instance {
        let inst = s.model.instance(key).ok_or_else(|| EngineError::invalid("instance", format!("part instance `{key}` not found")))?;
        if inst.bodies.is_empty() {
            return Err(EngineError::invalid("instance", format!("part instance `{key}` owns no bodies")));
        }
        let transform = if local_frame { PartInstance::IDENTITY_TRANSFORM } else { inst.transform };
        return Ok((inst.bodies.clone(), transform));
    }

    if let Some(body) = &params.body {
        if !body_exists(design, &s.model, body) {
            return Err(EngineError::invalid("body", format!("body `{body}` not found in the design or tagged mesh")));
        }
        return Ok((vec![body.clone()], instance_transform(body)));
    }

    if !s.model.instances().is_empty()
        && let Some(inst) = find_instance_by_occurrence(s.model.instances(), lc.occurrence, &lc.part_name)
        && !inst.bodies.is_empty()
    {
        let transform = if local_frame { PartInstance::IDENTITY_TRANSFORM } else { inst.transform };
        return Ok((inst.bodies.clone(), transform));
    }

    let bodies = all_model_bodies(design, &s.model);
    if bodies.iter().any(|b| b == &lc.part_name) {
        return Ok((vec![lc.part_name.clone()], instance_transform(&lc.part_name)));
    }
    if bodies.len() == 1 {
        let transform = instance_transform(&bodies[0]);
        return Ok((bodies, transform));
    }
    if bodies.is_empty() {
        return Err(EngineError::Params("no open design or tagged mesh body; open a part or pass `body` / `interfaces`".to_string()));
    }
    Err(EngineError::invalid("body", format!("multiple bodies in model ({}); pass `instance` or `body`", bodies.join(", "))))
}

/// Check that persistent face `face` exists on `body` (in the open design or mesh classification).
fn verify_face_on_body(design: Option<&Design>, model: &Model, iface_name: &str, body: &str, face: &str) -> Result<GeometryRef> {
    let gref = GeometryRef::face(body, face).map_err(|e| EngineError::invalid("interfaces", format!("interface `{iface_name}`: {e}")))?;
    if let Some(d) = design {
        let shapes: Vec<&Shape> = bodies_for(d, body);
        if !shapes.is_empty() {
            let found = shapes.iter().any(|shape| FaceNames::new(shape).indices(&gref).next().is_some());
            if found {
                return Ok(gref);
            }
            return Err(EngineError::Params(format!("interface `{iface_name}`: face `{face}` not found on body `{body}`")));
        }
    }
    let class = model.classification();
    if !class.tags_selected_by(&gref).is_empty() {
        return Ok(gref);
    }
    if class.entities().iter().any(|e| e.body == body) {
        return Err(EngineError::Params(format!("interface `{iface_name}`: face `{face}` not found on body `{body}`")));
    }
    Err(EngineError::Params(format!("interface `{iface_name}`: body `{body}` not found")))
}

/// Find which body in `bodies` owns persistent face `face`, failing with a named error if missing
/// or ambiguous across bodies.
fn resolve_face_in_bodies(design: Option<&Design>, model: &Model, iface_name: &str, bodies: &[String], face: &str) -> Result<GeometryRef> {
    if bodies.len() == 1
        && let Some(only) = bodies.first()
    {
        return verify_face_on_body(design, model, iface_name, only, face);
    }
    let mut found: Vec<GeometryRef> = Vec::new();
    for body in bodies {
        if let Ok(gref) = verify_face_on_body(design, model, iface_name, body, face) {
            found.push(gref);
        }
    }
    if found.len() > 1 {
        let names: Vec<&str> = found.iter().map(|g| g.body.as_str()).collect();
        return Err(EngineError::Params(format!(
            "interface `{iface_name}`: face `{face}` is on several bodies [{}]; set `interfaces[].body`",
            names.join(", ")
        )));
    }
    if let Some(gref) = found.pop() {
        return Ok(gref);
    }
    Err(EngineError::Params(format!("interface `{iface_name}`: face `{face}` not found on bodies [{}]", bodies.join(", "))))
}

fn resolve_interfaces(
    s: &Session,
    params: &ImportParams,
    lc: &ParsedLoadCase,
    bodies: &[String],
    transform: &[f64; 16],
) -> Result<Vec<ResolvedInterface>> {
    let mut overrides: BTreeMap<String, &InterfaceOverride> = BTreeMap::new();
    for ov in params.interfaces.iter().flatten() {
        if ov.interface.trim().is_empty() || ov.interface.len() > MAX_FIELD_LEN {
            return Err(EngineError::invalid("interfaces", "interface name must be non-empty"));
        }
        if ov.set.is_some() && ov.faces.is_some() {
            return Err(EngineError::invalid("interfaces", format!("interface `{}`: give `set` or `faces`, not both", ov.interface)));
        }
        if ov.set.is_some() && ov.body.is_some() {
            return Err(EngineError::invalid("interfaces", format!("interface `{}`: `body` cannot be paired with `set`", ov.interface)));
        }
        if let Some(pt) = ov.point {
            check_finite_vec3(&format!("interface `{}` point", ov.interface), pt)?;
        }
        if overrides.insert(ov.interface.clone(), ov).is_some() {
            return Err(EngineError::invalid("interfaces", format!("duplicate mapping for interface `{}`", ov.interface)));
        }
    }

    for key in overrides.keys() {
        if !lc.interfaces.iter().any(|i| &i.name == key) {
            return Err(EngineError::invalid("interfaces", format!("unknown interface `{key}` (not in load case file)")));
        }
    }

    let design = s.design.as_deref();
    let mut resolved = Vec::with_capacity(lc.interfaces.len());

    for iface in &lc.interfaces {
        let ov = overrides.get(&iface.name).copied();
        let target = if let Some(ov) = ov {
            if let Some(set_name) = &ov.set {
                if s.model.set(set_name).is_none() {
                    return Err(EngineError::invalid("interfaces", format!("interface `{}`: set `{set_name}` does not exist", iface.name)));
                }
                if !s.model.elements().is_empty() {
                    s.model.resolve_set(set_name)?;
                }
                TargetSet::Existing(set_name.clone())
            } else if let Some(faces) = &ov.faces {
                if faces.is_empty() {
                    return Err(EngineError::invalid("interfaces", format!("interface `{}`: `faces` must not be empty", iface.name)));
                }
                if faces.len() > MAX_FACES_PER_IFACE {
                    return Err(EngineError::invalid("interfaces", format!("interface `{}`: too many faces", iface.name)));
                }
                let refs = match ov.body.as_deref() {
                    Some(b) => faces.iter().map(|f| verify_face_on_body(design, &s.model, &iface.name, b, f)).collect::<Result<Vec<_>>>()?,
                    None => faces.iter().map(|f| resolve_face_in_bodies(design, &s.model, &iface.name, bodies, f)).collect::<Result<Vec<_>>>()?,
                };
                TargetSet::NewFaces(refs)
            } else if !iface.near_faces.is_empty() {
                let refs = match ov.body.as_deref() {
                    Some(b) => {
                        iface.near_faces.iter().map(|f| verify_face_on_body(design, &s.model, &iface.name, b, f)).collect::<Result<Vec<_>>>()?
                    }
                    None => iface
                        .near_faces
                        .iter()
                        .map(|f| resolve_face_in_bodies(design, &s.model, &iface.name, bodies, f))
                        .collect::<Result<Vec<_>>>()?,
                };
                TargetSet::NewFaces(refs)
            } else {
                return Err(EngineError::invalid(
                    "interfaces",
                    format!("interface `{}` has no face references in the file; specify `set` or `faces`", iface.name),
                ));
            }
        } else if !iface.near_faces.is_empty() {
            let refs =
                iface.near_faces.iter().map(|f| resolve_face_in_bodies(design, &s.model, &iface.name, bodies, f)).collect::<Result<Vec<_>>>()?;
            TargetSet::NewFaces(refs)
        } else {
            return Err(EngineError::invalid(
                "interfaces",
                format!("interface `{}` has no face references in the file; map it in `interfaces`", iface.name),
            ));
        };

        let point_world_m = ov.and_then(|o| o.point).or_else(|| iface.origin_part_m.map(|p| transform_point(transform, p)));

        resolved.push(ResolvedInterface { name: iface.name.clone(), kind: iface.kind, target, point_world_m });
    }

    Ok(resolved)
}

/// Sanitize a base name and append a suffix while keeping `<= MAX_NAME_LEN` and unique across `taken`.
fn alloc_name(prefix: &str, suffix: &str, taken: &mut BTreeSet<String>) -> String {
    let raw = if suffix.is_empty() { prefix.to_string() } else { format!("{prefix}_{suffix}") };
    let base = suggest_name(&raw).unwrap_or_else(|| "LC".to_string());
    if !taken.contains(&base) {
        taken.insert(base.clone());
        return base;
    }
    for n in 2usize..100_000 {
        let tag = format!("_{n}");
        let max_stem = MAX_NAME_LEN.saturating_sub(tag.len());
        let stem: String = base.chars().take(max_stem).collect();
        let candidate = format!("{stem}{tag}");
        if !taken.contains(&candidate) {
            taken.insert(candidate.clone());
            return candidate;
        }
    }
    base
}

fn slot_xyz(mesh: &Mesh, slot: usize) -> Option<[f64; 3]> {
    mesh.xyz.get(slot).copied().or_else(|| slot.checked_sub(mesh.labels.len()).and_then(|i| mesh.points.get(i)).map(|p| p.xyz))
}

/// Sum nodal forces and moments (about `about`) of a static step's assembled load vector.
fn step_resultant(model: &Model, step: &Step, about: [f64; 3], max_dofs: usize) -> Result<([f64; 3], [f64; 3])> {
    let resolved = model.resolve()?;
    let mesh = Mesh::new(model, &resolved, max_dofs)?;
    let active = vec![true; mesh.dofs()];
    let f = assemble_loads(model, &resolved, &mesh, step, &active)?;
    let mut force = [0.0; 3];
    let mut moment = [0.0; 3];
    let mut nodal_f: BTreeMap<usize, [f64; 3]> = BTreeMap::new();
    for (dof, &val) in f.iter().enumerate() {
        if val == 0.0 {
            continue;
        }
        let Some((slot, kind)) = mesh.layout.locate(dof) else { continue };
        match kind {
            DofKind::Ux => {
                force[0] += val;
                nodal_f.entry(slot).or_default()[0] += val;
            }
            DofKind::Uy => {
                force[1] += val;
                nodal_f.entry(slot).or_default()[1] += val;
            }
            DofKind::Uz => {
                force[2] += val;
                nodal_f.entry(slot).or_default()[2] += val;
            }
            DofKind::Rx => moment[0] += val,
            DofKind::Ry => moment[1] += val,
            DofKind::Rz => moment[2] += val,
            _ => {}
        }
    }
    for (slot, fv) in nodal_f {
        if let Some(p) = slot_xyz(&mesh, slot) {
            let r = [p[0] - about[0], p[1] - about[1], p[2] - about[2]];
            let m = cross(r, fv);
            for k in 0..3 {
                moment[k] += m[k];
            }
        }
    }
    Ok((force, moment))
}

/// Compute mass, centre of mass and 3x3 inertia tensor of `body_set` on the meshed model by
/// evaluating unit `Gravity` (including shell eccentricity couples) and, when requested, unit
/// `Centrifugal` angular accelerations via `step_resultant`.
fn mesh_mass_properties(base_model: &Model, body_set: &str, max_dofs: usize, need_inertia: bool) -> Result<MeshMassProperties> {
    let mut probe = base_model.clone();
    let mut taken_loads: BTreeSet<String> = probe.loads().keys().cloned().collect();
    let mut taken_steps: BTreeSet<String> = probe.steps().iter().map(|st| st.name.clone()).collect();
    let mut gravity_probe = |suffix: &str, acceleration: [f64; 3]| -> Result<([f64; 3], [f64; 3])> {
        let lname = alloc_name("probe", suffix, &mut taken_loads);
        let sname = alloc_name("probe", &format!("{suffix}_step"), &mut taken_steps);
        probe.add_load(&lname, Load::Gravity { acceleration, set: Some(body_set.to_string()) })?;
        let mut st = Step::new(&sname, Procedure::Static {});
        st.loads.insert(lname);
        probe.add_step(st.clone(), None)?;
        step_resultant(&probe, &st, [0.0; 3], max_dofs)
    };
    let (f_gx, m_gx) = gravity_probe("grav_x", [1.0, 0.0, 0.0])?;
    let mass = f_gx[0];
    if !(mass > 0.0 && mass.is_finite()) {
        return Err(EngineError::Params(format!("body set `{body_set}` has zero mass on the mesh; assign a material density first")));
    }
    let (_, m_gy) = gravity_probe("grav_y", [0.0, 1.0, 0.0])?;
    // For g = e_x, M = r_com × e_x = [0, z_com, -y_com] * m; for g = e_y, M_z = m * x_com.
    let com = [m_gy[2] / mass, -m_gx[2] / mass, m_gx[1] / mass];

    let mut inertia = [[0.0; 3]; 3];
    if need_inertia {
        for axis_idx in 0..3 {
            let mut axis = [0.0; 3];
            if let Some(a) = axis.get_mut(axis_idx) {
                *a = 1.0;
            }
            let lname = alloc_name("probe", &format!("rot_{axis_idx}"), &mut taken_loads);
            let sname = alloc_name("probe", &format!("rot_step_{axis_idx}"), &mut taken_steps);
            probe.add_load(
                &lname,
                Load::Centrifugal { angular_velocity: 0.0, angular_acceleration: Some(1.0), point: com, axis, set: Some(body_set.to_string()) },
            )?;
            let mut st = Step::new(&sname, Procedure::Static {});
            st.loads.insert(lname);
            probe.add_step(st.clone(), None)?;
            let (_, m_vec) = step_resultant(&probe, &st, com, max_dofs)?;
            // Rotational load with α = e_j gives moment −I e_j about com.
            for (row, &val) in m_vec.iter().enumerate() {
                if let Some(cell) = inertia.get_mut(row).and_then(|r| r.get_mut(axis_idx)) {
                    *cell = -val;
                }
            }
        }
    }

    Ok(MeshMassProperties { mass, center_of_mass: com, inertia })
}

/// Solve `3x3` system `a * x = b` by Gaussian elimination with partial pivoting.
fn solve_3x3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for col in 0..3 {
        let mut piv_row = col;
        let mut piv_val = a[col][col].abs();
        for (r, row) in a.iter().enumerate().skip(col + 1) {
            if row[col].abs() > piv_val {
                piv_val = row[col].abs();
                piv_row = r;
            }
        }
        if piv_val == 0.0 {
            return None;
        }
        if piv_row != col {
            a.swap(col, piv_row);
            b.swap(col, piv_row);
        }
        let diag = a[col][col];
        let piv_vals = a[col];
        for r in (col + 1)..3 {
            let factor = a[r][col] / diag;
            a[r][col] = 0.0;
            for (dst, &pv) in a[r].iter_mut().zip(&piv_vals).skip(col + 1) {
                *dst -= factor * pv;
            }
            b[r] -= factor * b[col];
        }
    }
    let mut x = [0.0; 3];
    for i in (0..3).rev() {
        let mut sum = b[i];
        for c in (i + 1)..3 {
            sum -= a[i][c] * x[c];
        }
        x[i] = sum / a[i][i];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// Compute area-weighted or nodal centroid of an existing set on the mesh.
fn set_centroid(model: &Model, set_name: &str) -> Result<[f64; 3]> {
    let resolved = model.resolve_set(set_name)?;
    if !resolved.faces.is_empty() {
        let mut area = 0.0;
        let mut weighted = [0.0; 3];
        for f in &resolved.faces {
            let labels = model
                .face_nodes(*f)
                .ok_or_else(|| EngineError::Params(format!("set `{set_name}`: element {} face {} missing", f.element, f.face)))?;
            // `face_nodes` lists corners first (3 for linear/quadratic triangles, 4 for quads) followed by midside nodes.
            let corners = match labels.len() {
                3 | 6 => 3,
                4 | 8 => 4,
                _ => continue,
            };
            let pts: Vec<[f64; 3]> = labels.iter().take(corners).filter_map(|n| model.node(*n).map(|p| p.xyz)).collect();
            if pts.len() != corners {
                continue;
            }
            let Some(&p0) = pts.first() else { continue };
            for i in 1..(pts.len() - 1) {
                if let (Some(&p1), Some(&p2)) = (pts.get(i), pts.get(i + 1)) {
                    let e1 = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
                    let e2 = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
                    let tri_area = 0.5 * norm(cross(e1, e2));
                    area += tri_area;
                    for k in 0..3 {
                        weighted[k] += tri_area * (p0[k] + p1[k] + p2[k]) / 3.0;
                    }
                }
            }
        }
        if area > 0.0 {
            return Ok(weighted.map(|v| v / area));
        }
    }
    if !resolved.nodes.is_empty() {
        let mut sum = [0.0; 3];
        let mut count = 0usize;
        for label in &resolved.nodes {
            if let Some(n) = model.node(*label) {
                for (s, &x) in sum.iter_mut().zip(&n.xyz) {
                    *s += x;
                }
                count += 1;
            }
        }
        if count > 0 {
            return Ok(sum.map(|v| v / count as f64));
        }
    }
    Err(EngineError::invalid(
        "interfaces",
        format!("cannot infer application `point` for set `{set_name}` without a mesh; mesh the part or specify `point`"),
    ))
}

fn add_rotational_loads(
    model: &mut Model,
    step: &mut Step,
    step_name: &str,
    omega: [f64; 3],
    alpha: [f64; 3],
    point: [f64; 3],
    body_set: Option<&str>,
    taken_loads: &mut BTreeSet<String>,
) -> Result<Vec<String>> {
    let w_mag = norm(omega);
    let a_mag = norm(alpha);
    if w_mag == 0.0 && a_mag == 0.0 {
        return Ok(Vec::new());
    }
    let set = body_set.map(str::to_string);
    let mut created = Vec::new();
    if w_mag > 0.0 && a_mag > 0.0 {
        let u_w = omega.map(|c| c / w_mag);
        let u_a = alpha.map(|c| c / a_mag);
        if cross(u_w, u_a) == [0.0; 3] {
            let alpha_signed = dot(alpha, u_w);
            let name = alloc_name(step_name, "centrifugal", taken_loads);
            model.add_load(
                &name,
                Load::Centrifugal {
                    angular_velocity: w_mag,
                    angular_acceleration: (alpha_signed != 0.0).then_some(alpha_signed),
                    point,
                    axis: u_w,
                    set,
                },
            )?;
            step.loads.insert(name.clone());
            created.push(name);
            return Ok(created);
        }
    }
    if w_mag > 0.0 {
        let u_w = omega.map(|c| c / w_mag);
        let name = alloc_name(step_name, "centrifugal", taken_loads);
        model.add_load(&name, Load::Centrifugal { angular_velocity: w_mag, angular_acceleration: None, point, axis: u_w, set: set.clone() })?;
        step.loads.insert(name.clone());
        created.push(name);
    }
    if a_mag > 0.0 {
        let u_a = alpha.map(|c| c / a_mag);
        let name = alloc_name(step_name, "euler", taken_loads);
        model.add_load(&name, Load::Centrifugal { angular_velocity: 0.0, angular_acceleration: Some(a_mag), point, axis: u_a, set })?;
        step.loads.insert(name.clone());
        created.push(name);
    }
    Ok(created)
}

fn import(s: &mut Session, p: &Value) -> Result<Value> {
    let path = file_param(s, p, "path", Access::Read)?;
    let params: ImportParams = serde_json::from_value(p.clone()).map_err(|e| EngineError::Params(format!("model.load_case.import: {e}")))?;
    let format = detect_format(&path, params.format)?;

    if let Some(prefix) = &params.prefix {
        check_name("prefix", prefix)?;
    }

    let mut bcs = Vec::new();
    let mut seen_bcs = BTreeSet::new();
    for bc in params.boundary_conditions.iter().flatten() {
        if s.model.boundary_condition(bc).is_none() {
            return Err(EngineError::invalid("boundary_conditions", format!("boundary condition `{bc}` does not exist")));
        }
        if seen_bcs.insert(bc.clone()) {
            bcs.push(bc.clone());
        }
    }

    let bytes = super::file::read_file(&path, MAX_INPUT_BYTES)?;
    let text = std::str::from_utf8(&bytes).map_err(|_| EngineError::invalid("path", "load case file is not valid UTF-8"))?;
    let lc = match format {
        ImportFormat::Json => parse_json(text)?,
        ImportFormat::Csv => parse_csv(text)?,
    };

    let selected = select_instants(&lc, &params)?;
    let (bodies, transform) = resolve_target_part(s, &params, &lc)?;
    let resolved_ifaces = resolve_interfaces(s, &params, &lc, &bodies, &transform)?;

    let prefix = match &params.prefix {
        Some(pr) => pr.clone(),
        None => suggest_name(&lc.part_name).unwrap_or_else(|| "LC".to_string()),
    };

    let mut next_model = s.model.clone();
    let mut taken_sets: BTreeSet<String> = next_model.sets().keys().cloned().collect();
    let mut taken_loads: BTreeSet<String> = next_model.loads().keys().cloned().collect();
    let mut taken_steps: BTreeSet<String> = next_model.steps().iter().map(|st| st.name.clone()).collect();

    // Create the part body set so gravity/centrifugal loads scope cleanly to this part.
    let body_refs: Vec<GeometryRef> = bodies.iter().map(GeometryRef::body).collect::<std::result::Result<Vec<_>, _>>()?;
    let body_set = alloc_name(&prefix, "body", &mut taken_sets);
    next_model.add_set(&body_set, Set::of_geometry(body_refs))?;

    let mut warnings = Vec::new();
    let mut iface_sets = Vec::with_capacity(resolved_ifaces.len());
    let mut iface_points = Vec::with_capacity(resolved_ifaces.len());
    let mut iface_summary = Vec::with_capacity(resolved_ifaces.len());

    for iface in &resolved_ifaces {
        let set_name = match &iface.target {
            TargetSet::Existing(existing) => existing.clone(),
            TargetSet::NewFaces(refs) => {
                let sname = alloc_name(&prefix, &format!("if_{}", iface.name), &mut taken_sets);
                next_model.add_set(&sname, Set::of_geometry(refs.clone()))?;
                sname
            }
        };
        let point = match iface.point_world_m {
            Some(pt) => pt,
            None => set_centroid(&next_model, &set_name)?,
        };
        iface_sets.push(set_name.clone());
        iface_points.push(point);
        iface_summary.push(json!({
            "name": iface.name,
            "kind": iface.kind.as_str(),
            "set": set_name,
            "point": point,
        }));
    }

    // For CSV (where accelerations aren't stored directly), extract mass properties from the mesh.
    let needs_csv_mass = lc.format == ImportFormat::Csv
        && selected.iter().any(|&(idx, _)| {
            lc.inertial.get(idx).is_some_and(|s| norm(s.weight_n) > 0.0 || norm(s.inertial_force_n) > 0.0 || norm(s.inertial_moment_nm) > 0.0)
        });
    let needs_csv_inertia =
        lc.format == ImportFormat::Csv && selected.iter().any(|&(idx, _)| lc.inertial.get(idx).is_some_and(|s| norm(s.inertial_moment_nm) > 0.0));
    let max_dofs = s.limits.max_dofs.min(fieldcraft_solver::Limits::MAX_DOFS);
    let csv_mass = if needs_csv_mass { Some(mesh_mass_properties(&next_model, &body_set, max_dofs, needs_csv_inertia)?) } else { None };

    let com_world = match lc.center_of_mass_part_m {
        Some(com_part) => transform_point(&transform, com_part),
        None => csv_mass.as_ref().map_or([0.0; 3], |m| m.center_of_mass),
    };

    let is_2d_model = next_model.sections().values().any(|sec| {
        matches!(
            sec.kind,
            fieldcraft_model::SectionKind::PlaneStress { .. }
                | fieldcraft_model::SectionKind::PlaneStrain { .. }
                | fieldcraft_model::SectionKind::GeneralizedPlaneStrain { .. }
                | fieldcraft_model::SectionKind::Axisymmetric { .. }
        )
    });
    if lc.source_complete == Some(false) {
        warnings.push(
            "source load case marks `balance.complete = false` (omitted interface or motion stop): imported loads may be incomplete even when mesh residuals are zero"
                .to_string(),
        );
    }
    let can_check_residual = !next_model.elements().is_empty() && !next_model.sections().is_empty() && !next_model.materials().is_empty();
    let mut step_summaries = Vec::with_capacity(selected.len());

    for (order_idx, (sample_idx, reasons)) in selected.into_iter().enumerate() {
        let time = lc.times.get(sample_idx).copied().ok_or_else(|| EngineError::Internal {
            command: "model.load_case.import".into(),
            message: format!("missing time for sample {sample_idx}"),
        })?;
        let in_sample = lc.inertial.get(sample_idx).ok_or_else(|| EngineError::Internal {
            command: "model.load_case.import".into(),
            message: format!("missing inertial sample {sample_idx}"),
        })?;

        let step_name = alloc_name(&prefix, &(order_idx + 1).to_string(), &mut taken_steps);
        let mut step = Step::new(&step_name, Procedure::Static {});
        for bc in &bcs {
            step.boundary_conditions.insert(bc.clone());
        }
        let mut created_loads = Vec::new();

        for (i_idx, iface) in lc.interfaces.iter().enumerate() {
            let Some(&(f_part, m_part)) = iface.samples.get(sample_idx) else { continue };
            let force = rotate_vec(&transform, f_part);
            let moment = rotate_vec(&transform, m_part);
            if force.iter().chain(&moment).all(|&c| c == 0.0) {
                continue;
            }
            if is_2d_model {
                return Err(EngineError::Params(format!(
                    "interface `{}` has a nonzero wrench, which requires a remote load that is not supported in 2D planar/axisymmetric models yet",
                    iface.name
                )));
            }
            let set_name = iface_sets.get(i_idx).cloned().ok_or_else(|| EngineError::Internal {
                command: "model.load_case.import".into(),
                message: format!("missing resolved set for interface `{}` (index {i_idx})", iface.name),
            })?;
            let point = iface_points.get(i_idx).copied().ok_or_else(|| EngineError::Internal {
                command: "model.load_case.import".into(),
                message: format!("missing resolved application point for interface `{}` (index {i_idx})", iface.name),
            })?;
            let lname = alloc_name(&step_name, &iface.name, &mut taken_loads);
            next_model.add_load(&lname, Load::RemoteLoad { set: set_name, point, force, moment })?;
            step.loads.insert(lname.clone());
            created_loads.push(lname);
        }

        let (accel_world, omega_world, alpha_world, rot_point) = match (in_sample.linear_accel_part, in_sample.omega_part, in_sample.alpha_part) {
            (Some(a_part), Some(w_part), Some(al_part)) => {
                (rotate_vec(&transform, a_part), rotate_vec(&transform, w_part), rotate_vec(&transform, al_part), com_world)
            }
            _ => {
                warnings.push(format!(
                    "step `{step_name}` imported from CSV: CSV exports carry only resultant inertial forces and moments without angular velocity ω, so centrifugal/spin body forces (ρ ω² r) are not reproduced and only the net resultants are matched; use the JSON export for spinning parts"
                ));
                let has_csv_inertial =
                    norm(in_sample.weight_n) > 0.0 || norm(in_sample.inertial_force_n) > 0.0 || norm(in_sample.inertial_moment_nm) > 0.0;
                if has_csv_inertial {
                    let mprops = csv_mass
                        .as_ref()
                        .ok_or_else(|| EngineError::Params("CSV inertial loads require a meshed part with material density".to_string()))?;
                    let f_lin_world = rotate_vec(
                        &transform,
                        [
                            in_sample.weight_n[0] + in_sample.inertial_force_n[0],
                            in_sample.weight_n[1] + in_sample.inertial_force_n[1],
                            in_sample.weight_n[2] + in_sample.inertial_force_n[2],
                        ],
                    );
                    let a_lin = f_lin_world.map(|v| v / mprops.mass);
                    let m_in_world = rotate_vec(&transform, in_sample.inertial_moment_nm);
                    let alpha_eff = if norm(m_in_world) > 0.0 {
                        solve_3x3(mprops.inertia, m_in_world.map(|v| -v))
                            .ok_or_else(|| EngineError::Params("cannot invert mesh inertia tensor to apply CSV inertial moment".to_string()))?
                    } else {
                        [0.0; 3]
                    };
                    (a_lin, [0.0; 3], alpha_eff, mprops.center_of_mass)
                } else {
                    ([0.0; 3], [0.0; 3], [0.0; 3], com_world)
                }
            }
        };

        if accel_world.iter().any(|&c| c != 0.0) {
            let lname = alloc_name(&step_name, "gravity", &mut taken_loads);
            next_model.add_load(&lname, Load::Gravity { acceleration: accel_world, set: Some(body_set.clone()) })?;
            step.loads.insert(lname.clone());
            created_loads.push(lname);
        }

        let rot_loads =
            add_rotational_loads(&mut next_model, &mut step, &step_name, omega_world, alpha_world, rot_point, Some(&body_set), &mut taken_loads)?;
        created_loads.extend(rot_loads);

        next_model.add_step(step.clone(), None)?;

        let (force_residual, moment_residual) = if can_check_residual {
            match step_resultant(&next_model, &step, com_world, max_dofs) {
                Ok((fr, mr)) => (Some(norm(fr)), Some(norm(mr))),
                Err(e @ EngineError::Solver(fieldcraft_solver::Error::Limit(_))) => return Err(e),
                Err(e) => {
                    warnings.push(format!("step `{step_name}` residual not checked: {e}"));
                    (None, None)
                }
            }
        } else {
            (None, None)
        };

        step_summaries.push(json!({
            "step": step_name,
            "index": sample_idx,
            "time": time,
            "reasons": reasons,
            "loads": created_loads,
            "force_residual": force_residual,
            "moment_residual": moment_residual,
        }));
    }

    s.model = next_model;

    let source_completeness = match lc.source_complete {
        Some(true) => "complete",
        Some(false) => "incomplete",
        None => "unknown",
    };

    Ok(json!({
        "format": match lc.format { ImportFormat::Json => "json", ImportFormat::Csv => "csv" },
        "part": lc.part_name,
        "source_completeness": source_completeness,
        "bodies": bodies,
        "body_set": body_set,
        "interfaces": iface_summary,
        "steps": step_summaries,
        "warnings": warnings,
    }))
}

#[cfg(test)]
mod tests {
    use serde_json::{Value, json};

    use crate::Session;

    /// Build a meshed 200 × 40 × 20 mm steel bar (`Box`) with a 3-2-1 statically determinate
    /// support or fixed face if requested, in `mm-t-s-N-MPa`.
    fn bar_session(with_support: bool) -> (crate::tests::TempDir, Session, Vec<String>) {
        let script = r#"{"commands": [
            {"command": "solid.box", "params": {"length": 200, "width": 40, "height": 20, "body_name": "Box"}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let (dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        let faces: Vec<String> = bodies[0]["faces"].as_array().unwrap().iter().map(|f| f["name"].as_str().unwrap().to_string()).collect();
        s.execute("mesh.tet.generate", &json!({"body": "Box", "size": 25.0})).unwrap();
        s.execute("model.set.create", &json!({"name": "all", "geometry": [{"body": "Box"}]})).unwrap();
        s.execute(
            "model.material.create",
            &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9}),
        )
        .unwrap();
        s.execute("model.section.create", &json!({"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}})).unwrap();
        if with_support {
            s.execute("model.set.create", &json!({"name": "support_face", "geometry": [{"body": "Box", "face": faces[0]}]})).unwrap();
            s.execute("model.boundary_condition.create", &json!({"name": "Hold", "type": "fixed", "target": {"set": "support_face"}})).unwrap();
        }
        (dir, s, faces)
    }

    /// Exact Newton-Euler equilibrium JSON load case for a 200 × 40 × 20 mm steel bar
    /// (mass = 0.2 × 0.04 × 0.02 × 7850 = 1.256 kg, CoM = [100, 20, 10] mm) with two interfaces
    /// (`Left` on faces[0] at origin [0, 20, 10] mm, `Right` on faces[1] at origin [200, 20, 10] mm),
    /// gravity, linear acceleration, angular velocity and non-parallel angular acceleration.
    fn exact_balanced_json(face_left: &str, face_right: &str) -> Value {
        let rho = 7850.0;
        let (lx, ly, lz) = (0.200_f64, 0.040_f64, 0.020_f64);
        let mass = rho * lx * ly * lz; // 1.256 kg
        let com_m = [0.100, 0.020, 0.010];
        let ixx = mass * (ly * ly + lz * lz) / 12.0;
        let iyy = mass * (lx * lx + lz * lz) / 12.0;
        let izz = mass * (lx * lx + ly * ly) / 12.0;

        // Instant 0: static weight only; Instant 1: peak force & non-collinear omega + alpha.
        let make_sample = |t: f64, g_m_s2: [f64; 3], a_m_s2: [f64; 3], w: [f64; 3], alpha: [f64; 3]| {
            let weight = g_m_s2.map(|c| mass * c);
            let f_in = a_m_s2.map(|c| -mass * c);
            let iw = [ixx * w[0], iyy * w[1], izz * w[2]];
            let w_x_iw = [w[1] * iw[2] - w[2] * iw[1], w[2] * iw[0] - w[0] * iw[2], w[0] * iw[1] - w[1] * iw[0]];
            let m_in = [-(ixx * alpha[0] + w_x_iw[0]), -(iyy * alpha[1] + w_x_iw[1]), -(izz * alpha[2] + w_x_iw[2])];

            // Balance: F_left + F_right + weight + f_in = 0
            //          (p_left - com) x F_left + (p_right - com) x F_right + M_left + M_right + m_in = 0
            let f_needed = [-(weight[0] + f_in[0]), -(weight[1] + f_in[1]), -(weight[2] + f_in[2])];
            let f_left = [0.6 * f_needed[0], 0.4 * f_needed[1], 0.7 * f_needed[2]];
            let f_right = [f_needed[0] - f_left[0], f_needed[1] - f_left[1], f_needed[2] - f_left[2]];

            // p_left - com = (-0.1, 0, 0), p_right - com = (0.1, 0, 0)
            let r_l = [-0.1, 0.0, 0.0];
            let r_r = [0.1, 0.0, 0.0];
            let cross = |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
            let rl_x_fl = cross(r_l, f_left);
            let rr_x_fr = cross(r_r, f_right);
            let m_needed = [-(m_in[0] + rl_x_fl[0] + rr_x_fr[0]), -(m_in[1] + rl_x_fl[1] + rr_x_fr[1]), -(m_in[2] + rl_x_fl[2] + rr_x_fr[2])];
            let m_left = [0.5 * m_needed[0], 0.3 * m_needed[1], 0.2 * m_needed[2]];
            let m_right = [m_needed[0] - m_left[0], m_needed[1] - m_left[1], m_needed[2] - m_left[2]];
            (t, g_m_s2, a_m_s2, w, alpha, weight, f_in, m_in, f_left, m_left, f_right, m_right)
        };

        let s0 = make_sample(0.0, [0.0, 0.0, -9.81], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]);
        let s1 = make_sample(0.25, [0.0, 0.0, -9.81], [12.0, -5.0, 3.0], [10.0, 20.0, -15.0], [-30.0, 45.0, 80.0]);
        let s2 = make_sample(0.50, [0.0, 0.0, -9.81], [2.0, 1.0, 0.0], [5.0, 0.0, 0.0], [0.0, 0.0, 0.0]);
        let samples = [s0, s1, s2];

        let mm_s2 = |v: [f64; 3]| v.map(|c| c * 1000.0);
        let iface_samples = |pick_left: bool| -> Vec<Value> {
            samples
                .iter()
                .map(|s| {
                    let (f, m) = if pick_left { (s.8, s.9) } else { (s.10, s.11) };
                    json!({"time": s.0, "force": f, "moment": m})
                })
                .collect()
        };
        let inertial_samples: Vec<Value> = samples
            .iter()
            .map(|s| {
                json!({
                    "time": s.0,
                    "gravity": mm_s2(s.1),
                    "acceleration": mm_s2(s.2),
                    "angular_velocity": s.3,
                    "angular_acceleration": s.4,
                    "weight": s.5,
                    "inertial_force": s.6,
                    "inertial_moment": s.7,
                })
            })
            .collect();

        json!({
            "occurrence": 2,
            "name": "Box",
            "group": 0,
            "mass_kg": mass,
            "center_of_mass": com_m.map(|c| c * 1000.0),
            "inertia_kg_mm2": [[ixx * 1e6, 0.0, 0.0], [0.0, iyy * 1e6, 0.0], [0.0, 0.0, izz * 1e6]],
            "gravity": [0.0, 0.0, -9810.0],
            "instants": 3,
            "interfaces": [
                {
                    "name": "Left",
                    "kind": "moving_joint",
                    "joint": 1,
                    "joint_kind": "revolute",
                    "frame": {"origin": [0.0, 20.0, 10.0], "x": [1.0, 0.0, 0.0], "y": [0.0, 1.0, 0.0], "z": [0.0, 0.0, 1.0]},
                    "faces": [
                        {"side": "near", "occurrence": 2, "face": face_left, "role": "face"},
                        {"side": "far", "occurrence": 1, "face": "OtherFace", "role": "face"}
                    ],
                    "samples": iface_samples(true),
                },
                {
                    "name": "Right",
                    "kind": "rigid_cut",
                    "joint": 2,
                    "joint_kind": "rigid",
                    "frame": {"origin": [200.0, 20.0, 10.0], "x": [1.0, 0.0, 0.0], "y": [0.0, 1.0, 0.0], "z": [0.0, 0.0, 1.0]},
                    "faces": [{"side": "near", "occurrence": 2, "face": face_right, "role": "face"}],
                    "samples": iface_samples(false),
                }
            ],
            "inertial": {
                "weight_n": mass * 9.81,
                "samples": inertial_samples,
            },
            "balance": {"complete": true, "max_force_residual": 0.0, "max_moment_residual": 0.0}
        })
    }

    #[test]
    fn json_load_case_creates_balanced_steps_and_solves_with_near_zero_reactions() {
        let (dir, mut s, faces) = bar_session(true);
        let json_path = dir.path().join("case.json");
        let doc = exact_balanced_json(&faces[0], &faces[1]);
        std::fs::write(&json_path, serde_json::to_string_pretty(&doc).unwrap()).unwrap();

        let reply = s
            .execute(
                "model.load_case.import",
                &json!({
                    "path": json_path.to_string_lossy(),
                    "prefix": "Arm",
                    "boundary_conditions": ["Hold"],
                }),
            )
            .unwrap();
        assert_eq!(reply["format"], "json");
        assert_eq!(reply["warnings"], json!([]));
        assert_eq!(reply["interfaces"].as_array().map(Vec::len), Some(2));
        let steps = reply["steps"].as_array().unwrap();
        // Peak instant 1 (0.25 s) must be among the selected peak steps with near-zero residuals.
        let peak_step = steps.iter().find(|st| st["index"] == 1).expect("peak instant 1 selected");
        assert!(peak_step["force_residual"].as_f64().unwrap() < 1e-10, "{peak_step}");
        assert!(peak_step["moment_residual"].as_f64().unwrap() < 1e-10, "{peak_step}");

        // Solving the peak step with Hold produces near-zero reaction forces and moments.
        let step_name = peak_step["step"].as_str().unwrap();
        s.execute("solve.static", &json!({"step": step_name})).unwrap();
        let rxn = s.execute("results.reactions", &json!({"step": step_name, "about": [100, 20, 10]})).unwrap();
        let total = &rxn["total"];
        for k in 0..3 {
            assert!(total["force"][k].as_f64().unwrap().abs() < 1e-9, "reaction force {total}");
            assert!(total["moment"][k].as_f64().unwrap().abs() < 1e-9, "reaction moment {total}");
        }

        // Undo removes all created sets, loads, and steps cleanly.
        s.execute("edit.undo", &json!({})).unwrap();
        assert!(s.model.step(step_name).is_none());
    }

    #[test]
    fn csv_load_case_creates_balanced_steps_from_mesh_mass_properties() {
        let (dir, mut s, faces) = bar_session(true);
        let doc = exact_balanced_json(&faces[0], &faces[1]);
        let mut csv = String::from("time_s,source,name,fx_n,fy_n,fz_n,mx_nm,my_nm,mz_nm\n");
        for iface in doc["interfaces"].as_array().unwrap() {
            let name = iface["name"].as_str().unwrap();
            let kind = iface["kind"].as_str().unwrap();
            for smp in iface["samples"].as_array().unwrap() {
                let (f, m) = (&smp["force"], &smp["moment"]);
                csv.push_str(&format!("{},{kind},{name},{},{},{},{},{},{}\n", smp["time"], f[0], f[1], f[2], m[0], m[1], m[2]));
            }
        }
        for smp in doc["inertial"]["samples"].as_array().unwrap() {
            let w = &smp["weight"];
            csv.push_str(&format!("{},weight,weight,{},{},{},,,\n", smp["time"], w[0], w[1], w[2]));
        }
        for smp in doc["inertial"]["samples"].as_array().unwrap() {
            let f = &smp["inertial_force"];
            let m = &smp["inertial_moment"];
            csv.push_str(&format!("{},inertial,inertial,{},{},{},{},{},{}\n", smp["time"], f[0], f[1], f[2], m[0], m[1], m[2]));
        }
        let csv_path = dir.path().join("case.csv");
        std::fs::write(&csv_path, csv).unwrap();

        let reply = s
            .execute(
                "model.load_case.import",
                &json!({
                    "path": csv_path.to_string_lossy(),
                    "times": [0.25],
                    "boundary_conditions": ["Hold"],
                    "interfaces": [
                        {"interface": "Left", "faces": [faces[0]], "point": [0, 20, 10]},
                        {"interface": "Right", "faces": [faces[1]], "point": [200, 20, 10]}
                    ]
                }),
            )
            .unwrap();
        assert_eq!(reply["format"], "csv");
        let st = &reply["steps"][0];
        assert!(st["force_residual"].as_f64().unwrap() < 1e-10, "{st}");
        assert!(st["moment_residual"].as_f64().unwrap() < 1e-10, "{st}");

        let step_name = st["step"].as_str().unwrap();
        let warnings = reply["warnings"].as_array().unwrap();
        assert!(
            warnings.iter().any(|w| {
                let text = w.as_str().unwrap_or_default();
                text.contains(step_name) && text.contains("ω") && text.contains("centrifugal") && text.contains("JSON")
            }),
            "{warnings:?}"
        );
        s.execute("solve.static", &json!({"step": step_name})).unwrap();
        let rxn = s.execute("results.reactions", &json!({"step": step_name, "about": [100, 20, 10]})).unwrap();
        for k in 0..3 {
            assert!(rxn["total"]["force"][k].as_f64().unwrap().abs() < 1e-9, "{rxn}");
            assert!(rxn["total"]["moment"][k].as_f64().unwrap().abs() < 1e-9, "{rxn}");
        }
    }

    #[test]
    fn assembly_instance_transform_maps_part_local_load_case_to_world() {
        let script = r#"{"commands": [
            {"command": "component.create", "params": {"name": "Arm"}},
            {"command": "solid.box", "params": {"length": 100, "width": 20, "height": 20, "body_name": "Body"}},
            {"command": "component.activate", "params": {"component": "root"}},
            {"command": "occurrence.ground", "params": {"occurrence": "Arm:1", "grounded": false}},
            {"command": "occurrence.move", "params": {"occurrence": "Arm:1", "axis": [0, 0, 1], "angle": "90 deg", "translate": [300, 0, 0]}}
        ]}"#;
        let bytes = fieldcraft_geometry::script_design(script).unwrap();
        let (dir, path) = crate::tests::design_file(&bytes);
        let mut s = Session::default();
        s.execute("geometry.open", &json!({"path": path})).unwrap();
        let bodies = s.execute("geometry.bodies", &json!({})).unwrap();
        let body_name = bodies[0]["name"].as_str().unwrap().to_string();
        let face0 = bodies[0]["faces"][0]["name"].as_str().unwrap().to_string();

        s.execute("mesh.tet.generate", &json!({"body": body_name, "size": 20.0})).unwrap();
        s.execute("model.set.create", &json!({"name": "all", "geometry": [{"body": body_name}]})).unwrap();
        s.execute(
            "model.material.create",
            &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9}),
        )
        .unwrap();
        s.execute("model.section.create", &json!({"name": "solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}})).unwrap();

        // Occurrence transform rotates local +X to world +Y and translates by (300, 0, 0) mm.
        // Force has a Y component so r x F requires an equal and opposite interface moment.
        let mass = 0.1 * 0.02 * 0.02 * 7850.0;
        let fy = mass * 4.0;
        let mz_balance = 0.05 * fy;
        let doc = json!({
            "occurrence": 1,
            "name": "Arm:1",
            "center_of_mass": [50.0, 10.0, 10.0],
            "interfaces": [{
                "name": "Joint",
                "kind": "moving_joint",
                "frame": {"origin": [0.0, 10.0, 10.0]},
                "faces": [{"side": "near", "face": face0}],
                "samples": [{"time": 0.0, "force": [mass * 10.0, fy, 0.0], "moment": [0.0, 0.0, mz_balance]}]
            }],
            "inertial": {
                "samples": [{
                    "time": 0.0,
                    "gravity": [0.0, 0.0, 0.0],
                    "acceleration": [10000.0, 4000.0, 0.0],
                    "angular_velocity": [0.0, 0.0, 0.0],
                    "angular_acceleration": [0.0, 0.0, 0.0],
                    "weight": [0.0, 0.0, 0.0],
                    "inertial_force": [-mass * 10.0, -fy, 0.0],
                    "inertial_moment": [0.0, 0.0, 0.0]
                }]
            }
        });
        let json_path = dir.path().join("arm.json");
        std::fs::write(&json_path, serde_json::to_string(&doc).unwrap()).unwrap();

        let reply = s.execute("model.load_case.import", &json!({"path": json_path.to_string_lossy()})).unwrap();
        let st = &reply["steps"][0];
        assert!(st["force_residual"].as_f64().unwrap() < 1e-10, "{st}");
        assert!(st["moment_residual"].as_f64().unwrap() < 1e-10, "{st}");
    }

    #[test]
    fn missing_face_is_named_error_and_hostile_inputs_leave_model_unchanged() {
        let (dir, mut s, faces) = bar_session(false);
        let before = s.model.clone();

        // Missing persistent face in JSON returns a named error.
        let mut bad_doc = exact_balanced_json(&faces[0], "F999:missing_face");
        let missing_path = dir.path().join("missing_face.json");
        std::fs::write(&missing_path, serde_json::to_string(&bad_doc).unwrap()).unwrap();
        let err = s.execute("model.load_case.import", &json!({"path": missing_path.to_string_lossy()})).unwrap_err().to_string();
        assert!(err.contains("Right") && err.contains("F999:missing_face") && err.contains("Box"), "{err}");
        assert_eq!(s.model, before);

        // Non-finite numbers in JSON are refused.
        bad_doc["interfaces"][0]["samples"][0]["force"][0] = json!("NaN");
        let bad_num_path = dir.path().join("bad_num.json");
        std::fs::write(&bad_num_path, serde_json::to_string(&bad_doc).unwrap()).unwrap();
        assert!(s.execute("model.load_case.import", &json!({"path": bad_num_path.to_string_lossy()})).is_err());
        assert_eq!(s.model, before);

        // Valid JSON with hostile command parameters (bad BC, conflicting selectors, out-of-range index/time).
        let ok_doc = exact_balanced_json(&faces[0], &faces[1]);
        let ok_path = dir.path().join("ok.json");
        std::fs::write(&ok_path, serde_json::to_string(&ok_doc).unwrap()).unwrap();
        let ok_str = ok_path.to_string_lossy().into_owned();
        for hostile in [
            json!({"path": ok_str, "boundary_conditions": ["NoSuchBC"]}),
            json!({"path": ok_str, "times": [0.0], "indices": [0]}),
            json!({"path": ok_str, "select": "peaks", "times": [0.0]}),
            json!({"path": ok_str, "indices": [99]}),
            json!({"path": ok_str, "times": [9.9]}),
            json!({"path": ok_str, "times": []}),
            json!({"path": ok_str, "prefix": "1Bad"}),
            json!({"path": ok_str, "interfaces": [{"interface": "Nope", "faces": [faces[0]]}]}),
            json!({"path": dir.path().join("unknown.txt").to_string_lossy()}),
        ] {
            assert!(s.execute("model.load_case.import", &hostile).is_err(), "{hostile}");
            assert_eq!(s.model, before, "{hostile}");
        }

        // Hostile CSV (bad header, non-finite number, truncated quotes).
        for bad_csv in [
            "a,b,c\n1,2,3\n",
            "time_s,source,name,fx_n,fy_n,fz_n,mx_nm,my_nm,mz_nm\n0,weight,weight,NaN,0,0,,,\n",
            "time_s,source,name,fx_n,fy_n,fz_n,mx_nm,my_nm,mz_nm\n0,moving_joint,\"unterminated,0,0,0,0,0,0\n",
        ] {
            let csv_path = dir.path().join("bad.csv");
            std::fs::write(&csv_path, bad_csv).unwrap();
            assert!(s.execute("model.load_case.import", &json!({"path": csv_path.to_string_lossy()})).is_err());
            assert_eq!(s.model, before);
        }
    }

    #[test]
    fn csv_spinning_flywheel_warns_about_missing_omega_and_points_to_json() {
        let (dir, mut s, faces) = bar_session(true);

        // Flywheel spinning at constant ω about a principal axis through its centre of mass:
        // SolidCraft writes inertial force = 0 and inertial moment = −ω × Iω = 0.
        // Test both a weightless instant (0.0 s, zero resultants) and a gravity-balanced instant (0.5 s).
        let weight_z = -(0.2 * 0.04 * 0.02 * 7850.0) * 9.81;
        let zero_g_csv = "\
time_s,source,name,fx_n,fy_n,fz_n,mx_nm,my_nm,mz_nm
0.0,moving_joint,Hub,0,0,0,0,0,0
0.0,weight,weight,0,0,0,,,
0.0,inertial,inertial,0,0,0,0,0,0
";
        let zero_g_path = dir.path().join("flywheel_zero_g.csv");
        std::fs::write(&zero_g_path, zero_g_csv).unwrap();

        let reply_zero_g = s
            .execute(
                "model.load_case.import",
                &json!({
                    "path": zero_g_path.to_string_lossy(),
                    "prefix": "FlyZeroG",
                    "boundary_conditions": ["Hold"],
                    "interfaces": [{"interface": "Hub", "faces": [faces[0]], "point": [100, 20, 10]}],
                }),
            )
            .unwrap();
        let step_name = reply_zero_g["steps"][0]["step"].as_str().unwrap();
        let step = s.model.step(step_name).unwrap();
        assert!(
            !step.loads.iter().any(|l| matches!(s.model.load(l), Some(super::Load::Centrifugal { .. }))),
            "CSV cannot synthesize spin ω when inertial moment is zero"
        );
        let warnings = reply_zero_g["warnings"].as_array().unwrap();
        assert!(
            warnings.iter().any(|w| {
                let text = w.as_str().unwrap_or_default();
                text.contains(step_name) && text.contains("ω") && text.contains("centrifugal") && text.contains("ρ ω² r") && text.contains("JSON")
            }),
            "{warnings:?}"
        );

        let hub_z = -weight_z;
        let multi_csv = format!(
            "time_s,source,name,fx_n,fy_n,fz_n,mx_nm,my_nm,mz_nm\n\
             0.0,moving_joint,Hub,0,0,0,0,0,0\n\
             0.5,moving_joint,Hub,0,0,{hub_z},0,0,0\n\
             0.0,weight,weight,0,0,0,,,\n\
             0.5,weight,weight,0,0,{weight_z},,,\n\
             0.0,inertial,inertial,0,0,0,0,0,0\n\
             0.5,inertial,inertial,0,0,0,0,0,0\n",
        );
        let multi_path = dir.path().join("flywheel_multi.csv");
        std::fs::write(&multi_path, multi_csv).unwrap();

        let reply = s
            .execute(
                "model.load_case.import",
                &json!({
                    "path": multi_path.to_string_lossy(),
                    "prefix": "Flywheel",
                    "select": "all",
                    "boundary_conditions": ["Hold"],
                    "interfaces": [{"interface": "Hub", "faces": [faces[0]], "point": [100, 20, 10]}],
                }),
            )
            .unwrap();
        let steps = reply["steps"].as_array().unwrap();
        assert_eq!(steps.len(), 2);
        let multi_warnings = reply["warnings"].as_array().unwrap();
        for st in steps {
            let sname = st["step"].as_str().unwrap();
            let step = s.model.step(sname).unwrap();
            assert!(!step.loads.iter().any(|l| matches!(s.model.load(l), Some(super::Load::Centrifugal { .. }))));
            assert!(
                multi_warnings.iter().any(|w| {
                    let text = w.as_str().unwrap_or_default();
                    text.contains(sname) && text.contains("ω") && text.contains("centrifugal") && text.contains("JSON")
                }),
                "missing CSV spin warning for {sname}: {multi_warnings:?}"
            );
        }
    }

    #[test]
    fn small_session_max_dofs_refuses_import_immediately() {
        let (dir, mut s, faces) = bar_session(false);
        // Well below the bar mesh's DOFs and far below any hardcoded floor.
        s.limits.max_dofs = 12;
        let before = s.model.clone();

        // CSV path with inertial loads calls mesh_mass_properties and refuses immediately.
        let csv = "\
time_s,source,name,fx_n,fy_n,fz_n,mx_nm,my_nm,mz_nm
0.0,moving_joint,Left,0,0,10,0,0,0
0.0,weight,weight,0,0,-10,,,
0.0,inertial,inertial,0,0,0,0,0,0
";
        let csv_path = dir.path().join("capped.csv");
        std::fs::write(&csv_path, csv).unwrap();
        let csv_err = s
            .execute(
                "model.load_case.import",
                &json!({
                    "path": csv_path.to_string_lossy(),
                    "interfaces": [{"interface": "Left", "faces": [faces[0]], "point": [0, 20, 10]}],
                }),
            )
            .unwrap_err();
        assert!(matches!(csv_err, crate::EngineError::Solver(fieldcraft_solver::Error::Limit(_))), "{csv_err}");
        assert!(csv_err.to_string().contains("12"), "{csv_err}");
        assert_eq!(s.model, before);

        // JSON path on a meshed model also honours s.limits.max_dofs without a hardcoded floor.
        let json_path = dir.path().join("capped.json");
        std::fs::write(&json_path, serde_json::to_string(&exact_balanced_json(&faces[0], &faces[1])).unwrap()).unwrap();
        let json_err = s.execute("model.load_case.import", &json!({"path": json_path.to_string_lossy()})).unwrap_err();
        assert!(matches!(json_err, crate::EngineError::Solver(fieldcraft_solver::Error::Limit(_))), "{json_err}");
        assert!(json_err.to_string().contains("12"), "{json_err}");
        assert_eq!(s.model, before);
    }

    #[test]
    fn time_matching_uses_voronoi_half_spacing_and_scale_relative_tolerance() {
        let make_lc = |times: Vec<f64>| super::ParsedLoadCase {
            format: super::ImportFormat::Json,
            occurrence: None,
            part_name: "Part".into(),
            center_of_mass_part_m: Some([0.0; 3]),
            source_complete: None,
            inertial: vec![
                super::ParsedInertial {
                    linear_accel_part: Some([0.0; 3]),
                    omega_part: Some([0.0; 3]),
                    alpha_part: Some([0.0; 3]),
                    weight_n: [0.0; 3],
                    inertial_force_n: [0.0; 3],
                    inertial_moment_nm: [0.0; 3],
                };
                times.len()
            ],
            times,
            interfaces: Vec::new(),
        };
        let params_for = |times: Vec<f64>| super::ImportParams {
            path: "p.json".into(),
            format: None,
            prefix: None,
            instance: None,
            body: None,
            local_frame: None,
            select: None,
            times: Some(times),
            indices: None,
            boundary_conditions: None,
            interfaces: None,
        };

        // Non-uniform grid [0.0, 0.1, 0.5]: Voronoi half-spacings are 0.05 on [0.0, 0.1] and 0.20 on [0.1, 0.5].
        let non_uniform = make_lc(vec![0.0, 0.1, 0.5]);
        assert_eq!(super::select_instants(&non_uniform, &params_for(vec![0.05])).unwrap()[0].0, 0);
        assert_eq!(super::select_instants(&non_uniform, &params_for(vec![0.06])).unwrap()[0].0, 1);
        assert_eq!(super::select_instants(&non_uniform, &params_for(vec![0.25])).unwrap()[0].0, 1);
        assert_eq!(super::select_instants(&non_uniform, &params_for(vec![0.30])).unwrap()[0].0, 1);
        assert_eq!(super::select_instants(&non_uniform, &params_for(vec![0.31])).unwrap()[0].0, 2);
        // Past half the adjacent boundary spacing (0.05 at left, 0.20 at right): refused.
        assert!(super::select_instants(&non_uniform, &params_for(vec![-0.06])).is_err());
        assert!(super::select_instants(&non_uniform, &params_for(vec![0.71])).is_err());

        // Single-instant microsecond file: accepts IEEE-754 rounding, rejects 2e-7 (scale-relative, not 1e-6 s).
        let micro = make_lc(vec![1e-7]);
        assert_eq!(super::select_instants(&micro, &params_for(vec![1e-7])).unwrap()[0].0, 0);
        assert_eq!(super::select_instants(&micro, &params_for(vec![1e-7 * (1.0 + 4.0 * f64::EPSILON)])).unwrap()[0].0, 0);
        assert!(super::select_instants(&micro, &params_for(vec![2e-7])).is_err());
    }

    #[test]
    fn tet10_centroid_offset_shell_com_and_inferred_instance_and_planar_csv_work() {
        // Quadratic Tet10 face: curved midside nodes must not shift the corner-triangle centroid (1/3, 1/3, 0).
        let mut tet_model = fieldcraft_model::Model::default();
        let coords = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.55, -0.05, 0.0],
            [0.6, 0.6, 0.0],
            [-0.05, 0.55, 0.0],
            [0.0, 0.0, 0.5],
            [0.5, 0.0, 0.5],
            [0.0, 0.5, 0.5],
        ];
        for (i, xyz) in coords.into_iter().enumerate() {
            tet_model.set_node((i + 1) as u32, xyz).unwrap();
        }
        tet_model.set_element(1, fieldcraft_model::ElementKind::Tet10, (1..=10).collect()).unwrap();
        tet_model
            .add_set("tri_face", fieldcraft_model::Set { faces: vec![fieldcraft_model::ElementFace { element: 1, face: 1 }], ..Default::default() })
            .unwrap();
        let c = super::set_centroid(&tet_model, "tri_face").unwrap();
        assert!((c[0] - 1.0 / 3.0).abs() < 1e-12 && (c[1] - 1.0 / 3.0).abs() < 1e-12 && c[2].abs() < 1e-12, "tet10 centroid {c:?}");

        // Offset shell at z = 0 with eccentricity offset = 0.5 (e = -offset * t = -0.1): CoM z must include -0.1.
        let mut shell_s = Session::default();
        shell_s
            .run_script(&json!([
                {"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}},
                {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 3, "xyz": [1, 1, 0]}},
                {"command": "mesh.node.add", "params": {"label": 4, "xyz": [0, 1, 0]}},
                {"command": "mesh.element.add", "params": {"label": 1, "kind": "quad4", "nodes": [1, 2, 3, 4]}},
                {"command": "model.set.create", "params": {"name": "all", "elements": [1], "nodes": [1, 2, 3, 4]}},
                {"command": "model.material.create", "params": {"name": "Steel", "density": 1000.0, "elastic": {"type": "isotropic", "young": 2e11, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "Plate", "set": "all", "material": "Steel", "kind": {"type": "shell", "thickness": 0.2, "offset": 0.5}}}
            ]))
            .unwrap();
        let props = super::mesh_mass_properties(&shell_s.model, "all", 10_000, false).unwrap();
        assert!((props.center_of_mass[2] + 0.1).abs() < 1e-12, "offset shell CoM {:?}", props.center_of_mass);

        // Single-body placed PartInstance (3D shell) without explicit `instance`/`body` must transform CSV forces.
        let mut inst_s = Session::default();
        inst_s
            .run_script(&json!([
                {"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}},
                {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 3, "xyz": [1, 1, 0]}},
                {"command": "mesh.node.add", "params": {"label": 4, "xyz": [0, 1, 0]}},
                {"command": "mesh.element.add", "params": {"label": 1, "kind": "quad4", "nodes": [1, 2, 3, 4]}},
                {"command": "model.set.create", "params": {"name": "if_set", "faces": [[1, 1]]}},
                {"command": "model.material.create", "params": {"name": "ZeroRho", "elastic": {"type": "isotropic", "young": 2e11, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "Plate", "set": "if_set", "material": "ZeroRho", "kind": {"type": "shell", "thickness": 0.1}}}
            ]))
            .unwrap();
        let mut next = inst_s.model.clone();
        next.geometry_tag(&fieldcraft_model::GeometryRef::body("Arm").unwrap()).unwrap();
        let f1 = next.geometry_tag(&fieldcraft_model::GeometryRef::face("Arm", "F1").unwrap()).unwrap();
        next.tag_element(1, f1).unwrap();
        next.set_instances(vec![fieldcraft_model::PartInstance {
            id: "Arm:1".into(),
            occurrence_path: vec![1],
            name: "Arm:1".into(),
            path: "Arm:1".into(),
            component: "Arm".into(),
            parent: None,
            transform: [0.0, -1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0],
            bodies: vec!["Arm".into()],
            visible: true,
            suppressed: false,
        }])
        .unwrap();
        inst_s.model = next;
        let dir = crate::tests::TempDir::new();
        let csv_path = dir.path().join("pure_interface.csv");
        std::fs::write(
            &csv_path,
            "time_s,source,name,fx_n,fy_n,fz_n,mx_nm,my_nm,mz_nm\n0.0,moving_joint,Hinge,10,0,0,0,0,0\n0.0,weight,weight,0,0,0,,,\n0.0,inertial,inertial,0,0,0,0,0,0\n",
        )
        .unwrap();
        let reply = inst_s
            .execute(
                "model.load_case.import",
                &json!({"path": csv_path.to_string_lossy(), "interfaces": [{"interface": "Hinge", "set": "if_set", "point": [0, 0, 0]}]}),
            )
            .unwrap();
        assert_eq!(reply["source_completeness"], "unknown");
        let step_name = reply["steps"][0]["step"].as_str().unwrap();
        let load = inst_s.model.loads().get(&format!("{step_name}_Hinge")).unwrap();
        match load {
            fieldcraft_model::Load::RemoteLoad { force, .. } => {
                assert!((force[0]).abs() < 1e-12 && (force[1] - 10.0).abs() < 1e-12, "expected rotated force [0, 10, 0], got {force:?}");
            }
            other => panic!("expected RemoteLoad, got {other:?}"),
        }

        // Plane-stress CSV: linear inertial/weight loading without inertial moments imports and
        // solves cleanly, whereas a nonzero interface wrench (RemoteLoad) is refused before committing.
        let mut plane_s = Session::default();
        plane_s
            .run_script(&json!([
                {"command": "model.units", "params": {"system": "m-kg-s-N-Pa"}},
                {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1, 0, 0]}},
                {"command": "mesh.node.add", "params": {"label": 3, "xyz": [1, 1, 0]}},
                {"command": "mesh.node.add", "params": {"label": 4, "xyz": [0, 1, 0]}},
                {"command": "mesh.element.add", "params": {"label": 1, "kind": "quad4", "nodes": [1, 2, 3, 4]}},
                {"command": "model.set.create", "params": {"name": "all", "elements": [1], "nodes": [1, 2, 3, 4]}},
                {"command": "model.set.create", "params": {"name": "fix", "nodes": [1, 4]}},
                {"command": "model.material.create", "params": {"name": "Steel", "density": 1000.0, "elastic": {"type": "isotropic", "young": 2e11, "poisson": 0.3}}},
                {"command": "model.section.create", "params": {"name": "Plane", "set": "all", "material": "Steel", "kind": {"type": "plane_stress", "thickness": 0.1}}},
                {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "fix"}}}
            ]))
            .unwrap();
        let mut plane_model = plane_s.model.clone();
        let plate_tag = plane_model.geometry_tag(&fieldcraft_model::GeometryRef::face("Plate", "F1").unwrap()).unwrap();
        plane_model.tag_element(1, plate_tag).unwrap();
        plane_s.model = plane_model;
        let plane_bad_err = plane_s
            .execute(
                "model.load_case.import",
                &json!({"path": csv_path.to_string_lossy(), "interfaces": [{"interface": "Hinge", "set": "all", "point": [0, 0, 0]}]}),
            )
            .unwrap_err()
            .to_string();
        assert!(plane_bad_err.contains("not supported in 2D"), "{plane_bad_err}");
        assert!(plane_s.model.steps().is_empty(), "refused 2D import must not commit steps");

        let plane_grav_csv = dir.path().join("plane_grav.csv");
        std::fs::write(
            &plane_grav_csv,
            "time_s,source,name,fx_n,fy_n,fz_n,mx_nm,my_nm,mz_nm\n0.0,weight,weight,0,-981,0,,,\n0.0,inertial,inertial,0,0,0,0,0,0\n",
        )
        .unwrap();
        let plane_reply =
            plane_s.execute("model.load_case.import", &json!({"path": plane_grav_csv.to_string_lossy(), "boundary_conditions": ["clamp"]})).unwrap();
        let plane_step = plane_reply["steps"][0]["step"].as_str().unwrap();
        plane_s.execute("solve.static", &json!({"step": plane_step})).unwrap();
    }

    #[test]
    fn default_selection_picks_angular_velocity_peak_and_reports_source_completeness() {
        // 1. Flywheel with zero initial ω and a later spin peak, zero resultant force/moment:
        // default selection must pick the spin-peak instant (index 2), not just sample 0.
        let (dir, mut bar_s, _) = bar_session(true);
        let spin_json = dir.path().join("flywheel.json");
        std::fs::write(
            &spin_json,
            json!({
                "name": "Flywheel",
                "center_of_mass": [100.0, 20.0, 10.0],
                "balance": {"complete": true},
                "interfaces": [],
                "inertial": {
                    "samples": [
                        {"time": 0.0, "gravity": [0, 0, 0], "acceleration": [0, 0, 0], "angular_velocity": [0, 0, 0], "angular_acceleration": [0, 0, 0], "weight": [0, 0, 0], "inertial_force": [0, 0, 0], "inertial_moment": [0, 0, 0]},
                        {"time": 0.5, "gravity": [0, 0, 0], "acceleration": [0, 0, 0], "angular_velocity": [0, 0, 10], "angular_acceleration": [0, 0, 0], "weight": [0, 0, 0], "inertial_force": [0, 0, 0], "inertial_moment": [0, 0, 0]},
                        {"time": 1.0, "gravity": [0, 0, 0], "acceleration": [0, 0, 0], "angular_velocity": [0, 0, 50], "angular_acceleration": [0, 0, 0], "weight": [0, 0, 0], "inertial_force": [0, 0, 0], "inertial_moment": [0, 0, 0]}
                    ]
                }
            })
            .to_string(),
        )
        .unwrap();
        let r_spin = bar_s.execute("model.load_case.import", &json!({"path": spin_json.to_string_lossy()})).unwrap();
        assert_eq!(r_spin["steps"].as_array().unwrap().len(), 1);
        assert_eq!(r_spin["steps"][0]["index"], 2);
        assert_eq!(r_spin["source_completeness"], "complete");
        assert!(r_spin["warnings"].as_array().unwrap().is_empty());

        // 2. Cross-format source completeness with two balanced collinear opposing 100 N forces:
        // JSON complete=true vs JSON complete=false vs CSV (unknown), all with zero residuals.
        let make_balanced_json = |complete: bool| {
            json!({
                "name": "Box",
                "center_of_mass": [100.0, 20.0, 10.0],
                "balance": {"complete": complete},
                "interfaces": [
                    {"name": "Left", "kind": "applied_load", "frame": {"origin": [0.0, 20.0, 10.0]}, "samples": [{"time": 0.0, "force": [100.0, 0.0, 0.0], "moment": [0.0, 0.0, 0.0]}]},
                    {"name": "Right", "kind": "applied_load", "frame": {"origin": [200.0, 20.0, 10.0]}, "samples": [{"time": 0.0, "force": [-100.0, 0.0, 0.0], "moment": [0.0, 0.0, 0.0]}]}
                ],
                "inertial": {
                    "samples": [
                        {"time": 0.0, "gravity": [0, 0, 0], "acceleration": [0, 0, 0], "angular_velocity": [0, 0, 0], "angular_acceleration": [0, 0, 0], "weight": [0, 0, 0], "inertial_force": [0, 0, 0], "inertial_moment": [0, 0, 0]}
                    ]
                }
            })
            .to_string()
        };
        let add_end_sets = |s: &mut Session, faces: &[String]| {
            s.execute("model.set.create", &json!({"name": "left", "geometry": [{"body": "Box", "face": faces[0]}]})).unwrap();
            s.execute("model.set.create", &json!({"name": "right", "geometry": [{"body": "Box", "face": faces[1]}]})).unwrap();
        };
        let ifaces = json!([
            {"interface": "Left", "set": "left", "point": [0, 20, 10]},
            {"interface": "Right", "set": "right", "point": [200, 20, 10]}
        ]);

        let (_, mut s_true, f_true) = bar_session(true);
        add_end_sets(&mut s_true, &f_true);
        let p_true = dir.path().join("bal_true.json");
        std::fs::write(&p_true, make_balanced_json(true)).unwrap();
        let r_true = s_true.execute("model.load_case.import", &json!({"path": p_true.to_string_lossy(), "interfaces": ifaces})).unwrap();
        assert_eq!(r_true["source_completeness"], "complete");
        assert!(r_true["steps"][0]["force_residual"].as_f64().unwrap() < 1e-9);
        assert!(r_true["warnings"].as_array().unwrap().is_empty());

        let (_, mut s_false, f_false) = bar_session(true);
        add_end_sets(&mut s_false, &f_false);
        let p_false = dir.path().join("bal_false.json");
        std::fs::write(&p_false, make_balanced_json(false)).unwrap();
        let r_false = s_false.execute("model.load_case.import", &json!({"path": p_false.to_string_lossy(), "interfaces": ifaces})).unwrap();
        assert_eq!(r_false["source_completeness"], "incomplete");
        assert!(r_false["steps"][0]["force_residual"].as_f64().unwrap() < 1e-9);
        assert!(r_false["warnings"].as_array().unwrap().iter().any(|w| w.as_str().unwrap_or("").contains("balance.complete = false")));

        let (_, mut s_csv, f_csv) = bar_session(true);
        add_end_sets(&mut s_csv, &f_csv);
        let p_csv = dir.path().join("bal.csv");
        std::fs::write(
            &p_csv,
            "time_s,source,name,fx_n,fy_n,fz_n,mx_nm,my_nm,mz_nm\n0.0,applied_load,Left,100,0,0,0,0,0\n0.0,applied_load,Right,-100,0,0,0,0,0\n0.0,weight,weight,0,0,0,,,\n0.0,inertial,inertial,0,0,0,0,0,0\n",
        )
        .unwrap();
        let r_csv = s_csv.execute("model.load_case.import", &json!({"path": p_csv.to_string_lossy(), "interfaces": ifaces})).unwrap();
        assert_eq!(r_csv["source_completeness"], "unknown");
        assert!(r_csv["steps"][0]["force_residual"].as_f64().unwrap() < 1e-9);
    }

    #[test]
    fn ambiguous_face_name_across_bodies_refuses_until_body_is_given() {
        let mut model = fieldcraft_model::Model::default();
        for (body, id, x0) in [("BodyA", 1u32, 0.0), ("BodyB", 2u32, 1.0)] {
            let base = (id - 1) * 4;
            for (k, [dx, dy]) in [[0.0, 0.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5]].into_iter().enumerate() {
                model.set_node(base + k as u32 + 1, [x0 + dx, dy, 0.0]).unwrap();
            }
            model.set_element(id, fieldcraft_model::ElementKind::Quad4, vec![base + 1, base + 2, base + 3, base + 4]).unwrap();
            let tag = model.geometry_tag(&fieldcraft_model::GeometryRef::face(body, "F1").unwrap()).unwrap();
            model.tag_element(id, tag).unwrap();
        }
        let bodies = vec!["BodyA".to_string(), "BodyB".to_string()];
        let err = super::resolve_face_in_bodies(None, &model, "Mount", &bodies, "F1").unwrap_err().to_string();
        assert!(err.contains("BodyA") && err.contains("BodyB") && err.contains("interfaces[].body"), "{err}");

        let ok = super::verify_face_on_body(None, &model, "Mount", "BodyB", "F1").unwrap();
        assert_eq!(ok.body, "BodyB");
        assert_eq!(ok.entity, fieldcraft_model::Entity::Face("F1".into()));
    }
}
