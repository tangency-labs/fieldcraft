//! `results.extremes`: localized field maxima, minima, and spatially separated top-N hotspots.
//!
//! Evaluates any nodal field available on a solved mesh step (reusing [`crate::results::field_values`]
//! so no stress, principal, safety-factor, fatigue, or harmonic formula is duplicated) and reports
//! each peak's value, node label, reference coordinates, deformed coordinates (when physical
//! displacements exist for that pick), geometry tags (`body`/`faces`), adjacent elements, and
//! governing frame or mode.
//!
//! Multi-frame queries (`frame: "all"`) stream one frame at a time with
//! [`fieldcraft_model::progress::check`], never holding more than one frame's values in memory at
//! once.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use fieldcraft_model::units::{DisplaySystem, Quantity};
use fieldcraft_model::{Entity, GeometryRef, Model, Set};
use serde::Serialize;
use serde_json::{Map, Value, json};

use super::path::current_result;
use crate::requirement::Requirement;
use crate::results::{ElectricField, Field, HarmonicField, Kind, MagneticField, Pick, available_in, displacements, field_values, short};
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

/// Maximum number of top-N hotspots returned in `top_max` and `top_min`.
/// Bounds both the streaming selection buffer and the JSON reply size.
pub(crate) const MAX_TOP_EXTREMES: usize = 100;

/// Maximum number of stored frames scanned by `frame: "all"`.
/// Derived from [`fieldcraft_model::steps::MAX_FRAMES`] so the two cannot drift.
pub(crate) const MAX_SCAN_FRAMES: usize = fieldcraft_model::steps::MAX_FRAMES as usize;

/// Maximum number of adjacent element labels listed per extreme (`element_count` always gives
/// the full count).
pub(crate) const MAX_ADJACENT_ELEMENTS: usize = 32;

/// Progress check stride inside inner selection loops so cancellation stays responsive on large
/// meshes without adding atomic-load overhead to every node.
const PROGRESS_STRIDE: usize = 4096;

pub const EXTREMES: CommandSpec = CommandSpec {
    id: "results.extremes",
    label: "Max / Min",
    params: r#"{"step"?: "Load", "field"?: "von_mises", "set"?: "body", "body"?: "Beam", "frame"?: 0 | "all", "mode"?: 1, "top"?: 1, "min_distance"?: 5.0} — locates the maximum, minimum and optional top-N spatially separated hotspots (1 to 100, default 1) of a nodal field on a solved mesh step (refuses stale results and grid, fluid or driven steps). `field` defaults per result kind (`von_mises` for static, `temperature` for heat, `displacement` for modal and dynamic, `amplitude` for harmonic, `magnetic_field` for magnetostatic, `electric_field` for cavity). `set` and `body` restrict the search and are mutually exclusive. `frame` selects a 0-based stored frame or `"all"` to stream every stored frame (up to 10000, skipping frames that lack the field with a warning); `mode` selects a 1-based frequency, buckling or cavity mode. `min_distance` (non-negative length in display units) greedily suppresses candidate nodes closer than that reference distance to an already-selected hotspot. Ties break deterministically by earliest frame then lowest node label; NaN is skipped and infinite safety factor or fatigue life is formatted as "infinity". Replies with `max`, `min`, `top_max`/`top_min` (when `top > 1`), `count`, `evaluated`, `mean`, `units` and `warnings`. A read-only session query: not journalled"#,
    form: Some(super::forms::RESULTS_EXTREMES),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: extremes,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FrameSpec {
    Default,
    Index(usize),
    All,
}

/// A displayed scalar extreme value: either a finite number in display units or `+infinity`
/// (for unstressed safety factor or infinite fatigue life).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum ExtremeValue {
    Finite(f64),
    Infinity,
}

impl ExtremeValue {
    pub(crate) fn to_json(self) -> Value {
        match self {
            ExtremeValue::Finite(v) => json!(v),
            ExtremeValue::Infinity => json!("infinity"),
        }
    }
}

impl Serialize for ExtremeValue {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> std::result::Result<S::Ok, S::Error> {
        match *self {
            ExtremeValue::Finite(v) => serializer.serialize_f64(v),
            ExtremeValue::Infinity => serializer.serialize_str("infinity"),
        }
    }
}

/// One localized field extreme (max, min, or top-N hotspot) already expressed in display units.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub(crate) struct LocatedExtreme {
    pub value: ExtremeValue,
    pub node: u32,
    pub xyz: [f64; 3],
    #[serde(skip_serializing_if = "Option::is_none")]
    pub deformed_xyz: Option<[f64; 3]>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub body: Option<String>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub bodies: Vec<String>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub faces: Vec<String>,
    pub elements: Vec<u32>,
    pub element_count: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub frame: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub time: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub load_factor: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub frequency: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mode: Option<usize>,
}

impl LocatedExtreme {
    pub(crate) fn to_json(&self) -> Value {
        let mut obj = Map::new();
        obj.insert("value".into(), self.value.to_json());
        obj.insert("node".into(), json!(self.node));
        obj.insert("xyz".into(), json!(self.xyz));
        if let Some(def) = self.deformed_xyz {
            obj.insert("deformed_xyz".into(), json!(def));
        }
        if let Some(body) = &self.body {
            obj.insert("body".into(), json!(body));
        }
        if !self.bodies.is_empty() {
            obj.insert("bodies".into(), json!(self.bodies));
        }
        if !self.faces.is_empty() {
            obj.insert("faces".into(), json!(self.faces));
        }
        obj.insert("elements".into(), json!(self.elements));
        obj.insert("element_count".into(), json!(self.element_count));
        if let Some(k) = self.frame {
            obj.insert("frame".into(), json!(k));
        }
        if let Some(t) = self.time {
            obj.insert("time".into(), json!(t));
        }
        if let Some(lf) = self.load_factor {
            obj.insert("load_factor".into(), json!(lf));
        }
        if let Some(hz) = self.frequency {
            obj.insert("frequency".into(), json!(hz));
        }
        if let Some(m) = self.mode {
            obj.insert("mode".into(), json!(m));
        }
        Value::Object(obj)
    }
}

/// Unit labels for a localized extremes summary.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub(crate) struct ExtremesUnits {
    pub value: Option<String>,
    pub xyz: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub time: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub frequency: Option<String>,
}

impl ExtremesUnits {
    pub(crate) fn to_json(&self) -> Value {
        let mut u = Map::new();
        u.insert("value".into(), json!(self.value));
        u.insert("xyz".into(), json!(self.xyz));
        if let Some(t) = &self.time {
            u.insert("time".into(), json!(t));
        }
        if let Some(hz) = &self.frequency {
            u.insert("frequency".into(), json!(hz));
        }
        Value::Object(u)
    }
}

/// Structured localized field extremes returned by [`compute_extremes`] and reused by
/// `results.report`.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub(crate) struct FieldExtremes {
    pub step: String,
    pub field: String,
    pub field_title: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub set: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub body: Option<String>,
    #[serde(skip_serializing)]
    pub scanned_all: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub frame: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub frames_evaluated: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub frames_total: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mode: Option<usize>,
    pub max: LocatedExtreme,
    pub min: LocatedExtreme,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub top_max: Vec<LocatedExtreme>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub top_min: Vec<LocatedExtreme>,
    pub count: u64,
    pub evaluated: u64,
    pub mean: ExtremeValue,
    pub units: ExtremesUnits,
    pub warnings: Vec<String>,
}

#[derive(Clone, Copy, Debug)]
struct Candidate {
    value: f64,
    frame: Option<usize>,
    node_idx: usize,
    node: u32,
}

#[derive(Clone, Copy, Debug)]
enum GoverningMeta {
    None,
    Nonlinear { frame: Option<usize>, load_factor: Option<f64> },
    Explicit { frame: usize, time: f64 },
    Heat { frame: usize, time: f64 },
    Harmonic { frame: usize, frequency: f64 },
    Frequency { mode: usize, frequency: f64 },
    Buckling { mode: usize, load_factor: f64 },
    Cavity { mode: usize, frequency: f64 },
}

#[derive(Clone, Debug)]
struct ScanPlan {
    /// Frames to evaluate (`None` for single-state or modal results).
    frames: Vec<Option<usize>>,
    /// Total stored frames before skipping (set when scanning `frame: "all"`).
    frames_total: Option<usize>,
    /// Frames skipped because they lack the requested field.
    frames_skipped: usize,
    /// 1-based mode index for modal steps, else 1.
    mode: usize,
    /// `true` when `frame: "all"` was requested.
    scanned_all: bool,
}

#[derive(Default)]
struct NodeAdjacency {
    elements: Vec<u32>,
    element_count: usize,
    bodies: BTreeSet<String>,
    faces: BTreeSet<String>,
    last_element: Option<u32>,
}

/// Neumaier compensated running mean over valid samples (finite + optional `+inf`).
#[derive(Default)]
struct RunningStats {
    count: u64,
    evaluated: u64,
    finite_count: u64,
    infinite_count: u64,
    sum: f64,
    compensation: f64,
}

impl RunningStats {
    fn record_finite(&mut self, v: f64) {
        self.evaluated += 1;
        self.finite_count += 1;
        let t = self.sum + v;
        if self.sum.abs() >= v.abs() {
            self.compensation += (self.sum - t) + v;
        } else {
            self.compensation += (v - t) + self.sum;
        }
        self.sum = t;
    }

    fn record_infinite(&mut self) {
        self.evaluated += 1;
        self.infinite_count += 1;
    }

    fn mean_si(&self) -> Option<f64> {
        if self.evaluated == 0 {
            return None;
        }
        if self.infinite_count > 0 {
            return Some(f64::INFINITY);
        }
        Some((self.sum + self.compensation) / self.finite_count as f64)
    }
}

/// Bounded sorted buffer of at most `limit` distinct-node candidates, ordered best-first by `cmp`.
struct TopBuffer {
    limit: usize,
    cmp: fn(&Candidate, &Candidate) -> Ordering,
    items: Vec<Candidate>,
}

impl TopBuffer {
    fn new(limit: usize, cmp: fn(&Candidate, &Candidate) -> Ordering) -> Self {
        Self { limit, cmp, items: Vec::with_capacity(limit) }
    }

    fn push(&mut self, cand: Candidate) {
        if self.items.len() == self.limit
            && let Some(last) = self.items.last()
            && (self.cmp)(&cand, last) != Ordering::Less
        {
            return;
        }
        if let Some(pos) = self.items.iter().position(|existing| existing.node == cand.node) {
            if (self.cmp)(&cand, &self.items[pos]) == Ordering::Less {
                self.items[pos] = cand;
                let mut i = pos;
                while i > 0 && (self.cmp)(&self.items[i], &self.items[i - 1]) == Ordering::Less {
                    self.items.swap(i, i - 1);
                    i -= 1;
                }
            }
            return;
        }
        let idx = self.items.partition_point(|existing| (self.cmp)(existing, &cand) == Ordering::Less);
        if idx < self.limit {
            if self.items.len() == self.limit {
                self.items.pop();
            }
            self.items.insert(idx, cand);
        }
    }
}

/// Normalize `-0.0` to `+0.0` so signed zero never disturbs deterministic tie-breaking.
fn normalize_zero(v: f64) -> f64 {
    if v == 0.0 { 0.0 } else { v }
}

/// Ordering for maxima: higher value wins, then earliest frame, then lowest node label.
fn cmp_max(a: &Candidate, b: &Candidate) -> Ordering {
    b.value.total_cmp(&a.value).then_with(|| a.frame.cmp(&b.frame)).then_with(|| a.node.cmp(&b.node))
}

/// Ordering for minima: lower value wins, then earliest frame, then lowest node label.
fn cmp_min(a: &Candidate, b: &Candidate) -> Ordering {
    a.value.total_cmp(&b.value).then_with(|| a.frame.cmp(&b.frame)).then_with(|| a.node.cmp(&b.node))
}

/// Fields for which `+infinity` is a meaningful physical output (unstressed safety factor or
/// infinite fatigue life below the endurance limit).
fn allows_infinity(field: Field) -> bool {
    matches!(field, Field::SafetyFactor | Field::FatigueLogLife | Field::FatigueSafetyFactor)
}

/// Overflow- and underflow-safe check that Euclidean distance `||a - b||_2 < limit`.
fn distance_below(a: [f64; 3], b: [f64; 3], limit: f64) -> bool {
    let dx = (a[0] - b[0]).abs();
    let dy = (a[1] - b[1]).abs();
    let dz = (a[2] - b[2]).abs();
    if dx >= limit || dy >= limit || dz >= limit {
        return false;
    }
    let scale = dx.max(dy).max(dz);
    if scale == 0.0 {
        return limit > 0.0;
    }
    let (sx, sy, sz) = (dx / scale, dy / scale, dz / scale);
    scale * (sx * sx + sy * sy + sz * sz).sqrt() < limit
}

fn check_supported(result: &StepResult) -> Result<()> {
    match result {
        StepResult::Grid(g) => Err(EngineError::invalid(
            "step",
            format!(
                "step `{}` was solved on a grid (solve.static.grid): its result is kept on the surface of {}, with no mesh, and results.extremes reads a nodal result on a mesh",
                short(result.step()),
                g.named()
            ),
        )),
        StepResult::Fluid(f) => Err(EngineError::invalid(
            "step",
            format!(
                "step `{}` is a lattice-Boltzmann fluid step: its fields are per cell, not at mesh nodes (use solve.probe, results.slice or results.fluid.measure)",
                short(&f.step)
            ),
        )),
        StepResult::FluidFv(f) => Err(EngineError::invalid(
            "step",
            format!("step `{}` is a finite-volume fluid step: its fields are per cell (use solve.probe or results.fluid.forces)", short(&f.step)),
        )),
        StepResult::Explicit(_) => Ok(()),
        StepResult::Implicit(imp) => match imp {
            fieldcraft_solver::StepResult::Static(_)
            | fieldcraft_solver::StepResult::Frequency(_)
            | fieldcraft_solver::StepResult::Buckling(_)
            | fieldcraft_solver::StepResult::Heat(_)
            | fieldcraft_solver::StepResult::Cavity(_)
            | fieldcraft_solver::StepResult::Harmonic(_)
            | fieldcraft_solver::StepResult::Magnetostatic(_) => Ok(()),
            fieldcraft_solver::StepResult::Driven(_) => Err(crate::results::no_nodal_field(result.step())),
        },
    }
}

pub(crate) fn is_supported(result: &StepResult) -> bool {
    check_supported(result).is_ok()
}

fn resolve_step(s: &Session, p: &Value) -> Result<(String, Arc<StepResult>)> {
    if let Some(v) = p.get("step").filter(|v| !v.is_null()) {
        let name = v.as_str().ok_or_else(|| EngineError::param("step", ProblemKind::NotText))?;
        if s.latest_result(name).is_none() {
            let solved: Vec<&str> = s.result_steps().map(|(n, _)| n).collect();
            let hint = if solved.is_empty() { "no step is solved yet".to_string() } else { format!("solved steps: {}", solved.join(", ")) };
            return Err(EngineError::invalid("step", format!("step `{name}` has no result; {hint}")));
        }
        let result = current_result(s, name)?;
        check_supported(&result)?;
        return Ok((name.to_string(), result));
    }
    if let Some(view) = &s.results_view
        && let Some((r, _)) = s.latest_result(&view.step)
        && is_supported(r)
    {
        let step = view.step.clone();
        let result = current_result(s, &step)?;
        return Ok((step, result));
    }
    let mut supported: Vec<(&str, bool)> = s.result_steps().filter(|(name, _)| s.latest_result(name).is_some_and(|(r, _)| is_supported(r))).collect();
    supported.sort_by_key(|(_, current)| !*current);
    if let Some((name, _)) = supported.first() {
        let step = (*name).to_string();
        let result = current_result(s, &step)?;
        return Ok((step, result));
    }
    if let Some(view) = &s.results_view
        && let Some((r, _)) = s.latest_result(&view.step)
    {
        check_supported(r)?;
    }
    if let Some((name, _)) = s.result_steps().next()
        && let Some((r, _)) = s.latest_result(name)
    {
        check_supported(r)?;
    }
    Err(EngineError::Params("no solved step is available".into()))
}

fn default_field(result: &StepResult) -> Result<Field> {
    match result.kind() {
        Kind::Static(s) => Ok(if !s.stress.is_empty() { Field::VonMises } else { Field::Displacement }),
        Kind::Frequency(_) | Kind::Buckling(_) | Kind::Explicit(_) => Ok(Field::Displacement),
        Kind::Heat(_) => Ok(Field::Temperature),
        Kind::Cavity(_) => Ok(Field::Electric(ElectricField::Magnitude)),
        Kind::Harmonic(_) => Ok(Field::Harmonic(HarmonicField::Amplitude)),
        Kind::Magnetostatic(_) => Ok(Field::Magnetic(MagneticField::Magnitude)),
        Kind::Fluid(_) | Kind::FluidFv(_) | Kind::Driven(_) => {
            check_supported(result)?;
            Err(EngineError::Internal {
                command: "results.extremes".into(),
                message: format!("unsupported result kind for step `{}`", result.step()),
            })
        }
    }
}

fn resolve_field(model: &Model, result: &StepResult, step: &str, p: &Value) -> Result<Field> {
    let field = match p.get("field") {
        None | Some(Value::Null) => default_field(result)?,
        Some(v) => {
            let id = v.as_str().ok_or_else(|| EngineError::param("field", ProblemKind::NotText))?;
            Field::parse(id).ok_or_else(|| EngineError::invalid("field", format!("unknown field `{id}` (use a supported nodal contour field id)")))?
        }
    };
    let has_field = available_in(model, result).contains(&field)
        || matches!(result.kind(), Kind::Explicit(e) if e.frames.iter().any(|frame| explicit_frame_has_field(frame, field)))
        || matches!(result.kind(), Kind::Static(st) if st.nonlinear.as_ref().is_some_and(|h| (0..h.frames.len()).any(|k| nonlinear_frame_has_field(h, st, k, field))));
    if !has_field {
        if field.is_fatigue() {
            let availability = crate::fatigue::availability(model, result)?;
            if field == Field::FatigueLogLife && availability.once {
                return Err(EngineError::invalid("field", crate::fatigue::ONCE_HAS_NO_LIFE));
            }
            return Err(EngineError::invalid(
                "field",
                format!("{} is not available for step `{step}`: no material in use has an endurance limit", field.label()),
            ));
        }
        let reason = match result.kind() {
            Kind::Frequency(_) | Kind::Buckling(_) if field.is_stress() => {
                format!("{} is not available for step `{step}` (mode shapes have no stress scale)", field.label())
            }
            Kind::Static(_)
            | Kind::Frequency(_)
            | Kind::Buckling(_)
            | Kind::Explicit(_)
            | Kind::Heat(_)
            | Kind::Cavity(_)
            | Kind::Harmonic(_)
            | Kind::Magnetostatic(_)
            | Kind::Fluid(_)
            | Kind::FluidFv(_)
            | Kind::Driven(_) => format!("{} (`{}`) is not available for step `{step}`", field.label(), field.id()),
        };
        return Err(EngineError::invalid("field", reason));
    }
    Ok(field)
}

fn optional_nonempty_string(p: &Value, key: &str) -> Result<Option<String>> {
    match p.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(v) => {
            let s = v.as_str().ok_or_else(|| EngineError::param(key, ProblemKind::NotText))?;
            if s.trim().is_empty() {
                return Err(EngineError::invalid(key, "must not be empty"));
            }
            Ok(Some(s.to_string()))
        }
    }
}

fn parse_frame_spec(p: &Value) -> Result<FrameSpec> {
    match p.get("frame") {
        None | Some(Value::Null) => Ok(FrameSpec::Default),
        Some(Value::String(s)) if s == "all" => Ok(FrameSpec::All),
        Some(Value::String(other)) => Err(EngineError::invalid("frame", format!("must be a nonnegative whole number or \"all\", got `{other}`"))),
        Some(v) => v
            .as_u64()
            .and_then(|n| usize::try_from(n).ok())
            .map(FrameSpec::Index)
            .ok_or_else(|| EngineError::invalid("frame", "must be a nonnegative whole number or \"all\"")),
    }
}

fn parse_mode(p: &Value) -> Result<Option<usize>> {
    match p.get("mode") {
        None | Some(Value::Null) => Ok(None),
        Some(v) => v
            .as_u64()
            .and_then(|n| usize::try_from(n).ok())
            .filter(|&n| n >= 1)
            .map(Some)
            .ok_or_else(|| EngineError::param("mode", ProblemKind::NotAWholeNumber { min: 1, max: 1_000_000 })),
    }
}

fn parse_top(p: &Value) -> Result<usize> {
    match p.get("top") {
        None | Some(Value::Null) => Ok(1),
        Some(v) => v
            .as_u64()
            .and_then(|n| usize::try_from(n).ok())
            .filter(|n| (1..=MAX_TOP_EXTREMES).contains(n))
            .ok_or_else(|| EngineError::param("top", ProblemKind::NotAWholeNumber { min: 1, max: MAX_TOP_EXTREMES as i64 })),
    }
}

fn parse_min_distance(p: &Value) -> Result<Option<f64>> {
    match p.get("min_distance") {
        None | Some(Value::Null) => Ok(None),
        Some(v) => {
            let d = v.as_f64().filter(|x| x.is_finite()).ok_or_else(|| EngineError::param("min_distance", ProblemKind::NotANumber))?;
            if d < 0.0 {
                return Err(EngineError::param("min_distance", ProblemKind::Below(0.0)));
            }
            Ok((d > 0.0).then_some(d))
        }
    }
}

fn resolve_scope(model: &Model, result_nodes: &[u32], step: &str, set_name: Option<&str>, body_name: Option<&str>) -> Result<Vec<usize>> {
    if set_name.is_some() && body_name.is_some() {
        return Err(EngineError::invalid("body", "give `set` or `body`, not both"));
    }
    if result_nodes.is_empty() {
        return Err(EngineError::Params(format!("step `{step}` has no result nodes")));
    }
    match (set_name, body_name) {
        (None, None) => Ok((0..result_nodes.len()).collect()),
        (Some(name), None) => {
            let resolved = model.resolve_set(name).map_err(|e| EngineError::invalid("set", e.to_string()))?;
            if resolved.nodes.is_empty() {
                return Err(EngineError::invalid("set", format!("set `{name}` resolves to no mesh nodes")));
            }
            let indices: Vec<usize> = resolved.nodes.iter().filter_map(|n| result_nodes.binary_search(n).ok()).collect();
            if indices.is_empty() {
                return Err(EngineError::invalid("set", format!("set `{name}` contains no nodes in the result of step `{step}`")));
            }
            Ok(indices)
        }
        (None, Some(body)) => {
            let geom_ref = GeometryRef::body(body).map_err(|e| EngineError::invalid("body", e.to_string()))?;
            if model.classification().body_dimension(body).is_none() {
                let msg = if model.classification().is_empty() {
                    format!("body `{body}` is not on the mesh (the mesh carries no geometry tags)")
                } else {
                    format!("body `{body}` has no tagged elements on the mesh")
                };
                return Err(EngineError::invalid("body", msg));
            }
            let resolved = model.resolve_members(&Set::of_geometry(vec![geom_ref]));
            if resolved.nodes.is_empty() {
                return Err(EngineError::invalid("body", format!("body `{body}` resolves to no mesh nodes")));
            }
            let indices: Vec<usize> = resolved.nodes.iter().filter_map(|n| result_nodes.binary_search(n).ok()).collect();
            if indices.is_empty() {
                return Err(EngineError::invalid("body", format!("body `{body}` contains no nodes in the result of step `{step}`")));
            }
            Ok(indices)
        }
        (Some(_), Some(_)) => Err(EngineError::invalid("body", "give `set` or `body`, not both")),
    }
}

fn static_final_has_field(st: &fieldcraft_solver::StaticResult, field: Field) -> bool {
    match field {
        Field::Displacement | Field::DisplacementX | Field::DisplacementY | Field::DisplacementZ => !st.displacement.is_empty(),
        Field::VonMises
        | Field::SafetyFactor
        | Field::MaxPrincipal
        | Field::MidPrincipal
        | Field::MinPrincipal
        | Field::StressXx
        | Field::StressYy
        | Field::StressZz
        | Field::StressXy
        | Field::StressXz
        | Field::StressYz => !st.stress.is_empty(),
        Field::PlasticStrain => !st.plastic_strain.is_empty(),
        Field::ContactPressure | Field::ContactGap | Field::ContactStatus | Field::ContactShear | Field::ContactSlip => !st.contacts.is_empty(),
        Field::Temperature => st.temperature.is_some(),
        Field::Velocity
        | Field::VelocityX
        | Field::VelocityY
        | Field::VelocityZ
        | Field::Vorticity
        | Field::Pressure
        | Field::HeatFlux
        | Field::WallHeatFlux
        | Field::Electric(_)
        | Field::Harmonic(_)
        | Field::Magnetic(_)
        | Field::FatigueLogLife
        | Field::FatigueDamage
        | Field::FatigueSafetyFactor => false,
    }
}

fn missing_from_final_error(step: &str, field: Field, available: &[usize]) -> EngineError {
    let first = available.first().copied().unwrap_or(0);
    let shown: Vec<String> = available.iter().take(6).map(ToString::to_string).collect();
    let suffix = if available.len() > 6 { format!("{}, …", shown.join(", ")) } else { shown.join(", ") };
    EngineError::invalid(
        "frame",
        format!(
            "{} is not stored in the final frame of step `{step}` (available in frames {suffix}); pass frame: \"all\" or frame: {first}",
            field.label().to_lowercase()
        ),
    )
}

fn nonlinear_frame_has_field(h: &fieldcraft_solver::nonlinear::History, st: &fieldcraft_solver::StaticResult, k: usize, field: Field) -> bool {
    let Some(frame) = h.frames.get(k) else {
        return false;
    };
    let is_final = h.is_final_frame(k, &st.displacement);
    if is_final && static_final_has_field(st, field) {
        return true;
    }
    match field {
        Field::Displacement | Field::DisplacementX | Field::DisplacementY | Field::DisplacementZ => !frame.displacement.is_empty(),
        Field::VonMises
        | Field::SafetyFactor
        | Field::MaxPrincipal
        | Field::MidPrincipal
        | Field::MinPrincipal
        | Field::StressXx
        | Field::StressYy
        | Field::StressZz
        | Field::StressXy
        | Field::StressXz
        | Field::StressYz => frame.has_stress(),
        Field::PlasticStrain => frame.has_plastic_strain(),
        Field::ContactPressure | Field::ContactGap | Field::ContactStatus | Field::ContactShear | Field::ContactSlip => frame.has_contacts(),
        Field::Temperature
        | Field::Velocity
        | Field::VelocityX
        | Field::VelocityY
        | Field::VelocityZ
        | Field::Vorticity
        | Field::Pressure
        | Field::HeatFlux
        | Field::WallHeatFlux
        | Field::Electric(_)
        | Field::Harmonic(_)
        | Field::Magnetic(_)
        | Field::FatigueLogLife
        | Field::FatigueDamage
        | Field::FatigueSafetyFactor => false,
    }
}

fn explicit_frame_has_field(frame: &fieldcraft_explicit::Frame, field: Field) -> bool {
    match field {
        Field::Displacement | Field::DisplacementX | Field::DisplacementY | Field::DisplacementZ => !frame.displacement.is_empty(),
        Field::Velocity => !frame.velocity.is_empty(),
        Field::VonMises
        | Field::MaxPrincipal
        | Field::MidPrincipal
        | Field::MinPrincipal
        | Field::StressXx
        | Field::StressYy
        | Field::StressZz
        | Field::StressXy
        | Field::StressXz
        | Field::StressYz => !frame.stress.is_empty(),
        Field::PlasticStrain => !frame.plastic_strain.is_empty(),
        Field::VelocityX
        | Field::VelocityY
        | Field::VelocityZ
        | Field::Vorticity
        | Field::Pressure
        | Field::SafetyFactor
        | Field::Temperature
        | Field::HeatFlux
        | Field::WallHeatFlux
        | Field::ContactPressure
        | Field::ContactGap
        | Field::ContactStatus
        | Field::ContactShear
        | Field::ContactSlip
        | Field::Electric(_)
        | Field::Harmonic(_)
        | Field::Magnetic(_)
        | Field::FatigueLogLife
        | Field::FatigueDamage
        | Field::FatigueSafetyFactor => false,
    }
}

fn build_scan_plan(result: &StepResult, step: &str, field: Field, frame_spec: FrameSpec, mode: Option<usize>) -> Result<ScanPlan> {
    let check_cap = |count: usize| -> Result<()> {
        if count > MAX_SCAN_FRAMES {
            return Err(EngineError::invalid(
                "frame",
                format!("step `{step}` has {count} stored frames, exceeding the scan cap of {MAX_SCAN_FRAMES}"),
            ));
        }
        Ok(())
    };
    match result.kind() {
        Kind::Frequency(f) => {
            if frame_spec != FrameSpec::Default {
                return Err(EngineError::invalid("frame", "frequency results have modes, not frames"));
            }
            let count = f.modes.len();
            let m = mode.unwrap_or(1);
            if count == 0 || m > count {
                return Err(EngineError::invalid("mode", format!("step `{step}` has modes 1 to {count}; there is no mode {m}")));
            }
            Ok(ScanPlan { frames: vec![None], frames_total: None, frames_skipped: 0, mode: m, scanned_all: false })
        }
        Kind::Buckling(b) => {
            if frame_spec != FrameSpec::Default {
                return Err(EngineError::invalid("frame", "buckling results have modes, not frames"));
            }
            let count = b.modes.len();
            let m = mode.unwrap_or(1);
            if count == 0 || m > count {
                return Err(EngineError::invalid("mode", format!("step `{step}` has modes 1 to {count}; there is no mode {m}")));
            }
            Ok(ScanPlan { frames: vec![None], frames_total: None, frames_skipped: 0, mode: m, scanned_all: false })
        }
        Kind::Cavity(c) => {
            if frame_spec != FrameSpec::Default {
                return Err(EngineError::invalid("frame", "cavity results have modes, not frames"));
            }
            let count = c.modes.len();
            let m = mode.unwrap_or(1);
            if count == 0 || m > count {
                return Err(EngineError::invalid("mode", format!("step `{step}` has modes 1 to {count}; there is no mode {m}")));
            }
            Ok(ScanPlan { frames: vec![None], frames_total: None, frames_skipped: 0, mode: m, scanned_all: false })
        }
        Kind::Magnetostatic(_) => {
            if mode.is_some() {
                return Err(EngineError::invalid("mode", "magnetostatic results have no modes"));
            }
            if frame_spec != FrameSpec::Default {
                return Err(EngineError::invalid("frame", "magnetostatic results have a single state, not frames"));
            }
            Ok(ScanPlan { frames: vec![None], frames_total: None, frames_skipped: 0, mode: 1, scanned_all: false })
        }
        Kind::Static(st) => {
            if mode.is_some() {
                return Err(EngineError::invalid("mode", "static results have no modes"));
            }
            let Some(h) = &st.nonlinear else {
                if frame_spec != FrameSpec::Default {
                    return Err(EngineError::invalid("frame", "linear static results have no stored frames; omit `frame` for the solved state"));
                }
                return Ok(ScanPlan { frames: vec![None], frames_total: None, frames_skipped: 0, mode: 1, scanned_all: false });
            };
            match frame_spec {
                FrameSpec::Default => {
                    let final_idx = h.frames.len().checked_sub(1).filter(|&last| h.is_final_frame(last, &st.displacement));
                    let has_final = final_idx.map_or_else(|| static_final_has_field(st, field), |last| nonlinear_frame_has_field(h, st, last, field));
                    if !has_final {
                        let available: Vec<usize> = (0..h.frames.len()).filter(|&k| nonlinear_frame_has_field(h, st, k, field)).collect();
                        if !available.is_empty() {
                            return Err(missing_from_final_error(step, field, &available));
                        }
                    }
                    Ok(ScanPlan { frames: vec![final_idx], frames_total: None, frames_skipped: 0, mode: 1, scanned_all: false })
                }
                FrameSpec::Index(k) => {
                    let last = h
                        .frames
                        .len()
                        .checked_sub(1)
                        .ok_or_else(|| EngineError::invalid("frame", format!("step `{step}` has no stored nonlinear frames")))?;
                    if k > last {
                        return Err(EngineError::invalid("frame", format!("step `{step}` has frames 0 to {last}; there is no frame {k}")));
                    }
                    if field == Field::Temperature && !h.is_final_frame(k, &st.displacement) {
                        return Err(EngineError::invalid(
                            "field",
                            "temperature is stored only for the final state of a nonlinear static step; omit `frame` or select the final frame",
                        ));
                    }
                    Ok(ScanPlan { frames: vec![Some(k)], frames_total: None, frames_skipped: 0, mode: 1, scanned_all: false })
                }
                FrameSpec::All => {
                    let total = h.frames.len();
                    if total == 0 {
                        return Err(EngineError::invalid("frame", format!("step `{step}` has no stored nonlinear frames")));
                    }
                    check_cap(total)?;
                    let mut frames = Vec::with_capacity(total);
                    let mut skipped = 0usize;
                    for k in 0..total {
                        if nonlinear_frame_has_field(h, st, k, field) {
                            frames.push(Some(k));
                        } else {
                            skipped += 1;
                        }
                    }
                    if frames.is_empty() {
                        return Err(EngineError::invalid(
                            "field",
                            format!("no stored frame of step `{step}` carries {}", field.label().to_lowercase()),
                        ));
                    }
                    Ok(ScanPlan { frames, frames_total: Some(total), frames_skipped: skipped, mode: 1, scanned_all: true })
                }
            }
        }
        Kind::Explicit(e) => {
            if mode.is_some() {
                return Err(EngineError::invalid("mode", "dynamic results have frames, not modes"));
            }
            let last =
                e.frames.len().checked_sub(1).ok_or_else(|| EngineError::invalid("frame", format!("step `{step}` has no stored field frames")))?;
            match frame_spec {
                FrameSpec::Default => {
                    if !explicit_frame_has_field(&e.frames[last], field) {
                        let available: Vec<usize> = (0..e.frames.len()).filter(|&k| explicit_frame_has_field(&e.frames[k], field)).collect();
                        if !available.is_empty() {
                            return Err(missing_from_final_error(step, field, &available));
                        }
                    }
                    Ok(ScanPlan { frames: vec![Some(last)], frames_total: None, frames_skipped: 0, mode: 1, scanned_all: false })
                }
                FrameSpec::Index(k) => {
                    if k > last {
                        return Err(EngineError::invalid("frame", format!("step `{step}` has frames 0 to {last}; there is no frame {k}")));
                    }
                    Ok(ScanPlan { frames: vec![Some(k)], frames_total: None, frames_skipped: 0, mode: 1, scanned_all: false })
                }
                FrameSpec::All => {
                    let total = e.frames.len();
                    check_cap(total)?;
                    let mut frames = Vec::with_capacity(total);
                    let mut skipped = 0usize;
                    for (k, frame) in e.frames.iter().enumerate() {
                        if explicit_frame_has_field(frame, field) {
                            frames.push(Some(k));
                        } else {
                            skipped += 1;
                        }
                    }
                    if frames.is_empty() {
                        return Err(EngineError::invalid(
                            "field",
                            format!("no stored frame of step `{step}` carries {}", field.label().to_lowercase()),
                        ));
                    }
                    Ok(ScanPlan { frames, frames_total: Some(total), frames_skipped: skipped, mode: 1, scanned_all: true })
                }
            }
        }
        Kind::Heat(h) => {
            if mode.is_some() {
                return Err(EngineError::invalid("mode", "heat transfer results have frames, not modes"));
            }
            let last = h
                .frames
                .len()
                .checked_sub(1)
                .ok_or_else(|| EngineError::invalid("frame", format!("step `{step}` has no stored temperature frames")))?;
            if h.times.len() != h.frames.len() {
                return Err(EngineError::Internal {
                    command: "results.extremes".into(),
                    message: format!("step `{step}` has {} times for {} frames", h.times.len(), h.frames.len()),
                });
            }
            match frame_spec {
                FrameSpec::Default => Ok(ScanPlan { frames: vec![Some(last)], frames_total: None, frames_skipped: 0, mode: 1, scanned_all: false }),
                FrameSpec::Index(k) => {
                    if k > last {
                        return Err(EngineError::invalid("frame", format!("step `{step}` has frames 0 to {last}; there is no frame {k}")));
                    }
                    if field == Field::HeatFlux && k != last {
                        return Err(EngineError::invalid(
                            "field",
                            "heat flux is stored only for the final state; omit `frame` or select the final frame",
                        ));
                    }
                    Ok(ScanPlan { frames: vec![Some(k)], frames_total: None, frames_skipped: 0, mode: 1, scanned_all: false })
                }
                FrameSpec::All => {
                    let total = h.frames.len();
                    check_cap(total)?;
                    if field == Field::HeatFlux {
                        Ok(ScanPlan { frames: vec![Some(last)], frames_total: Some(total), frames_skipped: last, mode: 1, scanned_all: true })
                    } else {
                        Ok(ScanPlan {
                            frames: (0..total).map(Some).collect(),
                            frames_total: Some(total),
                            frames_skipped: 0,
                            mode: 1,
                            scanned_all: true,
                        })
                    }
                }
            }
        }
        Kind::Harmonic(h) => {
            if mode.is_some() {
                return Err(EngineError::invalid("mode", "harmonic results have frequencies (frames), not modes"));
            }
            let last = h
                .frames
                .len()
                .checked_sub(1)
                .ok_or_else(|| EngineError::invalid("frame", format!("step `{step}` has no stored frequency frames")))?;
            match frame_spec {
                FrameSpec::Default => Ok(ScanPlan { frames: vec![Some(last)], frames_total: None, frames_skipped: 0, mode: 1, scanned_all: false }),
                FrameSpec::Index(k) => {
                    if k > last {
                        return Err(EngineError::invalid("frame", format!("step `{step}` has frames 0 to {last}; there is no frame {k}")));
                    }
                    Ok(ScanPlan { frames: vec![Some(k)], frames_total: None, frames_skipped: 0, mode: 1, scanned_all: false })
                }
                FrameSpec::All => {
                    let total = h.frames.len();
                    check_cap(total)?;
                    Ok(ScanPlan { frames: (0..total).map(Some).collect(), frames_total: Some(total), frames_skipped: 0, mode: 1, scanned_all: true })
                }
            }
        }
        Kind::Fluid(_) | Kind::FluidFv(_) | Kind::Driven(_) => {
            check_supported(result)?;
            Err(EngineError::Internal { command: "results.extremes".into(), message: format!("unsupported result kind for step `{step}`") })
        }
    }
}

fn node_xyz(model: &Model, label: u32) -> Result<[f64; 3]> {
    model.node(label).map(|n| n.xyz).ok_or_else(|| EngineError::Internal {
        command: "results.extremes".into(),
        message: format!("result node {label} is missing from the model"),
    })
}

fn select_spaced(
    mut candidates: Vec<Candidate>,
    cmp: fn(&Candidate, &Candidate) -> Ordering,
    top: usize,
    min_distance: f64,
    model: &Model,
) -> Result<Vec<Candidate>> {
    candidates.sort_by(cmp);
    let mut picked: Vec<(Candidate, [f64; 3])> = Vec::with_capacity(top);
    for (i, c) in candidates.into_iter().enumerate() {
        if i.is_multiple_of(PROGRESS_STRIDE) {
            fieldcraft_model::progress::check()?;
        }
        let xyz = node_xyz(model, c.node)?;
        if picked.iter().all(|(_, other)| !distance_below(xyz, *other, min_distance)) {
            picked.push((c, xyz));
            if picked.len() == top {
                break;
            }
        }
    }
    Ok(picked.into_iter().map(|(c, _)| c).collect())
}

/// Collect adjacent elements and geometry body/face tags for only the selected extreme nodes in a
/// single pass over the model's elements (avoiding full-mesh adjacency allocation).
fn collect_adjacency(model: &Model, selected_nodes: &BTreeSet<u32>) -> BTreeMap<u32, NodeAdjacency> {
    let mut map: BTreeMap<u32, NodeAdjacency> = selected_nodes.iter().map(|&n| (n, NodeAdjacency::default())).collect();
    let classification = model.classification();

    for (&elem_label, elem) in model.elements() {
        let mut touched_any = false;
        for &n in &elem.nodes {
            if let Some(adj) = map.get_mut(&n) {
                touched_any = true;
                if adj.last_element != Some(elem_label) {
                    adj.last_element = Some(elem_label);
                    adj.element_count += 1;
                    if adj.elements.len() < MAX_ADJACENT_ELEMENTS {
                        adj.elements.push(elem_label);
                    }
                }
            }
        }
        if !touched_any {
            continue;
        }
        let Some(tags) = classification.elements().get(&elem_label) else {
            continue;
        };
        if let Some(geom_ref) = tags.region.and_then(|tag| classification.entity(tag)) {
            for &n in &elem.nodes {
                if let Some(adj) = map.get_mut(&n) {
                    adj.bodies.insert(geom_ref.body.clone());
                    if let Entity::Face(face_name) = &geom_ref.entity {
                        adj.faces.insert(face_name.clone());
                    }
                }
            }
        }
        let kind_faces = elem.kind.faces();
        for (&local_face, &face_tag) in &tags.faces {
            let Some(geom_ref) = classification.entity(face_tag) else {
                continue;
            };
            let Some(face_node_indices) = usize::from(local_face).checked_sub(1).and_then(|fi| kind_faces.get(fi)) else {
                continue;
            };
            for &local_idx in *face_node_indices {
                if let Some(&n) = elem.nodes.get(local_idx)
                    && let Some(adj) = map.get_mut(&n)
                {
                    adj.bodies.insert(geom_ref.body.clone());
                    if let Entity::Face(face_name) = &geom_ref.entity {
                        adj.faces.insert(face_name.clone());
                    }
                }
            }
        }
    }

    for (&n, adj) in &mut map {
        if let Some(geom_ref) = classification.nodes().get(&n).and_then(|&tag| classification.entity(tag)) {
            adj.bodies.insert(geom_ref.body.clone());
        }
    }
    map
}

fn governing_meta(result: &StepResult, candidate_frame: Option<usize>, mode: usize) -> Result<GoverningMeta> {
    match result.kind() {
        Kind::Static(st) => match &st.nonlinear {
            None => Ok(GoverningMeta::None),
            Some(h) => match candidate_frame {
                Some(k) => {
                    let f = h.frames.get(k).ok_or_else(|| EngineError::Internal {
                        command: "results.extremes".into(),
                        message: format!("nonlinear frame {k} out of range ({})", h.frames.len()),
                    })?;
                    Ok(GoverningMeta::Nonlinear { frame: Some(k), load_factor: Some(f.load_factor) })
                }
                None => {
                    let load_factor = h.increments.iter().rev().find(|i| i.converged).map(|i| i.load_factor);
                    Ok(GoverningMeta::Nonlinear { frame: None, load_factor })
                }
            },
        },
        Kind::Explicit(e) => {
            let k = candidate_frame.ok_or_else(|| EngineError::Internal {
                command: "results.extremes".into(),
                message: "missing frame index for dynamic result".into(),
            })?;
            let f = e.frames.get(k).ok_or_else(|| EngineError::Internal {
                command: "results.extremes".into(),
                message: format!("dynamic frame {k} out of range ({})", e.frames.len()),
            })?;
            Ok(GoverningMeta::Explicit { frame: k, time: f.time })
        }
        Kind::Heat(h) => {
            let k = candidate_frame
                .ok_or_else(|| EngineError::Internal { command: "results.extremes".into(), message: "missing frame index for heat result".into() })?;
            let &time = h.times.get(k).ok_or_else(|| EngineError::Internal {
                command: "results.extremes".into(),
                message: format!("heat frame {k} time out of range ({})", h.times.len()),
            })?;
            Ok(GoverningMeta::Heat { frame: k, time })
        }
        Kind::Harmonic(h) => {
            let k = candidate_frame.ok_or_else(|| EngineError::Internal {
                command: "results.extremes".into(),
                message: "missing frame index for harmonic result".into(),
            })?;
            let f = h.frames.get(k).ok_or_else(|| EngineError::Internal {
                command: "results.extremes".into(),
                message: format!("harmonic frame {k} out of range ({})", h.frames.len()),
            })?;
            Ok(GoverningMeta::Harmonic { frame: k, frequency: f.frequency })
        }
        Kind::Frequency(f) => {
            let m = mode.checked_sub(1).and_then(|i| f.modes.get(i)).ok_or_else(|| EngineError::Internal {
                command: "results.extremes".into(),
                message: format!("frequency mode {mode} out of range ({})", f.modes.len()),
            })?;
            Ok(GoverningMeta::Frequency { mode, frequency: m.frequency })
        }
        Kind::Buckling(b) => {
            let m = mode.checked_sub(1).and_then(|i| b.modes.get(i)).ok_or_else(|| EngineError::Internal {
                command: "results.extremes".into(),
                message: format!("buckling mode {mode} out of range ({})", b.modes.len()),
            })?;
            Ok(GoverningMeta::Buckling { mode, load_factor: m.eigenvalue })
        }
        Kind::Cavity(c) => {
            let m = mode.checked_sub(1).and_then(|i| c.modes.get(i)).ok_or_else(|| EngineError::Internal {
                command: "results.extremes".into(),
                message: format!("cavity mode {mode} out of range ({})", c.modes.len()),
            })?;
            Ok(GoverningMeta::Cavity { mode, frequency: m.frequency })
        }
        Kind::Magnetostatic(_) => Ok(GoverningMeta::None),
        Kind::Fluid(_) | Kind::FluidFv(_) | Kind::Driven(_) => Err(EngineError::Internal {
            command: "results.extremes".into(),
            message: format!("unsupported result kind for step `{}`", result.step()),
        }),
    }
}

/// Physical displacement at `(node_idx, frame)` in SI metres when the result holds physical
/// length displacements (mode shapes are normalised and have no physical displacement scale).
fn physical_displacement(result: &StepResult, node_idx: usize, frame: Option<usize>) -> Result<Option<[f64; 3]>> {
    match result.kind() {
        Kind::Static(_) | Kind::Harmonic(_) => {
            let disp = displacements(result, Pick { mode: 1, frame })?;
            let &u = disp.get(node_idx).ok_or_else(|| EngineError::Internal {
                command: "results.extremes".into(),
                message: format!("displacement index {node_idx} out of range ({})", disp.len()),
            })?;
            if u.iter().all(|c| c.is_finite()) { Ok(Some(u)) } else { Ok(None) }
        }
        Kind::Explicit(e) => {
            let k = frame.ok_or_else(|| EngineError::Internal {
                command: "results.extremes".into(),
                message: "missing frame index for dynamic result".into(),
            })?;
            let f = e.frames.get(k).ok_or_else(|| EngineError::Internal {
                command: "results.extremes".into(),
                message: format!("dynamic frame {k} out of range ({})", e.frames.len()),
            })?;
            if f.displacement.is_empty() {
                return Ok(None);
            }
            let &u = f.displacement.get(node_idx).ok_or_else(|| EngineError::Internal {
                command: "results.extremes".into(),
                message: format!("displacement index {node_idx} out of range ({})", f.displacement.len()),
            })?;
            if u.iter().all(|c| c.is_finite()) { Ok(Some(u)) } else { Ok(None) }
        }
        Kind::Frequency(_)
        | Kind::Buckling(_)
        | Kind::Heat(_)
        | Kind::Cavity(_)
        | Kind::Magnetostatic(_)
        | Kind::Fluid(_)
        | Kind::FluidFv(_)
        | Kind::Driven(_) => Ok(None),
    }
}

fn express_checked(display: &DisplaySystem, quantity: Quantity, si: f64, what: &str) -> Result<f64> {
    let v = display.express(quantity, si).map_err(|e| EngineError::Params(format!("{what}: {e}")))?;
    if !v.is_finite() {
        return Err(EngineError::Params(format!("displayed `{what}` overflows the selected units")));
    }
    Ok(v)
}

fn express_xyz(display: &DisplaySystem, si: [f64; 3], what: &str) -> Result<[f64; 3]> {
    Ok([
        express_checked(display, Quantity::Length, si[0], what)?,
        express_checked(display, Quantity::Length, si[1], what)?,
        express_checked(display, Quantity::Length, si[2], what)?,
    ])
}

fn express_field_value(field: Field, result: &StepResult, si: f64, display: &DisplaySystem) -> Result<ExtremeValue> {
    if si == f64::INFINITY && allows_infinity(field) {
        return Ok(ExtremeValue::Infinity);
    }
    if !si.is_finite() {
        return Err(EngineError::Params(format!("field `{}` produced a non-finite value ({si})", field.id())));
    }
    let shown = field.shown(result, si, display);
    if !shown.is_finite() {
        return Err(EngineError::Params(format!("displayed value of `{}` overflows the selected units", field.id())));
    }
    Ok(ExtremeValue::Finite(shown))
}

fn locate_pick(
    cand: &Candidate,
    field: Field,
    result: &StepResult,
    model: &Model,
    adjacency: &BTreeMap<u32, NodeAdjacency>,
    scoped_body: Option<&str>,
    mode: usize,
    display: &DisplaySystem,
) -> Result<LocatedExtreme> {
    let si_xyz = node_xyz(model, cand.node)?;
    let xyz = express_xyz(display, si_xyz, "xyz")?;
    let value = express_field_value(field, result, cand.value, display)?;
    let adj = adjacency.get(&cand.node).ok_or_else(|| EngineError::Internal {
        command: "results.extremes".into(),
        message: format!("missing adjacency record for node {}", cand.node),
    })?;

    let deformed_xyz = if let Some(u) = physical_displacement(result, cand.node_idx, cand.frame)? {
        let def_si = [si_xyz[0] + u[0], si_xyz[1] + u[1], si_xyz[2] + u[2]];
        if def_si.iter().all(|c| c.is_finite()) { Some(express_xyz(display, def_si, "deformed_xyz")?) } else { None }
    } else {
        None
    };

    let (body, bodies) = if !adj.bodies.is_empty() {
        let primary = scoped_body
            .filter(|b| adj.bodies.contains(*b))
            .map(str::to_string)
            .or_else(|| adj.bodies.iter().next().cloned())
            .ok_or_else(|| EngineError::Internal { command: "results.extremes".into(), message: "empty bodies set".into() })?;
        let extra = if adj.bodies.len() > 1 { adj.bodies.iter().cloned().collect() } else { Vec::new() };
        (Some(primary), extra)
    } else {
        (None, Vec::new())
    };
    let faces: Vec<String> = adj.faces.iter().cloned().collect();

    let (mut frame, mut time, mut load_factor, mut frequency, mut governing_mode) = (None, None, None, None, None);
    match governing_meta(result, cand.frame, mode)? {
        GoverningMeta::None => {}
        GoverningMeta::Nonlinear { frame: k, load_factor: lf } => {
            frame = k;
            load_factor = lf;
        }
        GoverningMeta::Explicit { frame: k, time: t } | GoverningMeta::Heat { frame: k, time: t } => {
            frame = Some(k);
            time = Some(express_checked(display, Quantity::Time, t, "time")?);
        }
        GoverningMeta::Harmonic { frame: k, frequency: hz } => {
            frame = Some(k);
            frequency = Some(express_checked(display, Quantity::Frequency, hz, "frequency")?);
        }
        GoverningMeta::Frequency { mode: m, frequency: hz } | GoverningMeta::Cavity { mode: m, frequency: hz } => {
            governing_mode = Some(m);
            frequency = Some(express_checked(display, Quantity::Frequency, hz, "frequency")?);
        }
        GoverningMeta::Buckling { mode: m, load_factor: lf } => {
            governing_mode = Some(m);
            load_factor = Some(lf);
        }
    }

    Ok(LocatedExtreme {
        value,
        node: cand.node,
        xyz,
        deformed_xyz,
        body,
        bodies,
        faces,
        elements: adj.elements.clone(),
        element_count: adj.element_count,
        frame,
        time,
        load_factor,
        frequency,
        mode: governing_mode,
    })
}

fn extremes_units(result: &StepResult, field: Field, display: &DisplaySystem) -> ExtremesUnits {
    let (time, frequency) = match result.kind() {
        Kind::Explicit(_) | Kind::Heat(_) => (Some(display.symbol(Quantity::Time).to_string()), None),
        Kind::Frequency(_) | Kind::Cavity(_) | Kind::Harmonic(_) => (None, Some(display.symbol(Quantity::Frequency).to_string())),
        Kind::Static(_) | Kind::Buckling(_) | Kind::Magnetostatic(_) | Kind::Fluid(_) | Kind::FluidFv(_) | Kind::Driven(_) => (None, None),
    };
    ExtremesUnits { value: field.unit(result, display), xyz: display.symbol(Quantity::Length).to_string(), time, frequency }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct ExtremesQuery<'a> {
    pub step: &'a str,
    pub field: Field,
    pub set: Option<&'a str>,
    pub body: Option<&'a str>,
    pub frame: FrameSpec,
    pub mode: Option<usize>,
    pub top: usize,
    pub min_distance: Option<f64>,
}

/// Core localized field extremes calculation shared by `results.extremes` and `results.report`.
pub(crate) fn compute_extremes(model: &Model, result: &StepResult, query: &ExtremesQuery<'_>, display: &DisplaySystem) -> Result<FieldExtremes> {
    let ExtremesQuery { step, field, set: set_name, body: body_name, frame: frame_spec, mode, top, min_distance } = *query;
    fieldcraft_model::progress::check()?;
    check_supported(result)?;
    let result_nodes = result.nodes();
    let scope = resolve_scope(model, result_nodes, step, set_name, body_name)?;
    let plan = build_scan_plan(result, step, field, frame_spec, mode)?;

    let mut warnings = Vec::new();
    if plan.frames_skipped > 0
        && let Some(total) = plan.frames_total
    {
        warnings.push(format!("skipped {} of {total} stored frames lacking {}", plan.frames_skipped, field.label().to_lowercase()));
    }

    let allow_inf = allows_infinity(field);
    let mut stats = RunningStats::default();

    // Stream frames one at a time. When `top == 1` or `min_distance` is unset, keep only bounded
    // `TopBuffer`s of size `<= top <= 100`. When `top > 1` with `min_distance > 0`, stream each
    // frame into per-node running best max/min (one frame in memory at a time, O(scope.len())
    // independent of frame count), then apply exact greedy spatial separation.
    let (top_max_cands, top_min_cands) = if top > 1
        && let Some(limit_dist) = min_distance
    {
        let mut node_max: Vec<Option<Candidate>> = vec![None; scope.len()];
        let mut node_min: Vec<Option<Candidate>> = vec![None; scope.len()];
        for &frame_opt in &plan.frames {
            fieldcraft_model::progress::check()?;
            let values = field_values(model, result, field, Pick { mode: plan.mode, frame: frame_opt })?;
            if values.len() != result_nodes.len() {
                return Err(EngineError::Internal {
                    command: "results.extremes".into(),
                    message: format!("field `{}` returned {} values for {} result nodes", field.id(), values.len(), result_nodes.len()),
                });
            }
            for (slot, &node_idx) in scope.iter().enumerate() {
                if slot.is_multiple_of(PROGRESS_STRIDE) {
                    fieldcraft_model::progress::check()?;
                }
                stats.count += 1;
                let &raw = values.get(node_idx).ok_or_else(|| EngineError::Internal {
                    command: "results.extremes".into(),
                    message: format!("node index {node_idx} out of range ({})", values.len()),
                })?;
                let &node = result_nodes.get(node_idx).ok_or_else(|| EngineError::Internal {
                    command: "results.extremes".into(),
                    message: format!("node label index {node_idx} out of range ({})", result_nodes.len()),
                })?;
                let value = if raw.is_nan() {
                    continue;
                } else if raw == f64::INFINITY && allow_inf {
                    stats.record_infinite();
                    f64::INFINITY
                } else if raw.is_finite() {
                    let v = normalize_zero(raw);
                    stats.record_finite(v);
                    v
                } else {
                    continue;
                };
                let cand = Candidate { value, frame: frame_opt, node_idx, node };
                if let Some(best_slot) = node_max.get_mut(slot)
                    && best_slot.is_none_or(|cur| cmp_max(&cand, &cur) == Ordering::Less)
                {
                    *best_slot = Some(cand);
                }
                if let Some(best_slot) = node_min.get_mut(slot)
                    && best_slot.is_none_or(|cur| cmp_min(&cand, &cur) == Ordering::Less)
                {
                    *best_slot = Some(cand);
                }
            }
        }
        let max_pool: Vec<Candidate> = node_max.into_iter().flatten().collect();
        let min_pool: Vec<Candidate> = node_min.into_iter().flatten().collect();
        (select_spaced(max_pool, cmp_max, top, limit_dist, model)?, select_spaced(min_pool, cmp_min, top, limit_dist, model)?)
    } else {
        let mut max_buf = TopBuffer::new(top, cmp_max);
        let mut min_buf = TopBuffer::new(top, cmp_min);
        for &frame_opt in &plan.frames {
            fieldcraft_model::progress::check()?;
            let values = field_values(model, result, field, Pick { mode: plan.mode, frame: frame_opt })?;
            if values.len() != result_nodes.len() {
                return Err(EngineError::Internal {
                    command: "results.extremes".into(),
                    message: format!("field `{}` returned {} values for {} result nodes", field.id(), values.len(), result_nodes.len()),
                });
            }
            for (slot, &node_idx) in scope.iter().enumerate() {
                if slot.is_multiple_of(PROGRESS_STRIDE) {
                    fieldcraft_model::progress::check()?;
                }
                stats.count += 1;
                let &raw = values.get(node_idx).ok_or_else(|| EngineError::Internal {
                    command: "results.extremes".into(),
                    message: format!("node index {node_idx} out of range ({})", values.len()),
                })?;
                let &node = result_nodes.get(node_idx).ok_or_else(|| EngineError::Internal {
                    command: "results.extremes".into(),
                    message: format!("node label index {node_idx} out of range ({})", result_nodes.len()),
                })?;
                let value = if raw.is_nan() {
                    continue;
                } else if raw == f64::INFINITY && allow_inf {
                    stats.record_infinite();
                    f64::INFINITY
                } else if raw.is_finite() {
                    let v = normalize_zero(raw);
                    stats.record_finite(v);
                    v
                } else {
                    continue;
                };
                let cand = Candidate { value, frame: frame_opt, node_idx, node };
                max_buf.push(cand);
                min_buf.push(cand);
            }
        }
        (max_buf.items, min_buf.items)
    };

    let Some(best_max) = top_max_cands.first() else {
        return Err(EngineError::Params(format!(
            "field `{}` has no defined values in the requested scope of step `{step}` ({} entries skipped as undefined)",
            field.id(),
            stats.count
        )));
    };
    let Some(best_min) = top_min_cands.first() else {
        return Err(EngineError::Params(format!(
            "field `{}` has no defined values in the requested scope of step `{step}` ({} entries skipped as undefined)",
            field.id(),
            stats.count
        )));
    };
    let mean_si = stats.mean_si().ok_or_else(|| EngineError::Internal {
        command: "results.extremes".into(),
        message: "evaluated sample count was zero after finding extremes".into(),
    })?;

    let mut selected_nodes = BTreeSet::new();
    for c in top_max_cands.iter().chain(&top_min_cands) {
        selected_nodes.insert(c.node);
    }
    let adjacency = collect_adjacency(model, &selected_nodes);

    let max = locate_pick(best_max, field, result, model, &adjacency, body_name, plan.mode, display)?;
    let min = locate_pick(best_min, field, result, model, &adjacency, body_name, plan.mode, display)?;
    let mean = express_field_value(field, result, mean_si, display)?;
    let (top_max, top_min) = if top > 1 {
        let mut tmax = Vec::with_capacity(top_max_cands.len());
        for c in &top_max_cands {
            tmax.push(locate_pick(c, field, result, model, &adjacency, body_name, plan.mode, display)?);
        }
        let mut tmin = Vec::with_capacity(top_min_cands.len());
        for c in &top_min_cands {
            tmin.push(locate_pick(c, field, result, model, &adjacency, body_name, plan.mode, display)?);
        }
        (tmax, tmin)
    } else {
        (Vec::new(), Vec::new())
    };

    let (frame, frames_evaluated, frames_total) =
        if plan.scanned_all { (None, Some(plan.frames.len()), plan.frames_total) } else { (plan.frames.first().copied().flatten(), None, None) };

    Ok(FieldExtremes {
        step: step.to_string(),
        field: field.id().to_string(),
        field_title: field.title(result, display),
        set: set_name.map(str::to_string),
        body: body_name.map(str::to_string),
        scanned_all: plan.scanned_all,
        frame,
        frames_evaluated,
        frames_total,
        mode: result.kind().modes().map(|_| plan.mode),
        max,
        min,
        top_max,
        top_min,
        count: stats.count,
        evaluated: stats.evaluated,
        mean,
        units: extremes_units(result, field, display),
        warnings,
    })
}

fn extremes(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let (step, result) = resolve_step(s, p)?;
    let field = resolve_field(&s.model, &result, &step, p)?;
    let set_name = optional_nonempty_string(p, "set")?;
    let body_name = optional_nonempty_string(p, "body")?;
    let frame_spec = parse_frame_spec(p)?;
    let mode = parse_mode(p)?;
    let top = parse_top(p)?;
    let min_distance = parse_min_distance(p)?;

    let display = s.units().clone();
    let query =
        ExtremesQuery { step: &step, field, set: set_name.as_deref(), body: body_name.as_deref(), frame: frame_spec, mode, top, min_distance };
    let computed = compute_extremes(&s.model, &result, &query, &display)?;

    let mut reply = Map::new();
    reply.insert("step".into(), json!(computed.step));
    reply.insert("field".into(), json!(computed.field));
    reply.insert("field_title".into(), json!(computed.field_title));
    if let Some(name) = &computed.set {
        reply.insert("set".into(), json!(name));
    }
    if let Some(body) = &computed.body {
        reply.insert("body".into(), json!(body));
    }
    if computed.scanned_all {
        reply.insert("frame".into(), json!("all"));
        if let Some(n) = computed.frames_evaluated {
            reply.insert("frames_evaluated".into(), json!(n));
        }
        if let Some(total) = computed.frames_total {
            reply.insert("frames_total".into(), json!(total));
        }
    } else if let Some(k) = computed.frame {
        reply.insert("frame".into(), json!(k));
    }
    if let Some(m) = computed.mode {
        reply.insert("mode".into(), json!(m));
    }
    reply.insert("max".into(), computed.max.to_json());
    reply.insert("min".into(), computed.min.to_json());
    if !computed.top_max.is_empty() {
        reply.insert("top_max".into(), Value::Array(computed.top_max.iter().map(LocatedExtreme::to_json).collect()));
        reply.insert("top_min".into(), Value::Array(computed.top_min.iter().map(LocatedExtreme::to_json).collect()));
    }
    reply.insert("count".into(), json!(computed.count));
    reply.insert("evaluated".into(), json!(computed.evaluated));
    reply.insert("mean".into(), computed.mean.to_json());
    reply.insert("units".into(), computed.units.to_json());
    reply.insert("warnings".into(), json!(computed.warnings));

    Ok(Value::Object(reply))
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::units::Preset;

    use super::*;

    const LAME_RECIPE: &str = include_str!("../../../../tests/oracle/lame-cylinder/recipe.json");

    /// Tagged hex20 cantilever beam (L = 100 mm, b = 10 mm, h = 10 mm, E = 210 000 MPa, ν = 0)
    /// clamped at x = 0 (`root`) with downward tip load P = 1000 N at x = 100 (`tip`).
    /// Analytical bending stress (Timoshenko & Goodier, Theory of Elasticity, 1970):
    /// σ_xx(x=0, z=h) = +6 P L / (b h²) = +600 MPa, σ_xx(x=0, z=0) = -600 MPa.
    /// Euler–Bernoulli tip deflection: P L³ / (3 E I) = 1.90476 mm (plus shear ≈ 1.916 mm).
    fn tagged_cantilever() -> Session {
        let mut s = Session::default();
        s.run_script(&json!([
            {
                "command": "mesh.block",
                "params": {
                    "body": "Beam",
                    "kind": "hex20",
                    "corners": [
                        [0.0, 0.0, 0.0], [100.0, 0.0, 0.0], [100.0, 10.0, 0.0], [0.0, 10.0, 0.0],
                        [0.0, 0.0, 10.0], [100.0, 0.0, 10.0], [100.0, 10.0, 10.0], [0.0, 10.0, 10.0]
                    ],
                    "divisions": [10, 1, 2],
                    "faces": {"6": "root", "4": "tip", "2": "top", "1": "bottom"}
                }
            },
            {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Beam"}]}},
            {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "Beam", "face": "root"}]}},
            {"command": "model.set.create", "params": {"name": "tip", "geometry": [{"body": "Beam", "face": "tip"}]}},
            {"command": "model.set.create", "params": {"name": "top", "geometry": [{"body": "Beam", "face": "top"}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000.0, "poisson": 0.0}, "density": 7.85e-9}},
            {"command": "model.section.create", "params": {"name": "beam", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
            {"command": "model.load.create", "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0.0, 0.0, -1000.0]}},
            {"command": "model.step.create", "params": {"name": "Bend", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["push"]}},
            {"command": "solve.static", "params": {"step": "Bend"}}
        ]))
        .unwrap();
        s
    }

    fn xyz_of(entry: &Value, key: &str) -> [f64; 3] {
        serde_json::from_value(entry[key].clone()).unwrap()
    }

    fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
        let dx = a[0] - b[0];
        let dy = a[1] - b[1];
        let dz = a[2] - b[2];
        (dx * dx + dy * dy + dz * dz).sqrt()
    }

    /// Closed-form cantilever bending: exact max/min `stress_xx` at root top/bottom, max
    /// `displacement` at tip, `xyz`, `deformed_xyz`, `body`/`faces`, adjacent `elements`, and
    /// consistent conversion between `mm-t-s-N-MPa` and SI (`m-kg-s-N-Pa`).
    #[test]
    fn cantilever_bending_extremes_location_tags_deformed_and_units() {
        let mut s = tagged_cantilever();
        let journal_before = s.journal.len();
        let rev_before = s.revision();

        // Default field on static step is von_mises; top defaults to 1 (no top_max/top_min).
        let default_reply = s.execute("results.extremes", &json!({"step": "Bend"})).unwrap();
        assert_eq!(default_reply["field"], "von_mises");
        assert!(default_reply.get("top_max").is_none());
        assert!(default_reply.get("top_min").is_none());
        assert_eq!(s.journal.len(), journal_before, "read-only query is not journalled");
        assert_eq!(s.revision(), rev_before, "read-only query does not change revision");

        // Exact bending stress_xx extrema: +600 MPa at root top (x=0, z=10), -600 MPa at root bottom (x=0, z=0).
        let stress_mm = s.execute("results.extremes", &json!({"step": "Bend", "field": "stress_xx"})).unwrap();
        assert_eq!(stress_mm["units"]["value"], "MPa");
        assert_eq!(stress_mm["units"]["xyz"], "mm");
        assert_eq!(stress_mm["count"], stress_mm["evaluated"]);

        let max_s = stress_mm["max"]["value"].as_f64().unwrap();
        let min_s = stress_mm["min"]["value"].as_f64().unwrap();
        let analytical_sigma = 600.0;
        assert!((max_s - analytical_sigma).abs() / analytical_sigma < 0.05, "max σ_xx {max_s} vs {analytical_sigma}");
        assert!((min_s + analytical_sigma).abs() / analytical_sigma < 0.05, "min σ_xx {min_s} vs -{analytical_sigma}");
        assert!((max_s + min_s).abs() < 1e-6 * analytical_sigma, "anti-symmetric bending: {max_s} vs {min_s}");

        let max_xyz = xyz_of(&stress_mm["max"], "xyz");
        let min_xyz = xyz_of(&stress_mm["min"], "xyz");
        assert!(max_xyz[0].abs() < 1e-9 && (max_xyz[2] - 10.0).abs() < 1e-9, "root top fibre: {max_xyz:?}");
        assert!(min_xyz[0].abs() < 1e-9 && min_xyz[2].abs() < 1e-9, "root bottom fibre: {min_xyz:?}");
        assert_eq!(stress_mm["max"]["body"], "Beam");
        assert_eq!(stress_mm["min"]["body"], "Beam");
        let max_faces: Vec<String> = serde_json::from_value(stress_mm["max"]["faces"].clone()).unwrap();
        let min_faces: Vec<String> = serde_json::from_value(stress_mm["min"]["faces"].clone()).unwrap();
        assert!(max_faces.contains(&"root".to_string()) && max_faces.contains(&"top".to_string()), "{max_faces:?}");
        assert!(min_faces.contains(&"root".to_string()) && min_faces.contains(&"bottom".to_string()), "{min_faces:?}");
        assert!(stress_mm["max"]["element_count"].as_u64().unwrap() >= 1);
        assert_eq!(stress_mm["max"]["elements"].as_array().unwrap().len(), stress_mm["max"]["element_count"].as_u64().unwrap() as usize);

        // Max displacement at tip x = 100 mm; deformed_xyz agrees with solve.probe to machine precision.
        let disp_mm = s.execute("results.extremes", &json!({"step": "Bend", "field": "displacement"})).unwrap();
        assert_eq!(disp_mm["units"]["value"], "mm");
        let max_u = disp_mm["max"]["value"].as_f64().unwrap();
        let eb_tip = 1000.0 * 100.0_f64.powi(3) / (3.0 * 210_000.0 * (10.0 * 10.0_f64.powi(3) / 12.0));
        assert!((max_u - eb_tip).abs() / eb_tip < 0.03, "tip displacement {max_u} vs Euler–Bernoulli {eb_tip}");
        let tip_xyz = xyz_of(&disp_mm["max"], "xyz");
        let tip_def = xyz_of(&disp_mm["max"], "deformed_xyz");
        assert!((tip_xyz[0] - 100.0).abs() < 1e-9, "tip x=100: {tip_xyz:?}");
        let tip_faces: Vec<String> = serde_json::from_value(disp_mm["max"]["faces"].clone()).unwrap();
        assert!(tip_faces.contains(&"tip".to_string()), "{tip_faces:?}");
        let tip_node = disp_mm["max"]["node"].as_u64().unwrap();
        let probed = s.execute("solve.probe", &json!({"step": "Bend", "nodes": [tip_node]})).unwrap();
        let u_probe: [f64; 3] = serde_json::from_value(probed["nodes"][0]["displacement"].clone()).unwrap();
        for k in 0..3 {
            assert!((tip_def[k] - (tip_xyz[k] + u_probe[k])).abs() < 1e-11, "deformed_xyz[{k}]: {tip_def:?} vs {tip_xyz:?} + {u_probe:?}");
        }

        // Scoped queries: set and body match expected subsets.
        let by_body = s.execute("results.extremes", &json!({"step": "Bend", "field": "stress_xx", "body": "Beam"})).unwrap();
        assert_eq!(by_body["body"], "Beam");
        assert_eq!(by_body["max"]["node"], stress_mm["max"]["node"]);
        assert_eq!(by_body["count"], stress_mm["count"]);
        let by_top = s.execute("results.extremes", &json!({"step": "Bend", "field": "stress_xx", "set": "top"})).unwrap();
        assert_eq!(by_top["set"], "top");
        assert!(by_top["count"].as_u64().unwrap() < stress_mm["count"].as_u64().unwrap());
        assert!(by_top["min"]["value"].as_f64().unwrap() >= -10.0, "top face is in tension/zero: {by_top}");

        // Switch display system to SI (m-kg-s-N-Pa): stress converts by 1e6 Pa/MPa, lengths by 1e-3 m/mm.
        s.default_units = DisplaySystem::new(Preset::MKgS);
        let stress_si = s.execute("results.extremes", &json!({"step": "Bend", "field": "stress_xx"})).unwrap();
        assert_eq!(stress_si["units"]["value"], "Pa");
        assert_eq!(stress_si["units"]["xyz"], "m");
        assert_eq!(stress_si["max"]["node"], stress_mm["max"]["node"]);
        assert!((stress_si["max"]["value"].as_f64().unwrap() - max_s * 1.0e6).abs() <= 1e-9 * (max_s * 1.0e6).abs());
        let si_xyz = xyz_of(&stress_si["max"], "xyz");
        for k in 0..3 {
            assert!((si_xyz[k] - max_xyz[k] * 1.0e-3).abs() <= 1e-15);
        }
        let disp_si = s.execute("results.extremes", &json!({"step": "Bend", "field": "displacement"})).unwrap();
        assert_eq!(disp_si["units"]["value"], "m");
        let si_def = xyz_of(&disp_si["max"], "deformed_xyz");
        for k in 0..3 {
            assert!((si_def[k] - tip_def[k] * 1.0e-3).abs() <= 1e-14);
        }
    }

    /// Closed-form Lamé thick-walled cylinder (Timoshenko & Goodier, Theory of Elasticity, 1970):
    /// inner bore r_i = 10 mm, outer wall r_o = 20 mm, internal pressure p = 100 MPa, ν = 0.3.
    /// Verifies `von_mises` peak at inner bore & minimum at outer wall, `stress_yy` (= σ_θ on y=0)
    /// peak & minimum, and `top: 5` with `min_distance` distinct hotspot separation.
    #[test]
    fn lame_cylinder_extremes_and_min_distance_hotspots() {
        let mut s = Session::default();
        let recipe: Value = serde_json::from_str(LAME_RECIPE).unwrap();
        s.run_script(&recipe).unwrap();

        let (a, b, p, nu) = (10.0_f64, 20.0_f64, 100.0_f64, 0.3_f64);
        let a0 = p * a * a / (b * b - a * a);
        let sigma_theta_a = p * (b * b + a * a) / (b * b - a * a);
        let sigma_theta_b = 2.0 * p * a * a / (b * b - a * a);
        let sigma_z = 2.0 * nu * a0;
        let vm_a = fieldcraft_fem::von_mises(&[-p, sigma_theta_a, sigma_z, 0.0, 0.0, 0.0]);
        let vm_b = fieldcraft_fem::von_mises(&[0.0, sigma_theta_b, sigma_z, 0.0, 0.0, 0.0]);

        // Axisymmetric von Mises peak on inner bore (r = a = 10) and minimum on outer wall (r = b = 20).
        // With bore arc length 10*pi/2 ≈ 15.71 mm and min_distance = 1.5 mm (> 1 mm thickness and
        // > 3x node spacing), greedy separation guarantees at least 5 distinct hotspots on the bore.
        let vm = s.execute("results.extremes", &json!({"step": "Pressure", "field": "von_mises", "top": 5, "min_distance": 1.5})).unwrap();
        let max_vm = vm["max"]["value"].as_f64().unwrap();
        let min_vm = vm["min"]["value"].as_f64().unwrap();
        assert!((max_vm - vm_a).abs() / vm_a < 0.01, "bore von Mises {max_vm} vs {vm_a}");
        assert!((min_vm - vm_b).abs() / vm_b < 0.01, "outer von Mises {min_vm} vs {vm_b}");
        assert_eq!(vm["max"]["body"], "Pipe");
        let bore_faces: Vec<String> = serde_json::from_value(vm["max"]["faces"].clone()).unwrap();
        assert!(bore_faces.contains(&"bore".to_string()), "{bore_faces:?}");

        let top_max = vm["top_max"].as_array().unwrap();
        let top_min = vm["top_min"].as_array().unwrap();
        assert_eq!(top_max.len(), 5, "{vm}");
        assert_eq!(top_min.len(), 5, "{vm}");
        assert_eq!(top_max[0], vm["max"]);
        assert_eq!(top_min[0], vm["min"]);

        // Every top_max hotspot sits on the inner bore r = 10 and every pair is >= 1.5 mm apart.
        let max_pts: Vec<[f64; 3]> = top_max.iter().map(|e| xyz_of(e, "xyz")).collect();
        for pt in &max_pts {
            let r = (pt[0] * pt[0] + pt[1] * pt[1]).sqrt();
            assert!((r - a).abs() < 1e-6, "top_max hotspot on bore: r={r}, pt={pt:?}");
        }
        for (i, p_i) in max_pts.iter().enumerate() {
            for (j, p_j) in max_pts.iter().enumerate().skip(i + 1) {
                let d = dist(*p_i, *p_j);
                assert!(d >= 1.5 - 1e-9, "top_max pair ({i},{j}) separated by {d} < 1.5 mm");
            }
        }
        // Every top_min hotspot sits on the outer wall r = 20 and every pair is >= 1.5 mm apart.
        let min_pts: Vec<[f64; 3]> = top_min.iter().map(|e| xyz_of(e, "xyz")).collect();
        for pt in &min_pts {
            let r = (pt[0] * pt[0] + pt[1] * pt[1]).sqrt();
            assert!((r - b).abs() < 1e-6, "top_min hotspot on outer wall: r={r}, pt={pt:?}");
        }
        for (i, p_i) in min_pts.iter().enumerate() {
            for (j, p_j) in min_pts.iter().enumerate().skip(i + 1) {
                let d = dist(*p_i, *p_j);
                assert!(d >= 1.5 - 1e-9, "top_min pair ({i},{j}) separated by {d} < 1.5 mm");
            }
        }

        // Explicit unit string on min_distance ("0.0015 m" == 1.5 mm) selects identical hotspots.
        let vm_unit_str =
            s.execute("results.extremes", &json!({"step": "Pressure", "field": "von_mises", "top": 5, "min_distance": "0.0015 m"})).unwrap();
        assert_eq!(vm_unit_str["top_max"], vm["top_max"]);
        assert_eq!(vm_unit_str["top_min"], vm["top_min"]);

        // Hoop stress σ_yy along the y = 0 symmetry plane (`set: "y0"`): max at inner bore, min at outer wall.
        let hoop = s.execute("results.extremes", &json!({"step": "Pressure", "field": "stress_yy", "set": "y0"})).unwrap();
        let max_yy = hoop["max"]["value"].as_f64().unwrap();
        let min_yy = hoop["min"]["value"].as_f64().unwrap();
        assert!((max_yy - sigma_theta_a).abs() / sigma_theta_a < 0.01, "bore σ_θ {max_yy} vs {sigma_theta_a}");
        assert!((min_yy - sigma_theta_b).abs() / sigma_theta_b < 0.01, "outer σ_θ {min_yy} vs {sigma_theta_b}");
        assert!((xyz_of(&hoop["max"], "xyz")[0] - a).abs() < 1e-6);
        assert!((xyz_of(&hoop["min"], "xyz")[0] - b).abs() < 1e-6);
    }

    /// Multi-frame `frame: "all"` on a peaking-then-unloading `load_path` (`0 -> 1.0 -> 0.2`):
    /// locates the peak at the intermediate `load_factor = 1.0` frame rather than the unloaded
    /// final `load_factor = 0.2` state, and skips frames lacking stress with a clear warning.
    #[test]
    fn multiframe_all_finds_intermediate_peak_on_unloading_load_path() {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.run_script(&json!([
            {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {}}},
            {
                "command": "model.step.create",
                "params": {
                    "name": "Cycle",
                    "procedure": {
                        "type": "nonlinear_static",
                        "nonlinear_geometry": false,
                        "initial_increment": 0.25,
                        "max_increment": 0.25,
                        "load_path": [[0.0, 0.0], [0.5, 1.0], [1.0, 0.2]]
                    },
                    "boundary_conditions": ["clamp"],
                    "loads": ["push"]
                }
            },
            {"command": "solve.nonlinear", "params": {"step": "Cycle"}}
        ]))
        .unwrap();

        let final_only = s.execute("results.extremes", &json!({"step": "Cycle", "field": "von_mises"})).unwrap();
        assert_eq!(final_only["frame"], 4);
        assert!((final_only["max"]["load_factor"].as_f64().unwrap() - 0.2).abs() < 1e-12);
        let final_peak = final_only["max"]["value"].as_f64().unwrap();

        let all_vm = s.execute("results.extremes", &json!({"step": "Cycle", "field": "von_mises", "frame": "all"})).unwrap();
        assert_eq!(all_vm["frame"], "all");
        assert_eq!(all_vm["frames_evaluated"], 5);
        assert_eq!(all_vm["frames_total"], 5);
        assert!(all_vm["warnings"].as_array().unwrap().is_empty());
        assert_eq!(all_vm["max"]["frame"], 2, "peak occurs at intermediate frame 2: {all_vm}");
        assert!((all_vm["max"]["load_factor"].as_f64().unwrap() - 1.0).abs() < 1e-12);
        let all_peak = all_vm["max"]["value"].as_f64().unwrap();
        assert!((all_peak - 5.0 * final_peak).abs() <= 1e-9 * all_peak, "peak at λ=1.0 is 5x λ=0.2: {all_peak} vs {final_peak}");
        // Minimum von Mises across all frames is 0 at unloaded frame 0, lowest node label 1.
        assert_eq!(all_vm["min"]["frame"], 0);
        assert_eq!(all_vm["min"]["node"], 1);
        assert_eq!(all_vm["min"]["value"], 0.0);

        // Displacement peak at frame 2 has deformed_xyz matching frame 2 (not final frame 4).
        let all_disp = s.execute("results.extremes", &json!({"step": "Cycle", "field": "displacement", "frame": "all"})).unwrap();
        assert_eq!(all_disp["max"]["frame"], 2);
        let peak_frame_only = s.execute("results.extremes", &json!({"step": "Cycle", "field": "displacement", "frame": 2})).unwrap();
        assert_eq!(all_disp["max"]["deformed_xyz"], peak_frame_only["max"]["deformed_xyz"]);
        let final_disp = s.execute("results.extremes", &json!({"step": "Cycle", "field": "displacement"})).unwrap();
        assert_ne!(all_disp["max"]["deformed_xyz"], final_disp["max"]["deformed_xyz"]);

        // Streaming top-N across all frames, both unspaced (bounded TopBuffer) and spaced (min_distance).
        let top3 = s.execute("results.extremes", &json!({"step": "Cycle", "field": "von_mises", "frame": "all", "top": 3})).unwrap();
        let top3_max = top3["top_max"].as_array().unwrap();
        assert_eq!(top3_max.len(), 3);
        let mut seen = BTreeSet::new();
        for entry in top3_max {
            assert_eq!(entry["frame"], 2);
            assert!(seen.insert(entry["node"].as_u64().unwrap()), "distinct nodes in top_max");
        }
        let top3_spaced =
            s.execute("results.extremes", &json!({"step": "Cycle", "field": "von_mises", "frame": "all", "top": 3, "min_distance": 2.0})).unwrap();
        let spaced_pts: Vec<[f64; 3]> = top3_spaced["top_max"].as_array().unwrap().iter().map(|e| xyz_of(e, "xyz")).collect();
        assert_eq!(spaced_pts.len(), 3);
        for (i, p_i) in spaced_pts.iter().enumerate() {
            for p_j in spaced_pts.iter().skip(i + 1) {
                assert!(dist(*p_i, *p_j) >= 2.0 - 1e-9);
            }
        }

        // Frame missing stress is skipped with a clear warning rather than failing the scan.
        let mut result = s.result("Cycle").unwrap().as_ref().clone();
        let StepResult::Implicit(fieldcraft_solver::StepResult::Static(st)) = &mut result else { panic!("static") };
        st.nonlinear.as_mut().unwrap().frames[1].stress.clear();
        s.store_result(result);
        let partial = s.execute("results.extremes", &json!({"step": "Cycle", "field": "von_mises", "frame": "all"})).unwrap();
        assert_eq!(partial["frames_evaluated"], 4);
        assert_eq!(partial["frames_total"], 5);
        assert_eq!(partial["max"]["frame"], 2);
        let warnings: Vec<String> = serde_json::from_value(partial["warnings"].clone()).unwrap();
        assert_eq!(warnings.len(), 1);
        assert!(warnings[0].contains("skipped 1 of 5"), "{warnings:?}");
    }

    /// Deterministic tie-breaking (earliest frame, lowest node label, `-0.0` == `+0.0`), NaN
    /// skipping, `+inf` safety factor formatted as `"infinity"`, and modal results without
    /// physical `deformed_xyz`.
    #[test]
    fn tie_breaking_nan_infinity_and_modal_results() {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.execute("model.material.strength", &json!({"name": "Mat", "yield": 200.0})).unwrap();
        s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();

        // Modal step: default field is displacement, reports mode & frequency, omits deformed_xyz.
        let modal = s.execute("results.extremes", &json!({"step": "Modes", "mode": 2})).unwrap();
        assert_eq!(modal["field"], "displacement");
        assert_eq!(modal["mode"], 2);
        assert_eq!(modal["max"]["mode"], 2);
        assert!(modal["max"]["frequency"].as_f64().unwrap() > 0.0);
        assert!(modal["units"]["value"].is_null(), "normalised mode shape has no unit");
        assert_eq!(modal["units"]["frequency"], "Hz");
        assert!(modal["max"].get("deformed_xyz").is_none(), "mode shape is normalised, not physical displacement");

        // Safety factor with an unstressed node (+inf) and a stressed node (finite).
        let mut r = s.result("Bend").unwrap().as_ref().clone();
        let StepResult::Implicit(fieldcraft_solver::StepResult::Static(st)) = &mut r else { panic!("static") };
        st.stress.fill([50.0e6, 0.0, 0.0, 0.0, 0.0, 0.0]);
        // Node index 0 (lowest label 1) unstressed -> +inf; node index 2 (label 3) highest stress -> min SF.
        st.stress[0] = [0.0; 6];
        st.stress[1] = [0.0; 6];
        st.stress[2] = [100.0e6, 0.0, 0.0, 0.0, 0.0, 0.0];
        s.store_result(r);
        let sf = s.execute("results.extremes", &json!({"step": "Bend", "field": "safety_factor"})).unwrap();
        assert_eq!(sf["max"]["value"], "infinity");
        assert_eq!(sf["max"]["node"], 1, "lowest node label breaks +inf tie");
        assert!((sf["min"]["value"].as_f64().unwrap() - 2.0).abs() < 1e-12);
        assert_eq!(sf["min"]["node"], 3);
        assert_eq!(sf["mean"], "infinity");

        // NaN skipped cleanly and -0.0 ties with +0.0 so lowest node label wins.
        let mut r = s.result("Bend").unwrap().as_ref().clone();
        let StepResult::Implicit(fieldcraft_solver::StepResult::Static(st)) = &mut r else { panic!("static") };
        for s_node in &mut st.stress {
            *s_node = [-0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        }
        st.stress[0][0] = f64::NAN;
        st.stress[1][0] = -0.0;
        st.stress[2][0] = 0.0;
        s.store_result(r);
        let nan_reply = s.execute("results.extremes", &json!({"step": "Bend", "field": "stress_xx"})).unwrap();
        assert_eq!(nan_reply["evaluated"].as_u64().unwrap() + 1, nan_reply["count"].as_u64().unwrap());
        assert_eq!(nan_reply["max"]["node"], 2, "node 1 is NaN; node 2 (-0.0) beats node 3 (+0.0) by lowest label");
        assert_eq!(nan_reply["min"]["node"], 2);
        assert_eq!(nan_reply["max"]["value"], 0.0);

        // All-NaN scope is refused cleanly.
        let mut r = s.result("Bend").unwrap().as_ref().clone();
        let StepResult::Implicit(fieldcraft_solver::StepResult::Static(st)) = &mut r else { panic!("static") };
        st.stress.fill([f64::NAN; 6]);
        s.store_result(r);
        assert!(s.execute("results.extremes", &json!({"step": "Bend", "field": "stress_xx"})).is_err());
    }

    /// Hostile parameters and refusals: stale results, `set`+`body`, invalid `top`, negative
    /// `min_distance`, unknown/unavailable fields, out-of-range frames/modes, empty scope, and
    /// unsupported result kinds.
    #[test]
    fn hostile_parameters_and_refusals() {
        let mut s = tagged_cantilever();
        s.execute("model.step.create", &json!({"name": "Modes", "procedure": {"type": "frequency", "modes": 2}, "boundary_conditions": ["clamp"]}))
            .unwrap();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();

        // A set containing a detached node that is not part of the solved step.
        s.execute("mesh.node.add", &json!({"label": 9999, "xyz": [500.0, 0.0, 0.0]})).unwrap();
        s.execute("model.set.create", &json!({"name": "detached", "nodes": [9999]})).unwrap();
        // Re-solve Bend so the model edit above does not make it stale yet.
        s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();

        let hostile = [
            json!({"step": "Bend", "set": "top", "body": "Beam"}),
            json!({"step": "Bend", "top": 0}),
            json!({"step": "Bend", "top": -1}),
            json!({"step": "Bend", "top": MAX_TOP_EXTREMES + 1}),
            json!({"step": "Bend", "top": 1.5}),
            json!({"step": "Bend", "top": "2"}),
            json!({"step": "Bend", "min_distance": -1.0}),
            json!({"step": "Bend", "min_distance": "not a length"}),
            json!({"step": "Bend", "min_distance": []}),
            json!({"step": "Bend", "field": "not_a_field"}),
            json!({"step": "Bend", "field": "temperature"}),
            json!({"step": "Modes", "field": "von_mises"}),
            json!({"step": "NoSuchStep"}),
            json!({"step": 123}),
            json!({"step": "Bend", "frame": 0}),
            json!({"step": "Bend", "frame": "all"}),
            json!({"step": "Bend", "frame": "bogus"}),
            json!({"step": "Bend", "frame": -1}),
            json!({"step": "Bend", "mode": 1}),
            json!({"step": "Modes", "frame": 0}),
            json!({"step": "Modes", "mode": 0}),
            json!({"step": "Modes", "mode": 99}),
            json!({"step": "Bend", "set": "NoSuchSet"}),
            json!({"step": "Bend", "set": "detached"}),
            json!({"step": "Bend", "body": "NoSuchBody"}),
            json!({"step": "Bend", "extra_unknown_key": true}),
        ];
        for p in hostile {
            let res = s.execute("results.extremes", &p);
            assert!(res.is_err(), "expected refusal for {p}, got {res:?}");
        }

        // Stale results are refused cleanly after editing a material read by the step.
        s.execute(
            "model.material.edit",
            &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 190000.0, "poisson": 0.0}, "density": 7.85e-9}),
        )
        .unwrap();
        let err = s.execute("results.extremes", &json!({"step": "Bend"})).unwrap_err().to_string();
        assert!(err.contains("stale"), "{err}");

        // Driven, Fluid, FluidFv, and Grid step results are refused by name.
        let driven = StepResult::Implicit(fieldcraft_solver::StepResult::Driven(fieldcraft_solver::DrivenResult {
            step: "Port".into(),
            ports: Vec::new(),
            points: Vec::new(),
            order: 1,
            stats: fieldcraft_solver::Stats::default(),
            warnings: Vec::new(),
        }));
        assert!(check_supported(&driven).unwrap_err().to_string().contains("driven"));
    }

    /// Input `min_distance` and reply `value`, `mean`, `xyz`, and `deformed_xyz` convert once
    /// across every display unit preset.
    #[test]
    fn units_convert_once_across_all_presets() {
        let mut s = tagged_cantilever();
        s.default_units = DisplaySystem::new(Preset::MKgS);
        // 13.1 mm sits strictly between grid-node distances (12.990 mm and 13.229 mm), so 1-ULP
        // unit conversions across presets cannot flip any distance threshold.
        let sep_si = 0.0131;
        let base = s.execute("results.extremes", &json!({"step": "Bend", "field": "stress_xx", "top": 3, "min_distance": sep_si})).unwrap();
        let base_max_pa = base["max"]["value"].as_f64().unwrap();
        let base_xyz_m = xyz_of(&base["max"], "xyz");
        let base_def_m = xyz_of(&base["max"], "deformed_xyz");
        let base_nodes: Vec<u64> = base["top_max"].as_array().unwrap().iter().map(|e| e["node"].as_u64().unwrap()).collect();

        for preset in Preset::ALL {
            let display = DisplaySystem::new(preset);
            s.default_units = display.clone();
            let d_in_display = display.express(Quantity::Length, sep_si).unwrap();
            let reply =
                s.execute("results.extremes", &json!({"step": "Bend", "field": "stress_xx", "top": 3, "min_distance": d_in_display})).unwrap();
            assert_eq!(reply["units"]["value"], display.symbol(Quantity::Pressure));
            assert_eq!(reply["units"]["xyz"], display.symbol(Quantity::Length));
            let got_nodes: Vec<u64> = reply["top_max"].as_array().unwrap().iter().map(|e| e["node"].as_u64().unwrap()).collect();
            assert_eq!(got_nodes, base_nodes, "{preset:?}");
            let got_pa = display.to_si(Quantity::Pressure, reply["max"]["value"].as_f64().unwrap()).unwrap();
            assert!((got_pa - base_max_pa).abs() <= 1e-11 * base_max_pa.abs(), "{preset:?}: {got_pa} vs {base_max_pa}");
            let got_xyz = xyz_of(&reply["max"], "xyz");
            let got_def = xyz_of(&reply["max"], "deformed_xyz");
            for k in 0..3 {
                let x_m = display.to_si(Quantity::Length, got_xyz[k]).unwrap();
                let d_m = display.to_si(Quantity::Length, got_def[k]).unwrap();
                assert!((x_m - base_xyz_m[k]).abs() <= 1e-14, "{preset:?}: xyz[{k}]");
                assert!((d_m - base_def_m[k]).abs() <= 1e-14, "{preset:?}: deformed_xyz[{k}]");
            }
        }
    }

    #[test]
    fn explicit_early_frame_stress_is_resolved_even_when_last_frame_omits_it() {
        let f0 = fieldcraft_explicit::Frame {
            time: 0.0,
            displacement: vec![[0.0; 3]],
            stress: vec![[100.0, 0.0, 0.0, 0.0, 0.0, 0.0]],
            ..fieldcraft_explicit::Frame::default()
        };
        let f1 = fieldcraft_explicit::Frame { time: 1.0, displacement: vec![[0.1, 0.0, 0.0]], ..fieldcraft_explicit::Frame::default() };
        let explicit = StepResult::Explicit(fieldcraft_explicit::ExplicitResult {
            step: "Expl".into(),
            nodes: vec![1],
            elements: vec![1],
            frames: vec![f0, f1],
            history: fieldcraft_explicit::History::default(),
            controlling: Vec::new(),
            initial_increment: 1.0,
            increments: 1,
            time: 1.0,
            completed: true,
            total_mass: 1.0,
            energy: fieldcraft_explicit::Energies::default(),
            initial_kinetic: 0.0,
            eroded: Vec::new(),
            contacts: Vec::new(),
            mass_scaling: None,
            warnings: Vec::new(),
        });
        let model = Model::default();
        let resolved = resolve_field(&model, &explicit, "Expl", &json!({"field": "von_mises"})).unwrap();
        assert_eq!(resolved, Field::VonMises);
        let plan = build_scan_plan(&explicit, "Expl", Field::VonMises, FrameSpec::All, None).unwrap();
        assert_eq!(plan.frames, vec![Some(0)]);
        assert_eq!(plan.frames_skipped, 1);

        // Omitting `frame` when only an earlier frame carries the field refuses cleanly with guidance
        // to pass `frame: "all"` or the available frame number (never an empty result).
        let err = build_scan_plan(&explicit, "Expl", Field::VonMises, FrameSpec::Default, None).unwrap_err().to_string();
        assert!(err.contains("frame: \"all\"") && err.contains("frame: 0"), "explicit default refusal: {err}");

        let nl = StepResult::Implicit(fieldcraft_solver::StepResult::Static(fieldcraft_solver::StaticResult {
            step: "NL".into(),
            nodes: vec![1],
            displacement: vec![[0.1, 0.0, 0.0]],
            rotation: Vec::new(),
            reaction: Vec::new(),
            reaction_moment: Vec::new(),
            stress: Vec::new(),
            von_mises: Vec::new(),
            elements: Vec::new(),
            shells: Vec::new(),
            beams: Vec::new(),
            reference_points: Vec::new(),
            applied_total: [0.0; 3],
            reaction_total: [0.0; 3],
            stats: fieldcraft_solver::Stats::default(),
            warnings: Vec::new(),
            table_ranges: Vec::new(),
            temperature: None,
            nonlinear: Some(fieldcraft_solver::nonlinear::History {
                increments: vec![fieldcraft_solver::nonlinear::Increment {
                    number: 1,
                    load_factor: 1.0,
                    size: 1.0,
                    iterations: Vec::new(),
                    converged: true,
                    cutback: None,
                    negative_pivots: 0,
                    augmentations: 0,
                }],
                frames: vec![
                    fieldcraft_solver::nonlinear::Frame {
                        load_factor: 0.5,
                        displacement: vec![[0.05, 0.0, 0.0]],
                        reaction: Vec::new(),
                        reference_points: Vec::new(),
                        stress: vec![[50.0, 0.0, 0.0, 0.0, 0.0, 0.0]],
                        contacts: Vec::new(),
                        plastic_strain: Vec::new(),
                        element_plastic_strain: Vec::new(),
                    },
                    fieldcraft_solver::nonlinear::Frame {
                        load_factor: 1.0,
                        displacement: vec![[0.1, 0.0, 0.0]],
                        reaction: Vec::new(),
                        reference_points: Vec::new(),
                        stress: Vec::new(),
                        contacts: Vec::new(),
                        plastic_strain: Vec::new(),
                        element_plastic_strain: Vec::new(),
                    },
                ],
                ..fieldcraft_solver::nonlinear::History::default()
            }),
            contacts: Vec::new(),
            plastic_strain: Vec::new(),
        }));
        let err_nl = build_scan_plan(&nl, "NL", Field::VonMises, FrameSpec::Default, None).unwrap_err().to_string();
        assert!(err_nl.contains("frame: \"all\"") && err_nl.contains("frame: 0"), "nonlinear default refusal: {err_nl}");
    }

    #[test]
    fn nonlinear_frame_only_contacts_are_evaluated_when_final_omits_them() {
        let contact = fieldcraft_solver::contact::ContactResult {
            name: "Pair".into(),
            nodes: vec![1],
            pressure: vec![12.5],
            multiplier: vec![12.5],
            shear: Vec::new(),
            slip: Vec::new(),
            gap: vec![Some(0.0)],
            status: vec![fieldcraft_solver::contact::Status::Closed],
            force: [0.0, 0.0, 12.5],
            normal_force: 12.5,
            penetration: 0.0,
            augmentations: 0,
        };
        let nl = StepResult::Implicit(fieldcraft_solver::StepResult::Static(fieldcraft_solver::StaticResult {
            step: "NL".into(),
            nodes: vec![1],
            displacement: vec![[0.1, 0.0, 0.0]],
            rotation: Vec::new(),
            reaction: Vec::new(),
            reaction_moment: Vec::new(),
            stress: Vec::new(),
            von_mises: Vec::new(),
            elements: Vec::new(),
            shells: Vec::new(),
            beams: Vec::new(),
            reference_points: Vec::new(),
            applied_total: [0.0; 3],
            reaction_total: [0.0; 3],
            stats: fieldcraft_solver::Stats::default(),
            warnings: Vec::new(),
            table_ranges: Vec::new(),
            temperature: None,
            nonlinear: Some(fieldcraft_solver::nonlinear::History {
                increments: vec![fieldcraft_solver::nonlinear::Increment {
                    number: 1,
                    load_factor: 1.0,
                    size: 1.0,
                    iterations: Vec::new(),
                    converged: true,
                    cutback: None,
                    negative_pivots: 0,
                    augmentations: 0,
                }],
                frames: vec![
                    fieldcraft_solver::nonlinear::Frame {
                        load_factor: 0.5,
                        displacement: vec![[0.05, 0.0, 0.0]],
                        reaction: Vec::new(),
                        reference_points: Vec::new(),
                        stress: Vec::new(),
                        contacts: vec![contact],
                        plastic_strain: Vec::new(),
                        element_plastic_strain: Vec::new(),
                    },
                    fieldcraft_solver::nonlinear::Frame {
                        load_factor: 1.0,
                        displacement: vec![[0.1, 0.0, 0.0]],
                        reaction: Vec::new(),
                        reference_points: Vec::new(),
                        stress: Vec::new(),
                        contacts: Vec::new(),
                        plastic_strain: Vec::new(),
                        element_plastic_strain: Vec::new(),
                    },
                ],
                ..fieldcraft_solver::nonlinear::History::default()
            }),
            contacts: Vec::new(),
            plastic_strain: Vec::new(),
        }));
        let model = Model::default();
        let resolved = resolve_field(&model, &nl, "NL", &json!({"field": "contact_pressure"})).unwrap();
        assert_eq!(resolved, Field::ContactPressure);
        let plan = build_scan_plan(&nl, "NL", Field::ContactPressure, FrameSpec::All, None).unwrap();
        assert_eq!(plan.frames, vec![Some(0)]);
        assert_eq!(plan.frames_skipped, 1);
        let values = field_values(&model, &nl, Field::ContactPressure, Pick { mode: 1, frame: Some(0) }).unwrap();
        assert_eq!(values, vec![12.5]);
        let err = build_scan_plan(&nl, "NL", Field::ContactPressure, FrameSpec::Default, None).unwrap_err().to_string();
        assert!(err.contains("frame: \"all\"") && err.contains("frame: 0"), "nonlinear contact default refusal: {err}");
    }
}
