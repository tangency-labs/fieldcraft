//! `results.xy`: one quantity of a solved step against its natural axis — a nodal field per
//! frame against the load factor (nonlinear static), time (explicit, transient heat) or frequency
//! (harmonic: a frequency response), a mode shape's value or the frequencies against the mode
//! number, and an explicit step's histories
//! (energies, momentum, constraint force, history nodes) against time. Read-only; with `path`
//! the series is also written as a two-column CSV.

use fieldcraft_solver::{BucklingResult, FrequencyResult, StaticResult};
use serde_json::{Value, json};

use super::fluid_forces::{self, NO_REFERENCE};
use super::opt;
use super::results::{Cell, Table, Want, step_for};
use crate::requirement::Requirement;
use crate::results::{Field, Kind, Pick, Quantity, field_values, with_unit};
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};
use fieldcraft_fv::result::FvResult;
use fieldcraft_model::DisplaySystem;

pub const XY: CommandSpec = CommandSpec {
    id: "results.xy",
    label: "XY Plot",
    params: r#"{"step": "Load", "y": {"field": "displacement_z", "node": 21}, "x": "auto", "every": 1, "path": "tip.csv"} — a quantity of a solved step against its natural axis: `x` "load_factor" (nonlinear static), "time" (explicit, transient heat), "mode" (frequency and buckling), "frequency" (harmonic: one point per frequency of the sweep, a frequency response) or "auto" (the step's own, the default). `y` is {"field": <a contour field id>, "node": <label>} (a nodal field per frame or mode: on nonlinear static steps the displacements, whose frames start at load factor 0, and the stress, equivalent plastic strain and contact fields when every frame kept them; on heat steps the temperature; on harmonic steps the displacements (the real part), amplitude, phase and imaginary part), {"energy": "kinetic|internal|hourglass|viscous|external|constraint|contact|friction|plastic|eroded|added_kinetic|balance"}, {"history": "constraint_force_x|_y|_z|momentum_x|_y|_z|increment"}, {"history_node": 21, "quantity": "displacement|displacement_x|…|velocity_z"} (explicit histories), {"reaction": "top", "component": "x|y|z|magnitude"} (nonlinear static: the reaction sum on a set per frame), "frequency" (frequency steps) or "load_factor" (buckling steps). On nonlinear static steps `x` may instead be {"displacement": "top", "component": "x|y|z|magnitude"} (the mean displacement of a set's nodes per frame) or {"displacement_node": 21, "component": …}: a reaction against it is a force–travel curve. An explicit step's `constraint_force` history is its reaction against time. At most 100000 points: `every` keeps one in so many (by default enough to fit). A stale result is refused. With `path` the series is written as CSV (a header line, then x,y rows). Replies {step, x: {label, values}, y: {label, values}, points, every, frames?} (`frames`: the field frame of each point, for results.frame)"#,
    form: Some(super::forms::RESULTS_XY),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: xy,
};

/// Most points a series holds.
pub const MAX_POINTS: usize = 100_000;

/// What a series is plotted against.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Axis {
    LoadFactor,
    Time,
    Mode,
    /// A harmonic step's frequencies.
    Frequency,
}

impl Axis {
    fn id(self) -> &'static str {
        match self {
            Axis::LoadFactor => "load_factor",
            Axis::Time => "time",
            Axis::Mode => "mode",
            Axis::Frequency => "frequency",
        }
    }

    fn parse(id: &str) -> Option<Axis> {
        [Axis::LoadFactor, Axis::Time, Axis::Mode, Axis::Frequency].into_iter().find(|a| a.id() == id)
    }

    fn label(self, units: &DisplaySystem) -> String {
        match self {
            Axis::LoadFactor => "Load factor".into(),
            Axis::Time => with_unit("Time", crate::results::unit_of(Quantity::Time, units).as_deref()),
            Axis::Mode => "Mode".into(),
            Axis::Frequency => with_unit("Frequency", crate::results::unit_of(Quantity::Frequency, units).as_deref()),
        }
    }
}

/// The energies of an explicit step (`y: {"energy": …}`).
pub const ENERGIES: [&str; 12] =
    ["kinetic", "internal", "hourglass", "viscous", "external", "constraint", "contact", "friction", "plastic", "eroded", "added_kinetic", "balance"];
/// The other histories of an explicit step (`y: {"history": …}`).
pub const HISTORIES: [&str; 7] =
    ["constraint_force_x", "constraint_force_y", "constraint_force_z", "momentum_x", "momentum_y", "momentum_z", "increment"];
/// What a history node keeps (`y: {"history_node": n, "quantity": …}`).
pub const NODE_QUANTITIES: [&str; 8] =
    ["displacement", "displacement_x", "displacement_y", "displacement_z", "velocity", "velocity_x", "velocity_y", "velocity_z"];

/// A series: its labels, its x values and a function giving the point at an index.
struct Series<'a> {
    x_label: String,
    y_label: String,
    len: usize,
    /// Point `i`, in SI.
    point: Box<dyn Fn(usize) -> Result<(f64, f64)> + 'a>,
    /// The values as the display system shows them.
    x_shown: Shown<'a>,
    y_shown: Shown<'a>,
    /// Whether point `i` is field frame `i` (results.frame can show it).
    frames: bool,
}

/// An SI value as the display system shows it.
type Shown<'a> = Box<dyn Fn(f64) -> f64 + 'a>;

/// Values of `q` as `units` shows them.
fn shown_as<'a>(units: &'a DisplaySystem, q: Quantity) -> Shown<'a> {
    Box::new(move |v| crate::results::shown(q, v, units))
}

/// Values without a unit.
fn plain<'a>() -> Shown<'a> {
    Box::new(|v| v)
}

fn y_error(why: impl Into<String>) -> EngineError {
    EngineError::invalid("y", why)
}

fn magnitude(v: &[f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// A vector's component or magnitude by suffix: `""` the magnitude, `"_x"`… a component.
fn component(v: &[f64; 3], suffix: &str) -> Option<f64> {
    match suffix {
        "" => Some(magnitude(v)),
        "_x" => Some(v[0]),
        "_y" => Some(v[1]),
        "_z" => Some(v[2]),
        _ => None,
    }
}

/// A node label from `y.node` or `y.history_node`.
fn node_label(y: &Value, key: &str) -> Result<u32> {
    let v = y.get(key).ok_or_else(|| y_error(format!("needs `{key}`: a node label")))?;
    v.as_u64()
        .and_then(|n| u32::try_from(n).ok())
        .filter(|n| *n > 0)
        .ok_or_else(|| y_error(format!("`{key}` must be a node label from 1 to {}", u32::MAX)))
}

/// The fields a step plots per frame or mode at a node.
pub fn plottable(r: &StepResult) -> Vec<Field> {
    let shapes = [Field::Displacement, Field::DisplacementX, Field::DisplacementY, Field::DisplacementZ];
    match r.kind() {
        // Nonlinear frames keep their stress and plastic strain (when the step's output requests
        // them) and contact fields while the step had room for them: a field plots when every
        // frame kept it.
        Kind::Static(StaticResult { nonlinear: Some(h), .. }) => {
            let stress = h.frames.iter().all(|f| f.has_stress());
            let plastic = h.frames.iter().all(|f| f.has_plastic_strain());
            let contact = h.frames.iter().all(|f| f.has_contacts());
            let kept = |f: &Field| match f {
                Field::PlasticStrain => plastic,
                f if f.is_stress() => stress,
                f => contact && f.is_contact(),
            };
            shapes.into_iter().chain(Field::available(r).filter(kept)).collect()
        }
        Kind::Static(StaticResult { transient_coupled: Some(tc), .. }) => {
            let stress = tc.frames.iter().all(fieldcraft_solver::TransientCoupledFrame::has_stress);
            let kept = |f: &Field| match f {
                Field::Temperature => true,
                f if f.is_stress() => stress,
                _ => false,
            };
            shapes.into_iter().chain(Field::available(r).filter(kept)).collect()
        }
        Kind::Static(_) | Kind::Frequency(_) | Kind::Buckling(_) => shapes.to_vec(),
        Kind::Explicit(_) => Field::available(r).collect(),
        Kind::Heat(_) => vec![Field::Temperature],
        Kind::Cavity(_) | Kind::Harmonic(_) => Field::available(r).collect(),
        // One state: nothing to plot against.
        Kind::Magnetostatic(_) | Kind::Driven(_) => Vec::new(),
        Kind::Fluid(_) | Kind::FluidFv(_) => Vec::new(),
    }
}

fn ids(list: &[&str]) -> String {
    list.join(", ")
}

/// The series `y` asks for on step `step`'s result `r`, against `axis`.
fn series<'a>(s: &'a Session, units: &'a DisplaySystem, step: &str, r: &'a StepResult, axis: Axis, y: &Value) -> Result<Series<'a>> {
    if let StepResult::FluidFv(f) = r {
        return fv_series(units, step, f.as_ref(), y);
    }
    let x_label = axis.label(units);
    let unit = |q: Quantity| crate::results::unit_of(q, units);
    let x_shown = || match axis {
        Axis::Time => shown_as(units, Quantity::Time),
        Axis::Frequency => shown_as(units, Quantity::Frequency),
        Axis::LoadFactor | Axis::Mode => plain(),
    };
    let not_explicit = || y_error(format!("step `{step}` is not an explicit dynamic step; it has no histories"));
    if let Some(name) = y.as_str() {
        let Some(modal) = r.kind().modal() else {
            return Err(y_error(format!("`{name}` needs a frequency or buckling step; `{step}` is not one")));
        };
        let buckling = modal.buckling;
        let (y_label, field): (String, fn(&fieldcraft_solver::Mode) -> f64) = match (name, buckling) {
            ("frequency", false) => (with_unit("Frequency", unit(Quantity::Frequency).as_deref()), |m| m.frequency),
            ("load_factor", true) => ("Buckling load factor".into(), |m| m.eigenvalue),
            ("frequency", true) => return Err(y_error(format!("step `{step}` is a buckling step: its modes are load factors (y: \"load_factor\")"))),
            ("load_factor", false) => return Err(y_error(format!("step `{step}` is a frequency step: y: \"frequency\""))),
            _ => {
                return Err(y_error(format!(
                    "`{name}` is not a series; use \"frequency\", \"load_factor\" or an object ({{\"field\", \"node\"}}, …)"
                )));
            }
        };
        return Ok(Series {
            x_label,
            y_label,
            len: modal.modes.len(),
            point: Box::new(move |i| Ok((i as f64 + 1.0, modal.modes.get(i).map_or(f64::NAN, field)))),
            x_shown: plain(),
            y_shown: if buckling { plain() } else { shown_as(units, Quantity::Frequency) },
            frames: false,
        });
    }
    if !y.is_object() {
        return Err(y_error(
            "must be an object ({\"field\", \"node\"}, {\"energy\"}, {\"history\"} or {\"history_node\", \"quantity\"}) or \"frequency\"",
        ));
    }
    if let Some(id) = y.get("field") {
        let available = plottable(r);
        let list = || available.iter().map(|f| f.id()).collect::<Vec<_>>().join(", ");
        let field = id.as_str().and_then(Field::parse).filter(|f| available.contains(f)).ok_or_else(|| {
            if matches!(r.kind(), Kind::Fluid(_)) {
                y_error(format!("step `{step}` is a fluid step: its fields are per cell (solve.probe)"))
            } else {
                y_error(format!("`field` must be one step `{step}` has per {}: {}", if axis == Axis::Mode { "mode" } else { "frame" }, list()))
            }
        })?;
        let label = node_label(y, "node")?;
        let at = r.nodes().iter().position(|n| *n == label).ok_or_else(|| y_error(format!("node {label} has no result in step `{step}`")))?;
        let model = &s.model;
        let value = move |pick: Pick| -> Result<f64> { Ok(field_values(model, r, field, pick)?.get(at).copied().unwrap_or(f64::NAN)) };
        let y_label = format!("{} at node {label}", field.title(r, units));
        let (len, frames, x): (usize, bool, Box<dyn Fn(usize) -> f64 + 'a>) = match r.kind() {
            Kind::Static(st) => {
                if let Some(h) = &st.nonlinear {
                    (h.frames.len(), true, Box::new(move |i| h.frames.get(i).map_or(f64::NAN, |f| f.load_factor)))
                } else if let Some(tc) = &st.transient_coupled {
                    (tc.frames.len(), true, Box::new(move |i| tc.frames.get(i).map_or(f64::NAN, |f| f.time)))
                } else {
                    return Err(y_error(format!(
                        "step `{step}` is a linear static step: one state, nothing to plot against (a nonlinear static or transient coupled step keeps frames)"
                    )));
                }
            }
            Kind::Explicit(e) => (e.frames.len(), true, Box::new(move |i| e.frames.get(i).map_or(f64::NAN, |f| f.time))),
            Kind::Heat(h) => (h.frames.len(), true, Box::new(move |i| h.times.get(i).copied().unwrap_or(f64::NAN))),
            Kind::Frequency(FrequencyResult { modes, .. }) | Kind::Buckling(BucklingResult { modes, .. }) => {
                (modes.len(), false, Box::new(|i| i as f64 + 1.0))
            }
            Kind::Cavity(c) => (c.modes.len(), false, Box::new(|i| i as f64 + 1.0)),
            Kind::Harmonic(h) => (h.frames.len(), true, Box::new(move |i| h.frames.get(i).map_or(f64::NAN, |f| f.frequency))),
            Kind::Magnetostatic(_) => {
                return Err(y_error(format!("step `{step}` is a magnetostatic step: one state, nothing to plot against")));
            }
            Kind::Driven(_) => return Err(crate::results::no_nodal_field(step)),
            Kind::Fluid(_) => return Err(y_error(format!("step `{step}` is a fluid step: its fields are per cell (solve.probe)"))),
            Kind::FluidFv(_) => return Err(y_error(format!("step `{step}` is a finite-volume fluid step: its fields are not shown yet"))),
        };
        let point = move |i: usize| -> Result<(f64, f64)> {
            let pick = if frames { Pick { mode: 1, frame: Some(i) } } else { Pick { mode: i + 1, frame: None } };
            Ok((x(i), value(pick)?))
        };
        return Ok(Series {
            x_label,
            y_label,
            len,
            point: Box::new(point),
            x_shown: x_shown(),
            y_shown: Box::new(move |v| field.shown(r, v, units)),
            frames,
        });
    }
    if let Some(set) = y.get("reaction") {
        let frames = static_frames(step, r).map_err(y_error)?;
        let set = set.as_str().ok_or_else(|| y_error("`reaction` must be a set name"))?;
        let (suffix, title) = vector_component(y).map_err(y_error)?;
        let at = set_indices(s, r, set)?;
        let point = move |i: usize| -> Result<(f64, f64)> {
            let Some(x) = frames.axis(i) else { return Ok((f64::NAN, f64::NAN)) };
            let sum = at.iter().map(|k| frames.reaction_at(i, *k)).fold([0.0; 3], |a, v| std::array::from_fn(|c| a[c] + v[c]));
            Ok((x, component(&sum, suffix).unwrap_or(f64::NAN)))
        };
        return Ok(Series {
            x_label,
            y_label: format!("{} on {set}", with_unit(&format!("Reaction {title}"), unit(Quantity::Force).as_deref())),
            len: frames.len(),
            point: Box::new(point),
            x_shown: x_shown(),
            y_shown: shown_as(units, Quantity::Force),
            frames: true,
        });
    }
    let Kind::Explicit(e) = r.kind() else { return Err(not_explicit()) };
    let h = &e.history;
    let time = move |i: usize| h.time.get(i).copied().unwrap_or(f64::NAN);
    if let Some(name) = y.get("energy") {
        let name = name.as_str().filter(|n| ENERGIES.contains(n)).ok_or_else(|| y_error(format!("`energy` must be one of {}", ids(&ENERGIES))))?;
        let pick: fn(&fieldcraft_explicit::Energies) -> f64 = match name {
            "kinetic" => |e| e.kinetic,
            "internal" => |e| e.internal,
            "hourglass" => |e| e.hourglass,
            "viscous" => |e| e.viscous,
            "external" => |e| e.external,
            "constraint" => |e| e.constraint,
            "contact" => |e| e.contact,
            "friction" => |e| e.friction,
            "plastic" => |e| e.plastic,
            "eroded" => |e| e.eroded,
            "added_kinetic" => |e| e.added_kinetic,
            _ => |e| e.balance,
        };
        let label = format!("{} energy", name.replace('_', " "));
        let label = label.get(..1).map(str::to_uppercase).unwrap_or_default() + label.get(1..).unwrap_or_default();
        return Ok(Series {
            x_label,
            y_label: with_unit(&label, unit(Quantity::Energy).as_deref()),
            len: h.time.len(),
            point: Box::new(move |i| Ok((time(i), h.energies.get(i).map_or(f64::NAN, pick)))),
            x_shown: shown_as(units, Quantity::Time),
            y_shown: shown_as(units, Quantity::Energy),
            frames: false,
        });
    }
    if let Some(name) = y.get("history") {
        let name = name.as_str().filter(|n| HISTORIES.contains(n)).ok_or_else(|| y_error(format!("`history` must be one of {}", ids(&HISTORIES))))?;
        let axis_of = |suffix: &str| match suffix {
            "x" => 0,
            "y" => 1,
            _ => 2,
        };
        let (y_label, value, q): (String, Box<dyn Fn(usize) -> f64 + 'a>, Quantity) = if let Some(c) = name.strip_prefix("constraint_force_") {
            let k = axis_of(c);
            (
                with_unit(&format!("Constraint force {}", c.to_uppercase()), unit(Quantity::Force).as_deref()),
                Box::new(move |i| h.constraint_force.get(i).map_or(f64::NAN, |v| v[k])),
                Quantity::Force,
            )
        } else if let Some(c) = name.strip_prefix("momentum_") {
            let k = axis_of(c);
            (
                with_unit(&format!("Momentum {}", c.to_uppercase()), unit(Quantity::Momentum).as_deref()),
                Box::new(move |i| h.momentum.get(i).map_or(f64::NAN, |v| v[k])),
                Quantity::Momentum,
            )
        } else {
            (
                with_unit("Time increment", unit(Quantity::Time).as_deref()),
                Box::new(move |i| h.increment.get(i).copied().unwrap_or(f64::NAN)),
                Quantity::Time,
            )
        };
        return Ok(Series {
            x_label,
            y_label,
            len: h.time.len(),
            point: Box::new(move |i| Ok((time(i), value(i)))),
            x_shown: shown_as(units, Quantity::Time),
            y_shown: shown_as(units, q),
            frames: false,
        });
    }
    if y.get("history_node").is_some() {
        let label = node_label(y, "history_node")?;
        let k = h.nodes.iter().position(|n| *n == label).ok_or_else(|| {
            let listed: Vec<String> = h.nodes.iter().take(super::LISTED).map(u32::to_string).collect();
            y_error(format!(
                "node {label} has no history in step `{step}`; {}",
                if listed.is_empty() { "the step keeps no node histories".to_string() } else { format!("history nodes: {}", listed.join(", ")) }
            ))
        })?;
        let quantity = y
            .get("quantity")
            .and_then(Value::as_str)
            .filter(|q| NODE_QUANTITIES.contains(q))
            .ok_or_else(|| y_error(format!("`quantity` must be one of {}", ids(&NODE_QUANTITIES))))?;
        let (values, suffix, title, q) = match quantity.strip_prefix("displacement") {
            Some(suffix) => (&h.displacement, suffix, "Displacement", Quantity::Length),
            None => (&h.velocity, quantity.trim_start_matches("velocity"), "Velocity", Quantity::Velocity),
        };
        let name =
            if suffix.is_empty() { format!("{title} magnitude") } else { format!("{title} {}", suffix.trim_start_matches('_').to_uppercase()) };
        let suffix = suffix.to_string();
        return Ok(Series {
            x_label,
            y_label: format!("{} at node {label}", with_unit(&name, unit(q).as_deref())),
            len: h.time.len(),
            point: Box::new(move |i| Ok((time(i), values.get(i).and_then(|row| row.get(k)).and_then(|v| component(v, &suffix)).unwrap_or(f64::NAN)))),
            x_shown: shown_as(units, Quantity::Time),
            y_shown: shown_as(units, q),
            frames: false,
        });
    }
    Err(y_error("must have one of `field` (with `node`), `reaction`, `energy`, `history` or `history_node` (with `quantity`)"))
}

/// Frames of a nonlinear static or transient coupled step (for per-frame reactions and travel).
#[derive(Clone, Copy)]
enum StaticFrames<'a> {
    Nonlinear(&'a [fieldcraft_solver::nonlinear::Frame]),
    TransientCoupled(&'a [fieldcraft_solver::TransientCoupledFrame]),
}

impl<'a> StaticFrames<'a> {
    fn len(self) -> usize {
        match self {
            StaticFrames::Nonlinear(f) => f.len(),
            StaticFrames::TransientCoupled(f) => f.len(),
        }
    }

    fn axis(self, i: usize) -> Option<f64> {
        match self {
            StaticFrames::Nonlinear(f) => f.get(i).map(|f| f.load_factor),
            StaticFrames::TransientCoupled(f) => f.get(i).map(|f| f.time),
        }
    }

    fn displacement(self, i: usize) -> Option<&'a [[f64; 3]]> {
        match self {
            StaticFrames::Nonlinear(f) => f.get(i).map(|f| f.displacement.as_slice()),
            StaticFrames::TransientCoupled(f) => f.get(i).map(|f| f.displacement.as_slice()),
        }
    }

    fn reaction_at(self, i: usize, node: usize) -> [f64; 3] {
        match self {
            StaticFrames::Nonlinear(f) => f.get(i).map_or([0.0; 3], |f| f.reaction_at(node)),
            StaticFrames::TransientCoupled(f) => f.get(i).map_or([0.0; 3], |f| f.reaction_at(node)),
        }
    }
}

/// The frames of a nonlinear static or transient coupled step.
fn static_frames<'a>(step: &str, r: &'a StepResult) -> std::result::Result<StaticFrames<'a>, String> {
    match r.kind() {
        Kind::Static(st) => {
            if let Some(h) = &st.nonlinear {
                Ok(StaticFrames::Nonlinear(&h.frames))
            } else if let Some(tc) = &st.transient_coupled {
                Ok(StaticFrames::TransientCoupled(&tc.frames))
            } else {
                Err(format!(
                    "step `{step}` is a linear static step: one state (a nonlinear static or transient coupled step keeps reactions and displacements per frame)"
                ))
            }
        }
        _ => Err(format!(
            "step `{step}` is not a nonlinear static or transient coupled step: reactions and set displacements per frame are kept for framed static steps"
        )),
    }
}

/// A vector's `component` (x, y, z or magnitude, the default): its [`component`] suffix and
/// its title.
fn vector_component(v: &Value) -> std::result::Result<(&'static str, &'static str), String> {
    match v.get("component").map(|c| c.as_str()) {
        None | Some(Some("magnitude")) => Ok(("", "magnitude")),
        Some(Some("x")) => Ok(("_x", "X")),
        Some(Some("y")) => Ok(("_y", "Y")),
        Some(Some("z")) => Ok(("_z", "Z")),
        _ => Err("`component` must be \"x\", \"y\", \"z\" or \"magnitude\"".into()),
    }
}

/// The result indices of a set's nodes (an error for an unknown set or one without results).
fn set_indices(s: &Session, r: &StepResult, set: &str) -> Result<Vec<usize>> {
    let nodes = r.nodes();
    let at: Vec<usize> = s.model.resolve_set(set)?.nodes.iter().filter_map(|l| nodes.binary_search(l).ok()).collect();
    if at.is_empty() {
        return Err(EngineError::Params(format!("set `{set}` has no nodes with results")));
    }
    Ok(at)
}

/// `x` as a travel on a nonlinear static step: {"displacement": set} (the mean over its nodes)
/// or {"displacement_node": label}, and a component. Its label and value per frame.
fn travel<'a>(s: &'a Session, step: &str, r: &'a StepResult, x: &Value) -> Result<(String, Box<dyn Fn(usize) -> f64 + 'a>)> {
    let x_error = |why: String| EngineError::invalid("x", why);
    let frames = static_frames(step, r).map_err(x_error)?;
    let (suffix, title) = vector_component(x).map_err(x_error)?;
    let (at, of) = match (x.get("displacement"), x.get("displacement_node")) {
        (Some(set), None) => {
            let set = set.as_str().ok_or_else(|| x_error("`displacement` must be a set name".into()))?;
            (set_indices(s, r, set)?, format!("of {set} (mean)"))
        }
        (None, Some(node)) => {
            let label =
                node.as_u64().and_then(|n| u32::try_from(n).ok()).ok_or_else(|| x_error("`displacement_node` must be a node label".into()))?;
            let i = r.nodes().binary_search(&label).map_err(|_| x_error(format!("node {label} has no result in step `{step}`")))?;
            (vec![i], format!("at node {label}"))
        }
        _ => return Err(x_error("an object must have one of `displacement` (a set) or `displacement_node` (a node label)".into())),
    };
    let label = format!("{} {of}", with_unit(&format!("Displacement {title}"), crate::results::unit_of(Quantity::Length, s.units()).as_deref()));
    let n = at.len() as f64;
    let value = move |i: usize| -> f64 {
        let Some(disp) = frames.displacement(i) else { return f64::NAN };
        let sum = at.iter().map(|k| disp.get(*k).copied().unwrap_or_default()).fold([0.0; 3], |a, v| std::array::from_fn(|c| a[c] + v[c]));
        component(&sum.map(|c| c / n), suffix).unwrap_or(f64::NAN)
    };
    Ok((label, Box::new(value)))
}

/// The step's own axis.
fn natural(step: &str, r: &StepResult) -> Result<Axis> {
    match r.kind() {
        Kind::Static(st) if st.nonlinear.is_some() => Ok(Axis::LoadFactor),
        Kind::Static(st) if st.transient_coupled.is_some() => Ok(Axis::Time),
        Kind::Static(_) => Err(EngineError::Params(format!(
            "step `{step}` is a linear static step: one state, nothing to plot against (a nonlinear static step keeps a frame per increment)"
        ))),
        Kind::Explicit(_) | Kind::Heat(_) => Ok(Axis::Time),
        Kind::Frequency(_) | Kind::Buckling(_) | Kind::Cavity(_) => Ok(Axis::Mode),
        Kind::Harmonic(_) => Ok(Axis::Frequency),
        Kind::Magnetostatic(_) => Err(EngineError::Params(format!("step `{step}` is a magnetostatic step: one state, nothing to plot against"))),
        Kind::Driven(_) => Err(crate::results::no_nodal_field(step)),
        Kind::Fluid(_) => Err(EngineError::Params(format!("step `{step}` is a fluid step: it has no series to plot yet"))),
        Kind::FluidFv(_) => Ok(Axis::Time),
    }
}

/// A finite-volume step's series against time: `{"history": "c_d" | "c_l" | "force_x" | "force_y" | "force_z", "wall": group}`
/// or `{"probe": k, "field": "speed" | "velocity_x" | "velocity_y" | "velocity_z" | "pressure"}`.
fn fv_series<'a>(units: &'a DisplaySystem, step: &str, f: &'a FvResult, y: &Value) -> Result<Series<'a>> {
    let unit = |q: Quantity| crate::results::unit_of(q, units);
    let times = &f.history.times;
    let time = move |i: usize| times.get(i).copied().unwrap_or(f64::NAN);
    let (y_label, values, y_shown): (String, Vec<f64>, Shown<'a>) = if let Some(name) = y.get("history") {
        let name = name.as_str().ok_or_else(|| y_error("`history` must be a name"))?;
        let wall = y.get("wall").and_then(Value::as_str).ok_or_else(|| y_error("a finite-volume history needs `wall`: a force group"))?;
        let group = fluid_forces::wall_group(f, wall).map_err(|e| y_error(e.to_string()))?;
        match name {
            "c_d" | "c_l" => {
                let reference = f.reference.as_ref().ok_or_else(|| y_error(format!("step `{step}`: {NO_REFERENCE}")))?;
                let drag = name == "c_d";
                let values = group.forces.iter().map(|force| {
                    let (d, l) = reference.coefficients(*force);
                    if drag { d } else { l }
                });
                let label = if drag { "Drag coefficient C_d" } else { "Lift coefficient C_l" };
                (format!("{label} on {wall}"), values.collect(), plain())
            }
            "force_x" | "force_y" | "force_z" => {
                let k = match name {
                    "force_x" => 0,
                    "force_y" => 1,
                    _ => 2,
                };
                let values = group.forces.iter().map(|force| force[k]).collect();
                let label =
                    with_unit(&format!("Force {} on {wall}", name.trim_start_matches("force_").to_uppercase()), unit(Quantity::Force).as_deref());
                (label, values, shown_as(units, Quantity::Force))
            }
            _ => return Err(y_error("`history` must be one of c_d, c_l, force_x, force_y, force_z")),
        }
    } else if let Some(k) = y.get("probe") {
        let count = f.history.probes.len();
        let index =
            k.as_u64().and_then(|k| usize::try_from(k).ok()).filter(|k| *k < count).ok_or_else(|| {
                y_error(if count == 0 { "the step has no probes".to_string() } else { format!("probe must be 0 to {}", count - 1) })
            })?;
        let probe = &f.history.probes[index];
        let field = y.get("field").and_then(Value::as_str).ok_or_else(|| y_error("a probe needs `field`"))?;
        let component = |c: usize| probe.velocity.iter().map(move |v| f64::from(v[c])).collect::<Vec<f64>>();
        let (title, q, values): (&str, Quantity, Vec<f64>) = match field {
            "speed" => (
                "Speed",
                Quantity::Velocity,
                probe.velocity.iter().map(|v| v.iter().map(|c| f64::from(*c) * f64::from(*c)).sum::<f64>().sqrt()).collect(),
            ),
            "velocity_x" => ("Velocity X", Quantity::Velocity, component(0)),
            "velocity_y" => ("Velocity Y", Quantity::Velocity, component(1)),
            "velocity_z" => ("Velocity Z", Quantity::Velocity, component(2)),
            "pressure" => ("Pressure", Quantity::Pressure, probe.pressure.iter().map(|p| f64::from(*p)).collect()),
            _ => return Err(y_error("`field` must be speed, velocity_x, velocity_y, velocity_z or pressure")),
        };
        (with_unit(&format!("{title} at probe {index}"), unit(q).as_deref()), values, shown_as(units, q))
    } else {
        return Err(y_error("a finite-volume step has `history` (with `wall`) or `probe` (with `field`)"));
    };
    Ok(Series {
        x_label: Axis::Time.label(units),
        y_label,
        len: times.len(),
        point: Box::new(move |i| Ok((time(i), values.get(i).copied().unwrap_or(f64::NAN)))),
        x_shown: shown_as(units, Quantity::Time),
        y_shown,
        frames: false,
    })
}

fn xy(s: &mut Session, p: &Value) -> Result<Value> {
    let step = step_for(s, p, Want::Mesh("results.xy"))?;
    let (r, current) = s.latest_result(&step).ok_or_else(|| EngineError::Params(format!("step `{step}` has no result")))?;
    let x_travel = p.get("x").filter(|x| x.is_object());
    let axis = match x_travel {
        Some(_) => None,
        None => match opt::<String>(p, "x")?.as_deref() {
            None | Some("auto") => None,
            Some(id) => Some(Axis::parse(id).ok_or_else(|| {
                EngineError::invalid(
                    "x",
                    "must be \"auto\", \"load_factor\", \"time\", \"mode\", \"frequency\" or a travel ({\"displacement\": set} or {\"displacement_node\": label})",
                )
            })?),
        },
    };
    let y = p.get("y").filter(|v| !v.is_null()).ok_or_else(|| EngineError::param("y", ProblemKind::Required))?;
    if !current {
        return Err(EngineError::Params(format!("the result of step `{step}` is stale (the model changed since it was solved); solve it again")));
    }
    let own = natural(&step, r)?;
    if let Some(a) = axis.filter(|a| *a != own) {
        return Err(EngineError::invalid("x", format!("step `{step}` is plotted against {}, not {}", own.id(), a.id())));
    }
    let every = match opt::<u64>(p, "every")? {
        Some(0) => return Err(EngineError::param("every", ProblemKind::Below(1.0))),
        Some(k) => Some(usize::try_from(k).unwrap_or(usize::MAX)),
        None => None,
    };
    let path = match p.get("path") {
        Some(_) => Some(super::file_param(s, p, "path", fieldcraft_io::roots::Access::Write)?),
        None => None,
    };
    let units = crate::results::plot_units(r, s.units());
    let mut series = series(s, &units, &step, r, own, y)?;
    let mut x_axis = own.id();
    if let Some(x) = x_travel {
        let (label, value) = travel(s, &step, r, x)?;
        if !series.frames {
            return Err(EngineError::invalid("x", "a travel needs a series per frame of the nonlinear static step"));
        }
        let point = series.point;
        series =
            Series { x_label: label, point: Box::new(move |i| Ok((value(i), point(i)?.1))), x_shown: shown_as(&units, Quantity::Length), ..series };
        x_axis = "displacement";
    }
    let every = every.unwrap_or_else(|| series.len.div_ceil(MAX_POINTS).max(1));
    if series.len.div_ceil(every) > MAX_POINTS {
        return Err(EngineError::invalid("every", format!("{} points in steps of {every} are more than {MAX_POINTS}; raise `every`", series.len)));
    }
    let picked: Vec<usize> = (0..series.len).step_by(every).collect();
    let (mut xs, mut ys) = (Vec::with_capacity(picked.len()), Vec::with_capacity(picked.len()));
    for &i in &picked {
        let (x, y) = (series.point)(i)?;
        xs.push((series.x_shown)(x));
        ys.push((series.y_shown)(y));
    }
    let mut out = json!({
        "step": step,
        "x": {"axis": x_axis, "label": series.x_label, "values": xs},
        "y": {"label": series.y_label, "values": ys},
        "points": picked.len(),
        "every": every,
    });
    if series.frames {
        out["frames"] = json!(picked);
    }
    if let Some(path) = path {
        let cell = |v: f64| if v.is_finite() { Cell::Number(v) } else { Cell::Empty };
        let table = Table { header: vec![series.x_label, series.y_label], rows: xs.iter().zip(&ys).map(|(x, y)| vec![cell(*x), cell(*y)]).collect() };
        fieldcraft_io::fs::write_output(std::path::Path::new(&path), table.csv().as_bytes())?;
        out["path"] = json!(path);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cmd::solve::tests::cantilever;

    fn values(r: &Value, axis: &str) -> Vec<f64> {
        r[axis]["values"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap_or(f64::NAN)).collect()
    }

    fn impact() -> Session {
        let mut s = Session::default();
        s.run_script(&crate::sample::impact_mesh()).unwrap();
        s.execute("solve.explicit", &json!({})).unwrap();
        s
    }

    /// Energies and constraint forces are solve.history's numbers, sample for sample.
    #[test]
    fn explicit_series_are_the_histories() {
        let mut s = impact();
        let history = s.execute("solve.history", &json!({"step": "Impact"})).unwrap();
        let r = s.execute("results.xy", &json!({"step": "Impact", "y": {"energy": "kinetic"}})).unwrap();
        let time: Vec<f64> = history["time"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
        let kinetic: Vec<f64> = history["energies"].as_array().unwrap().iter().map(|e| e["kinetic"].as_f64().unwrap()).collect();
        assert_eq!(values(&r, "x"), time);
        assert_eq!(values(&r, "y"), kinetic);
        assert_eq!(r["x"]["axis"], "time");
        assert!(r.get("frames").is_none(), "history samples are not field frames");
        let r = s.execute("results.xy", &json!({"step": "Impact", "x": "time", "y": {"history": "constraint_force_x"}})).unwrap();
        let fx: Vec<f64> = history["constraint_force"].as_array().unwrap().iter().map(|f| f[0].as_f64().unwrap()).collect();
        assert_eq!(values(&r, "y"), fx);
        // A nodal field per field frame, with the frames for results.frame.
        let r = s.execute("results.xy", &json!({"step": "Impact", "y": {"field": "velocity", "node": 1}})).unwrap();
        assert_eq!(r["points"], 11);
        assert_eq!(r["frames"].as_array().unwrap().len(), 11);
        assert!((values(&r, "y")[0] - 10_000.0).abs() < 1e-6, "every node starts at 10 m/s: {r}");
        // `every` strides.
        let r = s.execute("results.xy", &json!({"step": "Impact", "y": {"energy": "balance"}, "every": 2})).unwrap();
        assert_eq!(r["points"].as_u64().unwrap() as usize, time.len().div_ceil(2));
    }

    /// The frequency series is the solve's frequencies against modes 1 to n.
    #[test]
    fn frequencies_against_the_mode_number() {
        let mut s = Session::default();
        cantilever(&mut s);
        let summary = s.execute("solve.frequency", &json!({})).unwrap();
        let r = s.execute("results.xy", &json!({"step": "Modes", "y": "frequency"})).unwrap();
        let expected: Vec<f64> = summary["modes"].as_array().unwrap().iter().map(|m| m["frequency"].as_f64().unwrap()).collect();
        assert_eq!(values(&r, "y"), expected);
        assert_eq!(values(&r, "x"), (1..=expected.len()).map(|m| m as f64).collect::<Vec<_>>());
        assert!(s.execute("results.xy", &json!({"step": "Modes", "y": "load_factor"})).is_err());
        assert!(s.execute("results.xy", &json!({"step": "Modes", "x": "time", "y": "frequency"})).is_err());
    }

    /// A small tip load on the nonlinear cantilever stays linear: the tip deflection grows in
    /// proportion to the load factor, from 0, to the linear static answer (P L³ / 3 E I plus
    /// shear), and its last point is solve.probe's at the last frame. The CSV holds the series.
    #[test]
    fn tip_deflection_against_the_load_factor() {
        let mut s = Session::default();
        cantilever(&mut s);
        s.run_script(&json!([
            {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {}}},
            {"command": "model.load.edit", "params": {"name": "push", "type": "force", "target": {"set": "tip"}, "vector": [0, 0, -0.001]}},
            {"command": "model.step.create", "params": {"name": "Large", "procedure": {"type": "nonlinear_static", "initial_increment": 0.25},
                "boundary_conditions": ["clamp"], "loads": ["push"]}},
        ]))
        .unwrap();
        s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        let linear = -s.execute("solve.probe", &json!({"step": "Bend", "nodes": [11]})).unwrap()["nodes"][0]["displacement"][2].as_f64().unwrap();
        s.execute("solve.nonlinear", &json!({"step": "Large"})).unwrap();
        let path = std::env::temp_dir().join(format!("fieldcraft-xy-{}.csv", std::process::id())).to_string_lossy().into_owned();
        let r = s.execute("results.xy", &json!({"step": "Large", "y": {"field": "displacement_z", "node": 11}, "path": path})).unwrap();
        let (x, y) = (values(&r, "x"), values(&r, "y"));
        assert_eq!(r["x"]["axis"], "load_factor");
        assert_eq!((x[0], y[0]), (0.0, 0.0), "the undeformed state first");
        assert!((x.last().unwrap() - 1.0).abs() < 1e-12, "{r}");
        for (l, d) in x.iter().zip(&y).skip(1) {
            assert!((-d / l - linear).abs() / linear < 1e-3, "λ {l}: {d} against {linear} λ");
        }
        let frames = r["frames"].as_array().unwrap().len();
        let probe = s.execute("solve.probe", &json!({"step": "Large", "nodes": [11], "frame": frames - 1})).unwrap();
        assert_eq!(*y.last().unwrap(), probe["nodes"][0]["displacement"][2].as_f64().unwrap());
        let csv = std::fs::read_to_string(&path).unwrap();
        let lines: Vec<&str> = csv.lines().collect();
        assert_eq!(lines[0], "Load factor,Displacement Z [mm] at node 11");
        assert_eq!(lines.len(), x.len() + 1);
        assert_eq!(lines.last().unwrap().split(',').nth(1).unwrap().parse::<f64>().unwrap(), *y.last().unwrap());
        let _ = std::fs::remove_file(&path);
        // Each frame keeps its own stress (#205): at this small load, the root's grows in
        // proportion to the load factor from none.
        let vm = values(&s.execute("results.xy", &json!({"step": "Large", "y": {"field": "von_mises", "node": 1}})).unwrap(), "y");
        let end = *vm.last().unwrap();
        assert!(vm[0] == 0.0 && end > 0.0 && vm.len() == x.len(), "{vm:?}");
        for (l, v) in x.iter().zip(&vm) {
            assert!((v - l * end).abs() < 1e-3 * end, "λ {l}: {v} against {}", l * end);
        }
        // A linear step has one state.
        assert!(s.execute("results.xy", &json!({"step": "Bend", "y": {"field": "displacement_z", "node": 11}})).is_err());
        assert!(s.execute("results.xy", &json!({"step": "Bend", "y": {"reaction": "root"}})).is_err());
        // The root's reaction balances the dead end load at every frame: proportional to λ.
        let r = s.execute("results.xy", &json!({"step": "Large", "y": {"reaction": "root", "component": "z"}})).unwrap();
        let (x, y) = (values(&r, "x"), values(&r, "y"));
        let end = *y.last().unwrap();
        assert!(end.abs() > 0.0 && r["frames"].as_array().unwrap().len() == x.len(), "{r}");
        for (l, f) in x.iter().zip(&y) {
            assert!((f - l * end).abs() < 1e-6 * end.abs(), "λ {l}: {f} against {}", l * end);
        }
        // Against the tip's travel: the same reactions.
        let t = s
            .execute(
                "results.xy",
                &json!({"step": "Large", "y": {"reaction": "root", "component": "z"}, "x": {"displacement_node": 11, "component": "z"}}),
            )
            .unwrap();
        assert_eq!(values(&t, "y"), y);
        assert_eq!(t["x"]["label"], "Displacement Z [mm] at node 11");
        // A stale result is refused.
        s.execute("mesh.node.add", &json!({"label": 99_999, "xyz": [0, 0, 0]})).unwrap();
        let e = s.execute("results.xy", &json!({"step": "Large", "y": {"field": "displacement_z", "node": 11}})).unwrap_err().to_string();
        assert!(e.contains("stale"), "{e}");
    }

    #[test]
    fn xy_hostile_params_never_panic() {
        let mut modes = Session::default();
        cantilever(&mut modes);
        modes.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        let hostile = [
            json!(null),
            json!([]),
            json!({}),
            json!({"y": null}),
            json!({"y": 7}),
            json!({"y": []}),
            json!({"y": "nope"}),
            json!({"step": "Nope", "y": "frequency"}),
            json!({"step": "Impact", "y": {"field": "nope", "node": 1}}),
            json!({"step": "Impact", "y": {"field": "velocity", "node": 0}}),
            json!({"step": "Impact", "y": {"field": "velocity", "node": 4_294_967_296_u64}}),
            json!({"step": "Impact", "y": {"field": "velocity", "node": -1}}),
            json!({"step": "Impact", "y": {"field": "velocity", "node": f64::NAN}}),
            json!({"step": "Impact", "y": {"field": "velocity"}}),
            json!({"step": "Impact", "y": {"energy": 3}}),
            json!({"step": "Impact", "y": {"history": "nope"}}),
            json!({"step": "Impact", "y": {"history_node": 1e300, "quantity": "velocity"}}),
            json!({"step": "Impact", "y": {"history_node": 1, "quantity": "nope"}}),
            json!({"step": "Impact", "x": "load_factor", "y": {"energy": "kinetic"}}),
            json!({"step": "Impact", "x": 7, "y": {"energy": "kinetic"}}),
            json!({"step": "Impact", "y": {"energy": "kinetic"}, "every": 0}),
            json!({"step": "Impact", "y": {"energy": "kinetic"}, "every": 1e300}),
            json!({"step": "Impact", "y": {"energy": "kinetic"}, "path": ""}),
            json!({"step": "Impact", "y": {"energy": "kinetic"}, "path": "/no/such/dir/x.csv"}),
            json!({"step": "Modes", "y": {"energy": "kinetic"}}),
            json!({"step": "Modes", "y": {"field": "von_mises", "node": 1}}),
        ];
        for s in [impact(), modes] {
            for p in &hostile {
                let mut t = s.clone();
                assert!(t.execute("results.xy", p).is_err(), "{p}");
                assert_eq!(t.model, s.model);
            }
        }
        let mut empty = Session::default();
        let e = empty.execute("results.xy", &json!({"y": "frequency"})).unwrap_err().to_string();
        assert!(e.contains("solve"), "{e}");
    }
}
