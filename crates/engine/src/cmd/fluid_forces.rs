//! `results.fluid.forces`: the drag and lift of a finite-volume fluid step's wall groups, their statistics and the Strouhal
//! number; the CSV of the force and probe histories; and the cell model and per-frame fields the VTU export writes.
//! Read-only. The coefficients and the window are the step's own (`fieldcraft_fv`), the shedding estimate is
//! [`fieldcraft_fv::shedding::shedding`].

use std::collections::BTreeSet;
use std::sync::Arc;

use fieldcraft_fv::result::{ForceGroup, FvResult, ProbeHistory};
use fieldcraft_fv::shedding::{NotShedding, Shedding, acoustic_limit, shedding};
use fieldcraft_io::vtk::{Field, Location};
use fieldcraft_model::DisplaySystem;
use fieldcraft_model::Model;
use fieldcraft_model::units::Quantity as Q;
use serde_json::{Value, json};

use super::opt;
use super::results::{Cell, Table, Want, step_for};
use crate::requirement::Requirement;
use crate::results::shown;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

pub const FORCES: CommandSpec = CommandSpec {
    id: "results.fluid.forces",
    label: "Fluid Forces",
    params: r#"{"step": "Flow", "walls": ["walls"], "from": 20.0} — a finite-volume fluid step's force on each wall group (`walls`, default all), from the time `from` (default the end of the start-up ramp, or the first history time when the case no longer builds; `from_rule` says which). Per group: `force` (the last sample, N), `c_d` and `c_l` (mean, rms; c_l also its amplitude (max − min)/2) against ½ρU²LD over the samples from `from`, and `strouhal` (value f·L/U, frequency, periods, window, power) from the lift's strongest line below the Nyquist frequency and the domain's acoustic limit c/(4d), d the mesh's diagonal (`fieldcraft_fv::shedding`), with c_d's statistics over its whole periods (`window`); `power` is the share of the lift's variance in the line; null when the lift does not shed: `shedding` says "none" and `why` gives the reason. Without a force reference the coefficients and the Strouhal number are null and `coefficients` says why. Refuses a result that is not a finite-volume step or is stale"#,
    form: Some(super::forms::FLUID_FORCES),
    kind: CommandKind::Session,
    effect: crate::Effect::Works,
    requires: &[Requirement::Result, Requirement::FluidFvResult],
    run: forces,
};

/// The reply's coefficients name of a step without a force reference.
pub(super) const NO_REFERENCE: &str = "no reference: give the step a force reference";

/// The current result of `step`; a stale or missing one is refused.
fn current(s: &Session, step: &str) -> Result<Arc<StepResult>> {
    match s.latest_result(step) {
        Some((r, true)) => Ok(Arc::clone(r)),
        Some((_, false)) => {
            Err(EngineError::Params(format!("the result of step `{step}` is stale (the model changed since it was solved); solve it again")))
        }
        None => Err(EngineError::Params(format!("step `{step}` has no result; solve it first"))),
    }
}

/// The finite-volume result inside `r`, or a refusal naming `step`.
fn fv_of<'a>(step: &str, r: &'a StepResult) -> Result<&'a FvResult> {
    match r {
        StepResult::FluidFv(f) => Ok(f.as_ref()),
        _ => Err(EngineError::Params(format!("step `{step}` is not a finite-volume fluid step"))),
    }
}

/// Whether the step `p` selects (or the one shown or first) is a finite-volume step with a result.
pub(super) fn is_fv_step(s: &Session, p: &Value) -> Result<bool> {
    let step = step_for(s, p, Want::Any)?;
    Ok(matches!(s.latest_result(&step), Some((r, _)) if matches!(r.as_ref(), StepResult::FluidFv(_))))
}

/// The force group called `name`; an error listing the groups when there is none.
pub(super) fn wall_group<'a>(fv: &'a FvResult, name: &str) -> Result<&'a ForceGroup> {
    fv.history.groups.iter().find(|g| g.name == name).ok_or_else(|| {
        let walls: Vec<&str> = fv.history.groups.iter().map(|g| g.name.as_str()).collect();
        EngineError::invalid("walls", format!("no wall group `{name}`; the walls are {}", walls.join(", ")))
    })
}

/// The groups `walls` names (all when it is absent).
fn selected_groups<'a>(fv: &'a FvResult, p: &Value) -> Result<Vec<&'a ForceGroup>> {
    match opt::<Vec<String>>(p, "walls")? {
        None => Ok(fv.history.groups.iter().collect()),
        Some(names) => names.iter().map(|n| wall_group(fv, n)).collect(),
    }
}

/// The start of the statistics: `from` as given, else the case's start-up ramp, else the first history time.
fn start_time(s: &Session, step: &str, fv: &FvResult, p: &Value) -> Result<(f64, &'static str)> {
    if let Some(from) = opt::<f64>(p, "from")? {
        return if from.is_finite() { Ok((from, "given")) } else { Err(EngineError::invalid("from", "must be a finite time")) };
    }
    match crate::fv::case::case(&s.model, step, &fieldcraft_fv::Limits::default()) {
        Ok(case) => Ok((case.ramp.value, "start-up ramp")),
        Err(_) => fv
            .history
            .times
            .first()
            .map(|t| (*t, "first history time"))
            .ok_or_else(|| EngineError::Params(format!("step `{step}` has no force history yet"))),
    }
}

/// Mean, rms about the mean, and extremes of a sample (None when empty).
#[derive(Clone, Copy)]
struct Stats {
    mean: f64,
    rms: f64,
    min: f64,
    max: f64,
}

fn stats(v: &[f64]) -> Option<Stats> {
    if v.is_empty() {
        return None;
    }
    let n = v.len() as f64;
    let mean = v.iter().sum::<f64>() / n;
    let rms = (v.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / n).sqrt();
    let min = v.iter().copied().fold(f64::INFINITY, f64::min);
    let max = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    Some(Stats { mean, rms, min, max })
}

fn drag_json(v: &[f64]) -> Value {
    stats(v).map_or(Value::Null, |s| json!({"mean": s.mean, "rms": s.rms, "min": s.min, "max": s.max}))
}

fn lift_json(v: &[f64]) -> Value {
    stats(v).map_or(Value::Null, |s| json!({"mean": s.mean, "rms": s.rms, "amplitude": (s.max - s.min) / 2.0}))
}

/// One wall group's report from `from` on (SI).
fn group_report(fv: &FvResult, g: &ForceGroup, from: f64, limit: f64) -> Value {
    let times = &fv.history.times;
    let mut out = json!({"wall": g.name, "force": g.forces.last().map(|f| f.to_vec())});
    let Some(reference) = fv.reference.as_ref() else {
        out["coefficients"] = json!(NO_REFERENCE);
        out["c_d"] = Value::Null;
        out["c_l"] = Value::Null;
        out["strouhal"] = Value::Null;
        out["shedding"] = Value::Null;
        out["why"] = Value::Null;
        return out;
    };
    let drag: Vec<f64> = g.forces.iter().map(|f| reference.coefficients(*f).0).collect();
    let lift: Vec<f64> = g.forces.iter().map(|f| reference.coefficients(*f).1).collect();
    let start = times.partition_point(|t| *t < from);
    // The estimate takes the lift force and the force magnitudes (newtons): its resolution floor is relative to the force.
    let along = |f: &[f64; 3], d: [f64; 3]| f[0] * d[0] + f[1] * d[1] + f[2] * d[2];
    let lift_force: Vec<f64> = g.forces.iter().map(|f| along(f, reference.lift)).collect();
    let magnitude: Vec<f64> = g.forces.iter().map(|f| along(f, *f).sqrt()).collect();
    let shed: std::result::Result<Shedding, NotShedding> = shedding(times, &lift_force, &magnitude, from, limit);
    // C_d over the whole periods of the shedding, else from `from` on.
    let window: Vec<f64> = times
        .iter()
        .enumerate()
        .filter(|(_, t)| **t >= from && shed.as_ref().ok().is_none_or(|s| **t >= s.window.0 && **t <= s.window.1))
        .filter_map(|(k, _)| drag.get(k).copied())
        .collect();
    out["c_d"] = drag_json(&window);
    out["c_l"] = lift_json(lift.get(start..).unwrap_or(&[]));
    out["shedding"] = json!(if shed.is_ok() { "shedding" } else { "none" });
    out["why"] = json!(shed.as_ref().err().map(|e| e.reason()));
    out["strouhal"] = shed.ok().map_or(Value::Null, |s| {
        json!({
            "value": s.frequency * reference.length / reference.speed,
            "frequency": s.frequency,
            "periods": s.periods,
            "window": [s.window.0, s.window.1],
            "power": s.power,
        })
    });
    out
}

fn forces(s: &mut Session, p: &Value) -> Result<Value> {
    let step = step_for(s, p, Want::Any)?;
    let current = current(s, &step)?;
    let fv = fv_of(&step, current.as_ref())?;
    let groups = selected_groups(fv, p)?;
    let (from, rule) = start_time(s, &step, fv, p)?;
    // The acoustic limit of the estimate: from the result's own nodes and sound speed.
    let points: Vec<[f64; 3]> = fv.nodes.iter().filter_map(|n| s.model.node(*n).map(|node| node.xyz)).collect();
    let limit = acoustic_limit(&points, fv.stats.sound_speed);
    let walls: Vec<Value> = groups.into_iter().map(|g| group_report(fv, g, from, limit)).collect();
    Ok(json!({"step": step, "from": from, "from_rule": rule, "walls": walls}))
}

/// A column header: the name and its unit in brackets.
fn column(name: &str, unit: &str) -> String {
    if unit.is_empty() { name.to_string() } else { format!("{name} [{unit}]") }
}

fn cell(v: f64) -> Cell {
    if v.is_finite() { Cell::Number(v) } else { Cell::Empty }
}

/// The CSV of the walls' force histories: time, then per wall force_x, force_y, force_z and, with a reference, c_d and c_l.
pub(super) fn forces_table(s: &Session, p: &Value, display: &DisplaySystem) -> Result<(String, Table)> {
    let step = step_for(s, p, Want::Any)?;
    let current = current(s, &step)?;
    let fv = fv_of(&step, current.as_ref())?;
    let groups = selected_groups(fv, p)?;
    let (time_unit, force_unit) = (display.symbol(Q::Time).to_string(), display.symbol(Q::Force).to_string());
    let mut header = vec![column("time", &time_unit)];
    for g in &groups {
        for axis in ["x", "y", "z"] {
            header.push(column(&format!("{} force_{axis}", g.name), &force_unit));
        }
        if fv.reference.is_some() {
            header.push(format!("{} c_d", g.name));
            header.push(format!("{} c_l", g.name));
        }
    }
    let rows = fv
        .history
        .times
        .iter()
        .enumerate()
        .map(|(k, t)| {
            let mut row = vec![cell(shown(Q::Time, *t, display))];
            for g in &groups {
                let force = g.forces.get(k).copied().unwrap_or([f64::NAN; 3]);
                row.extend(force.iter().map(|v| cell(shown(Q::Force, *v, display))));
                if let Some(reference) = &fv.reference {
                    let (drag, lift) = reference.coefficients(force);
                    row.push(cell(drag));
                    row.push(cell(lift));
                }
            }
            row
        })
        .collect();
    Ok((step, Table { header, rows }))
}

/// The CSV of the probe histories: time, then per probe velocity_x, velocity_y, velocity_z, speed and pressure. With
/// `probe` one probe, its columns unprefixed; without it every probe, its columns prefixed `probe k`.
pub(super) fn probe_table(s: &Session, p: &Value, display: &DisplaySystem) -> Result<(String, Table)> {
    let step = step_for(s, p, Want::Any)?;
    let current = current(s, &step)?;
    let fv = fv_of(&step, current.as_ref())?;
    let (chosen, prefix): (Vec<(usize, &ProbeHistory)>, bool) = match opt::<u64>(p, "probe")? {
        Some(k) => {
            let index = usize::try_from(k).map_err(|_| EngineError::invalid("probe", "must be a probe index from 0"))?;
            let probe = fv.history.probes.get(index).ok_or_else(|| probe_error(fv))?;
            (vec![(index, probe)], false)
        }
        None => (fv.history.probes.iter().enumerate().collect(), true),
    };
    let (time_unit, velocity_unit, pressure_unit) =
        (display.symbol(Q::Time).to_string(), display.symbol(Q::Velocity).to_string(), display.symbol(Q::Pressure).to_string());
    let mut header = vec![column("time", &time_unit)];
    for (k, _) in &chosen {
        let name = if prefix { format!("probe {k} ") } else { String::new() };
        for part in ["velocity_x", "velocity_y", "velocity_z"] {
            header.push(column(&format!("{name}{part}"), &velocity_unit));
        }
        header.push(column(&format!("{name}speed"), &velocity_unit));
        header.push(column(&format!("{name}pressure"), &pressure_unit));
    }
    let rows = fv
        .history
        .times
        .iter()
        .enumerate()
        .map(|(k, t)| {
            let mut row = vec![cell(shown(Q::Time, *t, display))];
            for (_, probe) in &chosen {
                let v = probe.velocity.get(k).map_or([f64::NAN; 3], |v| v.map(f64::from));
                row.extend(v.iter().map(|c| cell(shown(Q::Velocity, *c, display))));
                row.push(cell(shown(Q::Velocity, v.iter().map(|c| c * c).sum::<f64>().sqrt(), display)));
                row.push(cell(probe.pressure.get(k).map_or(f64::NAN, |p| shown(Q::Pressure, f64::from(*p), display))));
            }
            row
        })
        .collect();
    Ok((step, Table { header, rows }))
}

fn probe_error(fv: &FvResult) -> EngineError {
    let count = fv.history.probes.len();
    let why = if count == 0 { "the step has no probes".to_string() } else { format!("the step has probes 0 to {}", count - 1) };
    EngineError::invalid("probe", format!("no probe with that index; {why}"))
}

/// The cells of a finite-volume result as a model of their own: the cells' nodes and elements, labels kept, so the
/// VTU writer's point and cell order is the model's and the cell data follows the result's cells.
pub(crate) fn cell_model(model: &Model, fv: &FvResult) -> Result<Model> {
    let mut nodes = BTreeSet::new();
    let mut elements = Vec::with_capacity(fv.cells.len());
    for &label in &fv.cells {
        let e = model.element(label).ok_or_else(|| EngineError::Params(format!("cell {label} is not an element of the model")))?;
        nodes.extend(e.nodes.iter().copied());
        elements.push((label, e));
    }
    let mut out = Model::default();
    for label in nodes {
        let node = model.node(label).ok_or_else(|| EngineError::Params(format!("node {label} of a cell is not in the model")))?;
        out.set_node(label, node.xyz)?;
    }
    for (label, e) in elements {
        out.set_element(label, e.kind, e.nodes.clone())?;
    }
    Ok(out)
}

/// Frame `frame` of a finite-volume result as VTU cell data (velocity, pressure, vorticity) in `display`, with its time, the
/// VTU writer's field-data time and the units of the arrays.
pub(crate) fn frame_fields(
    fv: &FvResult,
    frame: usize,
    display: &DisplaySystem,
) -> Result<(f64, Vec<Field>, Vec<(&'static str, f64)>, Vec<(String, String)>)> {
    let f = fv.frames.get(frame).ok_or_else(|| EngineError::Params(format!("the result has no frame {frame}")))?;
    let velocity: Vec<f64> = f.velocity.iter().flatten().map(|v| shown(Q::Velocity, f64::from(*v), display)).collect();
    let pressure: Vec<f64> = f.pressure.iter().map(|p| shown(Q::Pressure, f64::from(*p), display)).collect();
    let vorticity: Vec<f64> = f.vorticity.iter().map(|w| shown(Q::StrainRate, f64::from(*w), display)).collect();
    let time = shown(Q::Time, f.time, display);
    let fields = vec![
        Field { name: "velocity".into(), location: Location::Cell, components: 3, values: velocity, integer: false },
        Field { name: "pressure".into(), location: Location::Cell, components: 1, values: pressure, integer: false },
        Field { name: "vorticity".into(), location: Location::Cell, components: 1, values: vorticity, integer: false },
    ];
    let units = vec![
        ("velocity".to_string(), display.symbol(Q::Velocity).to_string()),
        ("pressure".to_string(), display.symbol(Q::Pressure).to_string()),
        ("vorticity".to_string(), display.symbol(Q::StrainRate).to_string()),
    ];
    Ok((time, fields, vec![("time", time)], units))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_fv::result::Reference;
    use serde_json::json;

    /// The 2D channel solved on the CPU: its result is current.
    fn solved() -> Session {
        let mut s = crate::fv::case::tests::channel([8, 4, 1]);
        s.execute("solve.fluid", &json!({})).unwrap();
        s
    }

    /// The solved result with a lift of a sine at `hz` sampled every millisecond over `seconds` (its drag zero), a unit
    /// reference and one probe; stored as the current result.
    fn with_shedding(s: &mut Session, hz: f64, seconds: f64) -> FvResult {
        let StepResult::FluidFv(mut r) = s.latest_result("Flow").unwrap().0.as_ref().clone() else { panic!("a finite-volume result") };
        let n = (seconds * 1000.0).round() as usize;
        let times: Vec<f64> = (0..=n).map(|k| k as f64 / 1000.0).collect();
        let w = 2.0 * std::f64::consts::PI * hz;
        let lift: Vec<[f64; 3]> = times.iter().map(|t| [0.0, (w * t).sin(), 0.0]).collect();
        let group = &mut r.history.groups[0];
        group.forces = lift;
        group.moments = vec![[0.0; 3]; times.len()];
        r.history.probes = vec![ProbeHistory {
            at: [1.0, 0.0, 0.0],
            cell: Some(r.cells[0]),
            velocity: vec![[0.5, 0.25, 0.0]; times.len()],
            pressure: vec![2.0; times.len()],
        }];
        r.history.times = times;
        r.reference = Some(Reference { density: 1.0, speed: 1.0, length: 1.0, depth: 1.0, drag: [1.0, 0.0, 0.0], lift: [0.0, 1.0, 0.0] });
        *r = FvResult { history: r.history.clone(), ..*r.clone() };
        let stored = (*r).clone();
        s.store_result(StepResult::FluidFv(r));
        stored
    }

    /// A channel's wall group reports finite coefficients from `from`, a null Strouhal number (a 1 s channel does not shed)
    /// and no synthetic shedding; a sine lift of 0.2 Hz over 30 s gives that frequency, St = 0.2 and whole periods.
    #[test]
    fn fluid_forces_reports_coefficients_and_a_window() {
        let mut s = solved();
        let report = s.execute(FORCES.id, &json!({"step": "Flow", "from": 0.0})).unwrap();
        let walls = report["walls"].as_array().unwrap();
        assert_eq!(walls.len(), 1);
        assert!(walls[0]["c_d"]["mean"].as_f64().unwrap().is_finite());
        assert!(walls[0]["strouhal"].is_null());
        assert_eq!(walls[0]["shedding"], "none");
        assert!(walls[0]["why"].is_string());
        assert!(walls[0].get("period_spread").is_none());
        assert_eq!(report["from_rule"], "given");
        assert_eq!(s.execute(FORCES.id, &json!({"step": "Flow"})).unwrap()["from_rule"], "start-up ramp");

        with_shedding(&mut s, 0.2, 30.0);
        let report = s.execute(FORCES.id, &json!({"step": "Flow", "from": 0.0})).unwrap();
        let st = &report["walls"][0]["strouhal"];
        let expect = s.units().express(Q::Frequency, 0.2).unwrap();
        assert!((st["frequency"].as_f64().unwrap() / expect - 1.0).abs() < 1e-6, "{st}");
        assert!((st["value"].as_f64().unwrap() - 0.2).abs() < 1e-6, "St = fL/U with L = U = 1: {st}");
        assert!(st["periods"].as_u64().unwrap() >= 3);
        assert!(st["power"].as_f64().unwrap() > 0.999, "{st}");
        assert!(report["walls"][0]["why"].is_null());
    }

    /// The forces, the probes and the bad parameters: every refusal is an error, never a panic.
    #[test]
    fn fluid_forces_refuse_bad_parameters() {
        let mut s = solved();
        for p in [json!({"walls": ["nope"]}), json!({"walls": 3}), json!({"from": "later"}), json!({"step": "missing"})] {
            assert!(s.execute(FORCES.id, &p).is_err(), "{p}");
        }
        with_shedding(&mut s, 0.2, 2.0);
        assert!(s.execute("results.export.csv", &json!({"what": "probe", "step": "Flow", "probe": 3, "path": "x.csv"})).is_err());
    }

    /// `results.xy` plots a wall's lift history and a probe's speed, one point per history time.
    #[test]
    fn xy_plots_a_lift_history_and_a_probe() {
        let mut s = solved();
        let r = with_shedding(&mut s, 0.2, 1.0);
        let wall = &r.history.groups[0].name;
        let lift = s.execute("results.xy", &json!({"step": "Flow", "y": {"history": "c_l", "wall": wall}})).unwrap();
        assert_eq!(lift["points"], r.history.times.len());
        let probe = s.execute("results.xy", &json!({"step": "Flow", "y": {"probe": 0, "field": "speed"}})).unwrap();
        assert_eq!(probe["points"], r.history.times.len());
        assert!(probe["y"]["values"][0].as_f64().unwrap() > 0.0);
        assert!(s.execute("results.xy", &json!({"step": "Flow", "y": {"history": "c_l", "wall": "nope"}})).is_err());
        assert!(s.execute("results.xy", &json!({"step": "Flow", "y": {"probe": 5, "field": "speed"}})).is_err());
    }

    fn scratch(name: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("fieldcraft-fv-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    /// The forces CSV has a row per history time and the wall's columns; the probe CSV one per time with its speed.
    #[test]
    fn forces_and_probes_export_as_csv() {
        let mut s = solved();
        let r = with_shedding(&mut s, 0.2, 1.0);
        let dir = scratch("csv");
        let forces = dir.join("forces.csv");
        let report = s.execute("results.export.csv", &json!({"what": "forces", "step": "Flow", "path": forces.to_string_lossy()})).unwrap();
        assert_eq!(report["rows"], r.history.times.len());
        let text = std::fs::read_to_string(&forces).unwrap();
        assert_eq!(text.lines().count(), r.history.times.len() + 1);
        let name = &r.history.groups[0].name;
        assert!(text.lines().next().unwrap().contains(&format!("{name} force_y")), "{text}");
        assert!(text.lines().next().unwrap().ends_with("c_l"), "{text}");

        let probes = dir.join("probes.csv");
        let report =
            s.execute("results.export.csv", &json!({"what": "probe", "step": "Flow", "probe": 0, "path": probes.to_string_lossy()})).unwrap();
        assert_eq!(report["rows"], r.history.times.len());
        let text = std::fs::read_to_string(&probes).unwrap();
        assert!(text.lines().next().unwrap().ends_with("speed [m/s],pressure [Pa]"), "{text}");
        assert_eq!(text.lines().count(), r.history.times.len() + 1);
    }

    /// A finite-volume step writes one VTU whose points are its cells' nodes and whose cell data holds the velocity.
    #[test]
    fn a_finite_volume_step_exports_as_vtu() {
        let s = solved();
        let dir = scratch("vtu");
        let file = dir.join("flow.vtu");
        let StepResult::FluidFv(fv) = s.latest_result("Flow").unwrap().0.as_ref().clone() else { panic!("a finite-volume result") };
        let mut s = s;
        s.execute("results.export.vtu", &json!({"step": "Flow", "path": file.to_string_lossy(), "frames": "last"})).unwrap();
        let xml = std::fs::read_to_string(&file).unwrap();
        let nodes: BTreeSet<u32> = fv.cells.iter().flat_map(|c| s.model.element(*c).unwrap().nodes.clone()).collect();
        assert!(xml.contains(&format!("NumberOfPoints=\"{}\" NumberOfCells=\"{}\"", nodes.len(), fv.cells.len())), "{xml}");
        assert!(xml.contains("Name=\"velocity\" NumberOfComponents=\"3\""));
        assert!(xml.contains("Name=\"pressure\"") && xml.contains("Name=\"vorticity\""));
    }
}
