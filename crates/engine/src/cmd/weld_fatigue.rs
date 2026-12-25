//! `results.weld_fatigue`: the fatigue life along a weld toe from the structural (hot-spot) stress
//! in front of it ([`fieldcraft_fem::weld`]) and a fatigue class the user gives. The stresses are
//! the elements' own nodal stresses averaged over the faces of the plate's surface alone, so
//! nothing of the weld or the attached part behind the toe is mixed in.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use fieldcraft_fem::weld::{Class, PlateFace, READ_AT, ToePoint, hot_spot, toe_points};
use fieldcraft_model::ElementKind;
use fieldcraft_model::units::Quantity;
use fieldcraft_solver::StaticResult;
use serde::Deserialize;
use serde_json::{Map, Value, json};

use super::{listed, opt, req};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

pub const WELD_FATIGUE: CommandSpec = CommandSpec {
    id: "results.weld_fatigue",
    label: "Weld Fatigue",
    params: r#"{"toe": "rib_toe", "surface": "plate_top", "thickness": 10, "range": {"from"?: "Unloaded", "to": "Loaded", "factors"?: [0, 1, 0.5, …]}, "class": {"range_at_2e6": "90 MPa", "slope": 3, "source": "project weld specification", "knee_cycles"?: 1e7, "second_slope"?: 5, "cut_off"?: "36 MPa"}, "cycles"?: 500000, "thickness_factor"?: 1, "stress"?: "extrapolate"} — the fatigue life along a weld toe by the structural (hot-spot) stress method, on solids or shells after linear static steps. `toe` is a set of the nodes along the toe; `surface` a set of the plate's element faces in front of it, on one side only (on shells the face number is the side read). The stress across the toe is read on the surface 0.4 and 1.0 `thickness` in front of each toe node and extended in a straight line to the toe. The stress goes from step `from` (none: unloaded) to step `to`, or follows `factors` between them (0: from, 1: to), one repeated block, rainflow counted. N = 2e6 (class · thickness_factor / range)^slope; past `knee_cycles` with `second_slope`; no damage at or below `cut_off` · thickness_factor. The class is yours: FieldCraft has no table. Replies each toe node's readings, hot-spot stress, range, life (cycles or blocks) and damage, and the worst node"#,
    form: Some(super::forms::RESULTS_WELD_FATIGUE),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::LinearStaticResult],
    run: weld_fatigue,
};

/// Most toe nodes a reply lists.
const LISTED_POINTS: usize = 1000;
/// Most lives read off the class: toe nodes times counted cycles.
const MAX_LIVES: usize = 100_000_000;
/// An element this much longer than the distance between the reading points is no coarser.
const ROUNDING: f64 = 1e-9; // unit-factors: a relative tolerance

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Range {
    from: Option<String>,
    to: String,
    factors: Option<Vec<f64>>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ClassInput {
    range_at_2e6: f64,
    slope: f64,
    source: String,
    knee_cycles: Option<f64>,
    second_slope: Option<f64>,
    cut_off: Option<f64>,
}

fn above_zero(p: &Value, key: &str) -> Result<Option<f64>> {
    match opt::<Option<f64>>(p, key)?.flatten() {
        Some(v) if !(v > 0.0 && v.is_finite()) => Err(EngineError::invalid(key, "must be a positive number")),
        v => Ok(v),
    }
}

/// The current linear static result of `step`.
fn solved(s: &Session, step: &str) -> Result<Arc<StepResult>> {
    let result = match s.latest_result(step) {
        Some((r, true)) => Arc::clone(r),
        Some((_, false)) => {
            return Err(EngineError::Params(format!("the result of step `{step}` is stale (the model changed since it was solved); solve it again")));
        }
        None => return Err(EngineError::Params(format!("step `{step}` has no result; solve it first"))),
    };
    result.on_mesh(WELD_FATIGUE.id)?;
    linear(&result)?;
    Ok(result)
}

fn linear(result: &StepResult) -> Result<&StaticResult> {
    match result.kind() {
        Kind::Static(r) if r.nonlinear.is_none() => Ok(r),
        _ => Err(EngineError::Params(format!(
            "step `{}` is not a linear static step: the hot-spot stress is read from linear static steps",
            result.step()
        ))),
    }
}

/// The plate's surface: its faces, and each face's element, number and place of its nodes in it.
struct Surface {
    faces: Vec<PlateFace>,
    members: Vec<(u32, u8, Vec<usize>)>,
}

fn surface(s: &Session, name: &str) -> Result<Surface> {
    let refuse = |why: String| Err(EngineError::Params(format!("set `{name}`: {why}")));
    let set = s.model.resolve_set(name)?;
    if set.faces.is_empty() {
        return refuse("has no element faces; `surface` is the plate's faces in front of the toe".into());
    }
    let mut out = Surface { faces: Vec::with_capacity(set.faces.len()), members: Vec::with_capacity(set.faces.len()) };
    let mut shells = BTreeSet::new();
    for face in &set.faces {
        let Some(element) = s.model.element(face.element) else { return refuse(format!("element {} is not on the mesh", face.element)) };
        let local = usize::from(face.face).checked_sub(1).and_then(|k| element.kind.faces().get(k)).copied().unwrap_or_default();
        if matches!(element.kind, ElementKind::Tri3 | ElementKind::Tri6 | ElementKind::Quad4 | ElementKind::Quad8) && !shells.insert(face.element) {
            return refuse(format!("has both sides of shell element {}; give the side to read", face.element));
        }
        let nodes: Vec<u32> = local.iter().filter_map(|&k| element.nodes.get(k).copied()).collect();
        let xyz = nodes.iter().filter_map(|n| s.model.node(*n).map(|n| n.xyz)).collect();
        out.faces.push(PlateFace { nodes, xyz });
        out.members.push((face.element, face.face, local.to_vec()));
    }
    Ok(out)
}

/// The stress of `r` at the surface's nodes, averaged over the surface's faces.
fn surface_stress(surface: &Surface, r: &StaticResult) -> Result<BTreeMap<u32, [f64; 6]>> {
    let wanted: BTreeSet<u32> = surface.members.iter().map(|(e, ..)| *e).collect();
    let solids: BTreeMap<u32, &[[f64; 6]]> = r.elements.iter().filter(|e| wanted.contains(&e.label)).map(|e| (e.label, e.nodal.as_slice())).collect();
    let shells: BTreeMap<u32, _> = r.shells.iter().filter(|e| wanted.contains(&e.label)).map(|e| (e.label, &e.stress)).collect();
    let mut sums: BTreeMap<u32, ([f64; 6], u32)> = BTreeMap::new();
    for (face, (element, side, local)) in surface.faces.iter().zip(&surface.members) {
        // A shell's face 1 is the side its normal points to.
        let shell = shells.get(element).map(|s| if *side == 1 { s.top.as_slice() } else { s.bottom.as_slice() });
        let Some(nodal) = solids.get(element).copied().or(shell) else { continue };
        for (node, k) in face.nodes.iter().zip(local) {
            let Some(t) = nodal.get(*k) else {
                return Err(EngineError::Params(format!("the results of element {element} are incomplete: they have no stress at its node {node}")));
            };
            let (sum, count) = sums.entry(*node).or_insert(([0.0; 6], 0));
            for (a, b) in sum.iter_mut().zip(t) {
                *a += b;
            }
            *count += 1;
        }
    }
    Ok(sums.into_iter().map(|(node, (sum, count))| (node, sum.map(|v| v / f64::from(count)))).collect())
}

/// A number for a reply: `"infinite"` when it is.
fn number(v: f64) -> Value {
    if v == f64::INFINITY { json!("infinite") } else { json!(v) }
}

/// A toe node's stresses and life.
struct Assessed<'a> {
    point: &'a ToePoint,
    /// The readings and the hot-spot stress in the step the range goes from, and to.
    from: Option<([f64; 2], f64)>,
    to: ([f64; 2], f64),
    range: f64,
    damage: f64,
}

impl Assessed<'_> {
    fn json(&self, cycles: Option<f64>) -> Value {
        let (mut read, mut toe) = (Map::new(), Map::new());
        for (key, values) in [("from", self.from), ("to", Some(self.to))] {
            if let Some((r, h)) = values {
                read.insert(key.into(), json!(r));
                toe.insert(key.into(), json!(h));
            }
        }
        let mut out = json!({
            "node": self.point.node,
            "position": self.point.xyz,
            "x": self.point.along,
            "read": read,
            "hot_spot": toe,
            "stress_range": self.range,
            "life": number(1.0 / self.damage),
            "damage_per_block": self.damage,
        });
        if let (Some(n), Some(o)) = (cycles, out.as_object_mut()) {
            o.insert("damage".into(), json!(n * self.damage));
        }
        out
    }
}

fn weld_fatigue(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let toe: String = req(p, "toe")?;
    let plate: String = req(p, "surface")?;
    let thickness = above_zero(p, "thickness")?.ok_or_else(|| EngineError::param("thickness", crate::schema::ProblemKind::Required))?;
    if let Some(how) = opt::<Option<String>>(p, "stress")?.flatten()
        && how != "extrapolate"
    {
        return Err(EngineError::invalid("stress", "is `extrapolate`"));
    }
    let range: Range = req(p, "range")?;
    let given: ClassInput = req(p, "class")?;
    let cycles = above_zero(p, "cycles")?;
    let factor = above_zero(p, "thickness_factor")?.unwrap_or(1.0);

    let second = match (given.knee_cycles, given.second_slope) {
        (Some(knee), Some(slope)) => Some((knee, slope)),
        (None, None) => None,
        _ => return Err(EngineError::invalid("class", "`knee_cycles` and `second_slope` go together")),
    };
    if given.source.trim().is_empty() {
        return Err(EngineError::invalid("class", "`source` says where the class comes from"));
    }
    // The cut-off is a point of the same line, so the factor lowers it too.
    let class = Class { range: given.range_at_2e6 * factor, slope: given.slope, second, cut_off: given.cut_off.map(|c| c * factor) };
    class.check().map_err(|e| {
        EngineError::invalid(
            "class",
            match e {
                fieldcraft_fem::Error::Invalid(why) => why,
                other => other.to_string(),
            },
        )
    })?;

    let factors = range.factors.unwrap_or_else(|| vec![0.0, 1.0]);
    if factors.len() > fieldcraft_model::fatigue::MAX_HISTORY || factors.iter().any(|f| !f.is_finite()) {
        return Err(EngineError::invalid("range", format!("`factors` is up to {} finite numbers", fieldcraft_model::fatigue::MAX_HISTORY)));
    }
    let counted = fieldcraft_fem::fatigue::rainflow_repeated(&factors);
    let Some(largest) = counted.first().map(|c| c.range) else {
        return Err(EngineError::invalid("range", "`factors` never change: there is no cycle"));
    };

    if s.model.sections().values().any(|section| section.kind.extent().is_some()) {
        return Err(EngineError::Params("not supported yet: the hot-spot stress of axisymmetric and 2D models".into()));
    }
    let to = solved(s, &range.to)?;
    let from = range.from.as_deref().map(|step| solved(s, step)).transpose()?;
    let plate_surface = surface(s, &plate)?;
    let nodes = s.model.resolve_set(&toe)?.nodes;
    if nodes.is_empty() {
        return Err(EngineError::Params(format!("set `{toe}`: has no nodes; `toe` is the nodes along the weld toe")));
    }
    let points = toe_points(&plate_surface.faces, &nodes, thickness);
    fieldcraft_model::progress::check()?;
    let points = points.map_err(|e| {
        let why = match e {
            fieldcraft_fem::Error::Invalid(why) => why,
            other => other.to_string(),
        };
        EngineError::Params(format!("toe `{toe}` on surface `{plate}`: {why}"))
    })?;
    if points.len().saturating_mul(counted.len()) > MAX_LIVES {
        return Err(EngineError::Params(format!("{} toe nodes with {} cycles each are too many to assess", points.len(), counted.len())));
    }

    let stress_to = surface_stress(&plate_surface, linear(&to)?)?;
    let stress_from = from.as_deref().map(|r| surface_stress(&plate_surface, linear(r)?)).transpose()?;
    let read = |point: &ToePoint, stress: &BTreeMap<u32, [f64; 6]>| {
        let [near, far] = point.readings.as_ref()?;
        let at = |n: u32| stress.get(&n).copied();
        let read = [near.stress(at)?, far.stress(at)?];
        Some((read, hot_spot(read)))
    };
    let mut assessed = Vec::with_capacity(points.len());
    let mut skipped = Vec::new();
    // By the cycle lives worked out, which one node may have many of.
    let mut since = 0usize;
    for point in &points {
        since = since.saturating_add(counted.len().max(1));
        if since >= crate::fatigue::CHECK_EVERY {
            since = 0;
            fieldcraft_model::progress::check()?;
        }
        let start = match &stress_from {
            Some(stress) => read(point, stress).map(Some),
            None => Some(None),
        };
        let Some((from, to)) = start.zip(read(point, &stress_to)) else {
            skipped.push(point.node);
            continue;
        };
        let change = (to.1 - from.map_or(0.0, |f| f.1)).abs();
        assessed.push(Assessed { point, from, to, range: largest * change, damage: class.damage(&counted, change) });
    }
    // The first of equally loaded nodes: the damage never falls as the range grows.
    let mut worst: Option<&Assessed> = None;
    for a in &assessed {
        if worst.is_none_or(|w| a.range > w.range) {
            worst = Some(a);
        }
    }
    let units = s.units();
    let length = |v: f64| crate::units::shown(units, crate::units::si(), Quantity::Length, v);
    let Some(worst) = worst else {
        return Err(EngineError::Params(format!(
            "surface `{plate}` has no stresses {} and {} in front of the toe (0.4 and 1.0 times the thickness): it ends too soon or its elements have no stresses",
            length(READ_AT[0] * thickness),
            length(READ_AT[1] * thickness)
        )));
    };

    let mut warnings = Vec::new();
    let apart = (READ_AT[1] - READ_AT[0]) * thickness;
    let coarse = assessed.iter().map(|a| a.point.element_size).fold(0.0, f64::max);
    if coarse > apart * (1.0 + ROUNDING) {
        warnings.push(format!(
            "the elements in front of the toe are up to {} long, more than the {} between the two reading points: refine them to at most 0.4 times the thickness, {}",
            length(coarse),
            length(apart),
            length(READ_AT[0] * thickness)
        ));
    }
    if !skipped.is_empty() {
        warnings.push(format!(
            "{} of the {} toe nodes are not assessed: the surface does not reach 1.0 times the thickness in front of them",
            skipped.len(),
            points.len()
        ));
    }
    let mut out = json!({
        "to": range.to,
        "toe": toe,
        "surface": plate,
        "thickness": thickness,
        "stress": "extrapolate",
        "class": {"range_at_2e6": given.range_at_2e6, "slope": given.slope, "source": given.source},
        "thickness_factor": factor,
        "worst": worst.json(cycles),
        "count": assessed.len(),
        "points": assessed.iter().take(LISTED_POINTS).map(|a| a.json(cycles)).collect::<Vec<_>>(),
        "skipped": listed(&skipped),
        "warnings": warnings,
    });
    if let Some(o) = out.as_object_mut() {
        for (key, value) in [("from", range.from.map(|f| json!(f))), ("cycles", cycles.map(|n| json!(n)))] {
            if let Some(value) = value {
                o.insert(key.into(), value);
            }
        }
        if let Some(c) = o.get_mut("class").and_then(Value::as_object_mut) {
            for (key, value) in [("knee_cycles", given.knee_cycles), ("second_slope", given.second_slope), ("cut_off", given.cut_off)] {
                if let Some(value) = value {
                    c.insert(key.into(), json!(value));
                }
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests;
