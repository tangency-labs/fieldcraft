//! Stress-life fatigue: `model.fatigue.set` and `model.fatigue.delete` define how a linear static
//! step's load repeats, `results.fatigue` reports the life, damage and safety factor that gives
//! with the materials' S-N data (`model.material.fatigue`) and strengths
//! (`model.material.strength`), computed from the step's result
//! ([`crate::fatigue`]). The fields themselves are results fields (`fatigue_log_life`,
//! `fatigue_damage`, `fatigue_safety_factor`) for results.contour, solve.probe and results.path.

use std::collections::BTreeSet;

use serde_json::{Value, json};

use super::path::current_result;
use super::results::{Want, step_for};
use super::{labels, opt, optional_number, req};
use crate::fatigue::{
    Evaluation, MAX_MULTIAXIAL_CHANNELS, MultiaxialChannel, MultiaxialEvaluation, NodeFatigue, NodeMultiaxialFatigue, evaluate, evaluate_multiaxial,
    linear_static, worse_multiaxial,
};
use crate::requirement::Requirement;
use crate::results::{Field, Quantity, shown, shown_all};
use crate::schema::{MAX_LABELS, ProblemKind};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};
use fieldcraft_fem::fatigue::multiaxial::{MAX_FINDLEY_K, findley_axial_to_torsion_ratio};
use fieldcraft_model::FatigueAssessment;
use fieldcraft_model::fatigue::{Counting, MAX_FACTOR, MAX_HISTORY};

pub const SET: CommandSpec = CommandSpec {
    id: "model.fatigue.set",
    label: "Fatigue Loading",
    params: r#"{"step": "Load", "loading": {"type": "constant_amplitude", "max": 1, "min": -1} | {"type": "stress_ratio", "ratio": 0.1, "scale"?: 1} | {"type": "history", "factors": [0, 1, -0.5, 0.8, …], "counting"?: "repeated" | "once"}, "measure": "signed_von_mises" | "max_abs_principal", "mean_stress": "none" | "goodman" | "gerber" | "soderberg" | "swt", "stress_factor"?: 1} — gives a linear static step its fatigue assessment (or replaces the one it has): the step's stress field is the response to its load, and the repeated load is that field times load factors (proportional loading: every stress component follows the same factor). `constant_amplitude` cycles between `min` and `max` times the step's load; `stress_ratio` from `scale` to R·scale (R = σ_min/σ_max, from -1 to 1); `history` is one block of load factors (2 to 100000), rainflow counted (the three-point procedure of ASTM E1049-85) as a block that repeats (`repeated`, the default: every cycle closes, Downing & Socie 1982; the life is in blocks) or happens once (`once`: the ranges left at the end count as half cycles; only its damage is given, no life), with Palmgren–Miner damage. `measure` is the scalar stress read at each node: the von Mises stress signed as the principal stress of largest magnitude (ductile metals), or that principal stress itself (brittle materials). `mean_stress` corrects the amplitude for a tensile mean (Goodman and Gerber need the materials' ultimate strength, Soderberg their yield strength, both set with model.material.strength; those three give a compressive mean no correction; `swt`, Smith, Watson and Topper 1970, reads the curve at √(σ_max σ_a), needs no strength, and does no damage where σ_max is not tensile). `stress_factor` (above 0, at most 100) multiplies the whole stress history, amplitude and mean alike: a stress concentration the mesh does not hold, or 1/k for a surface or size factor k (one number for both uses). Wherever a material has an ultimate strength, a peak stress at or above it is a static failure (life 0, safety factor at most 1) whatever the correction; a material without one gets no static check (a warning says so). A steady load (R = 1, max = min, or one repeated factor) has no cycle and does no damage; its mean is read as a cycle of no amplitude for the safety factor and the correction's static check. The step's result stays current: no solve is needed. Fields: fatigue_log_life, fatigue_damage, fatigue_safety_factor (results.contour, solve.probe, results.path); summary: results.fatigue"#,
    form: Some(super::forms::FATIGUE_SET),
    kind: CommandKind::Model,
    requires: &[Requirement::Step],
    run: set,
};

pub const DELETE: CommandSpec = CommandSpec {
    id: "model.fatigue.delete",
    label: "Delete Fatigue Loading",
    params: r#"{"step": "Load"} — removes a step's fatigue assessment"#,
    form: Some(super::forms::FATIGUE_DELETE),
    kind: CommandKind::Model,
    requires: &[Requirement::Step],
    run: delete,
};

pub const REPORT: CommandSpec = CommandSpec {
    id: "results.fatigue",
    label: "Fatigue",
    params: r#"{"step": "Load", "set"?: "fillet"} — the stress-life fatigue of a solved linear static step under its fatigue assessment (model.fatigue.set), its materials' S-N data (model.material.fatigue) and strengths (model.material.strength), over every node with fatigue data or over a set's nodes: the counted load factor `cycles` (range, mean and count; `cycles_per_block`), the `life_unit` (cycles of a constant amplitude loading, blocks of a history that repeats, none for a history counted once, which has damage only) with its `life_note`, and `static_check` (every material in use has an ultimate strength), the node of least life (`min_life`: its life, log₁₀ life, damage per cycle or block, material, governing cycle's stress amplitude, mean and equivalent fully reversed amplitude, and safety factor), the node of least safety factor against the endurance limit (`min_safety_factor`, when a material has one), counts of nodes assessed, of infinite life, of static failures (an amplitude beyond the curve's end, a mean beyond the strength, or a peak stress at or above the ultimate strength), of those above the yield strength at the peak load (the stress-life method does not apply there) and of those read beyond a tabulated curve's points, and `warnings`. Stresses in the display units. A query: not journalled"#,
    form: Some(super::forms::RESULTS_FATIGUE),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: report,
};

pub const MULTIAXIAL: CommandSpec = CommandSpec {
    id: "results.fatigue.multiaxial",
    label: "Multiaxial Fatigue",
    params: r#"{"loading": {"type": "history", "channels": [{"step": "Axial", "factors": [1, 0, -1, 0]}, {"step": "Shear", "factors": [0, 1, 0, -1]}], "counting"?: "repeated" | "once"}, "criterion": {"type": "findley", "k": 0.3}, "stress_factor"?: 1, "set"?: "fillet", "nodes"?: [1, 2]} — multiaxial critical-plane stress-life (S-N) fatigue across 1 to 64 solved, current linear static steps with matching node sets, superposed sample by sample as σ(m) = Σ c_k[m] σ_k and evaluated with the Findley critical-plane criterion (Findley 1959; Socie & Marquis 2000) reusing each material's S-N curve (`model.material.fatigue`) and strengths (`model.material.strength`). `loading` takes `{"type": "history", "channels": [{"step", "factors"}], "counting"?: "repeated" | "once"}` with unique step names and matching factor lengths (2 to 100000); synchronous `harmonic` phase-angle loading is deferred to a follow-up and refused by name. `criterion` takes `{"type": "findley", "k": k}` with 0 ≤ k ≤ 10 (`crossland`, strain-life `fatemi_socie`/`swt`/`wang_brown`, and `dang_van` are refused by name). `stress_factor` (above 0, at most 100, default 1) multiplies all stresses before the criterion and strength checks. `set` or `nodes` (not both) restricts the nodes assessed; `nodes` also returns per-node entries in `selected_nodes`. Replies with the critical-plane normal, shear direction, governing shear amplitude, peak normal stress, Findley parameter, equivalent fully reversed uniaxial amplitude, life, log₁₀ life, Palmgren–Miner damage, endurance safety factor of the damage-governing critical plane (other candidate planes may have a smaller factor), node counts, warnings, and display units. A query: not journalled"#,
    form: Some(super::forms::RESULTS_FATIGUE_MULTIAXIAL),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: multiaxial,
};

/// Most cycles a reply lists.
const LISTED_CYCLES: usize = 200;

fn set(s: &mut Session, p: &Value) -> Result<Value> {
    let step: String = req(p, "step")?;
    let mut fields = p.as_object().cloned().ok_or_else(|| EngineError::Params("the parameters are a JSON object".into()))?;
    fields.remove("step");
    let a: FatigueAssessment = serde_json::from_value(Value::Object(fields)).map_err(|e| EngineError::Params(format!("fatigue assessment: {e}")))?;
    s.model.set_fatigue(&step, a)?;
    Ok(json!({"step": step}))
}

fn delete(s: &mut Session, p: &Value) -> Result<Value> {
    let step: String = req(p, "step")?;
    s.model.remove_fatigue(&step)?;
    Ok(Value::Null)
}

/// A number for a reply: `"infinite"` when it is.
fn number(v: f64) -> Value {
    if v == f64::INFINITY { json!("infinite") } else { json!(v) }
}

/// A node's fatigue in a reply, its stresses as `stress` gives them. `life` is false for a
/// history counted once, which has damage but no life (null).
fn node_json(n: &NodeFatigue, stress_of: &dyn Fn(f64) -> f64, life: bool) -> Value {
    let stress = |v: f64| if v.is_finite() { json!(stress_of(v)) } else { number(v) };
    json!({
        "life": if life { number(n.point.life) } else { Value::Null },
        "log10_life": if life { number(n.point.log10_life()) } else { Value::Null },
        "damage": n.point.damage,
        "safety_factor": n.point.safety_factor.map(number),
        "strength_factor": n.point.strength_factor,
        "material": n.material,
        "stress_amplitude": stress(n.point.amplitude),
        "mean_stress": stress(n.point.mean),
        "equivalent_amplitude": stress(n.point.equivalent),
        "static_failure": n.point.static_failure,
        "above_yield": n.above_yield,
        "extrapolated": n.point.extrapolated,
    })
}

fn report(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let step = step_for(s, p, Want::Any)?;
    let result = current_result(s, &step)?;
    let only: Option<Vec<usize>> = match opt::<String>(p, "set")? {
        Some(name) => {
            let set = s.model.resolve_set(&name)?;
            let nodes = result.nodes();
            Some(set.nodes.iter().filter_map(|n| nodes.binary_search(n).ok()).collect())
        }
        None => None,
    };
    let e = evaluate(&s.model, &result, only.as_deref())?;
    let display = s.units().clone();
    let a = crate::fatigue::assessment(&s.model, &step)?;
    Ok(summary(&s.model, &step, a, &e, &display))
}

/// Each probed node's fatigue (`fatigue`, its stresses in SI for the probe to show) in a probe
/// reply `out` of the static result `r`; why there is none in `fatigue_unavailable`.
pub(crate) fn add_to_probe(model: &fieldcraft_model::Model, r: &crate::StepResult, out: &mut Value) {
    let Some(entries) = out.get_mut("nodes").and_then(Value::as_array_mut) else { return };
    let labels = r.nodes();
    let at: Vec<Option<usize>> = entries
        .iter()
        .map(|e| e.get("node").and_then(Value::as_u64).and_then(|l| u32::try_from(l).ok()).and_then(|l| labels.binary_search(&l).ok()))
        .collect();
    let wanted: Vec<usize> = at.iter().flatten().copied().collect();
    match evaluate(model, r, Some(&wanted)) {
        Ok(e) => {
            for (entry, k) in entries.iter_mut().zip(at) {
                if let (Some(n), Some(o)) = (k.and_then(|k| e.nodes.get(k)).and_then(|(_, n)| n.as_ref()), entry.as_object_mut()) {
                    o.insert("fatigue".into(), node_json(n, &|x| x, !e.once));
                }
            }
        }
        Err(e) => {
            if let Some(o) = out.as_object_mut() {
                o.insert("fatigue_unavailable".into(), json!(e.to_string()));
            }
        }
    }
}

fn summary(model: &fieldcraft_model::Model, step: &str, a: &FatigueAssessment, e: &Evaluation, display: &fieldcraft_model::DisplaySystem) -> Value {
    let assessed: Vec<(u32, &NodeFatigue)> = e.nodes.iter().filter_map(|(l, n)| n.as_ref().map(|n| (*l, n))).collect();
    let count = |f: &dyn Fn(&NodeFatigue) -> bool| assessed.iter().filter(|(_, n)| f(n)).count();
    let xyz = |label: u32| model.node(label).map(|n| shown_all(Quantity::Length, n.xyz, display));
    // Least life (a static failure, then the largest damage; the lowest label on a tie), then least
    // safety factor.
    let worst = assessed.iter().filter(|(_, n)| n.point.damage > 0.0).fold(None, |best: Option<&(u32, &NodeFatigue)>, x| match best {
        Some(b) if !crate::fatigue::worse(&x.1.point, &b.1.point) => best,
        _ => Some(x),
    });
    let min_life = worst.map(|(l, n)| {
        let mut v = node_json(n, &|x| shown(Quantity::Pressure, x, display), !e.once);
        v["node"] = json!(l);
        v["xyz"] = json!(xyz(*l));
        v
    });
    let least_sf = assessed
        .iter()
        .filter_map(|(l, n)| n.point.safety_factor.map(|f| (*l, f)))
        .fold(None, |best: Option<(u32, f64)>, x| if best.is_some_and(|b| b.1 <= x.1) { best } else { Some(x) });
    let (infinite, failures, yielded, extrapolated) =
        (count(&|n| n.point.damage == 0.0), count(&|n| n.point.static_failure), count(&|n| n.above_yield), count(&|n| n.point.extrapolated));
    let mut warnings = e.warnings.clone();
    if yielded > 0 {
        warnings.push(format!(
            "{yielded} node(s) are above the yield strength at the peak load (von Mises stress times the largest load factor): the stress is not elastic there, and stress-life does not apply (strain-life would)"
        ));
    }
    if failures > 0 {
        warnings.push(format!(
            "{failures} node(s) are static failures (an amplitude at or beyond the curve's end, a mean at or past the strength of the correction, or a peak stress at or above the ultimate strength): life 0, damage at least 2, safety factor (with an endurance limit) at most 1"
        ));
    }
    if extrapolated > 0 {
        warnings.push(format!("{extrapolated} node(s) read a tabulated S-N curve beyond its points (its end segment extended)"));
    }
    if assessed.is_empty() {
        warnings.push("no node of the selection has fatigue data".into());
    }
    let cycles: Vec<Value> = e.cycles.iter().take(LISTED_CYCLES).map(|c| json!({"range": c.range, "mean": c.mean, "count": c.count})).collect();
    let mut fields = vec![Field::FatigueDamage.id()];
    if !e.once {
        fields.insert(0, Field::FatigueLogLife.id());
    }
    if e.endurance {
        fields.push(Field::FatigueSafetyFactor.id());
    }
    json!({
        "step": step,
        "assessment": a,
        "life_unit": if e.constant { "cycles" } else if e.once { "none" } else { "blocks" },
        "life_note": if e.constant {
            "cycles of the constant amplitude loading"
        } else if e.once {
            "no life: the history is counted once, so only its damage (of one pass, with the ranges left at the end as half cycles) is given; use counting `repeated` for a life in blocks"
        } else {
            "blocks: repeats of the history as a block that repeats, every cycle closed (1 / damage)"
        },
        "static_check": e.static_check,
        "cycles": cycles,
        "distinct_cycles": e.cycles.len(),
        "cycles_per_block": e.cycles.iter().map(|c| c.count).sum::<f64>(),
        "nodes": {"assessed": assessed.len(), "infinite_life": infinite, "static_failures": failures, "above_yield": yielded, "extrapolated": extrapolated},
        "min_life": min_life,
        "min_safety_factor": least_sf.map(|(l, f)| json!({"node": l, "xyz": xyz(l), "value": number(f)})),
        "fields": fields,
        "warnings": warnings,
        "units": {"stress": crate::results::unit_of(Quantity::Pressure, display), "xyz": crate::results::unit_of(Quantity::Length, display)},
        "method": "stress-life (S-N) with proportional loading: the step's nodal stress times the load factors; linear (Palmgren–Miner) damage",
    })
}

struct ParsedChannel {
    step: String,
    factors: Vec<f64>,
}

fn parse_multiaxial_loading(p: &Value) -> Result<(Vec<ParsedChannel>, Counting)> {
    let Some(loading) = p.get("loading") else {
        return Err(EngineError::param("loading", ProblemKind::Required));
    };
    if loading.is_null() {
        return Err(EngineError::param("loading", ProblemKind::Required));
    }
    let Some(obj) = loading.as_object() else {
        return Err(EngineError::param("loading", ProblemKind::NotAnObject));
    };
    let Some(kind_val) = obj.get("type") else {
        return Err(EngineError::param("loading/type", ProblemKind::Required));
    };
    if kind_val.is_null() {
        return Err(EngineError::param("loading/type", ProblemKind::Required));
    }
    let Some(kind) = kind_val.as_str() else {
        return Err(EngineError::param("loading/type", ProblemKind::NotText));
    };
    match kind {
        "history" => {}
        "harmonic" => {
            return Err(EngineError::invalid(
                "loading/type",
                "not supported yet: synchronous harmonic phase-angle loading is deferred to a follow-up; pass a discrete time-ordered `history` instead",
            ));
        }
        other => {
            return Err(EngineError::invalid("loading/type", format!("unsupported loading type `{other}`: expected `history`")));
        }
    }
    for key in obj.keys() {
        if !matches!(key.as_str(), "type" | "channels" | "counting") {
            return Err(EngineError::invalid("loading", format!("unknown loading field `{key}`; expected `type`, `channels`, `counting`")));
        }
    }
    let counting = match obj.get("counting") {
        None | Some(Value::Null) => Counting::Repeated,
        Some(v) => match v.as_str() {
            Some("repeated") => Counting::Repeated,
            Some("once") => Counting::Once,
            _ => return Err(EngineError::param("loading/counting", ProblemKind::NotAChoice)),
        },
    };
    let Some(raw_channels) = obj.get("channels") else {
        return Err(EngineError::param("loading/channels", ProblemKind::Required));
    };
    if raw_channels.is_null() {
        return Err(EngineError::param("loading/channels", ProblemKind::Required));
    }
    let Some(arr) = raw_channels.as_array() else {
        return Err(EngineError::param("loading/channels", ProblemKind::NotAList { max: MAX_MULTIAXIAL_CHANNELS, what: "load-case channels" }));
    };
    if arr.is_empty() {
        return Err(EngineError::invalid("loading/channels", "at least one load-case channel is required"));
    }
    if arr.len() > MAX_MULTIAXIAL_CHANNELS {
        return Err(EngineError::param("loading/channels", ProblemKind::TooManyRows { max: MAX_MULTIAXIAL_CHANNELS }));
    }

    let mut parsed = Vec::with_capacity(arr.len());
    let mut seen_steps: BTreeSet<String> = BTreeSet::new();
    let mut expected_len: Option<usize> = None;

    for (i, item) in arr.iter().enumerate() {
        let row_path = format!("loading/channels/{i}");
        let Some(row) = item.as_object() else {
            return Err(EngineError::param(row_path, ProblemKind::NotAnObject));
        };
        for key in row.keys() {
            if !matches!(key.as_str(), "step" | "factors") {
                return Err(EngineError::invalid(row_path.as_str(), format!("unknown channel field `{key}`; expected `step` and `factors`")));
            }
        }
        let step_path = format!("{row_path}/step");
        let Some(step_val) = row.get("step") else {
            return Err(EngineError::param(step_path, ProblemKind::Required));
        };
        if step_val.is_null() {
            return Err(EngineError::param(step_path, ProblemKind::Required));
        }
        let Some(step) = step_val.as_str().filter(|s| !s.trim().is_empty()) else {
            return Err(EngineError::param(step_path, ProblemKind::NotAName));
        };
        if !seen_steps.insert(step.to_string()) {
            return Err(EngineError::invalid(step_path, format!("duplicate step `{step}`: each linear static load case may appear at most once")));
        }

        let factors_path = format!("{row_path}/factors");
        let Some(factors_val) = row.get("factors") else {
            return Err(EngineError::param(factors_path, ProblemKind::Required));
        };
        if factors_val.is_null() {
            return Err(EngineError::param(factors_path, ProblemKind::Required));
        }
        let Some(raw_factors) = factors_val.as_array() else {
            return Err(EngineError::param(factors_path, ProblemKind::NotAList { max: MAX_HISTORY, what: "load factors" }));
        };
        if raw_factors.len() < 2 {
            return Err(EngineError::invalid(factors_path, "a load-case channel needs at least two load factors"));
        }
        if raw_factors.len() > MAX_HISTORY {
            return Err(EngineError::param(factors_path, ProblemKind::NotAList { max: MAX_HISTORY, what: "load factors" }));
        }
        if let Some(len) = expected_len {
            if raw_factors.len() != len {
                let first_step = parsed.first().map_or("channel 1", |c: &ParsedChannel| c.step.as_str());
                return Err(EngineError::invalid(
                    factors_path,
                    format!("step `{step}` has {} load factors, expected {len} to match step `{first_step}`", raw_factors.len()),
                ));
            }
        } else {
            expected_len = Some(raw_factors.len());
        }
        let mut factors = Vec::with_capacity(raw_factors.len());
        for (j, fv) in raw_factors.iter().enumerate() {
            let Some(v) = fv.as_f64().filter(|x| x.is_finite()) else {
                return Err(EngineError::invalid(factors_path.as_str(), format!("load factor {} is not a finite number", j + 1)));
            };
            if v.abs() > MAX_FACTOR {
                return Err(EngineError::invalid(factors_path.as_str(), format!("load factor {} ({v}) is beyond ±{MAX_FACTOR:e}", j + 1)));
            }
            factors.push(v);
        }
        parsed.push(ParsedChannel { step: step.to_string(), factors });
    }
    Ok((parsed, counting))
}

fn parse_multiaxial_criterion(p: &Value) -> Result<f64> {
    let Some(criterion) = p.get("criterion") else {
        return Err(EngineError::param("criterion", ProblemKind::Required));
    };
    if criterion.is_null() {
        return Err(EngineError::param("criterion", ProblemKind::Required));
    }
    let Some(obj) = criterion.as_object() else {
        return Err(EngineError::param("criterion", ProblemKind::NotAnObject));
    };
    let Some(kind_val) = obj.get("type") else {
        return Err(EngineError::param("criterion/type", ProblemKind::Required));
    };
    if kind_val.is_null() {
        return Err(EngineError::param("criterion/type", ProblemKind::Required));
    }
    let Some(kind) = kind_val.as_str() else {
        return Err(EngineError::param("criterion/type", ProblemKind::NotText));
    };
    match kind {
        "findley" => {}
        "crossland" => {
            return Err(EngineError::invalid(
                "criterion/type",
                "not supported yet: the Crossland stress-invariant criterion is deferred to a follow-up; use `findley`",
            ));
        }
        "fatemi_socie" | "swt" | "smith_watson_topper" | "wang_brown" => {
            return Err(EngineError::invalid(
                "criterion/type",
                format!(
                    "not supported yet: `{kind}` is a strain-life criterion and FieldCraft currently provides stress-life (S-N) data only; use `findley`"
                ),
            ));
        }
        "dang_van" => {
            return Err(EngineError::invalid(
                "criterion/type",
                "not supported yet: the Dang Van microscopic shakedown criterion is not supported; use `findley`",
            ));
        }
        other => {
            return Err(EngineError::invalid("criterion/type", format!("unsupported multiaxial fatigue criterion `{other}`: expected `findley`")));
        }
    }
    for key in obj.keys() {
        if !matches!(key.as_str(), "type" | "k") {
            return Err(EngineError::invalid("criterion", format!("unknown Findley criterion field `{key}`; expected `type` and `k`")));
        }
    }
    let Some(k_val) = obj.get("k") else {
        return Err(EngineError::param("criterion/k", ProblemKind::Required));
    };
    if k_val.is_null() {
        return Err(EngineError::param("criterion/k", ProblemKind::Required));
    }
    let Some(k) = k_val.as_f64().filter(|x| x.is_finite()) else {
        return Err(EngineError::param("criterion/k", ProblemKind::NotANumber));
    };
    if k < 0.0 {
        return Err(EngineError::param("criterion/k", ProblemKind::Below(0.0)));
    }
    if k > MAX_FINDLEY_K {
        return Err(EngineError::param("criterion/k", ProblemKind::Above(MAX_FINDLEY_K)));
    }
    Ok(k)
}

fn multiaxial_node_json(n: &NodeMultiaxialFatigue, stress_of: &dyn Fn(f64) -> f64, life: bool) -> Value {
    let stress = |v: f64| if v.is_finite() { json!(stress_of(v)) } else { number(v) };
    json!({
        "life": if life { number(n.point.life) } else { Value::Null },
        "log10_life": if life { number(n.point.log10_life()) } else { Value::Null },
        "damage": n.point.damage,
        "safety_factor": n.point.safety_factor.map(number),
        "strength_factor": n.point.strength_factor,
        "material": n.material,
        "critical_plane": n.point.critical_plane,
        "shear_direction": n.point.shear_direction,
        "tau_amplitude": stress(n.point.tau_amplitude),
        "normal_stress_max": stress(n.point.normal_stress_max),
        "findley_parameter": stress(n.point.findley_parameter),
        "equivalent_amplitude": stress(n.point.equivalent),
        "cycles_per_block": n.point.cycles_per_block,
        "static_failure": n.point.static_failure,
        "above_yield": n.above_yield,
        "extrapolated": n.point.extrapolated,
    })
}

fn multiaxial(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let (parsed_channels, counting) = parse_multiaxial_loading(p)?;
    let k = parse_multiaxial_criterion(p)?;
    let stress_factor = optional_number(p, "stress_factor", 1.0)?;
    if !stress_factor.is_finite() {
        return Err(EngineError::param("stress_factor", ProblemKind::NotANumber));
    }
    if stress_factor <= 0.0 {
        return Err(EngineError::param("stress_factor", ProblemKind::NotAbove(0.0)));
    }
    if stress_factor > FatigueAssessment::MAX_STRESS_FACTOR {
        return Err(EngineError::param("stress_factor", ProblemKind::Above(FatigueAssessment::MAX_STRESS_FACTOR)));
    }
    let set_name: Option<String> = opt(p, "set")?;
    let node_list: Option<Vec<u32>> = if p.get("nodes").is_some_and(|v| !v.is_null()) { Some(labels(p, "nodes", MAX_LABELS)?) } else { None };
    if set_name.is_some() && node_list.is_some() {
        return Err(EngineError::invalid("nodes", "give either `set` or `nodes`, not both"));
    }

    let mut resolved_results: Vec<std::sync::Arc<StepResult>> = Vec::with_capacity(parsed_channels.len());
    for (i, ch) in parsed_channels.iter().enumerate() {
        let step_path = format!("loading/channels/{i}/step");
        if s.model.step(&ch.step).is_none() {
            return Err(EngineError::invalid(step_path, format!("unknown step `{}`", ch.step)));
        }
        let Some(res) = s.result(&ch.step).cloned() else {
            if s.latest_result(&ch.step).is_some() {
                return Err(EngineError::invalid(
                    step_path,
                    format!("the result of step `{}` is stale (the model changed since it was solved); solve it again", ch.step),
                ));
            }
            return Err(EngineError::invalid(step_path, format!("step `{}` has no result yet; solve it first", ch.step)));
        };
        resolved_results.push(res);
    }
    let mut channels: Vec<MultiaxialChannel<'_>> = Vec::with_capacity(parsed_channels.len());
    for (ch, res) in parsed_channels.iter().zip(&resolved_results) {
        let stat = linear_static(res)?;
        channels.push(MultiaxialChannel { step: &ch.step, result: stat, factors: &ch.factors });
    }

    let Some(first_ch) = channels.first() else {
        return Err(EngineError::invalid("loading/channels", "at least one load-case channel is required"));
    };
    let first_nodes = first_ch.result.nodes.as_slice();
    let (only, selected_labels): (Option<Vec<usize>>, Option<Vec<u32>>) = if let Some(name) = set_name {
        let set = s.model.resolve_set(&name)?;
        (Some(set.nodes.iter().filter_map(|n| first_nodes.binary_search(n).ok()).collect()), None)
    } else if let Some(raw_nodes) = node_list {
        if raw_nodes.is_empty() {
            return Err(EngineError::invalid("nodes", "list at least one node label, or omit `nodes` to assess all nodes"));
        }
        let mut unique = BTreeSet::new();
        let mut indices = Vec::with_capacity(raw_nodes.len());
        let mut kept = Vec::with_capacity(raw_nodes.len());
        for label in raw_nodes {
            if !unique.insert(label) {
                continue;
            }
            let Ok(idx) = first_nodes.binary_search(&label) else {
                return Err(EngineError::invalid("nodes", format!("node {label} is not in step `{}`'s result", first_ch.step)));
            };
            indices.push(idx);
            kept.push(label);
        }
        (Some(indices), Some(kept))
    } else {
        (None, None)
    };

    let e = evaluate_multiaxial(&s.model, &channels, k, stress_factor, counting, only.as_deref())?;
    let display = s.units().clone();
    let step_names: Vec<&str> = channels.iter().map(|ch| ch.step).collect();
    Ok(multiaxial_summary(&s.model, &step_names, k, stress_factor, counting, selected_labels.as_deref(), &e, &display))
}

fn multiaxial_summary(
    model: &fieldcraft_model::Model,
    steps: &[&str],
    k: f64,
    stress_factor: f64,
    counting: Counting,
    selected_labels: Option<&[u32]>,
    e: &MultiaxialEvaluation,
    display: &fieldcraft_model::DisplaySystem,
) -> Value {
    let assessed: Vec<(u32, &NodeMultiaxialFatigue)> = e.nodes.iter().filter_map(|(l, n)| n.as_ref().map(|n| (*l, n))).collect();
    let count = |f: &dyn Fn(&NodeMultiaxialFatigue) -> bool| assessed.iter().filter(|(_, n)| f(n)).count();
    let xyz = |label: u32| model.node(label).map(|n| shown_all(Quantity::Length, n.xyz, display));
    let stress_of = |x: f64| shown(Quantity::Pressure, x, display);

    let worst = assessed.iter().filter(|(_, n)| n.point.damage > 0.0 || n.point.static_failure).fold(
        None,
        |best: Option<&(u32, &NodeMultiaxialFatigue)>, x| match best {
            Some(b) if !worse_multiaxial(&x.1.point, &b.1.point) => best,
            _ => Some(x),
        },
    );
    let min_life = worst.map(|(l, n)| {
        let mut v = multiaxial_node_json(n, &stress_of, !e.once);
        v["node"] = json!(l);
        v["xyz"] = json!(xyz(*l));
        v
    });
    let least_sf = assessed
        .iter()
        .filter_map(|(l, n)| n.point.safety_factor.map(|f| (*l, f)))
        .fold(None, |best: Option<(u32, f64)>, x| if best.is_some_and(|b| b.1 <= x.1) { best } else { Some(x) });

    let (infinite, failures, yielded, extrapolated) = (
        count(&|n| n.point.damage == 0.0 && !n.point.static_failure),
        count(&|n| n.point.static_failure),
        count(&|n| n.above_yield),
        count(&|n| n.point.extrapolated),
    );
    let mut warnings = e.warnings.clone();
    if yielded > 0 {
        warnings.push(format!(
            "{yielded} node(s) are above the yield strength at the peak superposed stress (von Mises): the stress is not elastic there, and stress-life does not apply (strain-life would)"
        ));
    }
    if failures > 0 {
        warnings.push(format!(
            "{failures} node(s) are static failures (an equivalent amplitude at or beyond the curve's end, or a peak tensile principal stress at or above the ultimate strength): life 0, damage at least 2, safety factor (with an endurance limit) at most 1"
        ));
    }
    if extrapolated > 0 {
        warnings.push(format!("{extrapolated} node(s) read a tabulated S-N curve beyond its points (its end segment extended)"));
    }
    if assessed.is_empty() {
        warnings.push("no node of the selection has fatigue data".into());
    }

    let mut reply = json!({
        "steps": steps,
        "criterion": {
            "type": "findley",
            "k": k,
            "implied_axial_to_torsion_ratio": findley_axial_to_torsion_ratio(k),
        },
        "loading": {
            "type": "history",
            "channels": steps.len(),
            "samples": e.samples,
            "counting": counting,
        },
        "stress_factor": stress_factor,
        "life_unit": if e.once { "none" } else { "blocks" },
        "life_note": if e.once {
            "no life: the history is counted once, so only its damage (of one pass, with unclosed ranges as half cycles) is given; use counting `repeated` for a life in blocks"
        } else {
            "blocks: repeats of the multi-channel history as a repeating block, every cycle closed (1 / damage)"
        },
        "static_check": e.static_check,
        "nodes": {
            "assessed": assessed.len(),
            "infinite_life": infinite,
            "static_failures": failures,
            "above_yield": yielded,
            "extrapolated": extrapolated,
        },
        "min_life": min_life,
        "min_safety_factor": least_sf.map(|(l, f)| json!({"node": l, "xyz": xyz(l), "value": number(f)})),
        "warnings": warnings,
        "units": {"stress": crate::results::unit_of(Quantity::Pressure, display), "xyz": crate::results::unit_of(Quantity::Length, display)},
        "method": "multiaxial stress-life (S-N) critical-plane Findley criterion (Findley 1959; Socie & Marquis 2000) across linear static load-case histories with concurrent-normal rainflow (ASTM E1049-85; Downing & Socie 1982) and Palmgren–Miner linear damage (Miner 1945)",
    });

    if let Some(labels) = selected_labels {
        let mut entries = Vec::with_capacity(labels.len());
        for &label in labels {
            if let Ok(idx) = e.nodes.binary_search_by_key(&label, |(l, _)| *l)
                && let Some((_, Some(n))) = e.nodes.get(idx)
            {
                let mut v = multiaxial_node_json(n, &stress_of, !e.once);
                v["node"] = json!(label);
                v["xyz"] = json!(xyz(label));
                entries.push(v);
            }
        }
        reply["selected_nodes"] = Value::Array(entries);
    }
    reply
}

#[cfg(test)]
mod cost_tests;
#[cfg(test)]
mod multiaxial_tests;
#[cfg(test)]
mod tests;
