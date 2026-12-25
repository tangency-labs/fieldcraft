//! `results.envelope`: the smallest and largest value of a nodal field over several solved
//! static steps (load cases), each with the step that gives it. Each step is read at its final
//! state: the frames of a nonlinear step are not.

use serde_json::{Value, json};

use super::path::current_result;
use super::{labels, opt};
use crate::requirement::Requirement;
use crate::results::{Field, Kind, Pick, field_values};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

/// Most steps one envelope compares.
const MAX_STEPS: usize = 1_000;

/// Most nodes one envelope lists.
const MAX_NODES: usize = 10_000;

pub const ENVELOPE: CommandSpec = CommandSpec {
    id: "results.envelope",
    label: "Envelope",
    params: r#"{"steps": ["Lift", "Brake"], "field": "von_mises", "nodes": [1, 2] (or "set": "fillet", a set's nodes)} — the smallest and largest value of a nodal field over solved static steps (linear, coupled or nonlinear, each at its final state; not a grid solve), with the step that gives each. `steps` are every solved static step that supplies `field`, by name, when left out (stale ones and ones without `field` are left out with a warning); `field` is a static-supported nodal field id (default `von_mises`), computed in each step before the comparison; as in `results.contour`, a stress is the nodal average, at the top surface of a shell and 0 at a node of beams only. Replies `steps` (those compared), `min` and `max` (`node`, `value`, `step`: the extreme over every node), and, with `nodes` or `set`, `nodes`: per node `min`, `min_step`, `max` and `max_step`. A step without a value at a node (a contact gap off the contact) is passed over there; null where none has one; an infinite `safety_factor` (no stress) is "infinity". Of equal values the first step in `steps`, then the lowest node label, is named. A query: not journalled"#,
    form: Some(super::forms::RESULTS_ENVELOPE),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: envelope,
};

const LESS: fn(f64, f64) -> bool = |v, best| v < best;
const MORE: fn(f64, f64) -> bool = |v, best| v > best;

/// Whether `r` is a static result at the mesh's nodes.
pub(crate) fn is_static(r: &StepResult) -> bool {
    matches!(r.kind(), Kind::Static(_)) && r.grid().is_none()
}

/// Whether `field` can be supplied by a static result on the mesh.
pub(crate) fn is_static_field(field: Field) -> bool {
    matches!(
        field,
        Field::VonMises
            | Field::SafetyFactor
            | Field::Displacement
            | Field::DisplacementX
            | Field::DisplacementY
            | Field::DisplacementZ
            | Field::Temperature
            | Field::MaxPrincipal
            | Field::MidPrincipal
            | Field::MinPrincipal
            | Field::StressXx
            | Field::StressYy
            | Field::StressZz
            | Field::StressXy
            | Field::StressXz
            | Field::StressYz
            | Field::PlasticStrain
            | Field::ContactPressure
            | Field::ContactGap
            | Field::ContactStatus
            | Field::ContactShear
            | Field::ContactSlip
            | Field::FatigueLogLife
            | Field::FatigueDamage
            | Field::FatigueSafetyFactor
    )
}

/// Whether the solved static mesh result `result` can supply `field` at its final state.
fn step_has_field(model: &fieldcraft_model::Model, result: &StepResult, field: Field) -> bool {
    let Kind::Static(sr) = result.kind() else { return false };
    if result.grid().is_some() {
        return false;
    }
    match field {
        Field::Displacement | Field::DisplacementX | Field::DisplacementY | Field::DisplacementZ => true,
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
        | Field::StressYz => !sr.stress.is_empty(),
        Field::Temperature => sr.temperature.is_some(),
        Field::ContactPressure | Field::ContactGap | Field::ContactStatus | Field::ContactShear | Field::ContactSlip => !sr.contacts.is_empty(),
        Field::PlasticStrain => !sr.plastic_strain.is_empty(),
        Field::FatigueLogLife => {
            sr.nonlinear.is_none()
                && !sr.stress.is_empty()
                && model.fatigue(result.step()).is_some_and(|a| {
                    !matches!(a.loading, fieldcraft_model::Loading::History { counting: fieldcraft_model::fatigue::Counting::Once, .. })
                })
        }
        Field::FatigueDamage | Field::FatigueSafetyFactor => {
            sr.nonlinear.is_none() && !sr.stress.is_empty() && model.fatigue(result.step()).is_some()
        }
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
        | Field::Magnetic(_) => false,
    }
}

/// The value and step of a node no step has given a value yet.
const NONE: (f64, usize) = (f64::NAN, 0);

/// Take step `step`'s `values` into each node's best so far; a value that is not a number (the
/// field has none there) never counts.
fn compare(best: &mut [(f64, usize)], values: &[f64], step: usize, beats: fn(f64, f64) -> bool) {
    for (best, &value) in best.iter_mut().zip(values) {
        if beats(value, best.0) || (best.0.is_nan() && !value.is_nan()) {
            *best = (value, step);
        }
    }
}

/// The entry of `nodes` whose value `beats` every other: (node, value, step). Of equal values, the
/// earliest step's, then the first node's.
fn extreme(nodes: &[u32], values: &[(f64, usize)], beats: fn(f64, f64) -> bool) -> Option<(u32, f64, usize)> {
    nodes.iter().zip(values).filter(|(_, (value, _))| !value.is_nan()).fold(None, |best, (&node, &(value, step))| match best {
        Some((_, b, first)) if !(beats(value, b) || (value == b && step < first)) => best,
        _ => Some((node, value, step)),
    })
}

fn envelope(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let id = opt::<String>(p, "field")?;
    let field =
        Field::parse(id.as_deref().unwrap_or("von_mises")).ok_or_else(|| EngineError::invalid("field", "use a supported nodal contour field id"))?;
    if !is_static_field(field) {
        return Err(EngineError::invalid("field", format!("{} is not available on static steps", field.label())));
    }
    let mut warnings = Vec::new();
    let mut steps = opt::<Vec<String>>(p, "steps")?.unwrap_or_default();
    if steps.is_empty() {
        let mut any_current_static = false;
        for (name, current) in s.result_steps() {
            let Some((r, _)) = s.latest_result(name) else { continue };
            if !is_static(r) {
                continue;
            }
            if !current {
                warnings.push(format!("step `{name}` is left out: its result is stale (solve it again)"));
                continue;
            }
            any_current_static = true;
            if !step_has_field(&s.model, r, field) {
                warnings.push(format!("step `{name}` is left out: {} is not available for it", field.label()));
                continue;
            }
            steps.push(name.to_owned());
        }
        if steps.is_empty() {
            if any_current_static {
                return Err(EngineError::Params(format!("no current static step supplies {}", field.label())));
            }
            return Err(EngineError::Params("no static step has a current result; solve the steps first (solve.run)".into()));
        }
    }
    if steps.len() > MAX_STEPS {
        return Err(EngineError::invalid("steps", format!("at most {MAX_STEPS} steps")));
    }
    let listed = match (p.get("nodes"), opt::<String>(p, "set")?) {
        (Some(_), Some(_)) => return Err(EngineError::Params("give `nodes` or `set`, not both".into())),
        (Some(_), None) => labels(p, "nodes", MAX_NODES)?,
        (None, Some(name)) => {
            let set = s.model.resolve_set(&name)?;
            if set.nodes.len() > MAX_NODES {
                return Err(EngineError::Params(format!("set `{name}` has {} nodes; an envelope lists at most {MAX_NODES}", set.nodes.len())));
            }
            if set.nodes.is_empty() {
                return Err(EngineError::invalid("set", format!("set `{name}` has no nodes")));
            }
            set.nodes
        }
        (None, None) => Vec::new(),
    };

    // Per node, the smallest and largest value so far and the index of the step that gave it.
    let mut nodes: Vec<u32> = Vec::new();
    let mut low: Vec<(f64, usize)> = Vec::new();
    let mut high: Vec<(f64, usize)> = Vec::new();
    let mut first = None;
    for (k, name) in steps.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        if s.latest_result(name).is_none() {
            return Err(EngineError::invalid("steps", format!("step `{name}` has no result; solve it first")));
        }
        let result = current_result(s, name)?;
        if !is_static(&result) {
            return Err(EngineError::invalid("steps", format!("step `{name}` is not a static step solved on the mesh")));
        }
        let values = field_values(&s.model, &result, field, Pick { mode: 1, frame: None })?;
        if k == 0 {
            nodes = result.nodes().to_vec();
            low = vec![NONE; nodes.len()];
            high = low.clone();
            first = Some(result);
        } else if result.nodes() != nodes.as_slice() {
            return Err(EngineError::invalid("steps", format!("step `{name}` was solved on other nodes than the first step")));
        }
        compare(&mut low, &values, k, LESS);
        compare(&mut high, &values, k, MORE);
    }
    let first = first.ok_or_else(|| EngineError::Params("no step to compare".into()))?;

    // As in the results view: an unstressed node's factor of safety is infinite, which JSON lacks.
    let shown = |v: f64| if v == f64::INFINITY { json!("infinity") } else { json!(field.shown(&first, v, s.units())) };
    let step = |(value, k): (f64, usize)| if value.is_nan() { None } else { steps.get(k) };
    let entry = |found: Option<(u32, f64, usize)>| found.map(|(node, value, k)| json!({"node": node, "value": shown(value), "step": steps.get(k)}));
    let mut reply = json!({
        "field": field.id(),
        "steps": steps,
        "min": entry(extreme(&nodes, &low, LESS)),
        "max": entry(extreme(&nodes, &high, MORE)),
        "units": {"value": field.unit(&first, s.units())},
        "warnings": warnings,
    });
    if !listed.is_empty() {
        let rows = listed
            .iter()
            .map(|label| -> Result<Value> {
                let i = nodes.binary_search(label).map_err(|_| EngineError::invalid("nodes", format!("node {label} is not in the results")))?;
                let (Some(&min), Some(&max)) = (low.get(i), high.get(i)) else {
                    return Err(EngineError::invalid("nodes", format!("node {label} has no value")));
                };
                Ok(json!({"node": label, "min": shown(min.0), "min_step": step(min), "max": shown(max.0), "max_step": step(max)}))
            })
            .collect::<Result<Vec<_>>>()?;
        reply["nodes"] = Value::Array(rows);
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The cantilever's bar (10 long, 1 × 1 section, E = 1000, ν = 0) pulled by 3 and pushed by 2
    /// along its axis: σ = F / A and u(x) = F x / (E A) exactly.
    fn bar() -> Session {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        for (step, load, force) in [("Pull", "pull", 3.0), ("Press", "press", -2.0)] {
            s.execute("model.load.create", &json!({"name": load, "type": "force", "target": {"set": "tip"}, "vector": [force, 0, 0]})).unwrap();
            s.execute(
                "model.step.create",
                &json!({"name": step, "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": [load]}),
            )
            .unwrap();
        }
        for step in ["Pull", "Press"] {
            s.execute("solve.static", &json!({"step": step})).unwrap();
        }
        s
    }

    #[test]
    fn envelope_names_the_case_of_each_extreme() {
        let mut s = bar();
        let journal = s.journal.len();
        let near = |v: &Value, want: f64| assert!((v.as_f64().unwrap() - want).abs() <= 1e-9 * want.abs(), "{v} against {want}");

        let r = s.execute("results.envelope", &json!({"field": "stress_xx"})).unwrap();
        assert_eq!(r["steps"], json!(["Press", "Pull"]), "every solved static step, by name");
        near(&r["max"]["value"], 3.0);
        near(&r["min"]["value"], -2.0);
        assert_eq!((r["max"]["step"].as_str(), r["min"]["step"].as_str()), (Some("Pull"), Some("Press")));
        assert!(r.get("nodes").is_none(), "{r}");

        // Von Mises is |σ|, the default field.
        let r = s.execute("results.envelope", &json!({"steps": ["Pull", "Press"]})).unwrap();
        near(&r["max"]["value"], 3.0);
        near(&r["min"]["value"], 2.0);

        // Nodes 6 and 11 are at x = 5 and x = 10; node 1 is clamped, a tie the first step takes.
        let r = s.execute("results.envelope", &json!({"steps": ["Pull", "Press"], "field": "displacement_x", "nodes": [1, 6, 11]})).unwrap();
        for (row, x) in r["nodes"].as_array().unwrap().iter().zip([0.0, 5.0, 10.0]) {
            near(&row["max"], 3.0 * x / 1000.0);
            near(&row["min"], -2.0 * x / 1000.0);
            let steps = (row["max_step"].as_str(), row["min_step"].as_str());
            assert_eq!(steps, if x == 0.0 { (Some("Pull"), Some("Pull")) } else { (Some("Pull"), Some("Press")) }, "{row}");
        }
        assert_eq!(s.journal.len(), journal, "a query");
    }

    /// Fields without a value at some nodes (a contact gap off the contact is not a number) and an
    /// infinite factor of safety: a step without a value is passed over, whichever comes first, and
    /// a tie keeps the first step and the lowest node.
    #[test]
    fn envelope_passes_over_nodes_without_a_value() {
        let (nan, inf) = (f64::NAN, f64::INFINITY);
        let nodes = [4, 5, 6, 7];
        let steps = [[nan, nan, 2.0, 1.0], [nan, 3.0, 2.0, inf], [nan, -1.0, nan, 1.0]];
        let (mut low, mut high) = (vec![NONE; 4], vec![NONE; 4]);
        for (k, values) in steps.iter().enumerate() {
            compare(&mut low, values, k, LESS);
            compare(&mut high, values, k, MORE);
        }
        assert!(low[0].0.is_nan() && high[0].0.is_nan());
        assert_eq!(low[1..], [(-1.0, 2), (2.0, 0), (1.0, 0)]);
        assert_eq!(high[1..], [(3.0, 1), (2.0, 0), (inf, 1)]);
        assert_eq!(extreme(&nodes, &low, LESS), Some((5, -1.0, 2)));
        assert_eq!(extreme(&nodes, &high, MORE), Some((7, inf, 1)));
        assert_eq!(extreme(&nodes, &[(1.0, 1), (1.0, 0), NONE, NONE], MORE), Some((5, 1.0, 0)));
        assert_eq!(extreme(&nodes, &[(1.0, 0), (1.0, 0), NONE, NONE], LESS), Some((4, 1.0, 0)));
        assert_eq!(extreme(&nodes, &[NONE; 4], LESS), None);
    }

    /// A load and its reverse give the same von Mises stresses: the step listed first is named, in
    /// either order, while a signed displacement tells them apart.
    #[test]
    fn envelope_names_the_first_listed_step_of_a_tie() {
        let mut s = bar();
        s.execute("model.load.create", &json!({"name": "reverse", "type": "force", "target": {"set": "tip"}, "vector": [-3, 0, 0]})).unwrap();
        s.execute(
            "model.step.create",
            &json!({"name": "Reverse", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["reverse"]}),
        )
        .unwrap();
        for step in ["Pull", "Press", "Reverse"] {
            s.execute("solve.static", &json!({"step": step})).unwrap();
        }
        for steps in [["Pull", "Reverse", "Press"], ["Reverse", "Pull", "Press"]] {
            let r = s.execute("results.envelope", &json!({"steps": steps, "set": "tip"})).unwrap();
            assert_eq!((r["max"]["step"].as_str(), r["min"]["step"].as_str()), (Some(steps[0]), Some("Press")), "{r}");
            assert!(r["nodes"].as_array().unwrap().iter().all(|row| row["max_step"] == steps[0]), "{r}");
            let r = s.execute("results.envelope", &json!({"steps": steps, "field": "displacement_x", "set": "tip"})).unwrap();
            assert_eq!((r["max"]["step"].as_str(), r["min"]["step"].as_str()), (Some("Pull"), Some("Reverse")), "{r}");
        }
    }

    /// Von Mises is not linear: it is computed in each case and then compared, not taken from the
    /// extremes of the components.
    #[test]
    fn envelope_compares_the_field_of_each_case() {
        let mut s = bar();
        s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        let steps = ["Pull", "Press", "Bend"];
        let r = s.execute("results.envelope", &json!({"steps": steps, "set": "tip"})).unwrap();
        for row in r["nodes"].as_array().unwrap() {
            let of = |s: &Session, step: &str| {
                let result = s.result(step).unwrap();
                let i = result.nodes().binary_search(&(row["node"].as_u64().unwrap() as u32)).unwrap();
                let si = field_values(&s.model, result, Field::VonMises, Pick { mode: 1, frame: None }).unwrap()[i];
                Field::VonMises.shown(result, si, s.units())
            };
            let all: Vec<f64> = steps.iter().map(|step| of(&s, step)).collect();
            assert_eq!(row["max"].as_f64().unwrap(), all.iter().copied().fold(f64::MIN, f64::max), "{row} {all:?}");
            assert_eq!(row["min"].as_f64().unwrap(), all.iter().copied().fold(f64::MAX, f64::min), "{row} {all:?}");
        }
    }

    #[test]
    fn envelope_hostile_params_are_refused() {
        assert_eq!(ENVELOPE.requires, &[Requirement::Result]);
        let mut s = bar();
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        // Available even while a frequency step is displayed as long as static results exist.
        assert!(s.execute("results.envelope", &json!({})).is_ok());
        for bad in [
            json!({"steps": "Pull"}),
            json!({"steps": ["Nope"]}),
            json!({"steps": ["Bend"]}),
            json!({"steps": ["Modes"]}),
            json!({"steps": vec!["Pull"; MAX_STEPS + 1]}),
            json!({"field": "nope"}),
            json!({"field": "pressure"}),
            json!({"field": "electric_field"}),
            json!({"field": 3}),
            json!({"nodes": [9999]}),
            json!({"nodes": [0]}),
            json!({"set": "nope"}),
            json!({"set": "tip", "nodes": [1]}),
        ] {
            assert!(s.execute("results.envelope", &bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn envelope_default_steps_skips_steps_without_field_and_picker_filters_static() {
        let mut s = bar();
        s.run_script(&json!([
            {"command": "model.material.edit", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 1000, "poisson": 0}, "density": 1, "thermal": {"conductivity": 2, "expansion": 1e-5, "reference_temperature": 20}}},
            {"command": "model.boundary_condition.create", "params": {"name": "Hot", "type": "temperature", "target": {"set": "root"}, "value": 100}},
            {"command": "model.boundary_condition.create", "params": {"name": "Cold", "type": "temperature", "target": {"set": "tip"}, "value": 20}},
            {"command": "model.step.create", "params": {"name": "Heated", "procedure": {"type": "coupled_temperature_displacement"}, "boundary_conditions": ["clamp", "Hot", "Cold"]}},
        ]))
        .unwrap();
        for step in ["Pull", "Press", "Heated"] {
            s.execute("solve.static", &json!({"step": step})).unwrap();
        }
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();

        // SolvedStaticStep offers static steps only, excluding frequency steps.
        let static_picker = s.names(crate::schema::Collection::SolvedStaticStep);
        assert!(static_picker.contains(&"Pull".to_string()) && static_picker.contains(&"Heated".to_string()), "{static_picker:?}");
        assert!(!static_picker.contains(&"Modes".to_string()), "{static_picker:?}");

        // Omitting `steps` for temperature leaves out non-coupled steps with warnings instead of failing.
        let r = s.execute("results.envelope", &json!({"field": "temperature"})).unwrap();
        assert_eq!(r["steps"], json!(["Heated"]), "{r}");
        let warnings = r["warnings"].as_array().unwrap();
        assert!(warnings.iter().any(|w| w.as_str().is_some_and(|t| t.contains("Pull"))), "{warnings:?}");
        assert!(warnings.iter().any(|w| w.as_str().is_some_and(|t| t.contains("Press"))), "{warnings:?}");
        assert!((r["min"]["value"].as_f64().unwrap() - 20.0).abs() < 1e-6, "{r}");
        assert!((r["max"]["value"].as_f64().unwrap() - 100.0).abs() < 1e-6, "{r}");

        // Naming a step without that field explicitly is still refused.
        assert!(s.execute("results.envelope", &json!({"steps": ["Pull"], "field": "temperature"})).is_err());
        // Omitting `steps` when no static step supplies the field is refused cleanly.
        assert!(s.execute("results.envelope", &json!({"field": "contact_gap"})).is_err());
    }
}
