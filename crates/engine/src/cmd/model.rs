use std::collections::BTreeSet;

use fieldcraft_model::units::{DisplaySystem, Preset, Quantity};
use fieldcraft_model::{Diagnostic, Entity, Procedure, Severity};
use serde_json::{Value, json};

use super::{listed, name};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const INFO: CommandSpec =
    CommandSpec { id: "model.info", label: "Model Info", params: "{}", form: Some(&[]), kind: CommandKind::Model, requires: &[], run: info };

pub const UNITS: CommandSpec = CommandSpec {
    id: "model.units",
    label: "Unit System",
    params: r#"{"system": "mm-t-s-N-MPa|m-kg-s-N-Pa|mm-kg-ms-kN-GPa|mm-g-ms-N-MPa|in-lbf-s-psi|default", "temperature"?: "°C|K|°F" (temperature differences and per-degree units follow it), "overrides": {"energy": "J", "angle": "deg", "frequency": "auto", …}} — the units this model is shown and typed in (bare numbers of later commands are in them); `default` follows the user's setting. Stored values never change: every quantity is stored in SI. `unspecified` (older models) reads as mm-t-s-N-MPa"#,
    form: Some(super::forms::UNITS),
    kind: CommandKind::Model,
    requires: &[],
    run: units,
};

pub const CHECK: CommandSpec =
    CommandSpec { id: "model.check", label: "Check Model", params: "{}", form: Some(&[]), kind: CommandKind::Model, requires: &[], run: check };

pub const SET_RESOLVE: CommandSpec = CommandSpec {
    id: "model.set.resolve",
    label: "Resolve Set",
    params: r#"{"name": "root"} — the set's nodes, elements and element faces on the current mesh (the first 100 of each); fails naming every member that is not on the mesh"#,
    form: Some(super::forms::SET_RESOLVE),
    kind: CommandKind::Model,
    requires: &[Requirement::Set],
    run: set_resolve,
};

fn info(s: &mut Session, _: &Value) -> Result<Value> {
    let counts: serde_json::Map<String, Value> = s.model.element_counts().into_iter().map(|(k, n)| (k.name().to_string(), json!(n))).collect();
    let definitions: serde_json::Map<String, Value> = s.model.definition_counts().into_iter().map(|(k, n)| (k.to_string(), json!(n))).collect();
    Ok(json!({
        "nodes": s.model.nodes().len(),
        "elements": counts,
        "display_units": s.units().label(),
        "own_units": s.model.display_units().is_some(),
        "definitions": definitions,
    }))
}

/// The units a display system shows the common quantities in, for replies.
pub(crate) fn unit_table(d: &DisplaySystem) -> Value {
    let q = [
        Quantity::Length,
        Quantity::Mass,
        Quantity::Time,
        Quantity::Force,
        Quantity::Pressure,
        Quantity::Density,
        Quantity::Energy,
        Quantity::Temperature,
        Quantity::TemperatureDifference,
        Quantity::ThermalExpansion,
        Quantity::Angle,
    ];
    Value::Object(q.iter().map(|q| (q.name().to_string(), json!(d.symbol(*q)))).collect())
}

fn units(s: &mut Session, p: &Value) -> Result<Value> {
    let label = p.get("system").and_then(Value::as_str).unwrap_or_default();
    let base = match label {
        "default" => None,
        _ => Some(Preset::from_label(label).ok_or_else(|| {
            let known: Vec<&str> = Preset::ALL.iter().map(|u| u.label()).collect();
            EngineError::Params(format!("`system` must be one of {} or default", known.join(", ")))
        })?),
    };
    let overrides = p.get("overrides").and_then(Value::as_object);
    if base.is_none() && overrides.is_some_and(|o| !o.is_empty()) {
        return Err(EngineError::invalid("overrides", "need a `system` they change"));
    }
    let mut system = base.map(DisplaySystem::new);
    if let (Some(d), Some(o)) = (system.as_mut(), overrides) {
        for (name, unit) in o {
            let q = Quantity::from_name(name).ok_or_else(|| EngineError::invalid(format!("overrides/{name}"), "is not a quantity"))?;
            let unit = unit.as_str().ok_or_else(|| EngineError::invalid(format!("overrides/{name}"), "must be a unit, such as \"J\""))?;
            *d = d.clone().with_override(q, unit).map_err(|e| EngineError::invalid(format!("overrides/{name}"), e.to_string()))?;
        }
    }
    // A temperature scale of its own (the form's choice): the temperature differences and the
    // per-degree quantities follow it (`DisplaySystem`), unless overridden too.
    if let Some(t) = p.get("temperature").filter(|t| !t.is_null()) {
        let t = t.as_str().filter(|t| ["°C", "K", "°F"].contains(t)).ok_or_else(|| EngineError::invalid("temperature", "must be °C, K or °F"))?;
        if overrides.is_some_and(|o| o.contains_key("temperature")) {
            return Err(EngineError::invalid("temperature", "is given twice (also in overrides)"));
        }
        let d = system.as_mut().ok_or_else(|| EngineError::invalid("temperature", "needs a `system` it changes"))?;
        *d = d.clone().with_override(Quantity::Temperature, t).map_err(|e| EngineError::invalid("temperature", e.to_string()))?;
    }
    s.model.set_display_units(system);
    Ok(json!({"system": s.units().label(), "own_units": s.model.display_units().is_some(), "units": unit_table(s.units())}))
}

fn check(s: &mut Session, _: &Value) -> Result<Value> {
    let mut diagnostics = s.model.check();
    for step in s.model.steps() {
        let Procedure::Fluid { domain, .. } = &step.procedure else { continue };
        // The box's own cells: refinement only adds to them.
        let Some(Ok(cells)) = s.model.fluid_domain(domain).map(|d| d.cells()) else { continue };
        let (cells, most) = (cells.iter().copied().fold(1, u64::saturating_mul), fieldcraft_lbm::Limits::MAX_CELLS);
        if cells > most {
            diagnostics.push(Diagnostic {
                severity: Severity::Warning,
                subject: format!("step `{}`", step.name),
                message: format!(
                    "the domain has {cells} cells, more than the {most} solve.fluid takes unless told otherwise: use a larger `spacing`, or give solve.fluid `max_cells`"
                ),
            });
        }
    }
    if let Some(design) = s.design.as_deref() {
        let surfaces: BTreeSet<_> = s.surfaces.iter().map(|surface| surface.name.as_str()).collect();
        for (set, definition) in s.model.sets() {
            let bodies: BTreeSet<_> = definition
                .geometry
                .iter()
                // An imported surface can supply a body or face, but has no persistent CAD edges or vertices.
                .filter(|reference| matches!(reference.entity, Entity::Edge(_) | Entity::Vertex(_)) || !surfaces.contains(reference.body.as_str()))
                .map(|reference| reference.body.as_str())
                .collect();
            for body in bodies {
                if super::names::missing_partition_cell(design, body) {
                    diagnostics.push(Diagnostic {
                        severity: Severity::Error,
                        subject: format!("set `{set}`"),
                        message: format!("the open CAD design no longer has partition cell `{body}`. Update the set"),
                    });
                }
            }
        }
        for (body, n) in super::replace::stale(&s.model, design) {
            diagnostics.push(Diagnostic {
                severity: Severity::Warning,
                subject: format!("body `{body}`"),
                message: format!(
                    "{n} elements mesh a body the open design no longer has (its partitions changed since it was meshed); mesh.clear removes them"
                ),
            });
        }
    }
    if let Some(why) = s.mesh_outdated() {
        diagnostics.push(Diagnostic { severity: Severity::Warning, subject: "mesh".into(), message: why });
    }
    diagnostics.sort_by_key(|d| d.severity);
    let errors = diagnostics.iter().filter(|d| d.severity == Severity::Error).count();
    let first_error = diagnostics.iter().find(|d| d.severity == Severity::Error).map(ToString::to_string);
    let progress = crate::progress::to_json(&s.progress_given(first_error));
    Ok(json!({
        "ready": errors == 0,
        "errors": errors,
        "warnings": diagnostics.len() - errors,
        "diagnostics": diagnostics,
        "progress": progress,
    }))
}

fn set_resolve(s: &mut Session, p: &Value) -> Result<Value> {
    let r = s.model.resolve_set(name(p)?)?;
    Ok(json!({"nodes": listed(&r.nodes), "elements": listed(&r.elements), "faces": listed(&r.faces)}))
}

#[cfg(test)]
mod temperature_tests {
    use serde_json::json;

    use crate::Session;

    /// A temperature scale of its own carries to ΔT and the per-degree units; numbers typed
    /// after follow it (a 1.8 °F rise is 1 K).
    #[test]
    fn a_temperature_scale_carries_to_differences_and_per_degree_units() {
        let mut s = Session::default();
        let r = s.execute("model.units", &json!({"system": "mm-t-s-N-MPa", "temperature": "°F"})).unwrap();
        assert_eq!(
            (&r["units"]["temperature"], &r["units"]["temperature_difference"], &r["units"]["thermal_expansion"], &r["units"]["pressure"]),
            (&json!("°F"), &json!("°F"), &json!("°F⁻¹"), &json!("MPa")),
            "{r}"
        );
        s.execute("model.material.create", &json!({"name": "Steel", "thermal": {"expansion": 1e-5, "reference_temperature": 68}})).unwrap();
        let t = s.model.material("Steel").unwrap().thermal.unwrap();
        assert_eq!(t.reference_temperature, 293.15);
        assert!((t.expansion.unwrap().axes()[0] - 1.8e-5).abs() < 1e-20, "{t:?}");
        for bad in [
            json!({"system": "mm-t-s-N-MPa", "temperature": "°R"}),
            json!({"system": "mm-t-s-N-MPa", "temperature": "°F", "overrides": {"temperature": "K"}}),
        ] {
            assert!(s.execute("model.units", &bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn check_warns_on_disconnected_part_and_clears_when_tied() {
        let mut s = Session::default();
        s.run_script(&json!([
            {"command": "mesh.node.add", "params": {"label": 1, "xyz": [0, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 2, "xyz": [1, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 3, "xyz": [1, 1, 0]}},
            {"command": "mesh.node.add", "params": {"label": 4, "xyz": [0, 1, 0]}},
            {"command": "mesh.node.add", "params": {"label": 5, "xyz": [0, 0, 1]}},
            {"command": "mesh.node.add", "params": {"label": 6, "xyz": [1, 0, 1]}},
            {"command": "mesh.node.add", "params": {"label": 7, "xyz": [1, 1, 1]}},
            {"command": "mesh.node.add", "params": {"label": 8, "xyz": [0, 1, 1]}},
            {"command": "mesh.node.add", "params": {"label": 9, "xyz": [2, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 10, "xyz": [3, 0, 0]}},
            {"command": "mesh.node.add", "params": {"label": 11, "xyz": [3, 1, 0]}},
            {"command": "mesh.node.add", "params": {"label": 12, "xyz": [2, 1, 0]}},
            {"command": "mesh.node.add", "params": {"label": 13, "xyz": [2, 0, 1]}},
            {"command": "mesh.node.add", "params": {"label": 14, "xyz": [3, 0, 1]}},
            {"command": "mesh.node.add", "params": {"label": 15, "xyz": [3, 1, 1]}},
            {"command": "mesh.node.add", "params": {"label": 16, "xyz": [2, 1, 1]}},
            {"command": "mesh.element.add", "params": {"label": 1, "kind": "hex8", "nodes": [1, 2, 3, 4, 5, 6, 7, 8]}},
            {"command": "mesh.element.add", "params": {"label": 2, "kind": "hex8", "nodes": [9, 10, 11, 12, 13, 14, 15, 16]}},
            {"command": "model.set.create", "params": {"name": "all", "elements": [1, 2]}},
            {"command": "model.set.create", "params": {"name": "part_b", "elements": [2]}},
            {"command": "model.set.create", "params": {"name": "fix", "nodes": [1, 4, 5, 8]}},
            {"command": "model.set.create", "params": {"name": "fa", "faces": [{"element": 1, "face": 4}]}},
            {"command": "model.set.create", "params": {"name": "fb", "faces": [{"element": 2, "face": 6}]}},
            {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
            {"command": "model.section.create", "params": {"name": "Solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
            {"command": "model.boundary_condition.create", "params": {"name": "Clamp", "type": "fixed", "target": {"set": "fix"}}},
            {"command": "model.step.create", "params": {"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": ["Clamp"]}}
        ]))
        .unwrap();
        let r = s.execute("model.check", &json!({})).unwrap();
        let diags = r["diagnostics"].as_array().unwrap();
        assert!(diags.iter().any(|d| d["severity"] == "warning" && d["message"].as_str().unwrap_or("").contains("set `part_b`")), "{r}");
        s.execute("interaction.tie", &json!({"name": "Join", "main": "fa", "secondary": "fb"})).unwrap();
        let after = s.execute("model.check", &json!({})).unwrap();
        let diags = after["diagnostics"].as_array().unwrap();
        assert!(diags.iter().all(|d| !d["message"].as_str().unwrap_or("").contains("not connected to any active boundary condition")), "{after}");
    }
}

#[cfg(test)]
mod fluid_check_tests {
    use serde_json::{Value, json};

    use crate::Session;

    /// A box of fluid is checked for what drives it and lets it out, and for its size, before it
    /// is solved.
    #[test]
    fn the_check_names_what_a_fluid_step_is_missing() {
        let mut s = Session::default();
        for (id, p) in [
            ("model.units", json!({"system": "m-kg-s-N-Pa"})),
            ("model.material.create", json!({"name": "Oil", "density": 1.0, "fluid": {"type": "newtonian", "viscosity": 0.1}})),
            ("model.fluid_domain.create", json!({"name": "Duct", "material": "Oil", "min": [0, 0, 0], "max": [4, 1, 1], "spacing": 0.25})),
            ("model.step.create", json!({"name": "Flow", "procedure": {"type": "fluid", "domain": "Duct", "end_time": 1}})),
        ] {
            s.execute(id, &p).unwrap();
        }
        let said = |s: &mut Session| -> Vec<String> {
            let r = s.execute("model.check", &json!({})).unwrap();
            assert_eq!(r["errors"], 0, "{r}");
            let all = r["diagnostics"].as_array().unwrap();
            all.iter().filter(|d| d["subject"] == "step `Flow`").filter_map(|d| d["message"].as_str().map(str::to_string)).collect()
        };
        let boundary = |s: &mut Session, at: &str, condition: Value| {
            s.execute("model.fluid_domain.boundary", &json!({"domain": "Duct", "at": at, "condition": condition})).unwrap();
        };
        let w = said(&mut s);
        assert!(w.len() == 1 && w[0].contains("nothing moves the fluid"), "{w:?}");
        boundary(&mut s, "x_min", json!({"type": "velocity", "velocity": [0.1, 0, 0]}));
        let w = said(&mut s);
        assert!(w.len() == 1 && w[0].contains("can't leave"), "{w:?}");
        boundary(&mut s, "x_max", json!({"type": "pressure", "pressure": 0}));
        assert_eq!(said(&mut s), Vec::<String>::new());
        // 1024 × 256 × 256 cells.
        let fine = json!({
            "name": "Duct", "material": "Oil", "min": [0, 0, 0], "max": [4, 1, 1], "spacing": 0.00390625,
            "faces": {"x_min": {"type": "velocity", "velocity": [0.1, 0, 0]}, "x_max": {"type": "pressure", "pressure": 0}}
        });
        s.execute("model.fluid_domain.edit", &fine).unwrap();
        let w = said(&mut s);
        assert!(w.len() == 1 && w[0].contains("67108864 cells") && w[0].contains("max_cells"), "{w:?}");
    }
}
