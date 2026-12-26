//! The fixed, independently curated material catalogue. No runtime import or network lookup.

use fieldcraft_model::library::{self, Entry, Property};
use fieldcraft_model::units::Quantity;
use serde_json::{Value, json};

use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const LIST: CommandSpec = CommandSpec {
    id: "model.material.library.list",
    label: "Browse Material Library",
    params: r#"{"family"?: "steel|stainless|cast_iron|aluminium|copper|titanium|glass|polymer|fluid"} — list the fixed cited catalogue, with properties in display units, temperature curves (cited points, linear between them), conditions and unavailable properties. Read-only. Strengths are informational, never selected plasticity or failure criteria."#,
    form: Some(super::forms::MATERIAL_LIBRARY_LIST),
    kind: CommandKind::Model,
    requires: &[],
    run: list,
};

pub const ADD: CommandSpec = CommandSpec {
    id: "model.material.library.add",
    label: "Add Library Material",
    params: r#"{"entry": "EN10025-S235|EN10025-S275|EN10025-S355|EN10025-S460N|EN10083-C45-QT|EN10083-42CrMo4-QT|ASME-SA106-B|ASME-SA516-70|API5L-X52|API5L-X65|ASME-SA387-11-Cl2|ASME-SA387-22-Cl2|EN10088-14301|EN10088-14401|ASME-SA312-TP304|ASME-SA312-TP316L|EN1561-GJL-250|EN1563-GJS-400-15|AA5083-H111|AA6061-T6|AA6063-T6|AA6082-T6|AA7075-T6|AA2024-T3|Cu-ETP-R240|CuZn37-R350|Ti6Al4V-annealed|air|water|SiO2-HPFS-7980|Borosilicate-33|ethylene-glycol-50|FR-4|gap-pad", "name"?: "Steel" (default: entry id), "reference_temperature"?: 20 (default 20 °C; bare numbers in display units, or a value with its unit), "temperature"?: 20 (default 20 °C: where temperature-dependent properties give their constants)} — create an isotropic material (a Newtonian fluid for air) from cited properties, refusing duplicate names. Temperature curves are saved with the material: heat transfer follows its conductivity, specific heat and density curves, a fluid step with heat its viscosity curve; other solvers use the constants taken at `temperature`, with a warning when it lies outside a curve (the end value is taken). The stress-free temperature is your modelling choice. Missing data stays absent; strength data is reported but never applied as plasticity/damage/failure criteria."#,
    form: Some(super::forms::MATERIAL_LIBRARY),
    kind: CommandKind::Model,
    requires: &[],
    run: add,
};

fn parameters<'a>(p: &'a Value, allowed: &[&str]) -> Result<&'a serde_json::Map<String, Value>> {
    let obj = p.as_object().ok_or_else(|| EngineError::Params("material library parameters must be an object".into()))?;
    if obj.keys().any(|k| !allowed.contains(&k.as_str())) {
        return Err(EngineError::Params("unknown material library parameter; use the command's documented fields".into()));
    }
    Ok(obj)
}

fn text<'a>(p: &'a serde_json::Map<String, Value>, key: &str) -> Result<Option<&'a str>> {
    p.get(key)
        .map(|v| {
            v.as_str()
                .filter(|s| !s.is_empty() && s.len() <= 64)
                .ok_or_else(|| EngineError::invalid(key, "must be a nonempty string of at most 64 bytes"))
        })
        .transpose()
}

fn report(s: &Session, e: &Entry) -> Result<Value> {
    let (applied, information): (Vec<_>, Vec<_>) = e.report(s.units())?.into_iter().partition(|v| v.property.applied());
    // A fluid has no elastic constants, expansion or strengths to miss; a solid no viscosity.
    let relevant = |p: &Property| {
        if e.is_fluid() {
            matches!(p, Property::Density | Property::Conductivity | Property::SpecificHeat | Property::Viscosity)
        } else {
            // Only a laminate has a conductivity of its own through its thickness.
            !matches!(p, Property::Viscosity | Property::ThroughConductivity)
        }
    };
    let unavailable: Vec<_> =
        Property::ALL.into_iter().filter(relevant).filter(|p| !e.properties.contains_key(p) && !e.curves.contains_key(p)).collect();
    Ok(json!({
        "id": e.id, "name": e.name, "family": e.family, "designation": e.designation,
        "display_units": s.units().label(), "values": applied, "curves": e.report_curves(s.units())?,
        "not_applied": information, "unavailable": unavailable,
        "limits": "Isotropic properties (a `through_conductivity` is along the material's axis 3, `conductivity` then along axes 1 and 2) within each source's stated conditions; curves are linear between their points and held at their end values outside them. Strengths are informational; no plasticity, damage, safety factor or failure criterion is selected. Missing properties must be supplied before analyses that need them."
    }))
}

fn list(s: &mut Session, p: &Value) -> Result<Value> {
    let p = parameters(p, &["family"])?;
    let family = text(p, "family")?;
    if family.is_some_and(|f| !library::FAMILIES.iter().any(|(id, _)| *id == f)) {
        return Err(EngineError::invalid("family", "choose steel, stainless, cast_iron, aluminium, copper, titanium, glass, polymer or fluid"));
    }
    let entries = library::entries()?.iter().filter(|e| family.is_none_or(|f| e.family == f)).map(|e| report(s, e)).collect::<Result<Vec<_>>>()?;
    Ok(json!({"count": entries.len(), "entries": entries}))
}

fn add(s: &mut Session, p: &Value) -> Result<Value> {
    let p = parameters(p, &["entry", "name", "reference_temperature", "temperature"])?;
    let id = text(p, "entry")?.ok_or_else(|| EngineError::param("entry", crate::schema::ProblemKind::Required))?;
    let entry = library::entry(id)?;
    let name = if p.get("name").and_then(Value::as_str) == Some("") { &entry.id } else { text(p, "name")?.unwrap_or(&entry.id) };
    let temperature = |key: &str| match p.get(key) {
        Some(v) => v.as_f64().filter(|v| v.is_finite()).ok_or_else(|| EngineError::invalid(key, "must be a finite temperature")),
        None => Ok(library::DEFAULT_TEMPERATURE),
    };
    let (reference, at) = (temperature("reference_temperature")?, temperature("temperature")?);
    let material = entry.material(reference, at)?;
    let shown = |t: f64| s.units().express(Quantity::Temperature, t).map_err(|e| EngineError::Params(e.to_string()));
    let mut reply = report(s, entry)?;
    reply["name"] = json!(name);
    reply["material_si"] = json!(material);
    reply["reference_temperature"] = json!({
        "value": shown(reference)?,
        "unit": s.units().symbol(Quantity::Temperature),
        "basis": "user modelling choice: temperature of zero thermal strain; default 20 degrees Celsius",
        "applied": material.thermal.as_ref().is_some_and(|t| t.expansion.is_some())
    });
    reply["temperature"] = json!({
        "value": shown(at)?,
        "unit": s.units().symbol(Quantity::Temperature),
        "basis": "user modelling choice: the temperature the constants of temperature-dependent properties are taken at; default 20 degrees Celsius",
        "applied": !entry.curves.is_empty()
    });
    let outside = entry.outside(at);
    if !outside.is_empty() {
        reply["warnings"] = json!([format!(
            "{} lies outside the {} curve(s) of {}: their end values were taken as the constants, an extrapolation the source does not cover",
            Quantity::Temperature.format(at, s.units()).map_err(|e| EngineError::Params(e.to_string()))?,
            outside.iter().map(|p| p.name()).collect::<Vec<_>>().join(", "),
            entry.id
        )]);
    }
    s.model.add_material(name, material)?;
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_model::units::{DisplaySystem, Preset};

    #[test]
    fn list_is_read_only_and_filters_cited_conditions() {
        let mut s = Session::default();
        let before = s.revision();
        let all = s.execute(LIST.id, &json!({})).unwrap();
        assert_eq!(all["count"], 34);
        let steel = s.execute(LIST.id, &json!({"family": "steel"})).unwrap();
        assert_eq!(steel["count"], 12);
        let stainless = s.execute(LIST.id, &json!({"family": "stainless"})).unwrap();
        assert_eq!(stainless["count"], 4);
        let cast_iron = s.execute(LIST.id, &json!({"family": "cast_iron"})).unwrap();
        assert_eq!(cast_iron["count"], 2);
        let copper = s.execute(LIST.id, &json!({"family": "copper"})).unwrap();
        assert_eq!(copper["count"], 2);
        let aluminium = s.execute(LIST.id, &json!({"family": "aluminium"})).unwrap();
        assert_eq!(aluminium["count"], 6);
        assert_eq!(s.revision(), before);
        for e in aluminium["entries"].as_array().unwrap() {
            assert_eq!(e["family"], "aluminium");
            assert!(e["designation"]["condition"].as_str().unwrap().len() > 20);
            for value in e["values"].as_array().unwrap() {
                let source = &value["source"];
                for key in ["document", "edition", "location"] {
                    assert!(!source[key].as_str().unwrap().is_empty());
                }
                if let Some(page) = source.get("page") {
                    assert!(!page.as_str().unwrap().is_empty());
                }
                if let Some(url) = source.get("url") {
                    assert!(url.as_str().unwrap().starts_with("https://"));
                }
            }
        }
    }

    #[test]
    fn every_entry_is_the_same_si_material_in_all_presets_and_temperature_scales() {
        for preset in Preset::ALL {
            for temperature in ["K", "degC", "degF"] {
                let mut s = Session {
                    default_units: DisplaySystem::new(preset).with_override(Quantity::Temperature, temperature).unwrap(),
                    ..Session::default()
                };
                for &(id, _) in library::CHOICES {
                    let reply = s.execute(ADD.id, &json!({"entry": id, "reference_temperature": "68 degF"})).unwrap();
                    let material = s.model.material(id).unwrap();
                    assert_eq!(*material, library::entry(id).unwrap().material(293.15, 293.15).unwrap());
                    assert!(material.plastic.is_none() && material.damage.is_none() && material.erosion.is_none());
                    assert_eq!(reply["name"], id);
                    assert_eq!(reply["material_si"], json!(material));
                    for value in reply["values"].as_array().unwrap() {
                        let property: Property = serde_json::from_value(value["property"].clone()).unwrap();
                        let shown = value["value"].as_f64().unwrap();
                        let si = s.units().to_si(property.quantity(), shown).unwrap();
                        let expected = library::entry(id).unwrap().properties[&property].value;
                        assert!((si - expected).abs() < 1e-12 * expected.abs());
                    }
                }
            }
        }
    }

    #[test]
    fn default_reference_and_optional_data_are_honest_and_failures_atomic() {
        let mut s = Session::default();
        let r = s.execute(ADD.id, &json!({"entry": "AA2024-T3", "name": "Skin"})).unwrap();
        assert!(r["unavailable"].as_array().unwrap().contains(&json!("conductivity")));
        assert_eq!(s.model.material("Skin").unwrap().thermal, None);
        s.execute(ADD.id, &json!({"entry": "EN10025-S355"})).unwrap();
        assert_eq!(s.model.material("EN10025-S355").unwrap().thermal.unwrap().reference_temperature, 293.15);
        let before = s.model.clone();
        for bad in [
            json!({"entry": "AA2024-T3", "name": "Skin"}),
            json!({"entry": "no-such-entry"}),
            json!({"entry": 3}),
            json!({"entry": null}),
            json!({"entry": "x".repeat(100_000)}),
            json!({"entry": "AA2024-T3", "name": "invalid name"}),
            json!({"entry": "AA2024-T3", "name": "x".repeat(100_000)}),
            json!({"entry": "AA2024-T3", "reference_temperature": "-1 K"}),
            json!({"entry": "AA2024-T3", "density": 1}),
            json!([]),
        ] {
            assert!(s.execute(ADD.id, &bad).is_err());
            assert_eq!(s.model, before);
        }
        for bad in [json!({"family": []}), json!({"family": "x".repeat(100_000)}), json!({"family": "plastic"})] {
            assert!(s.execute(LIST.id, &bad).is_err());
            assert_eq!(s.model, before);
        }
    }

    #[test]
    fn cast_iron_reports_out_of_range_curve_warning_and_absent_properties() {
        let mut s = Session::default();
        let gjl = s.execute(ADD.id, &json!({"entry": "EN1561-GJL-250"})).unwrap();
        let warning = gjl["warnings"][0].as_str().unwrap();
        assert!(warning.contains("outside") && warning.contains("conductivity") && warning.contains("EN1561-GJL-250"), "{warning}");
        assert!(gjl["unavailable"].as_array().unwrap().contains(&json!("yield")));
        let mat = s.model.material("EN1561-GJL-250").unwrap();
        assert_eq!(mat.thermal.unwrap().conductivity.unwrap().axes()[0], 48.5);

        let gjs = s.execute(ADD.id, &json!({"entry": "EN1563-GJS-400-15"})).unwrap();
        assert!(gjs.get("warnings").is_none(), "{gjs}");
        assert!(gjs["unavailable"].as_array().unwrap().contains(&json!("conductivity")));
    }

    #[test]
    fn fluids_carry_their_cited_curves_and_warn_outside_them() {
        let mut s = Session::default();
        let r = s.execute(ADD.id, &json!({"entry": "air", "temperature": "30 degC"})).unwrap();
        assert!(r.get("warnings").is_none(), "{r}");
        assert_eq!(r["unavailable"], json!([]));
        let air = s.model.material("air").unwrap();
        let mu = air.fluid.unwrap().newtonian().unwrap();
        // 303.15 K, between the 300 K and 310 K points of the Standard's eq. (51).
        let sutherland = |t: f64| 1.458e-6 * t.powf(1.5) / (t + 110.4);
        let expected = sutherland(300.0) + (303.15 - 300.0) / 10.0 * (sutherland(310.0) - sutherland(300.0));
        assert!((mu - expected).abs() < 1e-15, "{mu}");
        assert_eq!(air.temperature_dependent.as_ref().unwrap().viscosity.as_ref().unwrap().0.len(), 21);
        let curves = r["curves"].as_array().unwrap();
        assert_eq!(curves.len(), 3);
        assert!(curves.iter().all(|c| c["source"]["document"].as_str().unwrap().contains("Standard Atmosphere")));
        // The default display system shows °C: the first point at 200 K is −73.15 °C.
        assert!((curves[0]["points"][0][0].as_f64().unwrap() + 73.15).abs() < 1e-9, "{}", curves[0]);

        let r = s.execute(ADD.id, &json!({"entry": "air", "name": "Hot_air", "temperature": "500 K"})).unwrap();
        let warning = r["warnings"][0].as_str().unwrap();
        assert!(warning.contains("outside") && warning.contains("viscosity") && warning.contains("air"), "{warning}");
        let air = s.model.material("Hot_air").unwrap();
        assert_eq!(air.density, Some(library::entry("air").unwrap().curves[&Property::Density].points.0.last().unwrap()[1]));
        assert!(air.elastic.is_none());
        let fluids = s.execute(LIST.id, &json!({"family": "fluid"})).unwrap();
        assert_eq!(fluids["count"], 3);
        let before = s.model.clone();
        for bad in [json!({"entry": "air", "name": "A2", "temperature": "-1 K"}), json!({"entry": "air", "name": "A3", "temperature": "hot"})] {
            assert!(s.execute(ADD.id, &bad).is_err());
            assert_eq!(s.model, before);
        }
    }

    /// Natural convection between a warm and a cool wall (Ra near 1000) with the library's air agrees with the Standard's
    /// values for it at the mean temperature typed by hand (#838).
    #[test]
    fn natural_convection_agrees_in_library_air_and_typed_air() {
        // The numbers of a reply, over `from`: temperatures over the cold wall's, since absolute ones would hide a difference.
        let numbers = |v: &Value, from: f64| -> Vec<f64> {
            fn walk(v: &Value, out: &mut Vec<f64>) {
                match v {
                    Value::Number(n) => out.extend(n.as_f64()),
                    Value::Array(a) => a.iter().for_each(|v| walk(v, out)),
                    Value::Object(o) => o.values().for_each(|v| walk(v, out)),
                    _ => {}
                }
            }
            let mut out = Vec::new();
            walk(v, &mut out);
            out.iter().map(|v| v - from).collect()
        };
        let run = |air: Value| {
            let mut s = Session::default();
            s.execute("model.units", &json!({"system": "m-kg-s-N-Pa", "temperature": "K"})).unwrap();
            s.execute(air["command"].as_str().unwrap(), &air["params"]).unwrap();
            let thermal = json!({
                "initial_temperature": 300, "gravity": [0, -9.81, 0], "expansion": 1.0 / 300.0,
                "faces": {"x_min": {"type": "temperature", "value": 305}, "x_max": {"type": "temperature", "value": 295}},
            });
            let periodic = json!({"type": "periodic"});
            let cavity = json!({
                "name": "Cavity", "material": "Air", "min": [0, 0, 0], "max": [0.0104, 0.0104, 0.00065], "spacing": 0.00065,
                "faces": {"z_min": periodic, "z_max": periodic}, "thermal": thermal,
            });
            s.execute("model.fluid_domain.create", &cavity).unwrap();
            let procedure = json!({"type": "fluid", "domain": "Cavity", "time_step": 5e-4, "steps": 2000, "frames": 1});
            s.execute("model.step.create", &json!({"name": "Run", "procedure": procedure})).unwrap();
            let reply = s.execute("solve.fluid", &json!({})).unwrap();
            ["heat", "max_speed", "temperature"].map(|k| numbers(&reply[k], if k == "temperature" { 295.0 } else { 0.0 }))
        };
        let library = run(json!({"command": ADD.id, "params": {"entry": "air", "name": "Air", "temperature": 300}}));
        // The Standard's equations (42), (51) and (53) and its perfect-gas specific heat, at 300 K.
        let t: f64 = 300.0;
        let viscosity = |t: f64| 1.458e-6 * t.powf(1.5) / (t + 110.4);
        let conductivity = 2.64638e-3 * t.powf(1.5) / (t + 245.4 * 10f64.powf(-12.0 / t));
        let typed = run(json!({"command": "model.material.create", "params": {
            "name": "Air",
            "density": 101_325.0 * 28.9644 / (8314.32 * t),
            "fluid": {"type": "newtonian", "viscosity": viscosity(t)},
            "thermal": {"conductivity": conductivity, "specific_heat": 1.4 / 0.4 * 8314.32 / 28.9644},
        }}));
        // The library's viscosity follows its curve cell by cell, typed air's is constant: they differ by at most this share.
        let share = viscosity(305.0) / viscosity(t) - 1.0;
        for (a, b) in library.iter().zip(&typed) {
            assert!(!a.is_empty() && a.len() == b.len(), "{a:?} {b:?}");
            let size = a.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            assert!(size > 0.0 && a.iter().zip(b).all(|(a, b)| (a - b).abs() <= share * size), "{a:?} {b:?}");
        }
    }

    /// The oracle's Kirchhoff slab, its hot end raised past the steel curves' 1200 °C: the heat
    /// solve warns, with the temperatures in the display units.
    #[test]
    fn a_heat_solve_past_a_curve_warns_in_display_units() {
        let mut recipe: Value = serde_json::from_str(include_str!("../../../../tests/oracle/kirchhoff-slab-steel/recipe.json")).unwrap();
        let steps = recipe.as_array_mut().unwrap();
        let hot = steps.iter_mut().find(|c| c["params"]["name"] == "hot" && c["command"] == "model.boundary_condition.create").unwrap();
        hot["params"]["value"] = json!(1500.0);
        steps.pop(); // Build the model once, then solve in each display system and thread count.
        let mut s = Session::default();
        s.run_script(&recipe).unwrap();
        for (unit, range) in
            [("°C", "conductivity (20 °C to 1200 °C)"), ("°F", "conductivity (68 °F to 2192 °F)"), ("K", "conductivity (293.15 K to 1473.15 K)")]
        {
            s.execute("model.units", &json!({"system": "mm-t-s-N-MPa", "temperature": unit})).unwrap();
            let mut previous = None;
            for threads in [1, 2] {
                let reply = s.execute("solve.heat", &json!({"threads": threads})).unwrap();
                let warnings = reply["warnings"].as_array().unwrap();
                let w = warnings.iter().filter_map(Value::as_str).find(|w| w.contains("outside")).unwrap();
                assert!(w.contains(range), "{unit}, {threads} threads: {w}");
                if let Some(previous) = &previous {
                    assert_eq!(w, previous);
                }
                previous = Some(w.to_string());
            }
        }
    }

    #[test]
    fn library_steel_preserves_the_cantilever_solution() {
        let original = crate::sample::cantilever_mesh();
        let mut baseline = Session::default();
        baseline.run_script(&original).unwrap();
        let expected = baseline.execute("solve.static", &json!({})).unwrap();
        let mut replacement = original;
        let steps = replacement.as_array_mut().unwrap();
        let steel = steps.iter_mut().find(|s| s["command"] == "model.material.create").unwrap();
        *steel = json!({"command": ADD.id, "params": {"entry": "EN10025-S355", "name": "Steel"}});
        let mut s = Session::default();
        s.run_script(&replacement).unwrap();
        let actual = s.execute("solve.static", &json!({})).unwrap();
        assert_eq!(actual["max_displacement"], expected["max_displacement"]);
        assert!(s.model.check().iter().all(|d| d.severity != fieldcraft_model::Severity::Warning));
    }

    #[test]
    fn cited_stainless_conductivity_gives_the_linear_temperature_patch() {
        let recipe: Value = serde_json::from_str(include_str!("../../../../docs/recipes/material-library-conduction.json")).unwrap();
        let mut s = Session::default();
        s.run_script(&recipe).unwrap();
        let probe = s.execute("solve.probe", &json!({"step": "Heat", "at": [[0.01, 0.01, 0.06]]})).unwrap();
        let node = &probe["nodes"][0];
        assert!((node["temperature"].as_f64().unwrap() - 298.15).abs() < 1e-10, "{probe}");
        assert!((node["heat_flux"][2].as_f64().unwrap() + 1250.0).abs() < 1e-8, "{probe}");
        let cold = s.execute("solve.probe", &json!({"step": "Heat", "set": "Cold"})).unwrap();
        let hot = s.execute("solve.probe", &json!({"step": "Heat", "set": "Hot"})).unwrap();
        let sum = |v: &Value| v["nodes"].as_array().unwrap().iter().map(|n| n["reaction"].as_f64().unwrap()).sum::<f64>();
        assert!((sum(&cold).abs() - 0.75).abs() < 1e-10, "{cold}");
        assert!((sum(&cold) + sum(&hot)).abs() < 1e-10);
    }

    #[test]
    fn asme_and_api_steels_add_with_minimum_strengths_and_absent_thermal_curves() {
        let mut s = Session::default();
        for id in ["ASME-SA516-70", "ASME-SA312-TP316L"] {
            let reply = s.execute(ADD.id, &json!({"entry": id})).unwrap();
            assert!(reply.get("warnings").is_none(), "{reply}");
            assert_eq!(reply["curves"], json!([]));
            let unavailable = reply["unavailable"].as_array().unwrap();
            assert!(unavailable.contains(&json!("conductivity")));
            assert!(unavailable.contains(&json!("specific_heat")));
            let info = reply["not_applied"].as_array().unwrap();
            assert!(info.iter().any(|v| v["property"] == "yield" && v["basis"] == "minimum"));
            assert!(info.iter().any(|v| v["property"] == "tensile" && v["basis"] == "minimum"));

            let mat = s.model.material(id).unwrap();
            assert!(mat.temperature_dependent.is_none());
            assert!(mat.plastic.is_none());
            let thermal = mat.thermal.unwrap();
            assert!(thermal.expansion.is_some());
            assert!(thermal.conductivity.is_none());
            assert!(thermal.specific_heat.is_none());
        }
    }
}
