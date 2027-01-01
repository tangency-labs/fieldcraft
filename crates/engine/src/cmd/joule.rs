//! `results.joule_heating`: the steady current of a step's `joule_heating` loads, the heat it
//! leaves and how well that heat matches the terminals' power ([`fieldcraft_solver::joule`]).
//!
//! It solves the current from the model as it is now, not from a stored result, so an answer never
//! outlives a changed terminal, conductivity or mesh.

use std::collections::BTreeMap;

use fieldcraft_solver::{ElementCurrent, JouleHeating, joule_heating_solved};
use serde_json::{Value, json};

use super::solve::{limits, threads, warnings_with, with_threads};
use super::{labels, opt};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// The most nodes or elements one call reads.
const MAX_PROBED: usize = 1000;

pub const JOULE_HEATING: CommandSpec = CommandSpec {
    id: "results.joule_heating",
    label: "Joule Heating",
    params: r#"{"step"?: "Heat", "load"?: "busbar", "nodes"?: [12], "elements"?: [40]} — the steady electric current of a heat transfer or coupled step's joule_heating loads, solved from the model as it is now (the step need not be solved). `step` is the only heat transfer or coupled step when empty, `load` one of its loads (all when empty). Replies {step, units, warnings (the heat solve of a thermoelectric conductor), loads}; per load the conductor's `set`, `nodes` and `elements` counts and `materials` with their `conductivity` and `seebeck_coefficient` (null without one), per terminal its `set`, `faces`, `potential`, `current` (amperes, positive into the conductor) and `power`, the `resistance` (ohms; null unless the terminals are at exactly two potentials, and for a thermoelectric conductor), the `loss` that heats the conductor, the `converted_power` (spent moving heat from cold to hot, negative where heat flow generates it; 0 without a Seebeck coefficient), the `terminal_power` their sum is checked against with the `relative_difference`, a thermoelectric conductor's `min_temperature` and `max_temperature` (null otherwise; its current follows the temperatures, so the step's heat is solved too), the `current_imbalance` (the terminals' currents summed), and `max_heat_density` and `max_current_density` ({value, element, xyz}). `nodes` (up to 1000) adds `node_values` [{node, potential}]; `elements` (up to 1000) adds `element_values` [{element, points: [{xyz, electric_field (V/m), current_density, heat_density}]}] at the integration points; a label outside the conductor is refused. A query: not journalled"#,
    form: Some(super::forms::RESULTS_JOULE_HEATING),
    kind: CommandKind::Session,
    requires: &[Requirement::Load, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run,
};

/// The units of the values no display system converts.
pub(crate) const OWN_UNITS: [(&str, &str); 3] = [("current", "A"), ("resistance", "Ω"), ("electric_field", "V/m")];

fn magnitude(v: [f64; 3]) -> f64 {
    // Not the root of the squares: those can overflow, or vanish, where the magnitude does not.
    libm::hypot(libm::hypot(v[0], v[1]), v[2])
}

/// The largest `value` over the integration points, with its element and place.
fn largest(elements: &[ElementCurrent], value: impl Fn(&ElementCurrent, [f64; 3]) -> f64) -> Value {
    let mut best: Option<(f64, u32, [f64; 3])> = None;
    for e in elements {
        for p in &e.points {
            let v = value(e, p.flux);
            if v.is_finite() && best.is_none_or(|(b, ..)| v > b) {
                best = Some((v, e.label, p.xyz));
            }
        }
    }
    best.map_or(Value::Null, |(value, element, xyz)| json!({"value": value, "element": element, "xyz": xyz}))
}

/// ΔV² / P when the terminals are at exactly two potentials, Ω. A thermoelectric conductor's current
/// is not proportional to the potentials, so it has none.
fn resistance(r: &JouleHeating) -> Option<f64> {
    if r.temperatures.is_some() {
        return None;
    }
    let first = r.terminals.first()?.potential;
    let other = r.terminals.iter().map(|t| t.potential).find(|v| *v != first)?;
    let two = r.terminals.iter().all(|t| t.potential == first || t.potential == other);
    let drop = other - first;
    two.then(|| drop * (drop / r.terminal_power())).filter(|v| v.is_finite())
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    // A form's picker left blank sends an empty name.
    let named = |key: &str| Ok::<_, EngineError>(opt::<Option<String>>(p, key)?.flatten().filter(|n| !n.is_empty()));
    let (step, load) = (named("step")?, named("load")?);
    let asked = |key: &str| if p.get(key).is_none_or(Value::is_null) { Ok(Vec::new()) } else { labels(p, key, MAX_PROBED) };
    let (nodes, elements) = (asked("nodes")?, asked("elements")?);

    let model = &s.model;
    let step = model.select_step(step.as_deref(), |p| p.is_thermal(), "heat transfer")?.name.clone();
    let (solved, warnings, ranges) = with_threads(threads(s, p)?, || joule_heating_solved(model, Some(&step), load.as_deref(), &limits))?;
    if let Some(name) = &load
        && solved.is_empty()
    {
        return Err(EngineError::invalid("load", format!("`{name}` is not a joule_heating load of step `{step}`")));
    }
    for n in &nodes {
        if !solved.iter().any(|r| r.nodes.binary_search(n).is_ok()) {
            return Err(EngineError::invalid("nodes", format!("node {n} is not on the conductor")));
        }
    }
    let element = |r: &JouleHeating, label: u32| r.elements.binary_search_by_key(&label, |e| e.label).ok();
    for e in &elements {
        if !solved.iter().any(|r| element(r, *e).is_some()) {
            return Err(EngineError::invalid("elements", format!("element {e} is not in the conductor")));
        }
    }

    let sets = model.resolve()?;
    let mut loads = Vec::with_capacity(solved.len());
    for r in &solved {
        let mut materials = BTreeMap::new();
        for section in model.sections().values() {
            let members = sets.sets.get(&section.set).map(|s| s.elements.as_slice()).unwrap_or_default();
            if members.iter().any(|l| element(r, *l).is_some()) {
                materials
                    .insert(section.material.as_str(), model.material(&section.material).map(|m| (m.electrical_conductivity, m.seebeck_coefficient)));
            }
        }
        let mut reply = json!({
            "load": r.load,
            "set": r.set,
            "nodes": r.nodes.len(),
            "elements": r.elements.len(),
            "materials": materials.iter().map(|(name, m)| json!({
                "material": name,
                "conductivity": m.and_then(|(sigma, _)| sigma),
                "seebeck_coefficient": m.and_then(|(_, seebeck)| seebeck),
            })).collect::<Vec<_>>(),
            "terminals": r.terminals.iter().map(|t| json!({
                "set": t.set,
                "faces": sets.sets.get(&t.set).map(|s| s.faces.len()),
                "potential": t.potential,
                "current": t.current,
                "power": t.power(),
            })).collect::<Vec<_>>(),
            "resistance": resistance(r),
            "loss": r.loss,
            "converted_power": r.converted,
            "terminal_power": r.terminal_power(),
            "relative_difference": Some(r.difference()).filter(|d| d.is_finite()),
            "min_temperature": r.temperatures.map(|t| t[0]),
            "max_temperature": r.temperatures.map(|t| t[1]),
            "current_imbalance": r.imbalance(),
            "max_heat_density": largest(&r.elements, |e, j| e.heat_density(j)),
            "max_current_density": largest(&r.elements, |_, j| magnitude(j)),
        });
        if !nodes.is_empty() {
            let at = |n: &u32| r.nodes.binary_search(n).ok().and_then(|i| r.potential.get(i)).map(|v| json!({"node": n, "potential": v}));
            reply["node_values"] = nodes.iter().filter_map(at).collect();
        }
        if !elements.is_empty() {
            let at = |l: &u32| {
                let e = r.elements.get(element(r, *l)?)?;
                let points: Vec<Value> = e
                    .points
                    .iter()
                    .zip(&e.field)
                    .map(|(p, field)| {
                        json!({"xyz": p.xyz, "electric_field": field, "current_density": p.flux, "heat_density": e.heat_density(p.flux)})
                    })
                    .collect();
                Some(json!({"element": l, "points": points}))
            };
            reply["element_values"] = elements.iter().filter_map(at).collect();
        }
        loads.push(reply);
    }
    // What has no display unit to follow stays in SI, named here.
    let warnings = warnings_with(&warnings, &ranges, s.units(), "the step's heat conduction: ");
    Ok(
        json!({"step": step, "units": Value::Object(OWN_UNITS.iter().map(|(key, unit)| ((*key).to_string(), json!(unit))).collect()), "warnings": warnings, "loads": loads}),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The bar 0.1 m × 1 cm × 1 cm of σ = 10⁵ S/m with 0.1 V along it, its ends at 300 K, in the
    /// display units `system`, in which a metre is `m`.
    fn bar(system: &str, m: f64) -> Session {
        let mut s = Session::default();
        let (l, w) = (0.1 * m, 0.01 * m);
        let corners = json!([[0, 0, 0], [l, 0, 0], [l, w, 0], [0, w, 0], [0, 0, w], [l, 0, w], [l, w, w], [0, w, w]]);
        for (command, p) in [
            ("model.units", json!({"system": system})),
            ("mesh.block", json!({"body": "B", "kind": "hex8", "corners": corners, "divisions": [4, 1, 1]})),
        ] {
            s.execute(command, &p).unwrap();
        }
        let all: Vec<u32> = s.model.elements().keys().copied().collect();
        let end = |x: f64| -> Vec<Value> {
            let mut faces = Vec::new();
            for (label, e) in s.model.elements() {
                for face in 1..=e.kind.faces().len() {
                    let f = fieldcraft_model::ElementFace { element: *label, face: face as u8 };
                    if s.model.face_nodes(f).unwrap().iter().all(|n| (s.model.node(*n).unwrap().xyz[0] - x).abs() < 1e-9) {
                        faces.push(json!({"element": label, "face": face}));
                    }
                }
            }
            faces
        };
        let (left, right) = (end(0.0), end(0.1));
        assert_eq!((left.len(), right.len()), (1, 1));
        for (command, p) in [
            ("model.set.create", json!({"name": "all", "elements": all})),
            ("model.set.create", json!({"name": "left", "faces": left})),
            ("model.set.create", json!({"name": "right", "faces": right})),
            (
                "model.material.create",
                json!({"name": "Alloy", "electrical_conductivity": "1e5 S/m",
                    "elastic": {"type": "isotropic", "young": "200 GPa", "poisson": 0.3}, "thermal": {"conductivity": "50 W/(m·K)"}}),
            ),
            ("model.section.create", json!({"name": "S", "set": "all", "material": "Alloy", "kind": {"type": "solid"}})),
            ("model.boundary_condition.create", json!({"name": "ends", "type": "temperature", "target": {"set": "left"}, "value": "300 K"})),
            ("model.load.create", busbar("100 mV")),
            (
                "model.step.create",
                json!({"name": "Heat", "procedure": {"type": "heat_transfer"}, "boundary_conditions": ["ends"], "loads": ["busbar"]}),
            ),
        ] {
            s.execute(command, &p).unwrap();
        }
        s
    }

    fn busbar(left: &str) -> Value {
        json!({"name": "busbar", "type": "joule_heating", "set": "all",
            "terminals": [{"set": "left", "potential": left}, {"set": "right", "potential": 0}]})
    }

    fn close(v: &Value, b: f64) -> bool {
        v.as_f64().is_some_and(|a| (a - b).abs() <= 1e-9 * b.abs())
    }

    /// 0.1 V, 0.01 Ω, 10 A, 1 W and 10⁵ W/m³, in SI and in mm, t and s (where a watt is 1000).
    #[test]
    fn the_bar_reports_its_current_loss_and_check() {
        for (system, m, watt) in [("m-kg-s-N-Pa", 1.0, 1.0), ("mm-t-s-N-MPa", 1000.0, 1000.0)] {
            let mut s = bar(system, m);
            let (journal, node, label) = (s.journal.len(), *s.model.nodes().keys().next().unwrap(), *s.model.elements().keys().next().unwrap());
            let r = s.execute("results.joule_heating", &json!({"nodes": [node], "elements": [label]})).unwrap();
            assert_eq!((&r["step"], r["loads"].as_array().unwrap().len(), s.journal.len()), (&json!("Heat"), 1, journal), "{r}");
            let l = &r["loads"][0];
            assert!(close(&l["resistance"], 0.01) && close(&l["loss"], watt) && close(&l["terminal_power"], watt), "{system}: {l}");
            assert!(l["relative_difference"].as_f64().unwrap() < 1e-9 && l["current_imbalance"].as_f64().unwrap().abs() < 1e-8, "{l}");
            let t = &l["terminals"][0];
            assert!(t["faces"] == json!(1) && close(&t["potential"], 0.1) && close(&t["current"], 10.0) && close(&t["power"], watt), "{t}");
            assert!(l["materials"][0]["material"] == json!("Alloy") && close(&l["materials"][0]["conductivity"], 1e5), "{l}");
            let density = 1e5 * watt / m.powi(3);
            assert!(close(&l["max_heat_density"]["value"], density) && close(&l["max_current_density"]["value"], 1e5), "{system}: {l}");
            assert!(l["node_values"][0]["node"] == json!(node) && l["node_values"][0]["potential"].is_number(), "{l}");
            let point = &l["element_values"][0]["points"][0];
            assert!(close(&point["electric_field"][0], 1.0) && close(&point["current_density"][0], 1e5), "{point}");
            assert!(close(&point["heat_density"], density) && point["xyz"][0].as_f64().unwrap() > 1e-3 * m, "{system}: {point}");
            // What the heat step receives is the same heat.
            let heat = s.execute("solve.heat", &json!({})).unwrap();
            let flow = &heat["heat_flows"]["loads"][0];
            assert!(flow["type"] == json!("joule_heating") && close(&flow["heat"], watt), "{system}: {heat}");
        }
    }

    /// The Peltier cooler at its best current: the bar of S = 200 µV/K and k = 1.5 W/(m·K) with its left
    /// end held at 300 K and S · 300 K = 60 mV across it cools its free end to T = (√(1 + 2 Z T_h) − 1)/Z,
    /// Z = S²σ/k (Goldsmid 2016, ch. 2, with no heat drawn).
    #[test]
    fn a_peltier_cooler_replies_its_power_and_temperatures() {
        let mut s = bar("m-kg-s-N-Pa", 1.0);
        let alloy = |seebeck: Value| {
            json!({"name": "Alloy", "electrical_conductivity": 1e5, "seebeck_coefficient": seebeck,
                "elastic": {"type": "isotropic", "young": 2e11, "poisson": 0.3}, "thermal": {"conductivity": 1.5}})
        };
        s.execute("model.material.edit", &alloy(json!("200 µV/K"))).unwrap();
        // The heat follows the current, from the free right end to the held left one.
        s.execute(
            "model.load.edit",
            &json!({"name": "busbar", "type": "joule_heating", "set": "all",
            "terminals": [{"set": "left", "potential": 0}, {"set": "right", "potential": "60 mV"}]}),
        )
        .unwrap();
        let r = s.execute("results.joule_heating", &json!({})).unwrap();
        let l = &r["loads"][0];
        let z = 2e-4 * 2e-4 * 1e5 / 1.5;
        let cold = ((1.0 + 2.0 * z * 300.0_f64).sqrt() - 1.0) / z;
        let near = |v: &Value, b: f64| v.as_f64().is_some_and(|a| (a - b).abs() <= 1e-6 * b.abs());
        assert!(near(&l["min_temperature"], cold) && near(&l["max_temperature"], 300.0), "{l}");
        // I = S T_c / R with R = 0.01 Ω.
        let current = 2e-4 * cold / 0.01;
        assert!(near(&l["terminals"][1]["current"], current) && near(&l["loss"], current * current * 0.01), "{l}");
        assert!(near(&l["converted_power"], current * 2e-4 * (300.0 - cold)) && near(&l["terminal_power"], 0.06 * current), "{l}");
        assert!(l["resistance"].is_null() && l["relative_difference"].as_f64().unwrap() < 1e-6, "{l}");
        assert!(close(&l["materials"][0]["seebeck_coefficient"], 2e-4), "{l}");
        let heat = s.execute("solve.heat", &json!({})).unwrap();
        assert!(near(&heat["heat_flows"]["loads"][0]["heat"], 0.06 * current), "{heat}");
        // Not a number, and a coefficient without a conductivity.
        for bad in [alloy(json!("5 V")), json!({"name": "Alloy", "seebeck_coefficient": 2e-4, "density": 1})] {
            let e = s.execute("model.material.edit", &bad).unwrap_err().to_string();
            assert!(e.to_lowercase().contains("seebeck"), "{e}");
        }
    }

    /// The heat step's result is stale once a terminal's faces or the conductivity change.
    #[test]
    fn a_changed_terminal_or_conductivity_outdates_the_heat() {
        for change in ["terminal", "conductivity"] {
            let mut s = bar("m-kg-s-N-Pa", 1.0);
            s.execute("solve.heat", &json!({})).unwrap();
            assert!(s.latest_result("Heat").unwrap().1);
            if change == "terminal" {
                let label = *s.model.elements().keys().next().unwrap();
                s.execute("model.set.edit", &json!({"name": "right", "faces": [{"element": label, "face": 1}]})).unwrap();
            } else {
                let p = json!({"name": "Alloy", "electrical_conductivity": 2e5, "elastic": {"type": "isotropic", "young": 2e11, "poisson": 0.3},
                    "thermal": {"conductivity": 50}});
                s.execute("model.material.edit", &p).unwrap();
            }
            assert!(s.latest_result("Heat").is_none_or(|(_, current)| !current), "{change}");
        }
    }

    #[test]
    fn hostile_joule_input_is_refused() {
        let mut s = bar("m-kg-s-N-Pa", 1.0);
        let before = s.model.clone();
        for (bad, says) in [
            (json!({"step": "Nope"}), "Nope"),
            (json!({"load": "Nope"}), "Nope"),
            (json!({"nodes": [999_999]}), "999999"),
            (json!({"nodes": "all"}), "nodes"),
            (json!({"elements": [999_999]}), "999999"),
            (json!({"elements": [-1]}), "elements"),
        ] {
            let e = s.execute("results.joule_heating", &bad).unwrap_err().to_string();
            assert!(e.contains(says), "{bad}: {e}");
        }
        let terminal = |set: &str, v: Value| json!({"set": set, "potential": v});
        for (terminals, says) in [
            (json!([]), "terminals"),
            (json!([terminal("left", json!(1))]), "terminals"),
            (json!([terminal("left", json!(1)), terminal("left", json!(0))]), "twice"),
            (json!([terminal("left", json!(1)), terminal("right", json!(1))]), "same potential"),
            (json!([terminal("left", json!("1 A")), terminal("right", json!(0))]), "potential"),
            (json!([terminal("left", json!(1)), terminal("Nope", json!(0))]), "Nope"),
        ] {
            let p = json!({"name": "other", "type": "joule_heating", "set": "all", "terminals": terminals});
            let e = s.execute("model.load.create", &p).unwrap_err().to_string();
            assert!(e.contains(says), "{terminals}: {e}");
        }
        for sigma in [json!(0), json!(-1e5), json!("5 mm")] {
            let e =
                s.execute("model.material.create", &json!({"name": "M", "density": 1, "electrical_conductivity": sigma})).unwrap_err().to_string();
            assert!(e.contains("conductivity"), "{sigma}: {e}");
        }
        assert_eq!(s.model, before);
        // Potentials whose heat is out of range are an error or a number, never a panic.
        s.execute("model.load.edit", &busbar("1e300 V")).unwrap();
        // A caught panic comes back as an internal error: refused here, whatever the replies say.
        for reply in [s.execute("results.joule_heating", &json!({})), s.execute("solve.heat", &json!({}))] {
            assert!(!matches!(reply, Err(EngineError::Internal { .. })), "{reply:?}");
        }
    }
}
