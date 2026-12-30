//! `solve.creeping_flow`: the steady flow of a very viscous fluid, a polymer melt in a nozzle or a die
//! ([`fieldcraft_solver::creeping`]).

use std::collections::{BTreeMap, BTreeSet};

use fieldcraft_model::units::Quantity;
use fieldcraft_solver::{
    ConductingSolid, CreepingInput, CreepingResult, GivenTemperature, GivenVelocity, Opening, OpeningCondition, solve_creeping_flow,
};
use serde::Deserialize;
use serde_json::{Value, json};

use super::draw::{NodalField, draw};
use super::solve::{limits, threads, warnings_with, with_threads};
use super::{labels, opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most nodes whose flow one reply gives.
const MAX_NODES: usize = 1000;

pub const CREEPING_FLOW: CommandSpec = CommandSpec {
    id: "solve.creeping_flow",
    label: "Creeping Flow",
    params: r#"{"material": "Melt", "temperature"?: "220 °C", "temperatures"?: [{"set": "In", "temperature": "220 °C"}, {"set": "Wall", "temperature": "200 °C", "film"?: "500 W/(m²·K)"}], "solids"?: [{"set": "Nozzle", "material": "Brass"}], "openings": [{"set": "In", "flow_rate": "20 mm³/s"}, {"set": "Out", "pressure": 0}], "velocities"?: [{"set": "Screw", "velocity": [0, 10, 0]}], "symmetry"?: ["Middle"], "set"?: "Bore", "nodes"?: [5], "draw"?: true, "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — the steady flow of a fluid so viscous that its inertia does not count: a polymer melt in a nozzle, a die or a runner, grease, honey. The elements of `set` (every solid element when left out, but those of `solids`) are the fluid: tet10 or hex20, or the tri6 or quad8 of an axisymmetric section, x the radius and y the axis. `material` gives its viscosity, Newtonian or falling with the shear rate, at one `temperature` (a cross_wlf viscosity needs one, or `temperatures`), or at the temperatures the flow comes to: with `temperatures`, sets of faces held at a `temperature`, or passing heat through a `film` coefficient to what is at that temperature behind them, the fluid carries, conducts and makes heat (its material needs a conductivity and a specific heat) and its viscosity follows. A material with `polymer` modes (model.material.create) has their elasticity, at one temperature: Oldroyd-B, Giesekus or Phan-Thien–Tanner. Give a temperature where the fluid comes in; every other face is insulated. Each of `solids` is a set of elements at rest round the fluid, a nozzle or a die, that conducts the heat on with the conductivity of its `material`: mesh it together with the fluid, so that they share nodes where they touch, and give the `temperatures` on its outside. Each of `openings` is a flat set of faces (edges of a section) with a `pressure` outside it or the `flow_rate` in through it, negative for out; at least one has a pressure, and the fluid crosses an opening at right angles, as in a long channel. Each of `velocities` is a set that moves the fluid with it, a moving wall or an inlet. `symmetry` names flat sets nothing crosses and nothing drags at. Every other face is a wall that the fluid sticks to. Needs a mesh and the material, and no section or step. Replies with each opening's `pressure` and `flow_rate` in, the `max_velocity`, the range of the `pressure`, the largest `shear_rate`, the range of the `viscosity`, the `power` the flow turns into heat, the fluid's `volume`, the `reynolds` number (which should be under 1), the `force` of the fluid on each of `velocities` (give a body at rest a zero velocity for its drag), and at each of `nodes` the `velocity` and `pressure`; with `temperatures` also the range of the `temperature`, the mean `temperature` of what passes each opening, the `heat` conducted in through each of the sets, the range of the `temperature` of each of the `solids`, and the nodes' `temperature`, a solid's too; with a polymer the `weissenberg` number and the largest tension (`max_tension`) in `polymer`, and the nodes' `polymer_stress` (xx, yy, zz, xy, xz, yz). Nothing is stored, but with `draw` the velocity, the pressure, the temperature and the polymer's tension are shown on the mesh, in place of imported results and as they are: `drawn` names them for `results.external.view`, and the project keeps them"#,
    form: Some(super::forms::SOLVE_CREEPING_FLOW),
    kind: CommandKind::Session,
    requires: &[Requirement::Mesh, Requirement::Material],
    run,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct OpeningRow {
    set: String,
    pressure: Option<f64>,
    flow_rate: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct VelocityRow {
    set: String,
    velocity: [f64; 3],
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SolidRow {
    set: String,
    material: String,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct TemperatureRow {
    set: String,
    temperature: f64,
    film: Option<f64>,
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let openings = opt::<Vec<OpeningRow>>(p, "openings")?
        .unwrap_or_default()
        .into_iter()
        .map(|o| {
            let condition = match (o.pressure, o.flow_rate) {
                (Some(p), None) => OpeningCondition::Pressure(p),
                (None, Some(q)) => OpeningCondition::FlowRate(q),
                _ => return Err(EngineError::invalid("openings", format!("`{}` needs a pressure or a flow_rate, and not both", o.set))),
            };
            Ok(Opening { set: o.set, condition })
        })
        .collect::<Result<Vec<_>>>()?;
    let velocities: Vec<VelocityRow> = opt(p, "velocities")?.unwrap_or_default();
    let temperatures: Vec<TemperatureRow> = opt(p, "temperatures")?.unwrap_or_default();
    let solids: Vec<SolidRow> = opt(p, "solids")?.unwrap_or_default();
    let input = CreepingInput {
        material: req(p, "material")?,
        temperature: opt(p, "temperature")?,
        temperatures: temperatures.into_iter().map(|t| GivenTemperature { set: t.set, temperature: t.temperature, film: t.film }).collect(),
        solids: solids.into_iter().map(|s| ConductingSolid { set: s.set, material: s.material }).collect(),
        region: opt(p, "set")?,
        velocities: velocities.into_iter().map(|v| GivenVelocity { set: v.set, velocity: v.velocity }).collect(),
        openings,
        symmetry: opt(p, "symmetry")?.unwrap_or_default(),
    };
    let nodes = match p.get("nodes") {
        None | Some(Value::Null) => Vec::new(),
        Some(_) => labels(p, "nodes", MAX_NODES)?,
    };
    let to_draw = opt::<bool>(p, "draw")?.unwrap_or(false);
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_creeping_flow(model, &input, &limits))?;
    let at = nodes
        .iter()
        .map(|n| {
            // The fluid's nodes are in ascending order, and so are each solid's.
            let Ok(i) = r.nodes.binary_search(n) else {
                let solids = r.heat.iter().flat_map(|h| &h.solids);
                let mut found = solids.filter_map(|s| s.temperature.get(s.nodes.binary_search(n).ok()?));
                let t =
                    found.next().ok_or_else(|| EngineError::invalid("nodes", format!("node {n} is not in the fluid, nor in one of its solids")))?;
                return Ok(json!({"node": n, "temperature": t}));
            };
            let mut at = json!({"node": n, "velocity": r.velocity.get(i), "pressure": r.pressure.get(i)});
            with_temperature(&mut at, r.heat.as_ref().and_then(|h| h.temperature.get(i)));
            if let (Some(row), Some(t)) = (at.as_object_mut(), r.polymer.as_ref().and_then(|p| p.stress.get(i))) {
                row.insert("polymer_stress".into(), json!(t));
            }
            Ok(at)
        })
        .collect::<Result<Vec<Value>>>()?;
    let openings: Vec<Value> = input
        .openings
        .iter()
        .zip(&r.openings)
        .enumerate()
        .map(|(i, (o, flow))| {
            let mut row = json!({"set": o.set, "pressure": flow.pressure, "flow_rate": flow.flow_rate});
            with_temperature(&mut row, r.heat.as_ref().and_then(|h| h.openings.get(i)?.as_ref()));
            row
        })
        .collect();
    // The first of the largest.
    let largest = |values: &mut dyn Iterator<Item = f64>| {
        let best = r.nodes.iter().zip(values).fold((0, 0.0f64), |best, (n, v)| if v > best.1 { (*n, v) } else { best });
        (best.1 > 0.0).then(|| json!({"node": best.0, "value": best.1}))
    };
    let fastest = largest(&mut r.velocity.iter().map(|u| u.iter().map(|x| x * x).sum::<f64>().sqrt()));
    let polymer = r.polymer.as_ref().map(|p| json!({"weissenberg": p.weissenberg, "max_tension": largest(&mut p.tension.iter().copied())}));
    let velocities: Vec<Value> = input.velocities.iter().zip(&r.forces).map(|(v, f)| json!({"set": v.set, "force": f})).collect();
    let span = |v: &[f64]| {
        let [low, high] = v.iter().fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], x| [low.min(*x), high.max(*x)]);
        json!({"min": low, "max": high})
    };
    let ranges: Vec<_> = r.heat.iter().flat_map(|h| h.table_ranges.iter().cloned()).collect();
    let mut warnings = warnings_with(&r.warnings, &ranges, s.units(), "");
    let drawn = to_draw.then(|| {
        // The flow is found: one too big to draw still has its reply.
        draw_flow(s, &r).unwrap_or_else(|e| {
            warnings.push(format!("the flow is not drawn: {e}"));
            Vec::new()
        })
    });
    let mut reply = json!({
        "openings": openings,
        "velocities": velocities,
        "max_velocity": fastest,
        "pressure": span(&r.pressure),
        "shear_rate": r.largest_rate,
        "viscosity": {"min": r.viscosity[0], "max": r.viscosity[1]},
        "power": r.dissipation,
        "volume": r.volume,
        "reynolds": r.reynolds,
        "nodes": at,
        "iterations": r.iterations,
        "equations": r.stats.equations,
        "warnings": warnings,
    });
    if let (Some(heat), Some(reply)) = (&r.heat, reply.as_object_mut()) {
        let taken = input.temperatures.iter().zip(&heat.taken).map(|(t, q)| json!({"set": t.set, "power": q}));
        reply.insert("temperature".into(), span(&heat.temperature));
        reply.insert("heat".into(), taken.collect());
        if !heat.solids.is_empty() {
            let solids = input.solids.iter().zip(&heat.solids).map(|(s, t)| json!({"set": s.set, "temperature": span(&t.temperature)}));
            reply.insert("solids".into(), solids.collect());
        }
    }
    if let (Some(polymer), Some(reply)) = (polymer, reply.as_object_mut()) {
        reply.insert("polymer".into(), polymer);
    }
    if let (Some(names), Some(reply)) = (drawn, reply.as_object_mut()) {
        reply.insert("drawn".into(), json!(names));
    }
    Ok(reply)
}

/// The flow on its elements, and the temperature on the solids' too, where nothing moves.
fn draw_flow(s: &mut Session, r: &CreepingResult) -> Result<Vec<String>> {
    let scalar = |nodes: &[u32], values: &[f64]| nodes.iter().copied().zip(values.iter().map(|v| [*v, 0.0, 0.0])).collect::<BTreeMap<_, _>>();
    let mut elements: BTreeSet<u32> = r.elements.iter().copied().collect();
    let mut fields = vec![
        NodalField {
            name: "velocity",
            quantity: Quantity::Velocity,
            components: 3,
            values: r.nodes.iter().copied().zip(r.velocity.iter().copied()).collect(),
        },
        NodalField { name: "pressure", quantity: Quantity::Pressure, components: 1, values: scalar(&r.nodes, &r.pressure) },
    ];
    if let Some(heat) = &r.heat {
        let mut values = scalar(&r.nodes, &heat.temperature);
        for solid in &heat.solids {
            elements.extend(&solid.elements);
            values.extend(scalar(&solid.nodes, &solid.temperature));
        }
        fields.push(NodalField { name: "temperature", quantity: Quantity::Temperature, components: 1, values });
    }
    if let Some(polymer) = &r.polymer {
        fields.push(NodalField { name: "polymer tension", quantity: Quantity::Pressure, components: 1, values: scalar(&r.nodes, &polymer.tension) });
    }
    draw(s, &elements, &fields)
}

/// Add a temperature to a row, if there is one.
fn with_temperature(row: &mut Value, temperature: Option<&f64>) {
    if let (Some(row), Some(t)) = (row.as_object_mut(), temperature) {
        row.insert("temperature".into(), json!(t));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Half of a slit 30 mm long, 2 mm high and 10 mm wide.
    fn slit() -> Session {
        let mut s = Session::default();
        let corners = json!([[0, 0, 0], [30, 0, 0], [30, 2, 0], [0, 2, 0], [0, 0, 10], [30, 0, 10], [30, 2, 10], [0, 2, 10]]);
        let faces = json!({"1": "left", "2": "right", "3": "middle", "5": "top", "4": "out", "6": "in"});
        let block = json!({"body": "Slit", "kind": "hex20", "corners": corners, "divisions": [2, 2, 1], "faces": faces});
        s.execute("mesh.block", &block).unwrap();
        for name in ["left", "right", "middle", "top", "out", "in"] {
            s.execute("model.set.create", &json!({"name": name, "geometry": [{"body": "Slit", "face": name}]})).unwrap();
        }
        let melt = json!({"name": "Melt", "density": "1000 kg/m³", "fluid": {"type": "newtonian", "viscosity": "800 Pa·s"}});
        s.execute("model.material.create", &melt).unwrap();
        s
    }

    /// Q = P W h³/(3μL), in the units typed, by the pressure and by the flow.
    #[test]
    fn a_slit_flows_by_its_pressure_or_presses_by_its_flow() {
        let mut s = slit();
        let before = s.model.clone();
        let near = |v: &Value, want: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < 1e-6, "{v} vs {want}");
        // 0.2 MPa: 2e5 · 0.01 · 0.002³/(3 · 800 · 0.03) m³/s.
        let flow = 2e5 * 0.01 * 0.002f64.powi(3) / (3.0 * 800.0 * 0.03) * 1e9;
        let corner = *s.model.nodes().iter().find(|(_, n)| n.xyz == [0.0; 3]).unwrap().0;
        let by_pressure = json!({"material": "Melt", "symmetry": ["left", "right", "middle"], "nodes": [corner],
            "openings": [{"set": "in", "pressure": 0.2}, {"set": "out", "pressure": 0}]});
        let r = s.execute("solve.creeping_flow", &by_pressure).unwrap();
        near(&r["openings"][0]["flow_rate"], flow);
        near(&r["openings"][1]["flow_rate"], -flow);
        // The fastest is on the middle, 1.5 times the mean.
        let mean = flow / 20.0;
        near(&r["max_velocity"]["value"], 1.5 * mean);
        near(&r["nodes"][0]["velocity"][0], 1.5 * mean);
        near(&r["nodes"][0]["pressure"], 0.2);
        near(&r["power"], 0.2 * flow);
        near(&r["volume"], 600.0);
        assert_eq!(r["warnings"], json!([]));

        let by_flow = json!({"material": "Melt", "symmetry": ["left", "right", "middle"],
            "openings": [{"set": "in", "flow_rate": flow}, {"set": "out", "pressure": 0}]});
        let r = s.execute("solve.creeping_flow", &by_flow).unwrap();
        near(&r["openings"][0]["pressure"], 0.2);
        near(&r["pressure"]["max"], 0.2);
        assert_eq!(s.model, before);

        // Drawn, in the units shown, its velocity contoured.
        assert!(s.external_results().is_none() && r.get("drawn").is_none());
        let mut drawing = by_pressure.clone();
        drawing["draw"] = json!(true);
        let r = s.execute("solve.creeping_flow", &drawing).unwrap();
        let names: Vec<&str> = r["drawn"].as_array().unwrap().iter().map(|n| n.as_str().unwrap()).collect();
        assert!(matches!(names[..], [u, p] if u.starts_with("velocity (") && p.starts_with("pressure (")), "{names:?}");
        let frame = &s.external_results().unwrap().frames[0];
        assert_eq!((frame.grid.cells.len(), frame.grid.points.len()), (4, s.model.nodes().len()));
        let largest = |name: &str| frame.point_data[name].values.iter().copied().fold(0.0, f64::max);
        near(&r["max_velocity"]["value"], largest(names[0]));
        near(&r["pressure"]["max"], largest(names[1]));
        assert_eq!(s.external_view.as_ref().unwrap().field.as_deref(), Some(names[0]));
        assert_eq!(s.model, before);

        // One temperature and no heat, so none in the reply.
        assert!(r.get("temperature").is_none() && r.get("heat").is_none() && r["openings"][0].get("temperature").is_none());

        for (key, bad) in [
            ("material", json!("none")),
            ("temperature", json!("-300 °C")),
            // The melt neither conducts nor stores heat.
            ("temperatures", json!([{"set": "in", "temperature": "200 °C"}])),
            ("openings", json!([])),
            ("openings", json!([{"set": "in"}, {"set": "out", "pressure": 0}])),
            ("openings", json!([{"set": "in", "pressure": 1, "flow_rate": 1}])),
            ("openings", json!([{"set": "in", "flow_rate": 1}])),
            ("openings", json!([{"set": "none", "pressure": 1}])),
            ("velocities", json!([{"set": "none", "velocity": [1, 0, 0]}])),
            ("velocities", json!([{"set": "in", "velocity": [1, 0]}])),
            ("symmetry", json!(["in"])),
            ("set", json!("none")),
            ("nodes", json!([4_000_000])),
            ("max_dofs", json!(3)),
            ("max_factor_entries", json!(3)),
        ] {
            let mut p = by_pressure.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.creeping_flow", &p).is_err(), "{key}: {bad}");
        }
    }
    /// The pressure's work heats an insulated slit by P/(ρc) on the mean, in the units typed: 20 MPa over
    /// 1000 kg/m³ · 2000 J/(kg·K) is 10 K.
    #[test]
    fn an_insulated_slit_is_heated_by_its_pressure() {
        let mut s = slit();
        let melt = json!({"name": "Melt", "density": "1000 kg/m³", "fluid": {"type": "newtonian", "viscosity": "800 Pa·s"},
            "thermal": {"conductivity": "0.2 W/(m·K)", "specific_heat": "2000 J/(kg·K)"}});
        s.execute("model.material.edit", &melt).unwrap();
        let corner = *s.model.nodes().iter().find(|(_, n)| n.xyz == [0.0; 3]).unwrap().0;
        let p = json!({"material": "Melt", "symmetry": ["left", "right", "middle"], "nodes": [corner],
            "openings": [{"set": "in", "pressure": 20}, {"set": "out", "pressure": 0}],
            "temperatures": [{"set": "in", "temperature": "200 °C"}]});
        let r = s.execute("solve.creeping_flow", &p).unwrap();
        let number = |v: &Value| v.as_f64().unwrap_or_else(|| panic!("{v}"));
        let zero = number(&r["nodes"][0]["temperature"]);
        assert!((number(&r["openings"][0]["temperature"]) - zero).abs() < 1e-6 && number(&r["temperature"]["max"]) > zero + 9.0, "{r}");
        // What is conducted back to the inlet is next to nothing at this speed.
        let rise = number(&r["openings"][1]["temperature"]) - zero;
        assert!((rise - 10.0).abs() < 0.2, "{rise}");
        assert_eq!(r["heat"][0]["set"], "in");
        assert!(number(&r["heat"][0]["power"]).abs() < 2e-2 * number(&r["power"]), "{r}");

        for bad in [
            json!([{"set": "in", "temperature": "-300 °C"}]),
            json!([{"set": "none", "temperature": "200 °C"}]),
            json!([{"set": "in", "temperature": "200 °C", "film": 0}]),
            json!([{"set": "in"}]),
        ] {
            let mut p = p.clone();
            p["temperatures"] = bad.clone();
            assert!(s.execute("solve.creeping_flow", &p).is_err(), "{bad}");
        }
        // One temperature everywhere, or the flow's own.
        let mut both = p.clone();
        both["temperature"] = json!("200 °C");
        assert!(s.execute("solve.creeping_flow", &both).is_err());
    }

    /// A melt with a polymer mode, in the units typed: an Oldroyd-B melt flows through a slit as a Newtonian
    /// one as viscous as its whole at rest does, with a tension along the wall of 2ηλγ̇².
    #[test]
    fn a_melt_with_a_polymer_pulls_along_its_walls() {
        let mut s = slit();
        let polymer = json!([{"viscosity": "600 Pa·s", "relaxation_time": "10 ms"}]);
        let melt = json!({"name": "Melt", "density": "1000 kg/m³", "fluid": {"type": "newtonian", "viscosity": "200 Pa·s"}, "polymer": polymer});
        s.execute("model.material.edit", &melt).unwrap();
        let wall = *s.model.nodes().iter().find(|(_, n)| (n.xyz[0] - 0.015).abs() < 1e-9 && n.xyz[1] > 1.999e-3 && n.xyz[2] == 0.0).unwrap().0;
        let p = json!({"material": "Melt", "symmetry": ["left", "right", "middle"], "nodes": [wall], "draw": true,
            "openings": [{"set": "in", "pressure": 0.4}, {"set": "out", "pressure": 0}],
            "velocities": [{"set": "top", "velocity": [0, 0, 0]}]});
        let r = s.execute("solve.creeping_flow", &p).unwrap();
        let near = |v: &Value, want: f64, tolerance: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < tolerance, "{v} vs {want}");
        // 4e5 Pa · 0.01 · 0.002³/(3 · 800 · 0.03) m³/s; two elements across resolve the stress roughly.
        near(&r["openings"][0]["flow_rate"], 4e5 * 0.01 * 0.002f64.powi(3) / (2400.0 * 0.03) * 1e9, 0.02);
        // The pressure's force goes into the wall: 0.4 MPa on 20 mm².
        near(&r["velocities"][0]["force"][0], 8.0, 1e-4);
        // The wall's stress Ph/L over the viscosity is its rate, 33.3 1/s.
        let rate = 4e5 * 0.002 / 0.03 / 800.0;
        near(&r["nodes"][0]["polymer_stress"][0], 2.0 * 600.0 * 0.01 * rate * rate / 1e6, 0.1);
        near(&r["polymer"]["weissenberg"], 0.01 * rate / 3f64.sqrt(), 0.05);
        assert!(r["polymer"]["max_tension"]["value"].as_f64().unwrap() > 0.0, "{r}");
        near(&r["viscosity"]["max"], 8e-4, 1e-9);
        assert!(r["drawn"][2].as_str().unwrap().starts_with("polymer tension ("), "{r}");

        let mut warm = p.clone();
        warm["temperature"] = json!("200 °C");
        assert!(s.execute("solve.creeping_flow", &warm).is_err());
        let mut bad = melt.clone();
        for modes in [json!([]), json!([{"viscosity": 1}]), json!([{"viscosity": 1, "relaxation_time": 1, "mobility": 0.1, "elongation": 0.1}])] {
            bad["polymer"] = modes.clone();
            assert!(s.execute("model.material.edit", &bad).is_err(), "{modes}");
        }
    }

    /// The outer half of the slit is steel, cooled from behind.
    #[test]
    fn a_steel_wall_takes_the_heat_through() {
        let mut s = slit();
        let melt = json!({"name": "Melt", "density": "1000 kg/m³", "fluid": {"type": "newtonian", "viscosity": "800 Pa·s"},
            "thermal": {"conductivity": "0.2 W/(m·K)", "specific_heat": "2000 J/(kg·K)"}});
        s.execute("model.material.edit", &melt).unwrap();
        s.execute("model.material.create", &json!({"name": "Steel", "thermal": {"conductivity": "40 W/(m·K)"}})).unwrap();
        let place = |s: &Session, n: &u32| s.model.node(*n).unwrap().xyz;
        let steel: Vec<u32> = s.model.elements().iter().filter(|(_, e)| e.nodes.iter().all(|n| place(&s, n)[1] > 0.99e-3)).map(|(l, _)| *l).collect();
        assert_eq!(steel.len(), 2);
        s.execute("model.set.create", &json!({"name": "Plate", "elements": steel})).unwrap();
        let behind = *s.model.nodes().iter().find(|(_, n)| n.xyz[0] > 29e-3 && n.xyz[1] > 1.9e-3).unwrap().0;
        let p = json!({"material": "Melt", "symmetry": ["left", "right", "middle"], "nodes": [behind],
            "openings": [{"set": "in", "flow_rate": 100}, {"set": "out", "pressure": 0}],
            "solids": [{"set": "Plate", "material": "Steel"}],
            "temperatures": [{"set": "in", "temperature": "220 °C"}, {"set": "top", "temperature": "180 °C"}]});
        let r = s.execute("solve.creeping_flow", &p).unwrap();
        let number = |v: &Value| v.as_f64().unwrap_or_else(|| panic!("{v}"));
        // Half of the block is fluid.
        assert!((number(&r["volume"]) - 300.0).abs() < 1e-6, "{r}");
        // The plate is coldest at its back.
        assert!((number(&r["nodes"][0]["temperature"]) - number(&r["solids"][0]["temperature"]["min"])).abs() < 1e-6, "{r}");
        assert!(r["nodes"][0].get("velocity").is_none(), "{r}");
        assert_eq!(r["solids"][0]["set"], "Plate");
        // It leaves cooler than it came, by what the plate takes.
        assert!(number(&r["openings"][1]["temperature"]) < number(&r["openings"][0]["temperature"]), "{r}");
        assert!(number(&r["heat"][1]["power"]) < 0.0, "{r}");

        // The plate is drawn too, with the melt's temperatures and its own.
        let mut drawing = p.clone();
        drawing["draw"] = json!(true);
        let r = s.execute("solve.creeping_flow", &drawing).unwrap();
        let name = r["drawn"][2].as_str().unwrap();
        let frame = &s.external_results().unwrap().frames[0];
        assert_eq!(frame.grid.cells.len(), 4);
        let lowest = frame.point_data[name].values.iter().copied().fold(f64::INFINITY, f64::min);
        assert!((lowest - number(&r["solids"][0]["temperature"]["min"])).abs() < 1e-6, "{lowest} {r}");

        for (key, bad) in [
            ("solids", json!([{"set": "none", "material": "Steel"}])),
            ("solids", json!([{"set": "Plate", "material": "none"}])),
            ("solids", json!([{"set": "Plate"}])),
            ("solids", json!([{"set": "Plate", "material": "Steel"}, {"set": "Plate", "material": "Steel"}])),
            ("set", json!("Plate")),
            ("temperatures", json!([])),
        ] {
            let mut p = p.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.creeping_flow", &p).is_err(), "{key}: {bad}");
        }
    }
}
