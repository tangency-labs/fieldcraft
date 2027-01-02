//! `solve.piezoelectric`: a structure with poled ceramic between electrodes, an actuator or a
//! sensor ([`fieldcraft_solver::piezo`]). `solve.piezoelectric_response`: its impedance and vibration
//! over a harmonic step.

use fieldcraft_model::units::radians_to_degrees;
use fieldcraft_solver::harmonic::amplitude_and_phase;
use fieldcraft_solver::{
    Electrode, ElectrodeCondition, PiezoInput, PiezoRegion, PiezoResponseInput, solve_piezoelectric, solve_piezoelectric_response,
};
use serde::Deserialize;
use serde_json::{Value, json};

use super::solve::{limits, threads, with_threads};
use super::{labels, opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most nodes whose motion and potential one reply gives.
const MAX_NODES: usize = 1000;

pub const PIEZOELECTRIC: CommandSpec = CommandSpec {
    id: "solve.piezoelectric",
    label: "Piezoelectric",
    params: r#"{"step": "Hold", "regions": [{"set": "Plate", "poling": [0, 0, 1], "d31": -170e-12, "d33": 370e-12, "d15": 580e-12, "permittivity_across": 1700, "permittivity_along": 1800}], "electrodes": [{"set": "Bottom", "voltage": 0}, {"set": "Top", "voltage": 200}], "nodes"?: [5], "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — an actuator that a voltage moves, or a sensor that a load charges: static displacements and electric potential together, under a static step's loads and boundary conditions. Each of `regions` is a set of elements of poled ceramic: the `poling` axis, the strain coefficients `d31`, `d33` and `d15` in m/V (the same number in C/N; a data sheet's 370 pC/N is 370e-12) and the relative permittivities at constant stress `permittivity_across` the axis (ε11) and `permittivity_along` it (ε33); the elastic constants are the section's material's, at constant field. The rest of the structure is not electric. Each of `electrodes` is a set of faces, edges or nodes of the ceramic at one potential: a `voltage` in V, or a `charge` in C, 0 for an electrode with nothing connected; every ceramic part needs one with a voltage. A surface without an electrode holds no charge. Solids, or plane strain or axisymmetric elements poled in their plane. Replies with each electrode's `voltage` in V and `charge` in C (all of it in an axisymmetric model), the largest displacement, the `max_field` in V/m and its element, and at each of `nodes` the `displacement` and the `potential` in V. Nothing is stored"#,
    form: Some(super::forms::SOLVE_PIEZOELECTRIC),
    kind: CommandKind::Session,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RegionRow {
    set: String,
    poling: [f64; 3],
    d31: f64,
    d33: f64,
    d15: f64,
    permittivity_across: f64,
    permittivity_along: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ElectrodeRow {
    set: String,
    voltage: Option<f64>,
    charge: Option<f64>,
}

/// The ceramic and the electrodes of `p`.
fn input(p: &Value) -> Result<PiezoInput> {
    let regions: Vec<RegionRow> = req(p, "regions")?;
    let electrodes: Vec<ElectrodeRow> = req(p, "electrodes")?;
    Ok(PiezoInput {
        regions: regions
            .into_iter()
            .map(|r| PiezoRegion {
                set: r.set,
                poling: r.poling,
                d31: r.d31,
                d33: r.d33,
                d15: r.d15,
                permittivity: [r.permittivity_across, r.permittivity_along],
            })
            .collect(),
        electrodes: electrodes
            .into_iter()
            .map(|e| {
                let condition = match (e.voltage, e.charge) {
                    (Some(v), None) => ElectrodeCondition::Voltage(v),
                    (None, Some(q)) => ElectrodeCondition::Charge(q),
                    _ => return Err(EngineError::invalid("electrodes", format!("`{}` needs a voltage or a charge, and not both", e.set))),
                };
                Ok(Electrode { set: e.set, condition })
            })
            .collect::<Result<Vec<_>>>()?,
    })
}

fn asked_nodes(p: &Value) -> Result<Vec<u32>> {
    match p.get("nodes") {
        None | Some(Value::Null) => Ok(Vec::new()),
        Some(_) => labels(p, "nodes", MAX_NODES),
    }
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step: Option<String> = opt(p, "step")?;
    let input = input(p)?;
    let nodes = asked_nodes(p)?;
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_piezoelectric(model, step.as_deref(), &input, &limits))?;
    let at = nodes
        .iter()
        .map(|n| {
            // The nodes are in ascending order.
            let i = r.nodes.binary_search(n).map_err(|_| EngineError::invalid("nodes", format!("node {n} belongs to no element of the analysis")))?;
            Ok(json!({"node": n, "displacement": r.displacement.get(i), "potential": r.potential.get(i)}))
        })
        .collect::<Result<Vec<Value>>>()?;
    let electrodes: Vec<Value> = input
        .electrodes
        .iter()
        .zip(&r.electrodes)
        .map(|(e, state)| json!({"set": e.set, "voltage": state.voltage, "charge": state.charge}))
        .collect();
    // The first of the largest.
    let size = |u: &[f64; 3]| u.iter().map(|x| x * x).sum::<f64>().sqrt();
    let largest = r.nodes.iter().zip(&r.displacement).fold(None, |best: Option<(u32, f64)>, (n, u)| match best {
        Some((_, b)) if size(u) <= b => best,
        _ => Some((*n, size(u))),
    });
    Ok(json!({
        "step": r.step,
        "equations": r.stats.equations,
        "electrodes": electrodes,
        "max_displacement": largest.map(|(node, value)| json!({"node": node, "value": value})),
        "max_field": {"element": r.max_field.0, "value": r.max_field.1},
        "nodes": at,
        "warnings": r.warnings,
    }))
}

pub const PIEZOELECTRIC_RESPONSE: CommandSpec = CommandSpec {
    id: "solve.piezoelectric_response",
    label: "Piezoelectric Response",
    params: r#"{"step"?: "Sweep", "regions": [{"set": "Plate", "poling": [0, 0, 1], "d31": -170e-12, "d33": 370e-12, "d15": 580e-12, "permittivity_across": 1700, "permittivity_along": 1800}], "electrodes": [{"set": "Bottom", "voltage": 0}, {"set": "Top", "voltage": 1}], "dielectric_loss"?: 0.02, "nodes"?: [5], "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — the steady vibration of a structure with poled ceramic at each frequency of a harmonic step (the only one when `step` is left out): the impedance, resonances and stroke of a transducer, or what a shaken sensor shows. `regions` and `electrodes` are those of solve.piezoelectric, with the amplitudes of the voltages and charges, all at phase 0; the step has the sweep, the supports, the loads (each F cos(ωt + φ)) and the damping, whose structural part acts on the stiffness at constant field, and `dielectric_loss` is the ceramic's tan δ (0 when left out). Replies with `response`, one entry a frequency: per electrode the `amplitude` and `phase` of its `voltage` (V), `charge` (C), `current` drawn from its source (A) and, for a given voltage other than 0, `impedance` (Ω, the voltage over the current; null otherwise); the mean `power` put in, which the losses take; the largest `displacement` amplitude and its node; and at each of `nodes` the `displacement` along X, Y and Z and the `potential` in V (null outside the ceramic); and with `extremes`, per electrode with an impedance, the frequencies of the sweep with its smallest (`resonance`) and largest (`antiresonance`) size. Phases are in degrees. Nothing is stored"#,
    form: Some(super::forms::SOLVE_PIEZOELECTRIC_RESPONSE),
    kind: CommandKind::Session,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run: run_response,
};

/// A complex amplitude `[re, im]` as its size and its phase in degrees.
fn polar([re, im]: [f64; 2]) -> Value {
    let (amplitude, phase) = amplitude_and_phase(re, im);
    json!({"amplitude": amplitude, "phase": radians_to_degrees(phase)})
}

fn run_response(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step: Option<String> = opt(p, "step")?;
    let input = PiezoResponseInput { piezo: input(p)?, dielectric_loss: opt(p, "dielectric_loss")?.unwrap_or(0.0), nodes: asked_nodes(p)? };
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_piezoelectric_response(model, step.as_deref(), &input, &limits))?;
    let electrodes = &input.piezo.electrodes;
    let response: Vec<Value> = r
        .frames
        .iter()
        .map(|f| {
            let shown: Vec<Value> = electrodes
                .iter()
                .zip(&f.electrodes)
                .map(|(e, x)| {
                    json!({
                        "set": e.set,
                        "voltage": polar(x.voltage),
                        "charge": polar(x.charge),
                        "current": polar(x.current),
                        "impedance": x.impedance.map(polar),
                    })
                })
                .collect();
            let nodes: Vec<Value> = input
                .nodes
                .iter()
                .zip(&f.nodes)
                .map(|(node, (u, potential))| {
                    let parts = u.map(|[re, im]| amplitude_and_phase(re, im));
                    json!({
                        "node": node,
                        "displacement": {"amplitude": parts.map(|(a, _)| a), "phase": parts.map(|(_, phase)| radians_to_degrees(phase))},
                        "potential": potential.map(polar),
                    })
                })
                .collect();
            json!({
                "frequency": f.frequency,
                "electrodes": shown,
                "power": f.power,
                "displacement": {"node": f.displacement.0, "value": f.displacement.1},
                "nodes": nodes,
            })
        })
        .collect();
    // The smallest and the largest impedance over the sweep, the first of equal ones.
    let extremes: Vec<Value> = electrodes
        .iter()
        .enumerate()
        .filter_map(|(i, e)| {
            let mut sizes = r.frames.iter().filter_map(|f| {
                let [re, im] = f.electrodes.get(i)?.impedance?;
                Some((f.frequency, amplitude_and_phase(re, im).0))
            });
            let first = sizes.next()?;
            let (low, high) = sizes.fold((first, first), |(low, high), x| (if x.1 < low.1 { x } else { low }, if x.1 > high.1 { x } else { high }));
            let shown = |(frequency, impedance): (f64, f64)| json!({"frequency": frequency, "impedance": impedance});
            Some(json!({"set": e.set, "resonance": shown(low), "antiresonance": shown(high)}))
        })
        .collect();
    Ok(json!({
        "step": r.step,
        "response": response,
        "extremes": extremes,
        "equations": r.stats.equations,
        "warnings": r.warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A plate of ceramic 10 mm square and 1 mm thick, free to strain from one corner.
    fn plate() -> Session {
        let mut s = Session::default();
        let corners = json!([[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0], [0, 0, 1], [10, 0, 1], [10, 10, 1], [0, 10, 1]]);
        for (command, params) in [
            ("mesh.block", json!({"body": "Plate", "kind": "hex8", "corners": corners, "divisions": [2, 2, 2]})),
            ("model.material.create", json!({"name": "Ceramic", "elastic": {"type": "isotropic", "young": "60 GPa", "poisson": 0.3}})),
        ] {
            s.execute(command, &params).unwrap();
        }
        let elements: Vec<u32> = s.model.elements().keys().copied().collect();
        s.execute("model.set.create", &json!({"name": "all", "elements": elements})).unwrap();
        for (name, axis, at) in [("x", 0, 0.0), ("y", 1, 0.0), ("bottom", 2, 0.0), ("top", 2, 0.001)] {
            let nodes: Vec<u32> = s.model.nodes().iter().filter(|(_, n)| (n.xyz[axis] - at).abs() < 1e-9).map(|(l, _)| *l).collect();
            s.execute("model.set.create", &json!({"name": name, "nodes": nodes})).unwrap();
        }
        s.execute("model.section.create", &json!({"name": "plate", "set": "all", "material": "Ceramic", "kind": {"type": "solid"}})).unwrap();
        for (name, plane) in [("x", "x"), ("y", "y"), ("bottom", "z")] {
            s.execute("model.boundary_condition.create", &json!({"name": name, "type": "symmetry", "target": {"set": name}, "plane": plane}))
                .unwrap();
        }
        s.execute("model.step.create", &json!({"name": "Hold", "procedure": {"type": "static"}, "boundary_conditions": ["x", "y", "bottom"]}))
            .unwrap();
        s
    }

    fn drive() -> Value {
        json!({
            "regions": [{"set": "all", "poling": [0, 0, 1], "d31": -170e-12, "d33": 370e-12, "d15": 580e-12, "permittivity_across": 1700, "permittivity_along": 1800}],
            "electrodes": [{"set": "bottom", "voltage": 0}, {"set": "top", "voltage": -1000}],
        })
    }

    /// 1 MV/m along the poling axis: 0.37 μm thicker, in the display's millimetres, and as much
    /// charge as a capacitor of the free permittivity.
    #[test]
    fn a_plate_thickens_under_its_voltage() {
        let mut s = plate();
        let before = s.model.clone();
        let corner = *s.model.nodes().iter().find(|(_, n)| n.xyz[0] == 0.0 && n.xyz[1] == 0.0 && n.xyz[2] > 0.0009).unwrap().0;
        let mut p = drive();
        p["nodes"] = json!([corner]);
        let r = s.execute("solve.piezoelectric", &p).unwrap();
        let near = |v: &Value, want: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < 1e-6, "{v} against {want}");
        near(&r["nodes"][0]["displacement"][2], 370e-12 * 1e6);
        near(&r["nodes"][0]["potential"], -1000.0);
        near(&r["max_field"]["value"], 1e6);
        near(&r["electrodes"][1]["charge"], -1800.0 * 8.854_187_812_8e-12 * 1e-4 * 1e6);
        assert_eq!(r["warnings"], json!([]));
        assert_eq!(s.model, before);
    }

    /// A plate held across and swept through its thickness: a capacitor far below resonance, with
    /// the smallest impedance where it resonates and the largest above, in the display's units.
    #[test]
    fn a_plate_resonates() {
        let mut s = plate();
        s.execute(
            "model.material.edit",
            &json!({"name": "Ceramic", "elastic": {"type": "isotropic", "young": "60 GPa", "poisson": 0.3}, "density": "7500 kg/m³"}),
        )
        .unwrap();
        let procedure = json!({"type": "harmonic", "start_hz": 1e4, "stop_hz": 2e6, "points": 60, "damping": {"structural": 0.02}});
        s.execute("model.step.create", &json!({"name": "Sweep", "procedure": procedure, "boundary_conditions": ["x", "y", "bottom"]})).unwrap();
        let before = s.model.clone();
        let corner = *s.model.nodes().iter().find(|(_, n)| n.xyz[0] == 0.0 && n.xyz[1] == 0.0 && n.xyz[2] > 0.0009).unwrap().0;
        let good = || {
            let mut p = drive();
            p["nodes"] = json!([corner]);
            p["dielectric_loss"] = json!(0.02);
            p
        };
        let r = s.execute("solve.piezoelectric_response", &good()).unwrap();
        assert_eq!(s.model, before);
        assert_eq!((&r["step"], r["response"].as_array().unwrap().len()), (&json!("Sweep"), 60));
        // The check also speaks of the static step, which nothing loads.
        let warned: Vec<&str> = r["warnings"].as_array().unwrap().iter().filter_map(Value::as_str).collect();
        assert!(!warned.iter().any(|w| w.contains("Sweep") || w.contains("undamped")), "{warned:?}");
        let near = |v: &Value, want: f64, tolerance: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < tolerance, "{v} against {want}");
        let slow = &r["response"][0];
        near(&slow["frequency"], 1e4, 1e-12);
        let capacitance = 1800.0 * 8.854_187_812_8e-12 * 1e-4 / 1e-3;
        // Slow against the plate's first resonance across its width, near 70 kHz for its half.
        near(&slow["electrodes"][1]["impedance"]["amplitude"], 1.0 / (std::f64::consts::TAU * 1e4 * capacitance), 0.02);
        near(&slow["electrodes"][1]["voltage"]["amplitude"], 1000.0, 1e-12);
        near(&slow["electrodes"][1]["voltage"]["phase"], 180.0, 1e-12);
        assert_eq!(slow["electrodes"][0]["impedance"], Value::Null);
        near(&slow["nodes"][0]["displacement"]["amplitude"][2], 370e-12 * 1e6, 0.02);
        near(&slow["nodes"][0]["potential"]["amplitude"], 1000.0, 1e-12);
        assert!(r["response"].as_array().unwrap().iter().all(|f| f["power"].as_f64().unwrap() > 0.0), "{r}");
        let e = &r["extremes"][0];
        assert_eq!((r["extremes"].as_array().unwrap().len(), &e["set"]), (1, &json!("top")));
        assert!(e["resonance"]["impedance"].as_f64().unwrap() < e["antiresonance"]["impedance"].as_f64().unwrap(), "{e}");

        for (key, bad) in [
            ("step", json!("Hold")),
            ("dielectric_loss", json!(-1)),
            ("electrodes", json!([{"set": "bottom", "voltage": 0}])),
            ("electrodes", json!([{"set": "all", "voltage": 1}])),
            ("regions", json!([])),
            ("nodes", json!([99999])),
            ("max_dofs", json!(5)),
            ("max_factor_entries", json!(3)),
        ] {
            let mut p = good();
            p[key] = bad.clone();
            assert!(s.execute("solve.piezoelectric_response", &p).is_err(), "expected an error for {key} = {bad}");
        }
    }

    #[test]
    fn hostile_params_are_errors() {
        let mut s = plate();
        s.execute("solve.piezoelectric", &drive()).unwrap();
        for (key, bad) in [
            ("step", json!("none")),
            ("regions", json!([])),
            ("regions", json!([{"set": "all"}])),
            ("electrodes", json!([])),
            ("electrodes", json!([{"set": "bottom"}])),
            ("electrodes", json!([{"set": "bottom", "voltage": 0, "charge": 0}])),
            ("electrodes", json!([{"set": "bottom", "charge": 0}])),
            ("electrodes", json!([{"set": "absent", "voltage": 0}])),
            ("nodes", json!([99999])),
            ("max_dofs", json!(5)),
            ("max_factor_entries", json!(3)),
        ] {
            let mut p = drive();
            p[key] = bad.clone();
            assert!(s.execute("solve.piezoelectric", &p).is_err(), "expected an error for {key} = {bad}");
        }
        for (key, bad) in
            [("set", json!("absent")), ("poling", json!([0, 0, 0])), ("d33", json!(1)), ("d31", json!("much")), ("permittivity_along", json!(0))]
        {
            let mut p = drive();
            p["regions"][0][key] = bad.clone();
            assert!(s.execute("solve.piezoelectric", &p).is_err(), "expected an error for {key} = {bad}");
        }
        assert!(s.execute("solve.piezoelectric", &json!({})).is_err());
    }
}
