//! `solve.piezoelectric`: a structure with poled ceramic between electrodes, an actuator or a
//! sensor ([`fieldcraft_solver::piezo`]).

use fieldcraft_solver::{Electrode, ElectrodeCondition, PiezoInput, PiezoRegion, solve_piezoelectric};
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

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step: Option<String> = opt(p, "step")?;
    let regions: Vec<RegionRow> = req(p, "regions")?;
    let electrodes: Vec<ElectrodeRow> = req(p, "electrodes")?;
    let input = PiezoInput {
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
    };
    let nodes = match p.get("nodes") {
        None | Some(Value::Null) => Vec::new(),
        Some(_) => labels(p, "nodes", MAX_NODES)?,
    };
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
