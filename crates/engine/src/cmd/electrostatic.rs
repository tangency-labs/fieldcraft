//! `solve.electrostatic`: the field between charged conductors, and their capacitances
//! ([`fieldcraft_solver::electrostatic`]).

use fieldcraft_model::Extent;
use fieldcraft_solver::{Conductor, Dielectric, DielectricState, ElectrostaticInput, ElectrostaticResult, Held, solve_electrostatic};
use serde::Deserialize;
use serde_json::{Value, json};

use super::solve::{limits, threads, with_threads};
use super::{labels, opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most nodes whose potential and field one reply gives.
const MAX_NODES: usize = 1000;

pub const ELECTROSTATIC: CommandSpec = CommandSpec {
    id: "solve.electrostatic",
    label: "Electrostatic Field",
    params: r#"{"conductors": [{"set": "Anode", "potential": "5 kV"}, {"set": "Cathode", "potential": 0}, {"set": "Shield", "charge": 0}], "dielectrics"?: [{"set": "Insulator", "material": "PTFE"}], "section"?: "solid" | "plane" | "axisymmetric", "thickness"?: "10 mm", "set"?: "Gap", "nodes"?: [5], "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — the electrostatic field in the meshed space between `conductors`, each a set of faces, edges, nodes or elements at one potential: a given one, or for a conductor that floats the one its total `charge` gives it. At least one has a potential, which the others are measured against. `dielectrics` gives sets of elements the relative permittivity of a material (model.material.create `electromagnetic`); every other element is vacuum. The solid elements of `set` (every one when it is left out) are solved, or with `section` the 2D ones: a "plane" section of `thickness` (1 m when left out), or an "axisymmetric" one that revolves about the Y axis. No field line crosses the mesh's boundary where no conductor is: a symmetry plane, or a boundary far away. The reply gives each conductor's potential and charge, Maxwell's capacitance matrix by rows in the conductors' order (charge i for 1 V on conductor j and 0 on the others), the energy, the largest field at an integration point, in all and in each dielectric, and the potential and field at `nodes`. An axisymmetric result is of the full turn; charges, capacitances and energy are of the part that is meshed. Nothing is stored. Theory: Jackson, Classical Electrodynamics (1999)"#,
    form: Some(super::forms::SOLVE_ELECTROSTATIC),
    kind: CommandKind::Session,
    requires: &[Requirement::Mesh],
    run,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ConductorRow {
    set: String,
    potential: Option<f64>,
    charge: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct DielectricRow {
    set: String,
    material: String,
}

fn section(p: &Value) -> Result<Option<Extent>> {
    let thickness: Option<f64> = opt(p, "thickness")?;
    let section = match opt::<String>(p, "section")?.as_deref() {
        None | Some("solid") => None,
        Some("plane") => return Ok(Some(Extent::Thickness(thickness.unwrap_or(1.0)))),
        Some("axisymmetric") => Some(Extent::Revolved),
        Some(other) => return Err(EngineError::invalid("section", format!("must be solid, plane or axisymmetric, not `{other}`"))),
    };
    if thickness.is_some() {
        return Err(EngineError::invalid("thickness", "only a plane section has one"));
    }
    Ok(section)
}

/// The field that `conductors`, `dielectrics`, `section`, `thickness` and `set` describe.
pub(super) fn field(p: &Value) -> Result<ElectrostaticInput> {
    let conductors = req::<Vec<ConductorRow>>(p, "conductors")?
        .into_iter()
        .map(|c| match (c.potential, c.charge) {
            (Some(v), None) => Ok(Conductor { set: c.set, held: Held::Potential(v) }),
            (None, Some(q)) => Ok(Conductor { set: c.set, held: Held::Charge(q) }),
            _ => Err(EngineError::invalid("conductors", format!("`{}` needs a potential or a charge, and not both", c.set))),
        })
        .collect::<Result<Vec<_>>>()?;
    let dielectrics = opt::<Vec<DielectricRow>>(p, "dielectrics")?
        .unwrap_or_default()
        .into_iter()
        .map(|d| Dielectric { set: d.set, material: d.material })
        .collect();
    Ok(ElectrostaticInput { conductors, dielectrics, section: section(p)?, region: opt(p, "set")? })
}

/// Each conductor's potential and charge.
pub(super) fn states(input: &ElectrostaticInput, r: &ElectrostaticResult) -> Vec<Value> {
    let both = input.conductors.iter().zip(&r.conductors);
    both.map(|(c, state)| json!({"set": c.set, "potential": state.potential, "charge": state.charge})).collect()
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let input = field(p)?;
    let nodes = match p.get("nodes") {
        None | Some(Value::Null) => Vec::new(),
        Some(_) => labels(p, "nodes", MAX_NODES)?,
    };
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_electrostatic(model, &input, &limits))?;
    let at = nodes
        .iter()
        .map(|n| {
            let i = r.nodes.binary_search(n).map_err(|_| EngineError::invalid("nodes", format!("node {n} is not in the mesh that is solved")))?;
            Ok(json!({"node": n, "potential": r.potential.get(i), "field": r.field.get(i)}))
        })
        .collect::<Result<Vec<Value>>>()?;
    let largest = |d: &DielectricState| json!({"element": d.element, "value": d.largest_field});
    let dielectrics: Vec<Value> = input
        .dielectrics
        .iter()
        .zip(&r.dielectrics)
        .filter_map(|(d, state)| {
            let state = state.as_ref()?;
            Some(json!({"set": d.set, "material": d.material, "energy": state.energy, "max_field": largest(state)}))
        })
        .collect();
    // The first of the largest.
    let strongest = r.dielectrics.iter().flatten().chain(&r.vacuum).fold(None::<&DielectricState>, |best, d| match best {
        Some(b) if b.largest_field >= d.largest_field => Some(b),
        _ => Some(d),
    });
    Ok(json!({
        "conductors": states(&input, &r),
        "capacitance": r.capacitance,
        "energy": r.energy,
        "max_field": strongest.map(largest),
        "dielectrics": dielectrics,
        "nodes": at,
        "equations": r.stats.equations,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two plates 2 mm apart, 10 mm high and 30 mm deep, with PTFE in the half by the first.
    #[test]
    fn plates_have_their_capacitance() {
        let mut s = Session::default();
        let corners = json!([[0, 0, 0], [2, 0, 0], [2, 10, 0], [0, 10, 0]]);
        let edges = json!([{"corners": [2, 3], "name": "right"}, {"corners": [1, 4], "name": "left"}]);
        s.execute("mesh.block", &json!({"body": "Gap", "kind": "quad4", "corners": corners, "divisions": [2, 1], "edges": edges})).unwrap();
        for name in ["left", "right"] {
            s.execute("model.set.create", &json!({"name": name, "geometry": [{"body": "Gap", "edge": name}]})).unwrap();
        }
        let near_left = |e: &fieldcraft_model::Element, m: &fieldcraft_model::Model| e.nodes.iter().any(|n| m.nodes()[n].xyz[0] == 0.0);
        let half: Vec<u32> = s.model.elements().iter().filter(|(_, e)| near_left(e, &s.model)).map(|(l, _)| *l).collect();
        assert_eq!(half.len(), 1);
        s.execute("model.set.create", &json!({"name": "Sheet", "elements": half})).unwrap();
        s.execute("model.material.create", &json!({"name": "PTFE", "electromagnetic": {"permittivity": 2.1}})).unwrap();
        s.execute("model.material.create", &json!({"name": "Plain", "density": "1000 kg/m³"})).unwrap();
        let before = s.model.clone();
        let corner = *s.model.nodes().iter().find(|(_, n)| n.xyz == [0.0; 3]).unwrap().0;
        let p = json!({"conductors": [{"set": "left", "potential": "2 kV"}, {"set": "right", "potential": 0}],
            "dielectrics": [{"set": "Sheet", "material": "PTFE"}], "section": "plane", "thickness": 30, "nodes": [corner]});
        let r = s.execute("solve.electrostatic", &p).unwrap();
        let near = |v: &Value, want: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < 1e-9, "{v} vs {want}");
        let c = fieldcraft_model::VACUUM_PERMITTIVITY * 0.01 * 0.03 / (0.001 / 2.1 + 0.001);
        near(&r["capacitance"][0][0], c);
        near(&r["capacitance"][1][0], -c);
        near(&r["conductors"][0]["charge"], 2000.0 * c);
        near(&r["conductors"][0]["potential"], 2000.0);
        // mJ in the reply.
        near(&r["energy"], 1e3 * 0.5 * c * 4e6);
        // 2 kV over the air and the sheet, whose field is less by its permittivity.
        let air = 2000.0 / (0.001 / 2.1 + 0.001);
        near(&r["max_field"]["value"], air);
        near(&r["dielectrics"][0]["max_field"]["value"], air / 2.1);
        near(&r["nodes"][0]["field"][0], air / 2.1);
        near(&r["nodes"][0]["potential"], 2000.0);

        // The same charge on a plate that floats.
        let mut floating = p.clone();
        floating["conductors"][0] = json!({"set": "left", "charge": r["conductors"][0]["charge"]});
        near(&s.execute("solve.electrostatic", &floating).unwrap()["conductors"][0]["potential"], 2000.0);
        assert_eq!(s.model, before);

        for (key, bad) in [
            ("conductors", json!([])),
            ("conductors", json!([{"set": "left"}])),
            ("conductors", json!([{"set": "left", "potential": 1, "charge": 1}])),
            ("conductors", json!([{"set": "left", "charge": 1}])),
            ("conductors", json!([{"set": "none", "potential": 1}])),
            ("conductors", json!([{"set": "left", "potential": "1 mm"}])),
            ("dielectrics", json!([{"set": "Sheet", "material": "Plain"}])),
            ("dielectrics", json!([{"set": "left", "material": "PTFE"}])),
            ("section", json!("solid")),
            ("section", json!("axisymmetric")),
            ("section", json!("round")),
            ("thickness", json!(0)),
            ("set", json!("none")),
            ("nodes", json!([4_000_000])),
            ("max_dofs", json!(3)),
            ("max_factor_entries", json!(0)),
        ] {
            let mut p = p.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.electrostatic", &p).is_err(), "{key}: {bad}");
        }
    }
}
