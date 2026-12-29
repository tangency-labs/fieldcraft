//! `solve.bone_remodelling`: how bone grows and withers under its loads
//! ([`fieldcraft_solver::remodelling`]).

use fieldcraft_solver::{LoadCase, RemodellingInput, solve_remodelling};
use serde::Deserialize;
use serde_json::{Value, json};

use super::solve::{limits, threads, with_threads};
use super::{labels, opt, optional_number, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most nodes one reply lists.
const MAX_NODES: usize = 1000;
/// Most time increments, each a row of the reply.
const MAX_INCREMENTS: usize = 1000;
/// Time increments when none are given.
const INCREMENTS: usize = 100;
/// γ in E ∝ ρ^γ (Carter & Hayes 1977).
const EXPONENT: f64 = 3.0;
/// The least density, near none, and that of cortical bone, kg/m³ (Weinans, Huiskes &
/// Grootenboer 1992).
const LEAST: f64 = 10.0;
const MOST: f64 = 1740.0;

pub const BONE_REMODELLING: CommandSpec = CommandSpec {
    id: "solve.bone_remodelling",
    label: "Bone Remodelling",
    params: r#"{"set": "Femur", "cases": [{"step": "Stand", "weight": 1}], "reference_density": 1200, "stimulus": 4, "rate": 1, "days": 365, "exponent": 3, "start_density"?: 800, "least_density": 10, "most_density": 1740, "lazy_zone": 0, "increments": 100, "nodes"?: [5], "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — how bone grows where it is loaded and withers where it is not, around an implant for example (strain-adaptive remodelling after Huiskes): at every node of the `set` the apparent density changes until the strain energy per mass, averaged over the load `cases` (static steps, each by its `weight`, how often it comes), is the homeostatic `stimulus` (J/kg). `rate` is the change of density per day and per J/kg off balance, `lazy_zone` the share of the stimulus on either side in which nothing happens. The bone has its material's Young's modulus at the `reference_density` and that times (density/reference)^`exponent` elsewhere. `start_density` is the reference density when left out. Returns the mass over time (`increments`), whether the bone `settled`, the lowest and highest density and the asked `nodes`. Stores nothing"#,
    form: Some(super::forms::SOLVE_BONE_REMODELLING),
    kind: CommandKind::Session,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct CaseRow {
    step: String,
    weight: Option<f64>,
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let cases: Vec<CaseRow> = req(p, "cases")?;
    let reference_density: f64 = req(p, "reference_density")?;
    let increments: usize = opt(p, "increments")?.unwrap_or(INCREMENTS);
    if increments == 0 || increments > MAX_INCREMENTS {
        return Err(EngineError::invalid("increments", format!("must be a whole number from 1 to {MAX_INCREMENTS}, got {increments}")));
    }
    let input = RemodellingInput {
        set: req(p, "set")?,
        cases: cases.into_iter().map(|c| LoadCase { step: c.step, weight: c.weight.unwrap_or(1.0) }).collect(),
        reference_density,
        exponent: optional_number(p, "exponent", EXPONENT)?,
        start_density: optional_number(p, "start_density", reference_density)?,
        least_density: optional_number(p, "least_density", LEAST)?,
        most_density: optional_number(p, "most_density", MOST)?,
        stimulus: req(p, "stimulus")?,
        lazy: optional_number(p, "lazy_zone", 0.0)?,
        rate: req(p, "rate")?,
        duration: req(p, "days")?,
        increments,
    };
    let nodes = match p.get("nodes") {
        None | Some(Value::Null) => Vec::new(),
        Some(_) => labels(p, "nodes", MAX_NODES)?,
    };
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_remodelling(model, &input, &limits))?;
    let at = nodes
        .iter()
        .map(|n| {
            // The nodes are in ascending order.
            let i = r.nodes.binary_search(n).map_err(|_| EngineError::invalid("nodes", format!("node {n} is not in the bone")))?;
            Ok(json!({"node": n, "density": r.density.get(i), "stimulus": r.stimulus.get(i)}))
        })
        .collect::<Result<Vec<Value>>>()?;
    let increments: Vec<Value> =
        r.increments.iter().map(|i| json!({"day": i.time, "mass": i.mass, "largest_change": i.change, "active_nodes": i.active})).collect();
    // The first of the lowest and of the highest.
    let extreme = |better: fn(f64, f64) -> bool| {
        r.nodes.iter().zip(&r.density).fold(None, |best: Option<(u32, f64)>, (n, d)| match best {
            Some((_, b)) if !better(*d, b) => best,
            _ => Some((*n, *d)),
        })
    };
    let place = |found: Option<(u32, f64)>| found.map(|(node, density)| json!({"node": node, "density": density}));
    Ok(json!({
        "equations": r.stats.equations,
        "start_mass": r.start_mass,
        "increments": increments,
        "settled": r.settled,
        "lowest": place(extreme(|a, b| a < b)),
        "highest": place(extreme(|a, b| a > b)),
        "nodes": at,
        "warnings": r.warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    const YOUNG: f64 = 5e9;

    /// A cube of bone 10 mm wide, pressed at its top by `pressure` in Pa.
    fn cube(pressure: f64) -> Session {
        let mut s = Session::default();
        let corners = json!([[0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0], [0, 0, 10], [10, 0, 10], [10, 10, 10], [0, 10, 10]]);
        for (command, params) in [
            ("mesh.block", json!({"body": "Cube", "kind": "hex8", "corners": corners, "divisions": [2, 2, 2]})),
            ("model.material.create", json!({"name": "Bone", "elastic": {"type": "isotropic", "young": "5 GPa", "poisson": 0.3}})),
        ] {
            s.execute(command, &params).unwrap();
        }
        let elements: Vec<u32> = s.model.elements().keys().copied().collect();
        s.execute("model.set.create", &json!({"name": "all", "elements": elements})).unwrap();
        for (name, axis) in [("x", 0), ("y", 1), ("bottom", 2)] {
            let nodes: Vec<u32> = s.model.nodes().iter().filter(|(_, n)| n.xyz[axis].abs() < 1e-9).map(|(l, _)| *l).collect();
            s.execute("model.set.create", &json!({"name": name, "nodes": nodes})).unwrap();
        }
        s.execute("model.section.create", &json!({"name": "cube", "set": "all", "material": "Bone", "kind": {"type": "solid"}})).unwrap();
        for (name, plane) in [("x", "x"), ("y", "y"), ("bottom", "z")] {
            s.execute("model.boundary_condition.create", &json!({"name": name, "type": "symmetry", "target": {"set": name}, "plane": plane}))
                .unwrap();
        }
        let faces: Vec<Value> = s
            .model
            .elements()
            .iter()
            .flat_map(|(label, e)| {
                e.kind.faces().iter().enumerate().map(move |(i, face)| (*label, i + 1, face.iter().map(|k| e.nodes[*k]).collect::<Vec<u32>>()))
            })
            .filter(|(_, _, nodes)| nodes.iter().all(|n| (s.model.node(*n).unwrap().xyz[2] - 0.01).abs() < 1e-9))
            .map(|(element, face, _)| json!({"element": element, "face": face}))
            .collect();
        s.execute("model.set.create", &json!({"name": "top", "faces": faces})).unwrap();
        s.execute("model.load.create", &json!({"name": "press", "type": "pressure", "set": "top", "magnitude": format!("{pressure} Pa")})).unwrap();
        let held = json!(["x", "y", "bottom"]);
        s.execute("model.step.create", &json!({"name": "Stand", "procedure": {"type": "static"}, "boundary_conditions": held, "loads": ["press"]}))
            .unwrap();
        s
    }

    fn year() -> Value {
        json!({"set": "all", "cases": [{"step": "Stand"}], "reference_density": "1000 kg/m^3", "start_density": "800 kg/m^3",
            "stimulus": 4, "rate": 1, "days": 5000, "increments": 200})
    }

    /// In balance σ² ρ₀³/(2 E₀ ρ⁴) = k; the densities are in the display's units.
    #[test]
    fn a_pressed_cube_comes_to_its_balance() {
        let stress = (2.0 * YOUNG * 4.0 * 1200f64.powi(4) / 1e9).sqrt();
        let mut s = cube(stress);
        let before = s.model.clone();
        let mut p = year();
        p["nodes"] = json!([1]);
        let r = s.execute("solve.bone_remodelling", &p).unwrap();
        assert_eq!(r["settled"], json!(true));
        // The display is in t/mm³ and t.
        let near = |v: &Value, want: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < 5e-3, "{v} against {want}");
        near(&r["nodes"][0]["density"], 1200e-12);
        near(&r["lowest"]["density"], 1200e-12);
        near(&r["highest"]["density"], 1200e-12);
        near(&r["start_mass"], 800e-6 * 1e-3);
        let last = r["increments"].as_array().unwrap().last().unwrap().clone();
        near(&last["mass"], 1200e-6 * 1e-3);
        assert!((r["nodes"][0]["stimulus"].as_f64().unwrap() - 4.0).abs() < 0.05);
        assert_eq!(r["warnings"], json!([]));
        assert_eq!(s.model, before);
    }

    #[test]
    fn hostile_params_are_errors() {
        let mut s = cube(1e6);
        s.execute("solve.bone_remodelling", &year()).unwrap();
        for (key, bad) in [
            ("set", json!("absent")),
            ("set", json!("x")),
            ("cases", json!([])),
            ("cases", json!([{"step": "none"}])),
            ("cases", json!([{"step": "Stand", "weight": 0}])),
            ("cases", json!([{"step": "Stand", "often": 1}])),
            ("reference_density", json!(0)),
            ("start_density", json!("1 kg/m^3")),
            ("least_density", json!(-1)),
            ("most_density", json!("5 kg/m^3")),
            ("exponent", json!(0)),
            ("stimulus", json!(0)),
            ("lazy_zone", json!(1)),
            ("rate", json!("fast")),
            ("days", json!(-1)),
            ("increments", json!(0)),
            ("increments", json!(1_000_000)),
            ("nodes", json!([99999])),
            ("max_dofs", json!(5)),
            ("max_factor_entries", json!(3)),
        ] {
            let mut p = year();
            p[key] = bad.clone();
            assert!(s.execute("solve.bone_remodelling", &p).is_err(), "expected an error for {key} = {bad}");
        }
        assert!(s.execute("solve.bone_remodelling", &json!({})).is_err());
    }
}
