//! `solve.fracture`: where a brittle part cracks and what it still carries, with a damage field in
//! place of the crack ([`fieldcraft_solver::phase_field`]).

use fieldcraft_solver::phase_field::CRACKED;
use fieldcraft_solver::{FractureInput, FractureRegion, solve_fracture};
use serde::Deserialize;
use serde_json::{Value, json};

use super::solve::{limits, threads, with_threads};
use super::{labels, opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most nodes one reply lists.
const MAX_NODES: usize = 1000;
/// Most load increments, each a row of the reply.
const MAX_INCREMENTS: usize = 1000;
/// Load increments when none are given.
const INCREMENTS: usize = 50;
/// Turns between the displacements and the damage per increment when none are given.
const PASSES: usize = 2000;

pub const FRACTURE: CommandSpec = CommandSpec {
    id: "solve.fracture",
    label: "Brittle Fracture",
    params: r#"{"step": "Pull", "regions": [{"set": "Plate", "toughness": "2700 N/m"}], "length": 0.5, "crack"?: "Slit", "watch"?: "Top", "increments": 50, "max_passes": 2000, "nodes"?: [5], "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — where a brittle part cracks and what it still carries: the loads and prescribed motions of a static step grow from zero to their full values in equal `increments` while cracks start, turn, branch and run by themselves, as a damage field from 0 (whole) to 1 (cracked) (the phase-field method). `regions` are the parts that can crack, solids or plane stress, plane strain or axisymmetric elements of an isotropic material, each with its toughness, the energy a crack takes per area (1 N/m = 1 J/m²); everything else stays whole. `length` is the width a crack is smeared over: elements where it may run at most half of it, and the part's strength in tension falls as 1/√length. `crack` is a set of faces, edges or nodes that is cracked from the start; `watch` a set whose reaction and mean displacement to give at every increment. Returns the `increments` (load factor, stored and crack energy, largest damage), the `peak` reaction, whether the part came `apart`, the `cracked` nodes and the asked `nodes`. Pull it by a displacement to follow the load down after the peak. No contact, plasticity or temperature loads; stores nothing"#,
    form: Some(super::forms::SOLVE_FRACTURE),
    kind: CommandKind::Session,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RegionRow {
    set: String,
    toughness: f64,
}

/// A whole number from 1 to `most`.
fn count(p: &Value, key: &str, default: usize, most: usize) -> Result<usize> {
    let n: usize = opt(p, key)?.unwrap_or(default);
    if n == 0 || n > most {
        return Err(EngineError::invalid(key, format!("must be a whole number from 1 to {most}, got {n}")));
    }
    Ok(n)
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step: Option<String> = opt(p, "step")?;
    let regions: Vec<RegionRow> = req(p, "regions")?;
    let input = FractureInput {
        regions: regions.into_iter().map(|r| FractureRegion { set: r.set, toughness: r.toughness }).collect(),
        length: req(p, "length")?,
        crack: opt(p, "crack")?,
        watch: opt(p, "watch")?,
        increments: count(p, "increments", INCREMENTS, MAX_INCREMENTS)?,
        max_passes: count(p, "max_passes", PASSES, fieldcraft_solver::phase_field::MAX_PASSES)?,
    };
    let nodes = match p.get("nodes") {
        None | Some(Value::Null) => Vec::new(),
        Some(_) => labels(p, "nodes", MAX_NODES)?,
    };
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_fracture(model, step.as_deref(), &input, &limits))?;
    let at = nodes
        .iter()
        .map(|n| {
            // The nodes are in ascending order.
            let i = r.nodes.binary_search(n).map_err(|_| EngineError::invalid("nodes", format!("node {n} belongs to no element of the analysis")))?;
            Ok(json!({"node": n, "displacement": r.displacement.get(i), "damage": r.damage.get(i)}))
        })
        .collect::<Result<Vec<Value>>>()?;
    let watched = input.watch.is_some();
    let increments: Vec<Value> = r
        .increments
        .iter()
        .map(|i| {
            let mut row = json!({
                "factor": i.factor,
                "stored_energy": i.stored,
                "crack_energy": i.crack,
                "max_damage": i.damage,
                "passes": i.passes,
                "settled": i.settled,
            });
            if watched && let Some(row) = row.as_object_mut() {
                row.insert("reaction".into(), json!(i.reaction));
                row.insert("displacement".into(), json!(i.displacement));
            }
            row
        })
        .collect();
    // The first of the largest.
    let size = |v: &[f64; 3]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
    let peak = r.increments.iter().filter(|_| watched).fold(None, |best: Option<(f64, f64)>, i| match best {
        Some((_, b)) if size(&i.reaction) <= b => best,
        _ => Some((i.factor, size(&i.reaction))),
    });
    let cracked: Vec<u32> = r.nodes.iter().zip(&r.damage).filter(|(_, d)| d.is_some_and(|d| d >= CRACKED)).map(|(n, _)| *n).collect();
    Ok(json!({
        "step": r.step,
        "equations": r.stats.equations,
        "increments": increments,
        "peak": peak.map(|(factor, reaction)| json!({"factor": factor, "reaction": reaction})),
        "apart": r.apart,
        "cracked": {"count": cracked.len(), "nodes": cracked.get(..cracked.len().min(MAX_NODES))},
        "nodes": at,
        "warnings": r.warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    const YOUNG: f64 = 210e9;
    const TOUGHNESS: f64 = 2700.0;
    /// In metres; the display is in millimetres.
    const LENGTH: f64 = 2e-4;

    /// A cube of 1 mm in uniaxial stress along Z, stretched by `stretch` metres.
    fn cube(stretch: f64) -> Session {
        let mut s = Session::default();
        let corners = json!([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]);
        for (command, params) in [
            ("mesh.block", json!({"body": "Cube", "kind": "hex8", "corners": corners, "divisions": [2, 2, 2]})),
            ("model.material.create", json!({"name": "Glass", "elastic": {"type": "isotropic", "young": "210 GPa", "poisson": 0}})),
        ] {
            s.execute(command, &params).unwrap();
        }
        let elements: Vec<u32> = s.model.elements().keys().copied().collect();
        s.execute("model.set.create", &json!({"name": "all", "elements": elements})).unwrap();
        for (name, axis, at) in [("x", 0, 0.0), ("y", 1, 0.0), ("bottom", 2, 0.0), ("top", 2, 0.001)] {
            let nodes: Vec<u32> = s.model.nodes().iter().filter(|(_, n)| (n.xyz[axis] - at).abs() < 1e-9).map(|(l, _)| *l).collect();
            s.execute("model.set.create", &json!({"name": name, "nodes": nodes})).unwrap();
        }
        s.execute("model.section.create", &json!({"name": "cube", "set": "all", "material": "Glass", "kind": {"type": "solid"}})).unwrap();
        for (name, plane) in [("x", "x"), ("y", "y"), ("bottom", "z")] {
            s.execute("model.boundary_condition.create", &json!({"name": name, "type": "symmetry", "target": {"set": name}, "plane": plane}))
                .unwrap();
        }
        let values = json!([null, null, stretch * 1e3, null, null, null]);
        s.execute("model.boundary_condition.create", &json!({"name": "pull", "type": "displacement", "target": {"set": "top"}, "values": values}))
            .unwrap();
        let held = json!(["x", "y", "bottom", "pull"]);
        s.execute("model.step.create", &json!({"name": "Pull", "procedure": {"type": "static"}, "boundary_conditions": held})).unwrap();
        s
    }

    fn pull() -> Value {
        json!({"regions": [{"set": "all", "toughness": "2700 N/m"}], "length": "0.2 mm", "watch": "top", "increments": 10})
    }

    /// The peak is (9/16) √(E Gc/(3 l)), at half the stretch; the reply is in the display's units.
    #[test]
    fn a_cube_has_the_strength_of_its_toughness_and_length() {
        let strongest = (TOUGHNESS / (3.0 * LENGTH * YOUNG)).sqrt();
        let mut s = cube(2.0 * strongest * 1e-3);
        let before = s.model.clone();
        let corner = *s.model.nodes().iter().find(|(_, n)| n.xyz.iter().all(|x| *x > 9e-4)).unwrap().0;
        let mut p = pull();
        p["nodes"] = json!([corner]);
        let r = s.execute("solve.fracture", &p).unwrap();
        let near = |v: &Value, want: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < 5e-3, "{v} against {want}");
        near(&r["peak"]["factor"], 0.5);
        near(&r["peak"]["reaction"], 9.0 / 16.0 * YOUNG * strongest * 1e-6);
        near(&r["increments"][4]["displacement"][2], strongest);
        near(&r["increments"][4]["reaction"][2], 9.0 / 16.0 * YOUNG * strongest * 1e-6);
        near(&r["increments"][4]["max_damage"], 0.25);
        near(&r["nodes"][0]["displacement"][2], 2.0 * strongest);
        near(&r["nodes"][0]["damage"], 4.0 / 7.0);
        assert_eq!(r["apart"], json!(false));
        assert_eq!(r["cracked"], json!({"count": 0, "nodes": []}));
        assert_eq!(r["warnings"], json!([]));
        assert_eq!(s.model, before);

        p["crack"] = json!("bottom");
        p.as_object_mut().unwrap().remove("watch");
        let r = s.execute("solve.fracture", &p).unwrap();
        assert!(r["cracked"]["count"].as_u64().unwrap() >= 9, "{}", r["cracked"]);
        assert_eq!(r["peak"], Value::Null);
        assert!(r["increments"][0].get("reaction").is_none());
    }

    #[test]
    fn hostile_params_are_errors() {
        let mut s = cube(1e-8);
        s.execute("solve.fracture", &pull()).unwrap();
        for (key, bad) in [
            ("step", json!("none")),
            ("regions", json!([])),
            ("regions", json!([{"set": "all"}])),
            ("regions", json!([{"set": "absent", "toughness": 1}])),
            ("regions", json!([{"set": "all", "toughness": 0}])),
            ("regions", json!([{"set": "all", "toughness": -1}])),
            ("length", json!(0)),
            ("length", json!("wide")),
            ("crack", json!("absent")),
            ("crack", json!("all")),
            ("watch", json!("absent")),
            ("increments", json!(0)),
            ("increments", json!(1_000_000)),
            ("increments", json!(-3)),
            ("max_passes", json!(0)),
            ("nodes", json!([99999])),
            ("max_dofs", json!(5)),
            ("max_factor_entries", json!(3)),
        ] {
            let mut p = pull();
            p[key] = bad.clone();
            assert!(s.execute("solve.fracture", &p).is_err(), "expected an error for {key} = {bad}");
        }
        assert!(s.execute("solve.fracture", &json!({})).is_err());
    }
}
