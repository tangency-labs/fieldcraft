//! `solve.consolidation`: the settlement of a porous solid as the fluid in its pores drains
//! ([`fieldcraft_solver::consolidation`]).

use fieldcraft_solver::consolidation::MAX_HISTORY_NODES;
use fieldcraft_solver::{ConsolidationInput, solve_consolidation};
use serde_json::{Value, json};

use super::solve::{limits, threads, with_threads};
use super::{labels, opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, Result, Session};

const DEFAULT_STAGES: usize = 8;
const DEFAULT_INCREMENTS: usize = 10;

pub const CONSOLIDATION: CommandSpec = CommandSpec {
    id: "solve.consolidation",
    label: "Consolidation",
    params: r#"{"step": "Load", "conductivity": "1e-8 m/s", "fluid_weight": "9800 N/m³", "drained": ["Top"], "duration": "3e7 s", "biot"?: 1, "porosity"?: 0.4, "fluid_bulk_modulus"?: "2.2 GPa", "stages"?: 8, "increments"?: 10, "nodes"?: [5], "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — how a soil, or any porous elastic solid full of fluid, settles over time as the fluid drains out (Biot's theory). Takes a static step's loads, in full and constant from t = 0, and boundary conditions; the materials' elastic constants are the drained skeleton's. `conductivity` is the hydraulic conductivity and `fluid_weight` the fluid's unit weight; the fluid leaves through the `drained` sets of faces, edges or nodes, where its pressure stays zero, and no other surface lets it through. `biot` is Biot's coefficient (1 for grains that do not compress); it below 1, or a `fluid_bulk_modulus` (a fluid that does not compress without one), needs the `porosity`. The history has `stages` stages of `increments` increments, each stage's twice as long as the one before, to the `duration`. Needs tet10, hex20, or plane strain or axisymmetric tri6 or quad8 elements. Replies with the `times`, the mean pore pressure over the volume and the largest one at each, the largest displacement at the end, and for up to 100 `nodes` the histories of their displacement and pore pressure. Nothing is stored"#,
    form: Some(super::forms::SOLVE_CONSOLIDATION),
    kind: CommandKind::Session,
    requires: &[Requirement::Analysable, Requirement::ElementMaterial, Requirement::ElementSection, Requirement::Step],
    run,
};

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let step: Option<String> = opt(p, "step")?;
    let input = ConsolidationInput {
        conductivity: req(p, "conductivity")?,
        fluid_weight: req(p, "fluid_weight")?,
        fluid_bulk_modulus: opt(p, "fluid_bulk_modulus")?,
        porosity: opt(p, "porosity")?,
        biot: opt(p, "biot")?.unwrap_or(1.0),
        drained: req(p, "drained")?,
        duration: req(p, "duration")?,
        stages: opt(p, "stages")?.unwrap_or(DEFAULT_STAGES),
        increments: opt(p, "increments")?.unwrap_or(DEFAULT_INCREMENTS),
        nodes: match p.get("nodes") {
            None | Some(Value::Null) => Vec::new(),
            Some(_) => labels(p, "nodes", MAX_HISTORY_NODES)?,
        },
    };
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_consolidation(model, step.as_deref(), &input, &limits))?;
    // The first of the largest.
    let size = |u: &[f64; 3]| u.iter().map(|x| x * x).sum::<f64>().sqrt();
    let largest = r.nodes.iter().zip(&r.displacement).fold(None, |best: Option<(u32, f64)>, (n, u)| match best {
        Some((_, b)) if size(u) <= b => best,
        _ => Some((*n, size(u))),
    });
    let peak: Vec<Value> = r.peak_pressure.iter().map(|(node, value)| json!({"node": node, "value": value})).collect();
    let nodes: Vec<Value> =
        r.histories.iter().map(|h| json!({"node": h.node, "displacement": h.displacement, "pore_pressure": h.pressure})).collect();
    Ok(json!({
        "step": r.step,
        "equations": r.stats.equations,
        "times": r.times,
        "mean_pore_pressure": r.mean_pressure,
        "peak_pore_pressure": peak,
        "max_displacement": largest.map(|(node, value)| json!({"node": node, "value": value})),
        "nodes": nodes,
        "warnings": r.warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A clay layer 2 m thick on rock, in millimetres, loaded with 0.1 MPa and drained at its top.
    fn clay() -> Session {
        let mut s = Session::default();
        let corners = json!([[0, 0, 0], [200, 0, 0], [200, 200, 0], [0, 200, 0], [0, 0, 2000], [200, 0, 2000], [200, 200, 2000], [0, 200, 2000]]);
        for (command, params) in [
            ("mesh.block", json!({"body": "Clay", "kind": "hex20", "corners": corners, "divisions": [1, 1, 10]})),
            ("model.material.create", json!({"name": "Clay", "elastic": {"type": "isotropic", "young": 10, "poisson": 0.25}})),
        ] {
            s.execute(command, &params).unwrap();
        }
        let elements: Vec<u32> = s.model.elements().keys().copied().collect();
        s.execute("model.set.create", &json!({"name": "all", "elements": elements})).unwrap();
        for (name, axis, at) in [("x0", 0, 0.0), ("x1", 0, 0.2), ("y0", 1, 0.0), ("y1", 1, 0.2), ("base", 2, 0.0), ("top", 2, 2.0)] {
            let nodes: Vec<u32> = s.model.nodes().iter().filter(|(_, n)| (n.xyz[axis] - at).abs() < 1e-9).map(|(l, _)| *l).collect();
            s.execute("model.set.create", &json!({"name": name, "nodes": nodes})).unwrap();
        }
        s.execute("model.section.create", &json!({"name": "clay", "set": "all", "material": "Clay", "kind": {"type": "solid"}})).unwrap();
        for (name, plane) in [("x0", "x"), ("x1", "x"), ("y0", "y"), ("y1", "y"), ("base", "z")] {
            s.execute("model.boundary_condition.create", &json!({"name": name, "type": "symmetry", "target": {"set": name}, "plane": plane}))
                .unwrap();
        }
        let conditions = ["x0", "x1", "y0", "y1", "base"];
        let mut faces = Vec::new();
        for (label, e) in s.model.elements() {
            for face in 1..=6u8 {
                let nodes = s.model.face_nodes(fieldcraft_model::ElementFace { element: *label, face }).unwrap();
                if e.nodes.len() == 20 && nodes.iter().all(|n| s.model.node(*n).unwrap().xyz[2] > 1.999) {
                    faces.push(json!({"element": label, "face": face}));
                }
            }
        }
        assert_eq!(faces.len(), 1);
        s.execute("model.set.create", &json!({"name": "surface", "faces": faces})).unwrap();
        s.execute("model.load.create", &json!({"name": "fill", "type": "pressure", "set": "surface", "magnitude": 0.1})).unwrap();
        s.execute(
            "model.step.create",
            &json!({"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": conditions, "loads": ["fill"]}),
        )
        .unwrap();
        s
    }

    /// The clay settles by P L/M in the end, M = 12 MPa: 0.1 · 2000/12 mm, all but the last of it by a
    /// time factor of 2, and with units typed or not.
    #[test]
    fn a_clay_layer_settles_by_its_drained_stiffness() {
        let mut s = clay();
        let before = s.model.clone();
        let top = *s.model.nodes().iter().find(|(_, n)| n.xyz[2] > 1.999).unwrap().0;
        // c = k M/γ = 1e-8 · 12e6/1e4 = 1.2e-5 m²/s, so T = 2 is at 2 · 4/1.2e-5 s.
        let duration = 8.0 / 1.2e-5;
        let good = json!({"conductivity": "1e-8 m/s", "fluid_weight": "10000 N/m³", "drained": ["top"], "duration": format!("{duration} s"), "nodes": [top]});
        let r = s.execute("solve.consolidation", &good).unwrap();
        let end = r["max_displacement"]["value"].as_f64().unwrap();
        let want = 0.1 * 2000.0 / 12.0;
        // The part left is the series' first term, 8/π² e^{−π² T/4}.
        let left = 8.0 / std::f64::consts::PI.powi(2) * (-std::f64::consts::PI.powi(2) / 2.0).exp();
        assert!((end / want - (1.0 - left)).abs() < 1e-3, "{end} against {want}");
        let times = r["times"].as_array().unwrap();
        assert_eq!(times.len(), 80);
        // The fluid carries the whole load at first, in MPa, and next to nothing at the end.
        let mean = |i: usize| r["mean_pore_pressure"][i].as_f64().unwrap();
        assert!(mean(0) > 0.09 && mean(0) < 0.101, "{}", mean(0));
        assert!(mean(79) < 0.001 && mean(79) > 0.0, "{}", mean(79));
        assert!((r["nodes"][0]["displacement"][79][2].as_f64().unwrap() + end).abs() < 1e-6 * end, "{r}");
        assert_eq!(r["nodes"][0]["pore_pressure"][79], json!(0.0));
        assert_eq!(s.model, before);
    }

    #[test]
    fn hostile_params_are_errors() {
        let mut s = clay();
        let good =
            json!({"conductivity": "1e-8 m/s", "fluid_weight": "10000 N/m³", "drained": ["top"], "duration": "1000 s", "stages": 1, "increments": 1});
        s.execute("solve.consolidation", &good).unwrap();
        for (key, bad) in [
            ("step", json!("none")),
            ("conductivity", json!(0)),
            ("conductivity", json!("fast")),
            ("fluid_weight", json!(-1)),
            ("fluid_bulk_modulus", json!("2 GPa")),
            ("biot", json!(0)),
            ("biot", json!(1.5)),
            ("porosity", json!(1)),
            ("drained", json!([])),
            ("drained", json!(["absent"])),
            ("duration", json!(0)),
            ("stages", json!(0)),
            ("stages", json!(1000)),
            ("increments", json!(0)),
            ("nodes", json!([99999])),
            ("max_dofs", json!(5)),
        ] {
            let mut p = good.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.consolidation", &p).is_err(), "expected an error for {key} = {bad}");
        }
        assert!(s.execute("solve.consolidation", &json!({})).is_err());
    }
}
