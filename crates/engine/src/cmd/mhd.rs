//! `solve.mhd_duct`: the flow of a liquid metal along a duct through a magnetic field
//! ([`fieldcraft_solver::mhd`]).

use fieldcraft_solver::{ConductingWall, Drive, DuctInput, solve_duct};
use serde::Deserialize;
use serde_json::{Value, json};

use super::solve::{limits, threads, with_threads};
use super::{labels, opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most nodes whose velocity one reply gives.
const MAX_NODES: usize = 1000;

pub const MHD_DUCT: CommandSpec = CommandSpec {
    id: "solve.mhd_duct",
    label: "Magnetohydrodynamic Duct",
    params: r#"{"material": "Galinstan", "conductivity": "3.3 MS/m", "field": [0, "0.5 T"], "pressure_gradient": "2 kPa/m" | "flow_rate": "1000 mm³/s", "walls"?: [{"set": "Copper", "conductivity": "58 MS/m", "thickness": "1 mm"}, {"set": "Electrode"}], "symmetry"?: ["Middle"], "set"?: "Bore", "nodes"?: [5], "max_dofs": 6000000, "max_factor_entries": 400000000, "threads": 8} — the steady laminar flow of a liquid that conducts electricity, such as a liquid metal, along a straight duct through a magnetic `field` across it, [Bx, By], far from the duct's ends. The 2D elements of `set` (every one when left out), in the XY plane, are the duct's section, or the part of it on one side of its symmetry planes; the liquid flows along Z. `material` gives its Newtonian viscosity, and its density for the Reynolds number; `conductivity` is the liquid's. Give the pressure's fall per length, or the volume that flows through the meshed section. Every edge of the section is an insulating wall but those of `walls`, sets of edges that conduct: with their own `conductivity` and `thickness`, or perfectly without the two; and those of `symmetry`, straight sets of edges that the field lies in or crosses at right angles. Needs a mesh and the material, and no section or step. Replies with the `pressure_gradient`, the `flow_rate`, the section's `area`, the `mean_velocity` and the `max_velocity`, the largest current density `max_current`, the shares of the pumping power lost to `viscous` friction, to the currents in the `liquid` and to those in the `walls` (`losses`), the `hartmann` number, on half the duct's size along the field, the `reynolds` number, and the `velocity` at each of `nodes`. Nothing is stored"#,
    form: Some(super::forms::SOLVE_MHD_DUCT),
    kind: CommandKind::Session,
    requires: &[Requirement::Mesh, Requirement::Material],
    run,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct WallRow {
    set: String,
    conductivity: Option<f64>,
    thickness: Option<f64>,
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let limits = limits(s, p)?;
    let drive = match (opt(p, "pressure_gradient")?, opt(p, "flow_rate")?) {
        (Some(g), None) => Drive::PressureGradient(g),
        (None, Some(q)) => Drive::FlowRate(q),
        _ => return Err(EngineError::Params("give one of `pressure_gradient` and `flow_rate`".into())),
    };
    let walls = opt::<Vec<WallRow>>(p, "walls")?
        .unwrap_or_default()
        .into_iter()
        .map(|w| {
            let conductance = match (w.conductivity, w.thickness) {
                (Some(c), Some(t)) if c > 0.0 && t > 0.0 => c * t,
                (None, None) => f64::INFINITY,
                _ => {
                    let why = format!("`{}` needs a positive conductivity and thickness, or neither for a perfect conductor", w.set);
                    return Err(EngineError::invalid("walls", why));
                }
            };
            Ok(ConductingWall { set: w.set, conductance })
        })
        .collect::<Result<Vec<_>>>()?;
    let input = DuctInput {
        material: req(p, "material")?,
        conductivity: req(p, "conductivity")?,
        field: req(p, "field")?,
        drive,
        region: opt(p, "set")?,
        walls,
        symmetry: opt(p, "symmetry")?.unwrap_or_default(),
    };
    let nodes = match p.get("nodes") {
        None | Some(Value::Null) => Vec::new(),
        Some(_) => labels(p, "nodes", MAX_NODES)?,
    };
    let model = &s.model;
    let r = with_threads(threads(s, p)?, || solve_duct(model, &input, &limits))?;
    let at = nodes
        .iter()
        .map(|n| {
            let i = r.nodes.binary_search(n).map_err(|_| EngineError::invalid("nodes", format!("node {n} is not in the section")))?;
            Ok(json!({"node": n, "velocity": r.velocity.get(i)}))
        })
        .collect::<Result<Vec<Value>>>()?;
    // The first of the largest.
    let fastest = r.nodes.iter().zip(&r.velocity).fold((0, 0.0f64), |best, (n, u)| if u.abs() > best.1.abs() { (*n, *u) } else { best });
    let [viscous, liquid, walls] = r.losses;
    Ok(json!({
        "pressure_gradient": r.pressure_gradient,
        "flow_rate": r.flow_rate,
        "area": r.area,
        "mean_velocity": r.flow_rate / r.area,
        "max_velocity": {"node": fastest.0, "value": fastest.1},
        "max_current": r.largest_current,
        "losses": {"viscous": viscous, "liquid": liquid, "walls": walls},
        "hartmann": r.hartmann,
        "reynolds": r.reynolds,
        "nodes": at,
        "equations": r.stats.equations,
        "warnings": r.warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Half of a wide channel 10 mm deep, a strip of it 2 mm wide.
    #[test]
    fn a_channel_flows_as_hartmann_says() {
        let mut s = Session::default();
        let corners = json!([[0, 0, 0], [2, 0, 0], [2, 5, 0], [0, 5, 0]]);
        let edges = json!([{"corners": [1, 2], "name": "middle"}, {"corners": [2, 3], "name": "right"},
            {"corners": [3, 4], "name": "wall"}, {"corners": [1, 4], "name": "left"}]);
        let block = json!({"body": "Strip", "kind": "quad8", "corners": corners, "divisions": [1, 30], "edges": edges});
        s.execute("mesh.block", &block).unwrap();
        for name in ["middle", "right", "wall", "left"] {
            s.execute("model.set.create", &json!({"name": name, "geometry": [{"body": "Strip", "edge": name}]})).unwrap();
        }
        let metal = json!({"name": "Metal", "density": "6400 kg/m³", "fluid": {"type": "newtonian", "viscosity": "0.002 Pa·s"}});
        s.execute("model.material.create", &metal).unwrap();
        let before = s.model.clone();
        let corner = *s.model.nodes().iter().find(|(_, n)| n.xyz == [0.0; 3]).unwrap().0;
        let p = json!({"material": "Metal", "conductivity": "3 MS/m", "field": [0, "0.1 T"], "pressure_gradient": "200 Pa/m",
            "symmetry": ["middle", "left", "right"], "nodes": [corner]});
        let r = s.execute("solve.mhd_duct", &p).unwrap();
        let near = |v: &Value, want: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < 1e-3, "{v} vs {want}");
        let ha = 0.1 * 0.005 * (3e6f64 / 2e-3).sqrt();
        near(&r["hartmann"], ha);
        // m/s, and mm/s in the reply.
        let size = 200.0 * 0.005f64.powi(2) / (2e-3 * ha * ha.tanh());
        let mean = 1e3 * size * (1.0 - ha.tanh() / ha);
        near(&r["mean_velocity"], mean);
        near(&r["nodes"][0]["velocity"], 1e3 * size * (1.0 - 1.0 / ha.cosh()));
        near(&r["area"], 10.0);
        near(&r["flow_rate"], 10.0 * mean);
        let losses: f64 = ["viscous", "liquid", "walls"].map(|k| r["losses"][k].as_f64().unwrap()).iter().sum();
        assert!((losses - 1.0).abs() < 1e-9 && r["losses"]["walls"] == 0.0, "{r}");
        assert_eq!(r["warnings"], json!([]), "{r}");

        // The same by its flow, and a copper wall that lets the currents round.
        let mut by_flow = p.clone();
        by_flow.as_object_mut().unwrap().remove("pressure_gradient");
        by_flow["flow_rate"] = r["flow_rate"].clone();
        let same = s.execute("solve.mhd_duct", &by_flow).unwrap();
        near(&same["pressure_gradient"], r["pressure_gradient"].as_f64().unwrap());
        by_flow["walls"] = json!([{"set": "wall", "conductivity": "58 MS/m", "thickness": 1}]);
        let copper = s.execute("solve.mhd_duct", &by_flow).unwrap();
        let braked = |r: &Value| r["pressure_gradient"].as_f64().unwrap();
        assert!(braked(&copper) > 5.0 * braked(&same), "{copper}");
        by_flow["walls"] = json!([{"set": "wall"}]);
        assert!(braked(&s.execute("solve.mhd_duct", &by_flow).unwrap()) > braked(&copper));
        assert_eq!(s.model, before);

        for (key, bad) in [
            ("material", json!("none")),
            ("conductivity", json!(0)),
            ("field", json!([1])),
            ("field", json!([0.1, 0.1])),
            ("flow_rate", json!(5)),
            ("pressure_gradient", json!(0)),
            ("walls", json!([{"set": "wall", "thickness": 1}])),
            ("walls", json!([{"set": "none"}])),
            ("walls", json!([{"set": "left"}])),
            ("symmetry", json!(["wall", "middle", "left", "right"])),
            ("set", json!("none")),
            ("nodes", json!([4_000_000])),
            ("max_dofs", json!(3)),
            ("max_factor_entries", json!(3)),
        ] {
            let mut p = p.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.mhd_duct", &p).is_err(), "{key}: {bad}");
        }
    }
}
