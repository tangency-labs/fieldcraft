//! `solve.shock_tube`: a gas or a plasma in a tube, from its diaphragm's burst ([`fieldcraft_solver::shock_tube`]).

use fieldcraft_solver::shock_tube::{CELLS, GasState, MAX_READINGS, Symmetry, TubeInput, WaveSpeeds, solve_shock_tube};
use serde::Deserialize;
use serde_json::{Value, json};

use super::{opt, req};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most places whose state one reply gives.
const MAX_POINTS: usize = 10_000;

pub const SHOCK_TUBE: CommandSpec = CommandSpec {
    id: "solve.shock_tube",
    label: "Shock Tube",
    params: r#"{"left": {"density": "11.6 kg/m³", "pressure": "10 bar", "velocity"?: [0, 0, 0], "magnetic_field"?: [0, 0, 0]}, "right": {"density": "1.16 kg/m³", "pressure": "1 bar"}, "heat_ratio": 1.4, "length": "2 m", "diaphragm"?: "1 m", "duration": "1.5 ms", "ends": "open|closed", "symmetry": "plane|cylinder|sphere", "gauges"?: ["1.9 m"], "history_points": 100, "cells": 1000, "points": 200} — a gas in a tube, in one dimension, from the burst of the diaphragm between two uniform states: shocks, contacts and rarefactions. With a `magnetic_field` it is a plasma that conducts perfectly (ideal magnetohydrodynamics), with fast, slow and rotational waves too. Needs no mesh and no model. X is along the tube; the field along it must be the same on both sides. The gas is ideal, without viscosity, with the ratio of specific heats `heat_ratio` (1.4 when left out; 5/3 for a monatomic gas or a plasma). The `diaphragm` is in the middle when left out. Gas flows on through `open` ends, and `closed` ones are walls that send shocks back. With the `symmetry` of a `cylinder` or a `sphere` the gas moves away from an axis or a centre instead (a vessel that bursts, a blast in the open): `left` is inside, `right` outside, the `diaphragm`, the `length` and all positions are radii, nothing crosses the centre, and there is no magnetic field and no velocity across the radius. The reply gives at the end, at up to `points` places, `position`, `density`, `pressure`, `velocity` and, where there is a field, `magnetic_field`; for each of `gauges`, positions in the tube, the `time`, `pressure`, `density` and `velocity` at about `history_points` times; the speeds of `sound`, of `alfven` and `fast` waves in the states at the start; and `waves_at_ends`, whether a wave has got to the left and the right end. Nothing is stored. Theory: Miyoshi and Kusano, J. Comput. Phys. 208 (2005)"#,
    form: Some(super::forms::SOLVE_SHOCK_TUBE),
    kind: CommandKind::Session,
    requires: &[],
    run,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct StateRow {
    density: f64,
    pressure: f64,
    #[serde(default)]
    velocity: Option<[f64; 3]>,
    #[serde(default)]
    magnetic_field: Option<[f64; 3]>,
}

impl StateRow {
    fn state(self) -> GasState {
        GasState {
            density: self.density,
            pressure: self.pressure,
            velocity: self.velocity.unwrap_or_default(),
            magnetic: self.magnetic_field.unwrap_or_default(),
        }
    }
}

/// A whole number from `least` to `most`.
fn whole(p: &Value, key: &str, default: usize, least: usize, most: usize) -> Result<usize> {
    let n = opt::<usize>(p, key)?.unwrap_or(default);
    if (least..=most).contains(&n) { Ok(n) } else { Err(EngineError::invalid(key, format!("must be {least} to {most}, got {n}"))) }
}

fn run(_: &mut Session, p: &Value) -> Result<Value> {
    let length: f64 = req(p, "length")?;
    let input = TubeInput {
        symmetry: match opt::<String>(p, "symmetry")?.as_deref() {
            None | Some("plane") => Symmetry::Plane,
            Some("cylinder") => Symmetry::Cylinder,
            Some("sphere") => Symmetry::Sphere,
            Some(other) => return Err(EngineError::invalid("symmetry", format!("must be plane, cylinder or sphere, not `{other}`"))),
        },
        left: req::<StateRow>(p, "left")?.state(),
        right: req::<StateRow>(p, "right")?.state(),
        heat_ratio: opt(p, "heat_ratio")?.unwrap_or(1.4),
        length,
        diaphragm: opt(p, "diaphragm")?.unwrap_or(0.5 * length),
        duration: req(p, "duration")?,
        cells: whole(p, "cells", 1000, *CELLS.start(), *CELLS.end())?,
        closed: match opt::<String>(p, "ends")?.as_deref() {
            None | Some("open") => false,
            Some("closed") => true,
            Some(other) => return Err(EngineError::invalid("ends", format!("must be open or closed, not `{other}`"))),
        },
        gauges: opt(p, "gauges")?.unwrap_or_default(),
        readings: whole(p, "history_points", 100, 2, MAX_READINGS)?,
    };
    let points = whole(p, "points", 200, 2, MAX_POINTS)?.min(input.cells);
    let r = solve_shock_tube(&input)?;
    // Evenly, from the first cell to the last.
    let picked: Vec<(f64, GasState)> = (0..points)
        .filter_map(|i| {
            let k = i * (input.cells - 1) / (points - 1);
            Some((*r.position.get(k)?, *r.state.get(k)?))
        })
        .collect();
    let speeds = |s: &WaveSpeeds| json!({"sound": s.sound, "alfven": s.alfven, "fast": s.fast});
    let gauges: Vec<Value> = input
        .gauges
        .iter()
        .zip(&r.gauges)
        .map(|(x, readings)| {
            json!({
                "position": x,
                "time": readings.iter().map(|r| r.time).collect::<Vec<_>>(),
                "pressure": readings.iter().map(|r| r.state.pressure).collect::<Vec<_>>(),
                "density": readings.iter().map(|r| r.state.density).collect::<Vec<_>>(),
                "velocity": readings.iter().map(|r| r.state.velocity[0]).collect::<Vec<_>>(),
            })
        })
        .collect();
    let mut reply = json!({
        "position": picked.iter().map(|(x, _)| x).collect::<Vec<_>>(),
        "density": picked.iter().map(|(_, s)| s.density).collect::<Vec<_>>(),
        "pressure": picked.iter().map(|(_, s)| s.pressure).collect::<Vec<_>>(),
        "velocity": picked.iter().map(|(_, s)| s.velocity).collect::<Vec<_>>(),
        "speeds": {"left": speeds(&r.speeds[0]), "right": speeds(&r.speeds[1])},
        "gauges": gauges,
        "waves_at_ends": r.arrived,
        "steps": r.steps,
    });
    if [input.left, input.right].iter().any(|s| s.magnetic != [0.0; 3])
        && let Some(reply) = reply.as_object_mut()
    {
        reply.insert("magnetic_field".into(), json!(picked.iter().map(|(_, s)| s.magnetic).collect::<Vec<_>>()));
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Sod's tube in the units of a laboratory: 1 bar and 1 kg/m³ make √(p/ρ) = 316.2 m/s.
    #[test]
    fn a_diaphragm_bursts() {
        let mut s = Session::default();
        let before = s.model.clone();
        let p = json!({"left": {"density": "1 kg/m³", "pressure": "1 bar"}, "right": {"density": "0.125 kg/m³", "pressure": "0.1 bar"},
            "length": "1 m", "duration": 0.2 / 1e5f64.sqrt(), "cells": 400, "points": 41, "gauges": ["900 mm"], "history_points": 11});
        let r = s.execute("solve.shock_tube", &p).unwrap();
        let near = |v: &Value, want: f64, tolerance: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < tolerance, "{v} vs {want}");
        // Between the contact, at 0.685, and the shock, at 0.850: p = 0.30313, u = 0.92745 and ρ = 0.26557 (E. F. Toro's exact
        // solution), in MPa, mm/s and t/mm³.
        let k = r["position"].as_array().unwrap().iter().position(|x| x.as_f64().unwrap() > 760.0).unwrap();
        near(&r["pressure"][k], 0.030313, 2e-3);
        near(&r["velocity"][k][0], 1e3 * 0.92745 * 1e5f64.sqrt(), 2e-3);
        near(&r["density"][k], 0.26557e-12, 5e-3);
        near(&r["speeds"]["left"]["sound"], 1e3 * 1.4e5f64.sqrt(), 1e-9);
        assert_eq!((r["position"].as_array().unwrap().len(), &r["waves_at_ends"]), (41, &json!([false, false])));
        assert!(r.get("magnetic_field").is_none());
        let gauge = &r["gauges"][0];
        near(&gauge["position"], 900.0, 1e-12);
        near(&gauge["pressure"][0], 0.01, 1e-12);
        assert_eq!(gauge["time"].as_array().unwrap().len(), gauge["pressure"].as_array().unwrap().len());

        // The same burst from a ball: its shock weakens as it spreads.
        let mut ball = p.clone();
        ball["symmetry"] = json!("sphere");
        let r = s.execute("solve.shock_tube", &ball).unwrap();
        let most = |r: &Value| r["gauges"][0]["pressure"].as_array().unwrap().iter().filter_map(Value::as_f64).fold(0.0, f64::max);
        assert!(r["pressure"][k].as_f64().unwrap() < 0.9 * 0.030313, "{r}");
        assert!((most(&r) - 0.01).abs() < 1e-9);

        // A plasma, whose field is in teslas.
        let mut plasma = p.clone();
        plasma["left"]["magnetic_field"] = json!([0, "0.2 T", 0]);
        plasma["heat_ratio"] = json!(2);
        let r = s.execute("solve.shock_tube", &plasma).unwrap();
        near(&r["magnetic_field"][0][1], 0.2, 1e-9);
        near(&r["speeds"]["left"]["alfven"], 1e3 * 0.2 / fieldcraft_model::VACUUM_PERMEABILITY.sqrt(), 1e-9);
        assert_eq!(s.model, before);

        for (key, bad) in [
            ("left", json!({"density": 1e-12})),
            ("left", json!({"density": -1, "pressure": 1})),
            ("right", json!({"density": 1e-12, "pressure": 0.1, "magnetic_field": ["1 T", 0, 0]})),
            ("heat_ratio", json!(1)),
            ("length", json!(0)),
            ("diaphragm", json!(5000)),
            ("duration", json!(-1)),
            ("duration", json!(1e9)),
            ("ends", json!("half")),
            ("symmetry", json!("cube")),
            ("gauges", json!([-5])),
            ("cells", json!(1)),
            ("points", json!(1)),
            ("history_points", json!(1)),
        ] {
            let mut p = p.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.shock_tube", &p).is_err(), "{key}: {bad}");
        }
    }
}
