//! `solve.plasma_gap`: electrons and ions between two plates ([`fieldcraft_solver::plasma_gap`]).

use fieldcraft_solver::beam::ELEMENTARY_CHARGE;
use fieldcraft_solver::plasma_gap::{CELLS, Emitter, GapInput, PER_STEP, Plate, STEPS, solve_plasma_gap};
use serde::Deserialize;
use serde_json::{Value, json};

use super::beam::{count, named_particle};
use super::{opt, req};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most moments that one reply gives.
const MAX_HISTORY: usize = 10_000;

pub const PLASMA_GAP: CommandSpec = CommandSpec {
    id: "solve.plasma_gap",
    label: "Plasma Between Plates",
    params: r#"{"gap": "10 mm", "voltage"?: "1 kV", "emitters": [{"plate"?: "left" | "right", "particle"?: "electron" | "proton" | "ion", "atomic_mass"?: 39.95, "charge_number"?: 1, "current_density"?: "100 A/m²", "thermal_voltage": "0.1 V", "per_step"?: 10}], "duration": "10 ns", "steps": 4000, "cells": 200, "average": 0.5, "history_points": 100} — electrons and ions between two plates by particle-in-cell, in one dimension: they move without collisions in the field of the plates and of their own charge. For the current that space charge lets through a diode, a hot cathode, ions against electrons, and the sheath at a floating wall. Needs no mesh and no model. The left plate is at 0 V and the right one at `voltage`; without `voltage` the right plate floats: it is insulated, and the charge that lands on it sets its potential. The gap is empty at the start. Each of the `emitters` sends one kind of particle off a `plate` (left when left out) with a Maxwellian's flux at `thermal_voltage`, kT/e (0.1 V is 1160 K); its `current_density` is a size, and without it the plate emits as much as brings the field at its surface to 0 (space-charge-limited, one such emitter to a plate). An `ion` needs its `atomic_mass`. `per_step` macro-particles leave in each of the `steps`. Means are over the last `average` share of the run: make `duration` several crossings of the slowest particle. Returns, by emitter, the `emitted` current density, what `landed` on each plate (with the charge's sign), the kinetic energy that they land with as a voltage (`impact_voltage`) and their `density`, 1/m³; the `potential` at each `position`, its `lowest` and `highest`; `right_voltage`; `current`, of particles into the right plate; the `history`; and what tells whether the run is fine enough: `plasma_step`, the time step in 1/ω_p (keep it below 0.2; above 2 is refused), `debye_cell`, a cell in Debye lengths (keep it below 1 where a plasma fills the gap), and `cells_crossed`, the most cells that a particle crossed in a step"#,
    form: Some(super::forms::SOLVE_PLASMA_GAP),
    kind: CommandKind::Session,
    requires: &[],
    run,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct EmitterRow {
    plate: Option<String>,
    particle: Option<String>,
    atomic_mass: Option<f64>,
    charge_number: Option<i32>,
    current_density: Option<f64>,
    thermal_voltage: f64,
    per_step: Option<usize>,
}

fn emitter(r: &EmitterRow) -> Result<Emitter> {
    Ok(Emitter {
        plate: match r.plate.as_deref() {
            None | Some("left") => Plate::Left,
            Some("right") => Plate::Right,
            Some(other) => return Err(EngineError::invalid("emitters", format!("a plate is left or right, not `{other}`"))),
        },
        particle: named_particle(r.particle.as_deref(), r.atomic_mass, r.charge_number)
            .map_err(|e| EngineError::invalid("emitters", e.to_string()))?,
        current: r.current_density,
        temperature: r.thermal_voltage,
        per_step: r.per_step.unwrap_or(10),
    })
}

fn run(_: &mut Session, p: &Value) -> Result<Value> {
    let input = GapInput {
        gap: req(p, "gap")?,
        voltage: opt(p, "voltage")?,
        emitters: req::<Vec<EmitterRow>>(p, "emitters")?.iter().map(emitter).collect::<Result<_>>()?,
        duration: req(p, "duration")?,
        steps: count(p, "steps", 4000, *STEPS.start(), *STEPS.end())?,
        cells: count(p, "cells", 200, *CELLS.start(), *CELLS.end())?,
        average: opt(p, "average")?.unwrap_or(0.5),
    };
    let points = count(p, "history_points", 100, 2, MAX_HISTORY)?;
    if let Some(r) = input.emitters.iter().find(|e| !PER_STEP.contains(&e.per_step)) {
        let (least, most) = (PER_STEP.start(), PER_STEP.end());
        return Err(EngineError::invalid("emitters", format!("per_step must be {least} to {most}, got {}", r.per_step)));
    }
    let r = solve_plasma_gap(&input)?;

    // The current of a moment is the mean since the one before it.
    let last = r.history.len().saturating_sub(1);
    let apart = last.div_ceil(points - 1).max(1);
    let shown: Vec<_> = r.history.iter().enumerate().filter(|(i, _)| i % apart == 0 || *i == last).map(|(_, m)| m).collect();
    let history: Vec<Value> = shown
        .windows(2)
        .filter_map(|w| match w {
            [a, b] => Some(json!({
                "time": b.time, "right_voltage": b.voltage, "lowest": b.range[0], "highest": b.range[1],
                "current": (b.charge - a.charge) / (b.time - a.time),
            })),
            _ => None,
        })
        .collect();
    let volts = |e: [Option<f64>; 2]| json!({"left": e[0].map(|e| e / ELEMENTARY_CHARGE), "right": e[1].map(|e| e / ELEMENTARY_CHARGE)});
    let flows: Vec<Value> = r
        .flows
        .iter()
        .map(|f| {
            json!({"emitted": f.emitted, "landed": {"left": f.landed[0], "right": f.landed[1]}, "impact_voltage": volts(f.energy),
                "density": f.density, "macro_particles": f.macro_particles})
        })
        .collect();
    let current: f64 = r.flows.iter().zip(&input.emitters).map(|(f, e)| f.landed[1] - if e.plate == Plate::Right { f.emitted } else { 0.0 }).sum();
    Ok(json!({
        "emitters": flows,
        "current": current,
        "right_voltage": r.potential.last(),
        "lowest": r.potential.iter().copied().reduce(f64::min),
        "highest": r.potential.iter().copied().reduce(f64::max),
        "position": r.position,
        "potential": r.potential,
        "history": history,
        "steps": last,
        "plasma_step": r.plasma_step,
        "debye_cell": r.debye_cell,
        "cells_crossed": r.cells_crossed,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 1 kV over 10 mm: Child's law gives 737.9 A/m².
    #[test]
    fn a_diode_carries_childs_current() {
        let mut s = Session::default();
        let before = s.model.clone();
        let p = json!({"gap": "10 mm", "voltage": "1 kV", "emitters": [{"thermal_voltage": "0.05 V"}], "duration": "9.6 ns", "steps": 3000,
            "history_points": 20});
        let r = s.execute("solve.plasma_gap", &p).unwrap();
        let near = |v: &Value, want: f64, tolerance: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < tolerance, "{v} vs {want}");
        near(&r["current"], -737.9, 1.5e-2);
        near(&r["emitters"][0]["emitted"], -737.9, 1.5e-2);
        near(&r["emitters"][0]["impact_voltage"]["right"], 1000.0, 5e-3);
        assert!(r["emitters"][0]["impact_voltage"]["left"].is_null());
        near(&r["right_voltage"], 1000.0, 1e-9);
        assert_eq!(r["potential"].as_array().unwrap().len(), 201);
        // mm, in the default units.
        near(&r["position"][200], 10.0, 1e-9);
        let history = r["history"].as_array().unwrap();
        assert!(history.len() <= 20 && history.len() > 10, "{}", history.len());
        near(&history.last().unwrap()["current"], -737.9, 5e-2);
        assert_eq!(s.model, before);

        for (key, bad) in [
            ("gap", json!(0)),
            ("duration", json!(-1)),
            ("steps", json!(1)),
            ("steps", json!(100_000_000)),
            ("cells", json!(1)),
            ("average", json!(2)),
            ("history_points", json!(1)),
            ("emitters", json!([])),
            ("emitters", json!([{}])),
            ("emitters", json!([{"thermal_voltage": 0}])),
            ("emitters", json!([{"thermal_voltage": 1, "plate": "top"}])),
            ("emitters", json!([{"thermal_voltage": 1, "particle": "ion"}])),
            ("emitters", json!([{"thermal_voltage": 1, "atomic_mass": 4}])),
            ("emitters", json!([{"thermal_voltage": 1, "per_step": 0}])),
            ("emitters", json!([{"thermal_voltage": 1, "current_density": -1}])),
            ("emitters", json!([{"thermal_voltage": 1}, {"thermal_voltage": 2}])),
        ] {
            let mut p = p.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.plasma_gap", &p).is_err(), "{key}: {bad}");
        }
    }

    /// Without a voltage the right plate takes the potential that turns back all the electrons but the ions'
    /// number: T ln(Jᵢ/Jₑ).
    #[test]
    fn a_plate_without_a_voltage_floats() {
        let p = json!({"gap": "3 mm", "emitters": [
            {"thermal_voltage": "2 V", "current_density": "40 A/m²"},
            {"particle": "ion", "atomic_mass": 0.02, "thermal_voltage": "2 V", "current_density": "5 A/m²", "per_step": 4}],
            "duration": "240 ns", "steps": 8000, "cells": 100});
        let r = Session::default().execute("solve.plasma_gap", &p).unwrap();
        let v = r["right_voltage"].as_f64().unwrap();
        assert!((v / (2.0 * (5.0f64 / 40.0).ln()) - 1.0).abs() < 0.03, "{v}");
        assert!(r["current"].as_f64().unwrap().abs() < 0.1, "{}", r["current"]);
        assert_eq!(r["right_voltage"], r["potential"][100]);
    }
}
