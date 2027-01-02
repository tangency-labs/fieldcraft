//! `solve.vlasov`: waves and instabilities of an electron plasma ([`fieldcraft_solver::vlasov`]).

use fieldcraft_solver::vlasov::{Beam, CELLS, MAX_PICTURE, STEPS_PER_PERIOD, VlasovInput, solve_vlasov};
use serde::Deserialize;
use serde_json::{Value, json};

use super::beam::count;
use super::solve::{threads, with_threads};
use super::{opt, req};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most moments of the wave that one reply gives.
const MAX_HISTORY: usize = 10_000;

pub const VLASOV: CommandSpec = CommandSpec {
    id: "solve.vlasov",
    label: "Plasma Wave",
    params: r#"{"beams": [{"density": "1e16 1/m³", "thermal_voltage": "2 V", "velocity"?: "1000 km/s"}], "wavelength": "1 mm", "amplitude": 0.01, "duration": "5 ns", "fit"?: ["1 ns", "4 ns"], "velocities"?: ["-6000 km/s", "6000 km/s"], "space_cells": 32, "velocity_cells": 128, "steps_per_period": 64, "history_points": 100, "phase_space": 0, "threads": 8} — a wave in a plasma without collisions, in one dimension: electrons whose density in space and velocity follows the Vlasov equation in their own electric field, over ions that stand still and balance their charge and current. Shows Landau damping, the two-stream and bump-on-tail instabilities and the trapping that ends them. Needs no mesh and no model. The plasma is periodic, one `wavelength` long. It starts as the sum of `beams`, each with a Maxwellian spread of velocities about its drift `velocity` (0 when left out) and a temperature given as `thermal_voltage`, kT/e, which is the number of electronvolts; their density is changed by 1 + `amplitude`·cos(2πx/`wavelength`). The grid has `space_cells` by `velocity_cells` cells, 32 to 4096 each, over `velocities`, which reach well past the beams when left out; `steps_per_period` steps make one plasma period. The reply gives the `plasma_frequency` and the `debye_length`; `growth_rate`, of the wave's amplitude, below 0 when it is damped, and its `frequency` when it swings, both measured between the times of `fit`, or over the whole run; the wave's `history` at up to `history_points` times, its field's `amplitude` and the share `field_energy` of the starting energy; `phase_space`, for 2 to 256 points each way, the final density as shares of the largest at the start, a row for each velocity; and what to judge the grid by: `number_error`, `energy_error`, the density at the ends of the velocities (`edge`), and the `recurrence_time`, after which the grid itself brings damped waves back. Nothing is stored. Theory: Cheng and Knorr, J. Comput. Phys. 22 (1976)"#,
    form: Some(super::forms::SOLVE_VLASOV),
    kind: CommandKind::Session,
    requires: &[],
    run,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct BeamRow {
    density: f64,
    thermal_voltage: f64,
    velocity: Option<f64>,
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let beams = req::<Vec<BeamRow>>(p, "beams")?
        .into_iter()
        .map(|b| Beam { density: b.density, temperature: b.thermal_voltage, velocity: b.velocity.unwrap_or(0.0) })
        .collect();
    let picture = count(p, "phase_space", 0, 0, MAX_PICTURE)?;
    if picture == 1 {
        return Err(EngineError::invalid("phase_space", "takes 2 points or more, or 0 for none"));
    }
    let cells = |key, default| count(p, key, default, *CELLS.start(), *CELLS.end());
    let input = VlasovInput {
        beams,
        wavelength: req(p, "wavelength")?,
        amplitude: opt(p, "amplitude")?.unwrap_or(0.01),
        duration: req(p, "duration")?,
        steps_per_period: count(p, "steps_per_period", 64, *STEPS_PER_PERIOD.start(), *STEPS_PER_PERIOD.end())?,
        cells: [cells("space_cells", 32)?, cells("velocity_cells", 128)?],
        velocities: opt(p, "velocities")?,
        fit: opt(p, "fit")?,
        picture,
    };
    let points = count(p, "history_points", 100, 2, MAX_HISTORY)?;
    let r = with_threads(threads(s, p)?, || solve_vlasov(&input))?;
    let last = r.history.len().saturating_sub(1);
    let apart = last.div_ceil(points - 1).max(1);
    // From the first to the last, evenly but for the last.
    let history: Vec<Value> = r
        .history
        .iter()
        .enumerate()
        .filter(|(i, _)| i % apart == 0 || *i == last)
        .map(|(_, m)| json!({"time": m.time, "amplitude": m.amplitude, "field_energy": m.field_energy}))
        .collect();
    let mut reply = json!({
        "plasma_frequency": r.plasma_frequency / std::f64::consts::TAU,
        "debye_length": r.debye_length,
        "growth_rate": r.growth,
        "frequency": r.frequency,
        "history": history,
        "velocities": r.velocities,
        "steps": last,
        "number_error": r.number_error,
        "energy_error": r.energy_error,
        "edge": r.edge,
        "recurrence_time": r.recurrence,
    });
    if let (Some(p), Some(reply)) = (r.picture, reply.as_object_mut()) {
        reply.insert("phase_space".into(), json!({"position": p.x, "velocity": p.v, "density": p.density}));
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use fieldcraft_model::VACUUM_PERMITTIVITY;
    use fieldcraft_solver::beam::{ELECTRON_MASS, ELEMENTARY_CHARGE};

    use super::*;

    /// At kλ = 0.5, where linear theory has ω = (1.4157 − 0.1534i) ω_p.
    #[test]
    fn a_wave_is_landau_damped() {
        let mut s = Session::default();
        let before = s.model.clone();
        let debye = (VACUUM_PERMITTIVITY * 2.0 / (ELEMENTARY_CHARGE * 1e16)).sqrt();
        let rate = ELEMENTARY_CHARGE * (1e16 / (VACUUM_PERMITTIVITY * ELECTRON_MASS)).sqrt();
        // mm, in the default units.
        let wavelength = 1e3 * std::f64::consts::TAU * debye / 0.5;
        let p = json!({"beams": [{"density": "1e16 1/m³", "thermal_voltage": "2 V"}], "wavelength": wavelength, "amplitude": 1e-3,
            "duration": 25.0 / rate, "fit": [3.0 / rate, 25.0 / rate], "history_points": 30, "phase_space": 16});
        let r = s.execute("solve.vlasov", &p).unwrap();
        let near = |v: &Value, want: f64, tolerance: f64| assert!((v.as_f64().unwrap() / want - 1.0).abs() < tolerance, "{v} vs {want}");
        near(&r["plasma_frequency"], rate / std::f64::consts::TAU, 1e-9);
        near(&r["debye_length"], 1e3 * debye, 1e-9);
        near(&r["growth_rate"], -0.1534 * rate, 1e-2);
        near(&r["frequency"], 1.4157 * rate / std::f64::consts::TAU, 3e-3);
        let history = r["history"].as_array().unwrap();
        assert!(history.len() <= 31 && history.len() > 10, "{}", history.len());
        near(&history.last().unwrap()["time"], 25.0 / rate, 1e-9);
        assert_eq!((r["phase_space"]["density"].as_array().unwrap().len(), r["phase_space"]["position"].as_array().unwrap().len()), (16, 16));
        assert_eq!(s.model, before);

        for (key, bad) in [
            ("beams", json!([])),
            ("beams", json!([{"density": 1e16}])),
            ("beams", json!([{"density": 1e16, "thermal_voltage": 0}])),
            ("wavelength", json!(0)),
            ("amplitude", json!(2)),
            ("duration", json!(-1)),
            ("duration", json!(1)),
            ("fit", json!([1])),
            ("velocities", json!([5, 1])),
            ("space_cells", json!(4)),
            ("velocity_cells", json!(1_000_000)),
            ("steps_per_period", json!(1)),
            ("history_points", json!(1)),
            ("phase_space", json!(1)),
        ] {
            let mut p = p.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.vlasov", &p).is_err(), "{key}: {bad}");
        }
    }
}
