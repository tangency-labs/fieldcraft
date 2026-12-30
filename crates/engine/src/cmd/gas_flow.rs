//! `solve.gas_flow`: the steady flow of a compressible gas between two walls
//! ([`fieldcraft_solver::gas_flow`]).

use fieldcraft_solver::gas_flow::{End, GasCell, GasFlowInput, GasFlowResult, GasInlet, THRESHOLD, WallPoint, solve_gas_flow};
use serde::Deserialize;
use serde_json::{Value, json};

use super::solve::{threads, with_threads};
use super::{opt, req};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most points each way of the field in a reply.
pub(super) const MAX_FIELD: usize = 200;
/// Dry air: 8.314 J/(mol K) over 28.96 g/mol.
const AIR: f64 = 287.05;

pub const GAS_FLOW: CommandSpec = CommandSpec {
    id: "solve.gas_flow",
    label: "Gas Flow",
    params: r#"{"upper": [[0, "50 mm"], ["60 mm", "20 mm"], ["200 mm", "45 mm"]], "lower"?: [[0, 0], ["200 mm", 0]], "symmetry"?: "plane" | "axial", "depth"?: "1 m", "inlet": {"type": "reservoir", "pressure": "10 bar", "temperature": "600 K"} | {"type": "stream", "mach": 2, "pressure": "1 bar", "temperature": "300 K"}, "outlet_pressure"?: "1 bar", "ambient_pressure"?: "1 bar", "heat_ratio"?: 1.4, "gas_constant"?: "287.05 J/(kg·K)", "cells_along"?: 100, "cells_across"?: 20, "limiter_threshold"?: 5, "max_steps"?: 20000, "tolerance"?: 1e-4, "field"?: 0, "threads": 8} — the steady flow of a compressible gas without viscosity between two walls, with its shocks and expansions (finite volumes): a nozzle and its thrust, a diffuser, a ramp or a corner in a supersonic stream, a cone. The gas goes from the first points of the walls to the last ones, along x. `upper` and `lower` are the walls' points [x, y], x rising, both from the same x to the same x; without `lower` it is y = 0, the plane or the axis of symmetry. `symmetry` "axial" turns them about y = 0 (y is the radius); a "plane" flow is `depth` deep. From a `reservoir` the gas is accelerated from rest at a total pressure and temperature; a `stream` enters uniform along x. `outlet_pressure` is what the gas takes where it leaves slower than sound; leave it out where it leaves faster. `heat_ratio` and `gas_constant` are air's by default. `limiter_threshold` smooths the slopes' limiter so that the flow settles: 0 is the strictest at shocks and may never settle. Each cell marches at its own time step until the density's change per step has fallen by `tolerance`, for at most `max_steps`. Replies with `stations` along the flow (`x`, the `area`, and the averages of `mach` and `pressure` over it and of `total_pressure` over the mass flow), the `lower` and `upper` walls' `x`, `y`, `pressure` and `mach`, the `forces` of the gas on them, `mass_flow` in and out, the `impulse` ∫(p + ρu²)dA in and out, `thrust`, the outlet's impulse less `ambient_pressure` (the outlet's pressure by default, else 0) on its area, `total_pressure_kept` from the inlet to the outlet, `max_mach`, whether it `converged`, `steps`, `residual` and `warnings`; `field` n lists up to n points each way of the flow (`x`, `y`, `pressure`, `mach`, `temperature`, `density`, `velocity`, a row per station). No friction, boundary layers or separation. Takes no mesh, material or step, and stores nothing"#,
    form: Some(super::forms::SOLVE_GAS_FLOW),
    kind: CommandKind::Session,
    requires: &[],
    run,
};

#[derive(Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
enum InletRow {
    Stream { mach: f64, pressure: f64, temperature: f64 },
    Reservoir { pressure: f64, temperature: f64 },
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let axial = match opt::<String>(p, "symmetry")?.as_deref() {
        None | Some("plane") => false,
        Some("axial") => true,
        Some(other) => return Err(EngineError::invalid("symmetry", format!("`{other}` is not `plane` or `axial`"))),
    };
    let upper: Vec<[f64; 2]> = req(p, "upper")?;
    let lower = match opt::<Vec<[f64; 2]>>(p, "lower")?.filter(|w| !w.is_empty()) {
        Some(lower) => lower,
        // The plane or the axis of symmetry under the upper wall.
        None => upper.first().into_iter().chain(upper.last()).map(|p| [p[0], 0.0]).collect(),
    };
    let points: usize = opt(p, "field")?.unwrap_or(0);
    if points == 1 || points > MAX_FIELD {
        return Err(EngineError::invalid("field", format!("takes 2 to {MAX_FIELD} points, or 0 for none")));
    }
    let outlet_pressure: Option<f64> = opt(p, "outlet_pressure")?;
    let ambient = opt(p, "ambient_pressure")?.or(outlet_pressure).unwrap_or(0.0);
    if !(ambient >= 0.0 && ambient.is_finite()) {
        return Err(EngineError::invalid("ambient_pressure", "must be 0 or more"));
    }
    let input = GasFlowInput {
        lower,
        upper,
        axial,
        depth: opt(p, "depth")?.unwrap_or(1.0),
        heat_ratio: opt(p, "heat_ratio")?.unwrap_or(1.4),
        gas_constant: opt(p, "gas_constant")?.unwrap_or(AIR),
        inlet: match req::<InletRow>(p, "inlet")? {
            InletRow::Stream { mach, pressure, temperature } => GasInlet::Stream { mach, pressure, temperature },
            InletRow::Reservoir { pressure, temperature } => GasInlet::Reservoir { pressure, temperature },
        },
        outlet_pressure,
        cells: [opt(p, "cells_along")?.unwrap_or(100), opt(p, "cells_across")?.unwrap_or(20)],
        threshold: opt(p, "limiter_threshold")?.unwrap_or(THRESHOLD),
        max_steps: opt(p, "max_steps")?.unwrap_or(20_000),
        tolerance: opt(p, "tolerance")?.unwrap_or(1e-4),
    };
    let r = with_threads(threads(s, p)?, || solve_gas_flow(&input))?;
    let ends = |f: fn(&End) -> f64| json!({"inlet": f(&r.inlet), "outlet": f(&r.outlet)});
    let total = |s: Option<&fieldcraft_solver::gas_flow::Station>| s.map(|s| s.total_pressure);
    let kept = total(r.stations.last()).zip(total(r.stations.first())).map(|(out, into)| out / into);
    let mut reply = json!({
        "cells": r.cells,
        "stations": {
            "x": r.stations.iter().map(|s| s.x).collect::<Vec<_>>(),
            "area": r.stations.iter().map(|s| s.area).collect::<Vec<_>>(),
            "mach": r.stations.iter().map(|s| s.mach).collect::<Vec<_>>(),
            "pressure": r.stations.iter().map(|s| s.pressure).collect::<Vec<_>>(),
            "total_pressure": r.stations.iter().map(|s| s.total_pressure).collect::<Vec<_>>(),
        },
        "lower": wall(&r.lower),
        "upper": wall(&r.upper),
        "forces": {"lower": r.forces[0], "upper": r.forces[1]},
        "mass_flow": ends(|e| e.mass_flow),
        "impulse": ends(|e| e.impulse),
        "thrust": r.outlet.impulse - ambient * r.outlet.area,
        "total_pressure_kept": kept,
        "max_mach": r.field.iter().map(|c| c.mach).fold(0.0, f64::max),
        "converged": r.converged,
        "steps": r.steps,
        "residual": r.residual,
        "warnings": r.warnings,
    });
    if points > 0
        && let Some(out) = reply.as_object_mut()
    {
        out.insert("field".into(), field(&r, points));
    }
    Ok(reply)
}

fn wall(points: &[WallPoint]) -> Value {
    json!({
        "x": points.iter().map(|p| p.at[0]).collect::<Vec<_>>(),
        "y": points.iter().map(|p| p.at[1]).collect::<Vec<_>>(),
        "pressure": points.iter().map(|p| p.pressure).collect::<Vec<_>>(),
        "mach": points.iter().map(|p| p.mach).collect::<Vec<_>>(),
    })
}

/// The flow at up to `points` cells each way, evenly from the first to the last: a row per station, from the lower wall.
fn field(r: &GasFlowResult, points: usize) -> Value {
    let picked = |n: usize| {
        let most = points.min(n);
        (0..most).map(|k| k * (n - 1) / (most - 1).max(1)).collect::<Vec<_>>()
    };
    let (stations, across) = (picked(r.cells[0]), picked(r.cells[1]));
    let of = |f: &dyn Fn(&GasCell) -> Value| -> Vec<Vec<Value>> {
        stations.iter().map(|i| across.iter().filter_map(|j| r.field.get(i * r.cells[1] + j)).map(f).collect()).collect()
    };
    json!({
        "x": of(&|c| json!(c.center[0])),
        "y": of(&|c| json!(c.center[1])),
        "pressure": of(&|c| json!(c.pressure)),
        "mach": of(&|c| json!(c.mach)),
        "temperature": of(&|c| json!(c.temperature)),
        "density": of(&|c| json!(c.density)),
        "velocity": of(&|c| json!(c.velocity)),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A conical nozzle from 10 bar and 600 K into a vacuum, in the units typed.
    #[test]
    fn a_nozzle_gives_its_thrust_in_the_units_typed() {
        let mut s = Session::default();
        let before = s.model.clone();
        // The display units are mm, t, s and MPa: bare lengths are millimetres.
        let p = json!({"upper": [[0, 40], [60, "2 cm"], ["0.2 m", 40]], "symmetry": "axial",
            "inlet": {"type": "reservoir", "pressure": "10 bar", "temperature": "600 K"}, "cells_along": 40, "cells_across": 8, "field": 5});
        let r = s.execute("solve.gas_flow", &p).unwrap();
        let number = |v: &Value| v.as_f64().unwrap_or_else(|| panic!("{v}"));
        assert_eq!((&r["converged"], &r["warnings"], &r["cells"]), (&json!(true), &json!([]), &json!([40, 8])), "{r}");
        // Choked: ṁ = p₀A√(γ/(RT₀)) (2/(γ + 1))³ = 2.074 kg/s through a throat of 20 mm, a few per cent less for its
        // sharp corner.
        let ideal = 1e6 * std::f64::consts::PI * 4e-4 * (1.4f64 / (AIR * 600.0)).sqrt() * (1.0f64 / 1.2).powi(3);
        // t/s.
        let flow = number(&r["mass_flow"]["outlet"]) * 1e3 / ideal;
        assert!((0.9..1.005).contains(&flow) && (number(&r["mass_flow"]["inlet"]) * 1e3 / ideal / flow - 1.0).abs() < 2e-3, "{flow}");
        // Four times the throat's area is Mach 2.94, and 1.56 p₀A of thrust in a vacuum for a flow along the axis.
        let last = |v: &Value| number(v.as_array().unwrap().last().unwrap());
        assert!((last(&r["stations"]["mach"]) / 2.94 - 1.0).abs() < 0.08, "{}", r["stations"]);
        let thrust = number(&r["thrust"]) / (1e6 * std::f64::consts::PI * 4e-4);
        assert!((1.45..1.57).contains(&thrust), "{thrust}");
        assert_eq!(r["thrust"], r["impulse"]["outlet"]);
        assert!((number(&r["stations"]["x"][0]) - 2.5).abs() < 1e-6 && number(&r["upper"]["pressure"][0]) > 0.5, "{r}");
        let rows = r["field"]["temperature"].as_array().unwrap();
        assert!(rows.len() == 5 && rows[0].as_array().unwrap().len() == 5 && last(&r["field"]["x"][4]) > 190.0, "{}", r["field"]);
        assert_eq!(s.model, before);

        // At sea level the ambient pressure on the outlet comes off, and with a depth a plane flow is so much wider.
        let mut sea = p.clone();
        sea["ambient_pressure"] = json!("1 bar");
        let sea = s.execute("solve.gas_flow", &sea).unwrap();
        assert!((number(&r["thrust"]) - number(&sea["thrust"]) - 1e5 * std::f64::consts::PI * 1.6e-3).abs() < 1e-3, "{}", sea["thrust"]);
        let mut plane = p.clone();
        plane["symmetry"] = json!("plane");
        plane["lower"] = json!([[0, -10], [200, -10]]);
        let one = number(&s.execute("solve.gas_flow", &plane).unwrap()["thrust"]);
        plane["depth"] = json!("500 mm");
        let half = number(&s.execute("solve.gas_flow", &plane).unwrap()["thrust"]);
        assert!((half / one - 0.5).abs() < 1e-9, "{half} {one}");

        for (key, bad) in [
            ("upper", json!([[0, 40]])),
            ("upper", json!([[0, 40], [0, 50]])),
            ("lower", json!([[0, 50], [200, 50]])),
            ("symmetry", json!("round")),
            ("depth", json!(0)),
            ("inlet", json!({"type": "fan"})),
            ("inlet", json!({"type": "stream", "mach": 1e9, "pressure": 1, "temperature": "300 K"})),
            ("outlet_pressure", json!("10 bar")),
            ("ambient_pressure", json!(-1)),
            ("heat_ratio", json!(1)),
            ("gas_constant", json!(0)),
            ("cells_along", json!(1)),
            ("cells_across", json!(1e9)),
            ("limiter_threshold", json!(-1)),
            ("max_steps", json!(0)),
            ("tolerance", json!(2)),
            ("field", json!(1)),
        ] {
            let mut p = p.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.gas_flow", &p).is_err(), "{key}: {bad}");
        }
    }
}
