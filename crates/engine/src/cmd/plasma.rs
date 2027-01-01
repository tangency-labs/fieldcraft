//! `solve.plasma`: a plasma or a gas that moves in a plane ([`fieldcraft_solver::plasma`]).

use fieldcraft_io::roots::Access;
use fieldcraft_io::vtk::{self, CellGrid, CellValues, Encoding};
use fieldcraft_model::units::Quantity;
use fieldcraft_solver::plasma::{
    CELLS, FieldWave, GasState, MAX_READINGS, PlasmaInput, PlasmaResult, Region, Shape, Turns, VelocityWave, solve_plasma,
};
use serde::Deserialize;
use serde_json::{Value, json};

use super::solve::{threads, with_threads};
use super::{file_param, opt, req};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// Most points each way of the final state in a reply.
pub(super) const MAX_FIELD: usize = 200;
/// How far a cell may be from square in a written grid, as a share: the format keeps one spacing.
const SQUARE: f64 = 1e-6; // unit-factors: a share, not a conversion

pub const PLASMA: CommandSpec = CommandSpec {
    id: "solve.plasma",
    label: "Plasma Flow",
    params: r#"{"size": ["1 m", "1 m"], "cells": 200, "heat_ratio": 1.6666666666666667, "background": {"density": "1e-6 kg/m³", "pressure": "10 Pa", "velocity"?: [0, 0, 0], "magnetic_field"?: ["10 mT", 0, 0]}, "regions"?: [{"shape": {"type": "circle", "center": ["500 mm", "500 mm"], "radius": "100 mm"} | {"type": "rectangle", "corner": [0, 0], "size": ["500 mm", "1 m"]}, "density": "1e-6 kg/m³", "pressure": "1 kPa", "velocity"?: [0, 0, 0]}], "velocity_waves"?: [{"amplitude": ["1 km/s", 0, 0], "periods_y": 1, "phase"?: 0}], "field_waves"?: [{"amplitude": ["1 mT", 0], "periods_x": 1, "phase"?: 0}], "sides": {"x": "open|periodic", "y": "open|periodic"}, "duration": "20 us", "gauges"?: [["800 mm", "500 mm"]], "history_points": 100, "field": 0, "path"?: "blast.vti", "threads": 8} — a plasma that conducts perfectly (ideal magnetohydrodynamics), or without a field a gas, that moves in a plane: blasts, jets, shear layers, waves and turbulence with their shocks. Needs no mesh and no model. The plane is a rectangle with its lower left corner at 0, X to the right and Y up; nothing changes along Z, but the velocity and the field have Z parts. At the start the gas is `background`, whose `magnetic_field` is the same everywhere, but in `regions`; later ones cover earlier ones. `velocity_waves` add amplitude × sin(2π(m x/width + n y/height) + phase) with `periods_x` m and `periods_y` n (0 when left out) and the phase in degrees; `field_waves` add such a field, its amplitude [in the plane, along Z], the first across the way the phase grows. `cells` are along X, and as many of the same size as fit along Y. What leaves by a `periodic` side comes back by the opposite one; the gas flows on through `open` ones. `gauges` give pressure, density, velocity and field over time, `energy` the kinetic, internal and magnetic energies for a unit of length along Z, `field` up to that many points each way of the final state, and `path` writes all of it as a VTK image (.vti)."#,
    form: Some(super::forms::SOLVE_PLASMA),
    kind: CommandKind::Session,
    requires: &[],
    run,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct StateRow {
    density: f64,
    pressure: f64,
    velocity: Option<[f64; 3]>,
    magnetic_field: Option<[f64; 3]>,
}

#[derive(Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
enum ShapeRow {
    Rectangle { corner: [f64; 2], size: [f64; 2] },
    Circle { center: [f64; 2], radius: f64 },
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RegionRow {
    shape: ShapeRow,
    density: f64,
    pressure: f64,
    velocity: Option<[f64; 3]>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct VelocityWaveRow {
    amplitude: [f64; 3],
    #[serde(default)]
    periods_x: i32,
    #[serde(default)]
    periods_y: i32,
    phase: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct FieldWaveRow {
    /// In the plane, and along z.
    amplitude: [f64; 2],
    #[serde(default)]
    periods_x: i32,
    #[serde(default)]
    periods_y: i32,
    phase: Option<f64>,
}

/// The phase is given in degrees.
fn turns(x: i32, y: i32, phase: Option<f64>) -> Turns {
    Turns { periods: [x, y], phase: phase.unwrap_or(0.0).to_radians() }
}

#[derive(Deserialize, Clone, Copy, PartialEq)]
#[serde(rename_all = "snake_case")]
enum SideRow {
    Open,
    Periodic,
}

#[derive(Deserialize, Default)]
#[serde(deny_unknown_fields)]
struct SidesRow {
    x: Option<SideRow>,
    y: Option<SideRow>,
}

/// A whole number from `least` to `most`.
fn whole(p: &Value, key: &str, default: usize, least: usize, most: usize) -> Result<usize> {
    let n = opt::<usize>(p, key)?.unwrap_or(default);
    if (least..=most).contains(&n) { Ok(n) } else { Err(EngineError::invalid(key, format!("must be {least} to {most}, got {n}"))) }
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let size: [f64; 2] = req(p, "size")?;
    if !size.iter().all(|x| *x > 0.0 && x.is_finite()) {
        return Err(EngineError::invalid("size", "must be positive both ways"));
    }
    let across = whole(p, "cells", 200, *CELLS.start(), *CELLS.end())?;
    let up = (size[1] / size[0] * across as f64).round();
    if !(up >= *CELLS.start() as f64 && up <= *CELLS.end() as f64) {
        return Err(EngineError::invalid(
            "cells",
            format!("makes {up} square cells along Y: {} to {} are needed; change it or `size`", CELLS.start(), CELLS.end()),
        ));
    }
    let background: StateRow = req(p, "background")?;
    let regions = opt::<Vec<RegionRow>>(p, "regions")?.unwrap_or_default().into_iter().map(|r| Region {
        shape: match r.shape {
            ShapeRow::Rectangle { corner, size } => Shape::Rectangle { corner, size },
            ShapeRow::Circle { center, radius } => Shape::Circle { centre: center, radius },
        },
        density: r.density,
        pressure: r.pressure,
        velocity: r.velocity.unwrap_or_default(),
    });
    let velocity_waves = opt::<Vec<VelocityWaveRow>>(p, "velocity_waves")?.unwrap_or_default().into_iter();
    let field_waves = opt::<Vec<FieldWaveRow>>(p, "field_waves")?.unwrap_or_default().into_iter();
    let sides: SidesRow = opt(p, "sides")?.unwrap_or_default();
    let points = whole(p, "field", 0, 0, MAX_FIELD)?;
    if points == 1 {
        return Err(EngineError::invalid("field", "takes 2 points or more, or 0 for none"));
    }
    let input = PlasmaInput {
        size,
        cells: [across, up as usize],
        heat_ratio: opt(p, "heat_ratio")?.unwrap_or(5.0 / 3.0),
        background: GasState {
            density: background.density,
            pressure: background.pressure,
            velocity: background.velocity.unwrap_or_default(),
            magnetic: background.magnetic_field.unwrap_or_default(),
        },
        regions: regions.collect(),
        velocity_waves: velocity_waves.map(|w| VelocityWave { amplitude: w.amplitude, turns: turns(w.periods_x, w.periods_y, w.phase) }).collect(),
        field_waves: field_waves.map(|w| FieldWave { amplitude: w.amplitude, turns: turns(w.periods_x, w.periods_y, w.phase) }).collect(),
        periodic: [sides.x == Some(SideRow::Periodic), sides.y == Some(SideRow::Periodic)],
        duration: req(p, "duration")?,
        gauges: opt(p, "gauges")?.unwrap_or_default(),
        readings: whole(p, "history_points", 100, 2, MAX_READINGS)?,
    };
    // What cannot be written is refused before the work is done.
    let path = match p.get("path") {
        None | Some(Value::Null) => None,
        Some(Value::String(text)) if text.is_empty() => None,
        Some(_) => {
            let [dx, dy] = [size[0] / input.cells[0] as f64, size[1] / input.cells[1] as f64];
            if (dy / dx - 1.0).abs() > SQUARE {
                return Err(EngineError::invalid(
                    "path",
                    format!("needs square cells, and {across} along X do not fit a whole number of times along Y: change `cells` or `size`"),
                ));
            }
            Some(file_param(s, p, "path", Access::Write)?)
        }
    };
    let r = with_threads(threads(s, p)?, || solve_plasma(&input))?;
    let mut reply = json!({
        "cells": input.cells,
        "cell": r.cell,
        "steps": r.steps,
        "mass_left": r.mass[1] / r.mass[0],
        "energy": {
            "time": r.energies.iter().map(|e| e.time).collect::<Vec<_>>(),
            "kinetic": r.energies.iter().map(|e| e.kinetic).collect::<Vec<_>>(),
            "internal": r.energies.iter().map(|e| e.internal).collect::<Vec<_>>(),
            "magnetic": r.energies.iter().map(|e| e.magnetic).collect::<Vec<_>>(),
        },
        "divergence": r.divergence,
        "gauges": input.gauges.iter().zip(&r.gauges).map(|(at, readings)| json!({
            "position": at,
            "time": readings.iter().map(|r| r.time).collect::<Vec<_>>(),
            "pressure": readings.iter().map(|r| r.state.pressure).collect::<Vec<_>>(),
            "density": readings.iter().map(|r| r.state.density).collect::<Vec<_>>(),
            "velocity": readings.iter().map(|r| r.state.velocity).collect::<Vec<_>>(),
            "magnetic_field": readings.iter().map(|r| r.state.magnetic).collect::<Vec<_>>(),
        })).collect::<Vec<_>>(),
    });
    let Some(out) = reply.as_object_mut() else { return Ok(reply) };
    if points > 0 {
        out.insert("field".into(), field(&input, &r, points));
    }
    if let Some(path) = path {
        fieldcraft_io::fs::write_output(std::path::Path::new(&path), image(s, &input, &r)?.as_bytes())?;
        out.insert("path".into(), json!(path));
    }
    Ok(reply)
}

/// The final state at up to `points` cells each way, evenly from the first to the last: rows along X, from the bottom.
fn field(input: &PlasmaInput, r: &PlasmaResult, points: usize) -> Value {
    let [nx, ny] = input.cells;
    let picked = |n: usize| {
        let most = points.min(n);
        (0..most).map(|k| k * (n - 1) / (most - 1)).collect::<Vec<_>>()
    };
    let (columns, rows) = (picked(nx), picked(ny));
    let middles = |cells: &[usize], side: f64| cells.iter().map(|k| (*k as f64 + 0.5) * side).collect::<Vec<_>>();
    let of = |f: &dyn Fn(&GasState) -> Value| -> Vec<Vec<Value>> {
        rows.iter().map(|j| columns.iter().filter_map(|i| r.state.get(j * nx + i)).map(f).collect()).collect()
    };
    json!({
        "x": middles(&columns, r.cell[0]),
        "y": middles(&rows, r.cell[1]),
        "density": of(&|s| json!(s.density)),
        "pressure": of(&|s| json!(s.pressure)),
        "velocity": of(&|s| json!(s.velocity)),
        "magnetic_field": of(&|s| json!(s.magnetic)),
    })
}

/// The final state as a VTK image of one layer of cells, in the display units.
fn image(s: &Session, input: &PlasmaInput, r: &PlasmaResult) -> Result<String> {
    use Quantity as Q;
    let display = s.units();
    let shown = |q: Q, v: f64| display.express(q, v).map_err(|e| EngineError::Params(e.to_string()));
    let numbers = |q: Q, components: usize, values: &mut dyn Iterator<Item = f64>| -> Result<CellValues> {
        // The VTK writer turns a non-finite value into zero, so an overflow in f32 is refused here.
        let single = |v: f64| -> Result<f32> {
            let x = shown(q, v)?;
            let f = x as f32;
            if f.is_finite() {
                Ok(f)
            } else {
                Err(EngineError::Params(format!(
                    "the value {x:.3e} is beyond the range of the image's single precision values: use a smaller state or other display units"
                )))
            }
        };
        Ok(CellValues::Numbers { components, values: values.map(single).collect::<Result<Vec<f32>>>()? })
    };
    let arrays = [
        ("density", numbers(Q::Density, 1, &mut r.state.iter().map(|s| s.density))?),
        ("pressure", numbers(Q::Pressure, 1, &mut r.state.iter().map(|s| s.pressure))?),
        ("velocity", numbers(Q::Velocity, 3, &mut r.state.iter().flat_map(|s| s.velocity))?),
        ("magnetic_field", numbers(Q::MagneticFluxDensity, 3, &mut r.state.iter().flat_map(|s| s.magnetic))?),
    ];
    let units = [
        ("Points", Q::Length),
        ("density", Q::Density),
        ("pressure", Q::Pressure),
        ("velocity", Q::Velocity),
        ("magnetic_field", Q::MagneticFluxDensity),
        ("time", Q::Time),
    ];
    let units: Vec<(String, String)> = units.into_iter().map(|(name, q)| (name.to_string(), display.symbol(q).to_string())).collect();
    let grid = CellGrid { origin: [0.0; 3], spacing: shown(Q::Length, r.cell[0])?, cells: [input.cells[0], input.cells[1], 1] };
    let time = shown(Q::Time, input.duration)?;
    Ok(vtk::write_vti(&grid, &arrays, &[("time", time)], Encoding::Base64, &units, super::results::MAX_VTU_BYTES)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A cylinder at 10 bar bursts in air at 1 bar, and with a field along X its blast is no longer round.
    #[test]
    fn a_blast_in_a_plane() {
        let mut s = Session::default();
        let before = s.model.clone();
        let p = json!({"size": ["1 m", "1 m"], "cells": 40, "heat_ratio": 1.4,
            "background": {"density": "1 kg/m³", "pressure": "1 bar"},
            "regions": [{"shape": {"type": "circle", "center": ["500 mm", "500 mm"], "radius": "100 mm"}, "density": "1 kg/m³", "pressure": "10 bar"}],
            "duration": "0.4 ms", "gauges": [["800 mm", "500 mm"], ["500 mm", "800 mm"]], "history_points": 20, "field": 5});
        let r = s.execute("solve.plasma", &p).unwrap();
        let list = |v: &Value| v.as_array().unwrap().iter().filter_map(Value::as_f64).collect::<Vec<_>>();
        let most = |r: &Value, k: usize| list(&r["gauges"][k]["pressure"]).into_iter().fold(0.0, f64::max);
        // In MPa: the shock passes both gauges alike.
        assert!((list(&r["gauges"][0]["pressure"])[0] - 0.1).abs() < 1e-9, "{r}");
        assert!(most(&r, 0) > 0.13 && (most(&r, 0) - most(&r, 1)).abs() < 1e-9, "{r}");
        assert_eq!((&r["cells"], &r["field"]["x"][0], r["field"]["density"].as_array().unwrap().len()), (&json!([40, 40]), &json!(12.5), 5));
        assert!((r["mass_left"].as_f64().unwrap() - 1.0).abs() < 1e-9, "nothing has got to a side: {r}");
        // A newton is a joule per metre: 1 bar/0.4 over the square but the disk's 10 bar.
        let disk = 0.01 * std::f64::consts::PI;
        assert!((r["energy"]["internal"][0].as_f64().unwrap() / (1e5 * (1.0 + 9.0 * disk) / 0.4) - 1.0).abs() < 5e-3, "{r}");
        assert!(r.get("path").is_none());
        assert_eq!(s.model, before);

        let mut plasma = p.clone();
        plasma["background"]["magnetic_field"] = json!(["0.5 T", 0, 0]);
        let r = s.execute("solve.plasma", &plasma).unwrap();
        assert!((most(&r, 0) - most(&r, 1)).abs() > 1e-3, "{r}");
        assert!(r["divergence"].as_f64().unwrap() < 1e-12);
        assert!((r["gauges"][0]["magnetic_field"][0][0].as_f64().unwrap() - 0.5).abs() < 1e-9);

        for (key, bad) in [
            ("size", json!([0, 1])),
            ("size", json!([1000, 1])),
            ("cells", json!(1)),
            ("heat_ratio", json!(1)),
            ("background", json!({"density": 1e-12})),
            ("regions", json!([{"shape": {"type": "star"}, "density": 1, "pressure": 1}])),
            ("regions", json!([{"shape": {"type": "circle", "center": [0, 0], "radius": -1}, "density": 1e-12, "pressure": 1}])),
            ("field_waves", json!([{"amplitude": [1, 0]}])),
            ("velocity_waves", json!([{"amplitude": [1, 0, 0], "periods_x": 1e9}])),
            ("sides", json!({"x": "shut"})),
            ("duration", json!(0)),
            ("duration", json!(1e9)),
            ("gauges", json!([[-1, 0]])),
            ("history_points", json!(1)),
            ("field", json!(1)),
        ] {
            let mut p = p.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.plasma", &p).is_err(), "{key}: {bad}");
        }
    }

    #[test]
    fn the_final_state_is_written_as_an_image() {
        let dir = std::env::temp_dir().join(format!("fieldcraft-plasma-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("wave.vti").to_string_lossy().into_owned();
        let mut s = Session::default();
        let mut p = json!({"size": ["2 m", "1 m"], "cells": 16,
            "background": {"density": "1 kg/m³", "pressure": "1 bar", "magnetic_field": ["0.1 T", 0, 0]},
            "velocity_waves": [{"amplitude": [0, "10 m/s", 0], "periods_x": 1}],
            "field_waves": [{"amplitude": ["10 mT", "5 mT"], "periods_x": 1, "phase": 90}],
            "sides": {"x": "periodic", "y": "periodic"}, "duration": "0.1 ms", "path": path});
        let r = s.execute("solve.plasma", &p).unwrap();
        assert_eq!((&r["path"], &r["cells"]), (&json!(path), &json!([16, 8])));
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("WholeExtent=\"0 16 0 8 0 1\"") && text.contains("Spacing=\"125.0 125.0 125.0\""), "{}", &text[..600]);
        assert!(["density", "pressure", "velocity", "magnetic_field"].iter().all(|n| text.contains(&format!("Name=\"{n}\""))));

        // An image's cells are square.
        p["size"] = json!(["2 m", "1.01 m"]);
        assert!(s.execute("solve.plasma", &p).unwrap_err().to_string().contains("square"));
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
