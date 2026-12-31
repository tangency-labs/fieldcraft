//! `solve.splash`: liquid that breaks, sloshes and strikes the walls of a tank, in a vertical plane
//! ([`fieldcraft_solver::splash`]).

use fieldcraft_solver::splash::{LiquidBlock, Peak, Shake, SplashInput, solve_splash};
use serde::Deserialize;
use serde_json::{Value, json};

use super::solve::{threads, with_threads};
use super::{opt, req};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const SPLASH: CommandSpec = CommandSpec {
    id: "solve.splash",
    label: "Splash",
    params: r#"{"tank": ["2 m", "1.5 m"], "lid"?: false, "liquid": [{"low": [0, 0], "high": ["0.5 m", "1 m"], "shape"?: "rectangle" | "ellipse", "velocity"?: [0, 0]}], "boxes"?: [{"low": ["1.4 m", 0], "high": ["1.6 m", "0.2 m"]}], "density"?: "1000 kg/m³", "viscosity"?: "1 mPa·s", "no_slip"?: false, "gravity"?: "9.81 m/s²", "shake"?: {"amplitude": "10 mm", "frequency": "0.8 Hz"}, "sound_speed"?: "60 m/s", "spacing": "10 mm", "time": "2 s", "gauges"?: [{"at": ["2 m", "0.1 m"]}], "rows"?: 100, "pictures"?: 0, "threads": 8} — liquid with a free surface that breaks, sloshes, splashes and strikes walls, followed as particles (smoothed particle hydrodynamics) in a vertical plane, everything per unit of depth: a breaking dam, a tank shaken by an earthquake or a vehicle, a drop or a column that falls. The `tank` is [width, height] with its lower left corner at the origin, open above unless `lid`. `liquid` lists the bodies of liquid at the start by their lower left and upper right corners, `boxes` the solid ones in the tank (at least 4 spacings thick). A body that stands still on the floor starts with the pressure of its depth. `density` is water's by default and `viscosity` 0; `no_slip` walls hold the liquid that touches them. `shake` moves the tank along x by amplitude·(1 − cos 2πft); all places are in the tank. `spacing` is that of the particles: halving it takes about 8 times as long. `sound_speed` is that of the calculation, by default ten times the highest speed expected (a density within about 1 %); give the liquid's own only for the first instant of an impact, and expect many more steps. `gauges` read the pressure at places. Replies with `history`: `rows` + 1 even times with the `front` (how far right the liquid is), its `top`, its `centre` of mass, its root-mean-square `speed`, the `forces` per depth on the `left` and `right` walls, the `floor`, the `lid` and each of the `boxes`, and the `pressures` at the gauges; the `peaks` over every step ({value, time}) of the forces, the pressures and the speed; `pictures` of all the particles ([{time, positions, velocities, pressures}], at most 200000 particles together); the `area` of the liquid, the `spilled` share that went over the walls, `particles`, `steps`, the `sound_speed`, the greatest `compression`, the `added_viscosity` of the method and warnings. Air, surface tension and turbulence are left out. Needs no model. A query: not journalled"#,
    form: Some(super::forms::SOLVE_SPLASH),
    kind: CommandKind::Session,
    requires: &[],
    run,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LiquidRow {
    low: [f64; 2],
    high: [f64; 2],
    shape: Option<String>,
    velocity: Option<[f64; 2]>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct BoxRow {
    low: [f64; 2],
    high: [f64; 2],
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct GaugeRow {
    at: [f64; 2],
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ShakeRow {
    amplitude: f64,
    frequency: f64,
}

/// The forces or peaks of the surfaces by their names.
fn by_surface(values: Vec<Value>, lid: bool) -> Value {
    let mut values = values.into_iter();
    let mut next = || values.next().unwrap_or(Value::Null);
    let (left, right, floor, top) = (next(), next(), next(), next());
    json!({"left": left, "right": right, "floor": floor, "lid": if lid { top } else { Value::Null }, "boxes": values.collect::<Vec<_>>()})
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let mut liquid = Vec::new();
    for row in req::<Vec<LiquidRow>>(p, "liquid")? {
        let round = match row.shape.as_deref() {
            None | Some("rectangle") => false,
            Some("ellipse") => true,
            Some(other) => return Err(EngineError::invalid("liquid", format!("`{other}` is not `rectangle` or `ellipse`"))),
        };
        liquid.push(LiquidBlock { low: row.low, high: row.high, round, velocity: row.velocity.unwrap_or_default(), stretch: 0.0 });
    }
    let input = SplashInput {
        tank: req(p, "tank")?,
        lid: opt(p, "lid")?.unwrap_or(false),
        liquid,
        boxes: opt::<Vec<BoxRow>>(p, "boxes")?.unwrap_or_default().into_iter().map(|b| [b.low, b.high]).collect(),
        density: opt(p, "density")?.unwrap_or(1000.0), // unit-factors: water's density, kg/m³
        viscosity: opt(p, "viscosity")?.unwrap_or(0.0),
        no_slip: opt(p, "no_slip")?.unwrap_or(false),
        gravity: opt(p, "gravity")?.unwrap_or(9.81), // unit-factors: standard gravity, m/s²
        shake: opt::<Option<ShakeRow>>(p, "shake")?.flatten().map(|s| Shake { amplitude: s.amplitude, frequency: s.frequency }),
        sound_speed: opt(p, "sound_speed")?,
        spacing: req(p, "spacing")?,
        time: req(p, "time")?,
        gauges: opt::<Vec<GaugeRow>>(p, "gauges")?.unwrap_or_default().into_iter().map(|g| g.at).collect(),
        rows: opt(p, "rows")?.unwrap_or(100),
        pictures: opt(p, "pictures")?.unwrap_or(0),
    };
    let r = with_threads(threads(s, p)?, || solve_splash(&input))?;
    let history: Vec<Value> = r
        .rows
        .iter()
        .map(|row| {
            json!({
                "time": row.time,
                "front": row.front,
                "top": row.top,
                "centre": row.centre,
                "speed": row.speed,
                "forces": by_surface(row.forces.iter().map(|f| json!(f)).collect(), input.lid),
                "pressures": row.pressures,
            })
        })
        .collect();
    let peak = |p: &Peak| json!({"value": p.value, "time": p.time});
    let pictures: Vec<Value> = r
        .pictures
        .iter()
        .map(|(time, particles)| {
            json!({
                "time": time,
                "positions": particles.iter().map(|p| p.position).collect::<Vec<_>>(),
                "velocities": particles.iter().map(|p| p.velocity).collect::<Vec<_>>(),
                "pressures": particles.iter().map(|p| p.pressure).collect::<Vec<_>>(),
            })
        })
        .collect();
    Ok(json!({
        "history": history,
        "peaks": {
            "forces": by_surface(r.peak_forces.iter().map(peak).collect(), input.lid),
            "pressures": r.peak_pressures.iter().map(peak).collect::<Vec<_>>(),
            "speed": peak(&r.peak_speed),
        },
        "pictures": pictures,
        "area": r.mass / input.density,
        "spilled": r.spilled / r.mass,
        "particles": r.particles,
        "steps": r.steps,
        "sound_speed": r.sound_speed,
        "compression": r.compression,
        "added_viscosity": r.added_viscosity * input.density,
        "warnings": r.warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_dam_breaks_in_the_units_typed() {
        let mut s = Session::default();
        let before = s.model.clone();
        // The display units are mm, t and s: bare lengths are millimetres.
        let p = json!({"tank": [400, "0.3 m"], "liquid": [{"low": [0, 0], "high": ["10 cm", 200]}], "boxes": [{"low": [300, 0], "high": [360, 60]}],
            "spacing": 10, "time": "0.3 s", "gauges": [{"at": [0, 0]}], "rows": 6, "pictures": 2, "gravity": "9.81 m/s²"});
        let r = s.execute("solve.splash", &p).unwrap();
        let number = |v: &Value| v.as_f64().unwrap_or_else(|| panic!("{v}"));
        let history = r["history"].as_array().unwrap();
        assert_eq!((history.len(), &r["particles"], &r["spilled"]), (7, &json!(200), &json!(0.0)), "{r}");
        // At first ρgH = 1.96 kPa under the column, and it stands at 100 mm; then the front goes right.
        let first = &history[0];
        assert!((number(&first["pressures"][0]) / 1.962e-3 - 1.0).abs() < 0.1 && (number(&first["front"]) - 100.0).abs() < 1e-6, "{first}");
        assert!((number(&history[3]["time"]) - 0.15).abs() < 1e-9 && number(&history[3]["front"]) > 180.0, "{}", history[3]);
        assert!((number(&r["area"]) / 2e4 - 1.0).abs() < 0.01, "{}", r["area"]);
        let peaks = &r["peaks"];
        assert!(
            peaks["forces"]["lid"].is_null() && number(&peaks["forces"]["boxes"][0]["value"]) > 0.0 && number(&peaks["speed"]["value"]) > 1000.0,
            "{peaks}"
        );
        let pictures = r["pictures"].as_array().unwrap();
        assert!(
            pictures.len() == 2
                && pictures[1]["positions"].as_array().unwrap().len() == 200
                && pictures[1]["pressures"].as_array().unwrap().len() == 200
        );
        assert_eq!(s.model, before);

        for (key, bad) in [
            ("tank", json!([0, 1])),
            ("tank", json!(5)),
            ("liquid", json!([])),
            ("liquid", json!([{"low": [0, 0]}])),
            ("liquid", json!([{"low": [0, 0], "high": [100, 200], "shape": "star"}])),
            ("liquid", json!([{"low": [0, 0], "high": [500, 200]}])),
            ("boxes", json!([{"low": [50, 0], "high": [360, 60]}])),
            ("density", json!(-1)),
            ("viscosity", json!("5 mm")),
            ("gravity", json!(-1)),
            ("shake", json!({"amplitude": 0, "frequency": 1})),
            ("shake", json!({"amplitude": 5})),
            ("sound_speed", json!(0)),
            ("spacing", json!(0)),
            ("spacing", json!("1 nm")),
            ("time", json!(1e300)),
            ("gauges", json!([{"at": [1]}])),
            ("rows", json!(0)),
            ("rows", json!(1e9)),
            ("pictures", json!(-1)),
        ] {
            let mut p = p.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.splash", &p).is_err(), "{key}: {bad}");
        }
    }
}
