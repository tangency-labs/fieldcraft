//! `solve.ultrasound`: a burst of ultrasound in a cross-section ([`fieldcraft_solver::ultrasound`]).

use fieldcraft_solver::ultrasound::{
    BOTTOM, LEFT, MAX_PICTURE, MAX_READINGS, Medium, RESOLUTION, RIGHT, Region, Shape, Side, Source, TOP, WaveInput, solve_ultrasound,
};
use serde::Deserialize;
use serde_json::{Value, json};

use super::solve::{threads, with_threads};
use super::{opt, req};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// The readings in a cycle below which a sensor's trace is too coarse to see its shape.
const FEW_READINGS: f64 = 10.0;

pub const ULTRASOUND: CommandSpec = CommandSpec {
    id: "solve.ultrasound",
    label: "Ultrasound",
    params: r#"{"size": ["40 mm", "20 mm"], "medium": {"type": "material", "material": "Steel"} | {"type": "speeds", "density": "1000 kg/m³", "longitudinal": "1480 m/s", "shear"?: "0 m/s"}, "regions"?: [{"shape": {"type": "rectangle", "corner": [0, "15 mm"], "size": ["40 mm", "5 mm"]} | {"type": "ellipse", "center": ["20 mm", "8 mm"], "radii": ["1 mm", "1 mm"], "angle"?: 0}, "medium": … as above | {"type": "hole"}}], "sides"?: {"left": "absorbing", "right": "absorbing", "bottom": "free", "top": "free"}, "source": {"type": "pressure", "side": "top", "from": "17 mm", "to": "23 mm", "pressure": "1 kPa"} | {"type": "force", "at": ["20 mm", "10 mm"], "force": ["1 N/m", 0]}, "frequency": "5 MHz", "cycles": 3, "duration": "10 us", "sensors"?: [["20 mm", "20 mm"]], "history_points": 1000, "field": 0, "cells_per_wavelength": 20, "threads": 8} — a tone burst of ultrasound in a cross-section of a long body: longitudinal, shear, surface and guided waves in two dimensions (plane strain), with their reflections at faces, holes and other media. Needs no mesh; a `material` of the model gives its isotropic elasticity and density, and `speeds` a medium by its wave speeds, a liquid without `shear`. The section is a rectangle with its lower left corner at 0, X to the right and Y up. `regions` have their own medium or are holes; later ones cover earlier ones. Each of `sides` is `free`, `absorbing` (the section goes on without end) or a plane of `symmetry`; left and right absorb and bottom and top are free when left out. The burst has `cycles` cycles of `frequency` in a Hann window, as a `pressure` on part of a free side, `from` and `to` along it from the lower left corner, or as a `force` per length at a point. The grid has at least `cells_per_wavelength` cells in the shortest wavelength. For each of `sensors` the reply gives at up to `history_points` times (`time`) the `velocity` [x, y] and, in a liquid, the `pressure`, and the `peak` speed and its time; `field`, for 2 to 500 points each way, the speeds in the section at the end, a row for each y; and `energy_left`, the share of the source's work that has not left through absorbing sides. Without damping. Nothing is stored. Theory: Virieux, Geophysics 51 (1986); Fellinger et al., Wave Motion 21 (1995)"#,
    form: Some(super::forms::SOLVE_ULTRASOUND),
    kind: CommandKind::Session,
    requires: &[],
    run,
};

#[derive(Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
enum MediumRow {
    Material { material: String },
    Speeds { density: f64, longitudinal: f64, shear: Option<f64> },
    Hole {},
}

#[derive(Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
enum ShapeRow {
    Rectangle { corner: [f64; 2], size: [f64; 2] },
    Ellipse { center: [f64; 2], radii: [f64; 2], angle: Option<f64> },
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RegionRow {
    shape: ShapeRow,
    medium: MediumRow,
}

#[derive(Deserialize, Clone, Copy)]
#[serde(rename_all = "snake_case")]
enum SideRow {
    Free,
    Absorbing,
    Symmetry,
}

#[derive(Deserialize, Default)]
#[serde(deny_unknown_fields)]
struct SidesRow {
    left: Option<SideRow>,
    right: Option<SideRow>,
    bottom: Option<SideRow>,
    top: Option<SideRow>,
}

#[derive(Deserialize, Clone, Copy)]
#[serde(rename_all = "snake_case")]
enum Place {
    Left,
    Right,
    Bottom,
    Top,
}

#[derive(Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
enum SourceRow {
    Pressure { side: Place, from: f64, to: f64, pressure: f64 },
    Force { at: [f64; 2], force: [f64; 2] },
}

/// None for a hole.
fn medium(s: &Session, row: MediumRow, field: &str) -> Result<Option<Medium>> {
    let bad = |why: String| EngineError::invalid(field, why);
    match row {
        MediumRow::Hole {} => Ok(None),
        MediumRow::Speeds { density, longitudinal, shear } => Ok(Some(Medium { density, longitudinal, shear: shear.unwrap_or(0.0) })),
        MediumRow::Material { material: name } => {
            let material = s.model.material(&name).ok_or_else(|| bad(format!("the model has no material `{name}`")))?;
            let density = material.density.ok_or_else(|| bad(format!("material `{name}` has no density")))?;
            let Some(fieldcraft_model::Elastic::Isotropic { young, poisson }) = material.elastic else {
                return Err(bad(format!("material `{name}` has no isotropic elasticity")));
            };
            let shear = young / (2.0 * (1.0 + poisson));
            let wave = young * (1.0 - poisson) / ((1.0 + poisson) * (1.0 - 2.0 * poisson));
            Ok(Some(Medium { density, longitudinal: (wave / density).sqrt(), shear: (shear / density).sqrt() }))
        }
    }
}

/// A whole number from `least` to `most`.
fn whole(p: &Value, key: &str, default: usize, least: usize, most: usize) -> Result<usize> {
    let n = opt::<usize>(p, key)?.unwrap_or(default);
    if (least..=most).contains(&n) { Ok(n) } else { Err(EngineError::invalid(key, format!("must be {least} to {most}, got {n}"))) }
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let size = req(p, "size")?;
    let base = medium(s, req(p, "medium")?, "medium")?.ok_or_else(|| EngineError::invalid("medium", "the section itself cannot be a hole"))?;
    let source = match req::<SourceRow>(p, "source")? {
        SourceRow::Pressure { side, from, to, pressure } => {
            let side = match side {
                Place::Left => LEFT,
                Place::Right => RIGHT,
                Place::Bottom => BOTTOM,
                Place::Top => TOP,
            };
            Source::Pressure { side, from, to, amplitude: pressure }
        }
        SourceRow::Force { at, force } => Source::Force { at, force },
    };
    let regions = opt::<Vec<RegionRow>>(p, "regions")?
        .unwrap_or_default()
        .into_iter()
        .map(|r| {
            let shape = match r.shape {
                ShapeRow::Rectangle { corner, size } => Shape::Rectangle { corner, size },
                ShapeRow::Ellipse { center, radii, angle } => Shape::Ellipse { centre: center, radii, angle: angle.unwrap_or(0.0).to_radians() },
            };
            Ok(Region { shape, medium: medium(s, r.medium, "regions")? })
        })
        .collect::<Result<Vec<_>>>()?;
    let sides: SidesRow = opt(p, "sides")?.unwrap_or_default();
    let side = |row: Option<SideRow>, default: Side| match row {
        None => default,
        Some(SideRow::Free) => Side::Free,
        Some(SideRow::Absorbing) => Side::Absorbing,
        Some(SideRow::Symmetry) => Side::Symmetry,
    };
    let picture = whole(p, "field", 0, 0, MAX_PICTURE)?;
    if picture == 1 {
        return Err(EngineError::invalid("field", "takes 2 points or more, or 0 for none"));
    }
    let input = WaveInput {
        size,
        medium: base,
        regions,
        sides: [side(sides.left, Side::Absorbing), side(sides.right, Side::Absorbing), side(sides.bottom, Side::Free), side(sides.top, Side::Free)],
        source,
        frequency: req(p, "frequency")?,
        cycles: opt(p, "cycles")?.unwrap_or(3.0),
        duration: req(p, "duration")?,
        sensors: opt(p, "sensors")?.unwrap_or_default(),
        resolution: whole(p, "cells_per_wavelength", 20, *RESOLUTION.start(), *RESOLUTION.end())?,
        readings: whole(p, "history_points", 1000, 2, MAX_READINGS)?,
        picture,
    };
    let r = with_threads(threads(s, p)?, || solve_ultrasound(&input))?;
    let mut warnings = Vec::new();
    if let (Some(a), Some(b)) = (r.time.first(), r.time.get(1))
        && !input.sensors.is_empty()
        && (b - a) * input.frequency * FEW_READINGS > 1.0
    {
        warnings.push(format!(
            "the sensors give {:.1} readings in a cycle of the burst: raise `history_points` to see the waves' shape",
            1.0 / ((b - a) * input.frequency)
        ));
    }
    let sensors: Vec<Value> = input
        .sensors
        .iter()
        .zip(&r.sensors)
        .map(|(at, t)| {
            let mut row = json!({"position": at, "velocity": t.velocity, "peak": {"speed": t.peak[0], "time": t.peak[1]}});
            if let (Some(pressure), Some(row)) = (&t.pressure, row.as_object_mut()) {
                row.insert("pressure".into(), json!(pressure));
            }
            row
        })
        .collect();
    let mut reply = json!({
        "time": r.time,
        "sensors": sensors,
        "energy_left": (r.work > 0.0).then(|| r.energy / r.work),
        "wavelength": r.wavelength,
        "cells": r.cells,
        "cell": r.cell,
        "steps": r.steps,
        "slowing": r.slowing,
        "warnings": warnings,
    });
    if let (Some(field), Some(reply)) = (r.picture, reply.as_object_mut()) {
        reply.insert("field".into(), json!({"x": field.x, "y": field.y, "speed": field.speed}));
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The echo of a steel plate's far face, in the default units.
    #[test]
    fn a_plate_returns_an_echo() {
        let mut s = Session::default();
        s.execute(
            "model.material.create",
            &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210_000.0, "poisson": 0.3}, "density": 7.85e-9}),
        )
        .unwrap();
        let before = s.model.clone();
        // Wide, on planes of symmetry: a plane wave. It goes at 6.00 km/s, 20 mm there and back in 6.67 µs, and a free face
        // doubles its velocity, the source's too. The source's velocity is p/ρc at first. A burst of 2½ cycles has one highest
        // peak, in its middle.
        let p = json!({"size": ["1 mm", "20 mm"], "medium": {"type": "material", "material": "Steel"},
            "sides": {"left": "symmetry", "right": "symmetry", "bottom": "free", "top": "free"},
            "source": {"type": "pressure", "side": "top", "from": 0, "to": "1 mm", "pressure": "1 MPa"},
            "frequency": "1 MHz", "cycles": 2.5, "duration": "9 us", "sensors": [["0.5 mm", "20 mm"], ["0.5 mm", 0]],
            "history_points": 20_000, "field": 10});
        let r = s.execute("solve.ultrasound", &p).unwrap();
        let near = |v: f64, want: f64, tolerance: f64| assert!((v / want - 1.0).abs() < tolerance, "{v} vs {want}");
        let speed = (2.1e11 * 0.7 / (1.3 * 0.4) / 7850.0f64).sqrt();
        let peak = |k: usize, what: &str| r["sensors"][k]["peak"][what].as_f64().unwrap();
        let first = 1e3 * 1e6 / (7850.0 * speed);
        near(peak(1, "speed"), 2.0 * first, 0.02);
        near(peak(0, "speed"), 2.0 * first, 0.02);
        near(peak(0, "time") - peak(1, "time"), 0.02 / speed, 0.01);
        near(r["energy_left"].as_f64().unwrap(), 1.0, 1e-9);
        assert_eq!(
            (r["field"]["speed"].as_array().unwrap().len(), r["field"]["x"].as_array().unwrap().len()),
            (10, r["cells"][0].as_u64().unwrap() as usize)
        );
        near(r["sensors"][0]["position"][1].as_f64().unwrap(), 20.0, 1e-12);
        assert_eq!(r["warnings"], json!([]));
        assert_eq!(s.model, before);

        // Water over a hole in it, with a hydrophone.
        let water = json!({"size": [5, 5], "medium": {"type": "speeds", "density": "1000 kg/m³", "longitudinal": "1480 m/s"},
            "regions": [{"shape": {"type": "ellipse", "center": [2.5, 1], "radii": [0.5, 0.3], "angle": 30}, "medium": {"type": "hole"}}],
            "source": {"type": "pressure", "side": "top", "from": 1, "to": 4, "pressure": "1 kPa"},
            "frequency": "1 MHz", "duration": "3 us", "sensors": [[2.5, 3]], "history_points": 10});
        let r = s.execute("solve.ultrasound", &water).unwrap();
        assert_eq!(r["sensors"][0]["pressure"].as_array().unwrap().len(), r["time"].as_array().unwrap().len());
        assert_eq!(r["warnings"].as_array().unwrap().len(), 1);

        for (key, bad) in [
            ("size", json!([0, 1])),
            ("medium", json!({"type": "hole"})),
            ("medium", json!({"type": "material", "material": "Brass"})),
            ("medium", json!({"type": "speeds", "density": 1e-9, "longitudinal": 1e6, "shear": 2e6})),
            ("regions", json!([{"shape": {"type": "ellipse", "center": [0, 0], "radii": [0, 1]}, "medium": {"type": "hole"}}])),
            ("sides", json!({"top": "symmetry"})),
            ("sides", json!({"top": "sticky"})),
            ("source", json!({"type": "pressure", "side": "top", "from": 3, "to": 2, "pressure": 1})),
            ("source", json!({"type": "force", "at": [50, 50], "force": [1, 0]})),
            ("frequency", json!(0)),
            ("frequency", json!(1e15)),
            ("cycles", json!(0.5)),
            ("duration", json!(1e9)),
            ("sensors", json!([[2.5, 1]])),
            ("cells_per_wavelength", json!(2)),
            ("history_points", json!(1)),
            ("field", json!(1)),
        ] {
            let mut p = water.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.ultrasound", &p).is_err(), "{key}: {bad}");
        }
    }
}
