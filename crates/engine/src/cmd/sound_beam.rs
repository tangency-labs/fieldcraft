//! `solve.sound_beam`: the strong ultrasound of a round transducer through layers of fluid
//! ([`fieldcraft_solver::sound_beam`]).

use fieldcraft_solver::sound_beam::{BeamInput, BeamLayer, BeamSource, Wave, solve_sound_beam};
use serde::Deserialize;
use serde_json::{Value, json};

use super::solve::{threads, with_threads};
use super::{opt, req};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const SOUND_BEAM: CommandSpec = CommandSpec {
    id: "solve.sound_beam",
    label: "Sound Beam",
    params: r#"{"frequency": "1 MHz", "pressure": "200 kPa", "radius": "20 mm", "focal_length"?: "80 mm", "profile"?: "uniform" | "gaussian", "layers": [{"thickness": "30 mm", "density": "998 kg/m³", "sound_speed": "1482 m/s", "b_over_a"?: 5, "absorption"?: "0.025 1/m", "absorption_power"?: 2}, {"density": "1050 kg/m³", "sound_speed": "1540 m/s", "b_over_a": 6.5, "absorption": "5 1/m", "absorption_power": 1.1}], "depth": "100 mm", "harmonics"?: 16, "stations"?: 40, "width"?: "80 mm", "radial_points"?: 300, "steps"?: 400, "threads": 8} — the ultrasound of a round transducer, focused or flat, so strong that its wave steepens on the way and heats what absorbs it: focused ultrasound for therapy and cleaning, a probe's field in water. Solves the KZK equation of directional beams harmonic by harmonic. `pressure` is the amplitude at the source of radius `radius`, the same all over it (`uniform`) or e^(−(r/radius)²) (`gaussian`); `focal_length` is that of a lens or a bowl, flat without one. `layers` are the fluids along the beam, the nearest first, each with its `thickness` (the last goes on without one), density, sound speed, nonlinearity parameter B/A (`b_over_a`, default 0), and the `absorption` of the pressure at `frequency` in nepers per length (1 dB = 0.1151 Np; default 0), which grows as the frequency to `absorption_power` (default 2, a plain fluid; tissue is near 1.1). An interface is flat and passes what it does not reflect; echoes are left out. `depth` is how far to follow the beam. `harmonics` (default 16, at most 256) carry the steepened wave: more for a shock. The grid follows the beam unless `width`, `radial_points` (radii across the source) or `steps` are given. Replies with the `compression`, the `rarefaction` and the `heating` that are greatest on the axis, each with its `depth`, the −6 dB `focus` (`length`, `width`) round the highest compression, the wave there over a period (`waveform`) and `across` the beam, `stations` along the axis (`depth`, `compression`, `rarefaction`, `intensity`, `heating`, the amplitude of each of the `harmonics`, and the `power` through that depth), the `source_power`, `ka`, the linear focusing `gain`, and warnings where the equation or the harmonics do not hold. Needs no model. A query: not journalled"#,
    form: Some(super::forms::SOLVE_SOUND_BEAM),
    kind: CommandKind::Session,
    requires: &[],
    run,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LayerRow {
    thickness: Option<f64>,
    density: f64,
    sound_speed: f64,
    #[serde(default)]
    b_over_a: f64,
    #[serde(default)]
    absorption: f64,
    absorption_power: Option<f64>,
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let layers = req::<Vec<LayerRow>>(p, "layers")?
        .into_iter()
        .map(|l| BeamLayer {
            thickness: l.thickness,
            density: l.density,
            sound_speed: l.sound_speed,
            b_over_a: l.b_over_a,
            absorption: l.absorption,
            absorption_power: l.absorption_power.unwrap_or(2.0),
        })
        .collect();
    let gaussian = match opt::<String>(p, "profile")?.as_deref() {
        None | Some("uniform") => false,
        Some("gaussian") => true,
        Some(other) => return Err(EngineError::invalid("profile", format!("`{other}` is not `uniform` or `gaussian`"))),
    };
    let source = BeamSource {
        frequency: req(p, "frequency")?,
        pressure: req(p, "pressure")?,
        radius: req(p, "radius")?,
        focal_length: opt(p, "focal_length")?,
        gaussian,
    };
    let input = BeamInput {
        source,
        layers,
        depth: req(p, "depth")?,
        harmonics: opt(p, "harmonics")?.unwrap_or(16),
        stations: opt(p, "stations")?.unwrap_or(40),
        width: opt(p, "width")?,
        radial_points: opt(p, "radial_points")?,
        steps: opt(p, "steps")?,
    };
    let r = with_threads(threads(s, p)?, || solve_sound_beam(&input))?;
    let wave = |place: &str, at: f64, w: &Wave| {
        let mut row = json!({"compression": w.compression, "rarefaction": w.rarefaction, "intensity": w.intensity, "heating": w.heating});
        if let Some(row) = row.as_object_mut() {
            row.insert(place.into(), json!(at));
        }
        row
    };
    let stations: Vec<Value> = r
        .stations
        .iter()
        .map(|x| {
            let mut row = wave("depth", x.depth, &x.wave);
            if let Some(row) = row.as_object_mut() {
                row.insert("harmonics".into(), json!(x.harmonics));
                row.insert("power".into(), json!(x.power));
            }
            row
        })
        .collect();
    let across: Vec<Value> = r.across.iter().map(|(radius, w)| wave("radius", *radius, w)).collect();
    let most = |[depth, value]: [f64; 2]| json!({"depth": depth, "value": value});
    Ok(json!({
        "compression": most(r.compression),
        "rarefaction": most(r.rarefaction),
        "heating": most(r.heating),
        "focus": {"length": r.focus_length, "width": r.focus_width},
        "stations": stations,
        "across": across,
        "waveform": r.waveform,
        "source_power": r.source_power,
        "ka": r.ka,
        "gain": r.gain,
        "radii": r.radii,
        "steps": r.steps,
        "warnings": r.warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_probe_focuses_in_the_units_typed() {
        let mut s = Session::default();
        let before = s.model.clone();
        let water = json!({"density": "1000 kg/m³", "sound_speed": "1500 m/s", "b_over_a": 5, "absorption": "0.025 1/m"});
        let p = json!({"frequency": "1 MHz", "pressure": "100 kPa", "radius": "15 mm", "focal_length": 60, "layers": [water], "depth": 120,
            "harmonics": 4, "stations": 8, "radial_points": 120, "steps": 150});
        let r = s.execute("solve.sound_beam", &p).unwrap();
        let number = |v: &Value| v.as_f64().unwrap_or_else(|| panic!("{v}"));
        // ka²/(2F) and the pressure in MPa at depths in mm.
        let gain = 2.0 * std::f64::consts::PI / 1.5e-3 * 0.015 * 0.015 / 0.12;
        assert!((number(&r["gain"]) / gain - 1.0).abs() < 1e-9, "{r}");
        let depth = number(&r["compression"]["depth"]);
        assert!((45.0..60.0).contains(&depth) && number(&r["compression"]["value"]) > 0.09 * gain, "{r}");
        assert!(number(&r["rarefaction"]["value"]) < 0.0 && number(&r["heating"]["value"]) > 0.0, "{r}");
        let focus = &r["focus"];
        assert!((1.0..10.0).contains(&number(&focus["width"])) && number(&focus["length"]) > number(&focus["width"]), "{focus}");
        assert_eq!(r["stations"].as_array().unwrap().len(), 8);
        assert!((number(&r["stations"][7]["depth"]) - 120.0).abs() < 1e-9 && r["stations"][7]["harmonics"].as_array().unwrap().len() == 4, "{r}");
        assert_eq!(s.model, before);

        for (key, bad) in [
            ("frequency", json!(0)),
            ("pressure", json!("2 mm")),
            ("radius", json!(-1)),
            ("focal_length", json!(0)),
            ("profile", json!("square")),
            ("layers", json!([])),
            ("layers", json!([{"density": 1}])),
            ("depth", json!(null)),
            ("harmonics", json!(0)),
            ("stations", json!(1e9)),
            ("width", json!(1)),
            ("radial_points", json!(1e12)),
            ("steps", json!(-4)),
        ] {
            let mut p = p.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.sound_beam", &p).is_err(), "{key}: {bad}");
        }
    }
}
