//! `results.crack_growth`: the cycles a crack takes from a first size to fracture, by Paris's law on
//! published stress intensity equations ([`fieldcraft_fem::crack_growth`]).
//!
//! A stress intensity is a stress times the square root of a length, which no unit of the display
//! system is: it is in MPa·√m in every unit system, as test data are published.

use fieldcraft_fem::crack_growth::{End, Input, Law, Shape, grow};
use fieldcraft_model::units::{Quantity, Unit};
use serde::Deserialize;
use serde_json::{Value, json};

use super::{opt, req};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

const DEFAULT_POINTS: usize = 21;
pub const MAX_POINTS: usize = 500;

pub const CRACK_GROWTH: CommandSpec = CommandSpec {
    id: "results.crack_growth",
    label: "Crack Growth Life",
    params: r#"{"shape": {"type": "surface", "half_length": 2, "thickness": 20, "width"?: 200} | {"type": "edge", "width"?: 50} | {"type": "centre", "width"?: 100} | {"type": "embedded"}, "size": 1, "stress_range": 120, "ratio"?: 0.1, "growth": {"rate": 1e-5, "at"?: 10, "exponent": 3, "threshold"?: 5, "walker"?: 1}, "toughness"?: 60, "until"?: 15, "points"?: 21} — the cycles a fatigue crack takes to grow from `size` (the depth of a surface or edge crack, half the length of a centre crack, the radius of an embedded one) to fracture, under a remote stress of constant range across it, by linear elastic fracture mechanics; the model is not read. Stress intensities (`at`, `threshold`, `toughness` and those of the reply) are in MPa·√m in every unit system; sizes, stresses and `rate` are in the display units. `growth` is Paris's law: the crack grows by `rate` (a length per cycle) at the range `at` (default 1: `rate` is then the coefficient C), with ΔK to the `exponent`; `walker` is Walker's γ for the effect of `ratio` = σmin/σmax (1: none). It ends at `toughness` (K at the top of the cycle), at `until`, at the plate's far face, or where the stress intensity equation ends: give a toughness, a size or a width. Replies with `cycles` (null when the crack does not grow), `end` (`fracture`, `size`, `through`, `range` or `arrested`), the last `size` and `half_length`, and `history`, `points` rows from first to last"#,
    form: Some(super::forms::CRACK_GROWTH),
    kind: CommandKind::Session,
    requires: &[],
    run,
};

#[derive(Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
enum ShapeParams {
    Surface { half_length: Option<f64>, thickness: f64, width: Option<f64> },
    Edge { width: Option<f64> },
    Centre { width: Option<f64> },
    Embedded {},
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct GrowthParams {
    rate: f64,
    #[serde(default = "one")]
    at: f64,
    exponent: f64,
    threshold: Option<f64>,
    #[serde(default = "one")]
    walker: f64,
}

fn one() -> f64 {
    1.0
}

/// MPa·√m to Pa·√m and back: the length is in metres in both.
fn from_mpa(k: f64) -> Result<f64> {
    let si = Unit::parse("MPa").and_then(|unit| Quantity::Pressure.to_si(k, &unit));
    si.map_err(|e| EngineError::Params(e.to_string()))
}

fn to_mpa(k: f64) -> Result<f64> {
    let shown = Unit::parse("MPa").and_then(|unit| Quantity::Pressure.express(k, &unit));
    shown.map_err(|e| EngineError::Params(e.to_string()))
}

fn run(_: &mut Session, p: &Value) -> Result<Value> {
    let size: f64 = req(p, "size")?;
    let shape = match req(p, "shape")? {
        ShapeParams::Surface { half_length, thickness, width } => Shape::Surface { half_length: half_length.unwrap_or(size), thickness, width },
        ShapeParams::Edge { width } => Shape::Edge { width },
        ShapeParams::Centre { width } => Shape::Centre { width },
        ShapeParams::Embedded {} => Shape::Embedded,
    };
    let growth: GrowthParams = req(p, "growth")?;
    let rows = opt::<usize>(p, "points")?.unwrap_or(DEFAULT_POINTS);
    if !(2..=MAX_POINTS).contains(&rows) {
        return Err(EngineError::invalid("points", format!("must be a whole number from 2 to {MAX_POINTS}")));
    }
    let input = Input {
        shape,
        size,
        range: req(p, "stress_range")?,
        ratio: opt(p, "ratio")?.unwrap_or(0.0),
        law: Law {
            rate: growth.rate,
            reference: from_mpa(growth.at)?,
            exponent: growth.exponent,
            threshold: growth.threshold.map(from_mpa).transpose()?,
            walker: growth.walker,
        },
        toughness: opt::<f64>(p, "toughness")?.map(from_mpa).transpose()?,
        until: opt(p, "until")?,
    };
    let life = grow(&input).map_err(|e| EngineError::Params(e.to_string()))?;
    let (end, why) = match life.end {
        End::Fracture => ("fracture", "K at the top of the cycle reached the toughness"),
        End::Size => ("size", "the crack reached the size to stop at"),
        End::Through => ("through", "the crack reached the plate's far face: it goes on as a through crack, which this life does not count"),
        End::Range => ("range", "the crack left the range of its stress intensity equation: the life beyond it is not counted"),
        End::Arrested => ("arrested", "the stress intensity range is at or below the threshold: the crack does not grow"),
    };
    // Rows evenly spread over the growth, both ends included.
    let last = life.points.len().saturating_sub(1);
    let mut picked: Vec<usize> = (0..rows).map(|i| i * last / (rows - 1)).collect();
    picked.dedup();
    let history = picked
        .into_iter()
        .filter_map(|i| life.points.get(i))
        .map(|q| {
            let mut row = json!({"cycles": q.cycles, "size": q.size, "range": to_mpa(q.range)?});
            if let (Some(c), Some(k), Some(row)) = (q.half_length, q.surface_range, row.as_object_mut()) {
                row.insert("half_length".into(), json!(c));
                row.insert("surface_range".into(), json!(to_mpa(k)?));
            }
            Ok(row)
        })
        .collect::<Result<Vec<Value>>>()?;
    let final_state = life.points.last();
    Ok(json!({
        "cycles": final_state.filter(|_| life.end != End::Arrested).map(|q| q.cycles),
        "end": end,
        "why": why,
        "size": final_state.map(|q| q.size),
        "half_length": final_state.and_then(|q| q.half_length),
        "stress_intensity_unit": "MPa·√m",
        "history": history,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A centre crack in a wide plate, 100 MPa from zero, 1e-8 m per cycle at 10 MPa√m, m = 4, from 1 mm
    /// to 16 mm: N = (1/a₀ − 1/a₁) / (v₀ (σ√π/K₀)⁴), the same crack in every unit system.
    #[test]
    fn the_life_is_the_closed_form_in_any_units() {
        let speed = 1e-8 * (10.0 * std::f64::consts::PI.sqrt()).powi(4);
        let want = (1.0 / 1e-3 - 1.0 / 16e-3) / speed;
        for (system, size, until, stress, rate) in
            [("m-kg-s-N-Pa", 1e-3, 16e-3, 1e8, 1e-8), ("mm-t-s-N-MPa", 1.0, 16.0, 100.0, 1e-5), ("mm-kg-ms-kN-GPa", 1.0, 16.0, 0.1, 1e-5)]
        {
            let mut s = Session::default();
            s.execute("model.units", &json!({"system": system})).unwrap();
            let p = json!({"shape": {"type": "centre"}, "size": size, "until": until, "stress_range": stress, "growth": {"rate": rate, "at": 10, "exponent": 4}, "points": 5});
            let r = s.execute("results.crack_growth", &p).unwrap();
            assert!((r["cycles"].as_f64().unwrap() / want - 1.0).abs() < 1e-8, "{system}: {} vs {want}", r["cycles"]);
            assert_eq!((r["end"].as_str(), r["history"].as_array().unwrap().len()), (Some("size"), 5));
            assert!((r["size"].as_f64().unwrap() / until - 1.0).abs() < 1e-9, "{system}: {r}");
            let first = r["history"][0]["range"].as_f64().unwrap();
            assert!((first / (100.0 * (std::f64::consts::PI * 1e-3).sqrt()) - 1.0).abs() < 1e-9, "{first} MPa√m");
        }
    }

    #[test]
    fn a_surface_crack_replies_with_both_of_its_sizes() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        let mut p = json!({
            "shape": {"type": "surface", "thickness": 10}, "size": 1, "stress_range": 100, "growth": {"rate": 1e-5, "at": 10, "exponent": 3},
        });
        let r = s.execute("results.crack_growth", &p).unwrap();
        assert_eq!(r["end"], "through");
        assert!((r["size"].as_f64().unwrap() - 10.0).abs() < 1e-9 && r["half_length"].as_f64().unwrap() > 10.0, "{r}");
        assert!(r["history"][0]["surface_range"].as_f64() > r["history"][0]["range"].as_f64());
        // A threshold above the first range: it stays, and has no life.
        p["growth"]["threshold"] = json!(20);
        let r = s.execute("results.crack_growth", &p).unwrap();
        assert_eq!((&r["cycles"], r["end"].as_str()), (&Value::Null, Some("arrested")));
    }

    #[test]
    fn hostile_params_are_errors() {
        let mut s = Session::default();
        let good =
            json!({"shape": {"type": "edge", "width": 0.05}, "size": 0.001, "stress_range": 1e8, "growth": {"rate": 1e-8, "at": 10, "exponent": 3}});
        for (key, bad) in [
            ("shape", json!({"type": "corner"})),
            ("shape", json!({"type": "embedded"})),
            ("shape", json!({"type": "surface", "thickness": -1})),
            ("size", json!(0)),
            ("size", json!(1e300)),
            ("stress_range", json!("fast")),
            ("ratio", json!(1)),
            ("growth", json!({"rate": 1e-8})),
            ("growth", json!({"rate": 1e-8, "exponent": 1e9})),
            ("toughness", json!(0)),
            ("points", json!(1)),
            ("points", json!(1_000_000_000)),
        ] {
            let mut p = good.clone();
            p[key] = bad.clone();
            assert!(s.execute("results.crack_growth", &p).is_err(), "{key}: {bad}");
        }
    }
}
