//! `model.material.life_data`: a Weibull analysis of fatigue specimens tested at one level, runouts
//! included ([`fieldcraft_fem::life_data`]). It reads its parameters only: nothing is kept in the
//! model, and no fatigue assessment uses it.

use fieldcraft_fem::life_data::{Estimate, Observation, Weibull};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use super::opt;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const LIFE_DATA: CommandSpec = CommandSpec {
    id: "model.material.life_data",
    label: "Specimen Life Data",
    params: r#"{"specimens": [{"id"?: "A1", "cycles": 100000, "outcome": "failure" | "runout"}, …], "shape"?: 2, "scale"?: 100000, "cycles"?: 50000, "failure_probability"?: 0.1, "confidence"?: 0.95, "test"?: {"level"?, "loading"?, "conditions"?, "failure"?: text}} — a two-parameter Weibull analysis of independent fatigue specimens tested at one stress or strain level under the same conditions: the fraction surviving n cycles is S(n) = exp(−(n/η)^β), with the shape β and the scale η. A `runout` is a specimen still whole when its test stopped at `cycles`: it counts as a life longer than that (right censored), which assumes the test did not stop because the specimen was about to fail. `shape` and `scale` are estimated by maximum likelihood unless given: `shape` alone fixes it and the scale is estimated; both given make the model, and the specimens (not needed then) are only counted. `scale` alone is refused. Replies the counts `failures` and `runouts`; `shape`, `scale`, `life` (the life by which the fraction `failure_probability` has failed, 0.1 for B10) and `survival` (the fraction surviving `cycles`, when given), each {value, basis: "given" | "estimated", lower, upper}: the value itself, and the ends of its two-sided likelihood ratio interval at `confidence` (each end alone is a one-sided bound at (1 + confidence)/2; null for given parameters); `log_likelihood`; the `specimens` and the `test` as given; and `assumptions`. With runouts alone, or every failure at the longest life and no `shape`, nothing can be estimated: `estimated` is false, `reason` says why and no life is given. Nothing in the model changes, and no fatigue assessment reads the result"#,
    form: Some(super::forms::MATERIAL_LIFE_DATA),
    kind: CommandKind::Model,
    requires: &[],
    run: life_data,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
enum Outcome {
    Failure,
    Runout,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Specimen {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    id: Option<String>,
    cycles: f64,
    outcome: Outcome,
}

/// What the specimens have in common, in the user's words.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Test {
    #[serde(default)]
    level: Option<String>,
    #[serde(default)]
    loading: Option<String>,
    #[serde(default)]
    conditions: Option<String>,
    #[serde(default)]
    failure: Option<String>,
}

const CONFIDENCE: f64 = 0.95;
/// B10: the usual life to quote.
const FAILURE_PROBABILITY: f64 = 0.1;

fn failed(e: fieldcraft_fem::Error) -> EngineError {
    EngineError::Params(e.to_string())
}

fn estimate(e: Estimate, given: bool) -> Value {
    json!({"value": e.value, "basis": if given { "given" } else { "estimated" }, "lower": e.lower, "upper": e.upper})
}

fn life_data(_: &mut Session, p: &Value) -> Result<Value> {
    let shape: Option<f64> = opt(p, "shape")?;
    let scale: Option<f64> = opt(p, "scale")?;
    let given = match (shape, scale) {
        (Some(shape), Some(scale)) => Some((shape, scale)),
        (None, Some(_)) => return Err(EngineError::invalid("scale", "needs the `shape` too: give both, or leave the scale to be estimated")),
        _ => None,
    };
    let specimens: Vec<Specimen> = opt(p, "specimens")?.unwrap_or_default();
    if given.is_none() && specimens.is_empty() {
        return Err(EngineError::Params("give either `specimens`, or both the `shape` and the `scale`".into()));
    }
    let probability = opt(p, "failure_probability")?.unwrap_or(FAILURE_PROBABILITY);
    let confidence = opt(p, "confidence")?.unwrap_or(CONFIDENCE);
    let cycles: Option<f64> = opt(p, "cycles")?;
    let test: Test = opt(p, "test")?.unwrap_or_default();

    let observations: Vec<Observation> = specimens.iter().map(|s| Observation { cycles: s.cycles, failed: s.outcome == Outcome::Failure }).collect();
    let failures = observations.iter().filter(|o| o.failed).count();
    // The fit checks the specimens and the confidence even when both parameters are given.
    let fitted = Weibull::fit(&observations, shape, confidence).map_err(failed)?;
    let model = match given {
        Some((shape, scale)) => Ok(Weibull::given(shape, scale).map_err(failed)?),
        None => fitted,
    };
    let mut reply = json!({
        "distribution": "weibull",
        "failures": failures,
        "runouts": observations.len() - failures,
        "specimens": specimens,
        "test": test,
    });
    let (shape_given, all_given) = (shape.is_some(), given.is_some());
    let mut assumptions = vec!["the lives follow a two-parameter Weibull distribution"];
    if !all_given {
        assumptions.push("the specimens are independent and tested at one level under the same conditions");
        if failures < observations.len() {
            assumptions.push(
                "a runout's test stopped for a reason that says nothing of how near the specimen was to failing (non-informative right censoring)",
            );
        }
    }
    reply["assumptions"] = json!(assumptions);
    // Asked for even when nothing can be estimated, a bad request is refused.
    let check = Weibull::given(1.0, 1.0).map_err(failed)?;
    check.life(probability).map_err(failed)?;
    if let Some(n) = cycles {
        check.survival(n).map_err(failed)?;
    }
    let model = match model {
        Ok(model) => model,
        Err(none) => {
            reply["estimated"] = json!(false);
            reply["reason"] = json!(none.why());
            return Ok(reply);
        }
    };
    reply["estimated"] = json!(!all_given);
    reply["shape"] = estimate(model.shape(), shape_given);
    let scale = model.scale();
    let life_at = model.life(probability).map_err(failed)?;
    // A value or bound beyond the range of a number would be written as null, which reads as no
    // bound at all: refused instead.
    // Zero is no scale or life either: a value that underflows to it is beyond the range of a number too.
    let beyond = |e: &Estimate| [Some(e.value), e.lower, e.upper].into_iter().flatten().any(|v| !v.is_finite() || v <= 0.0);
    if beyond(&scale) || beyond(&life_at) {
        return Err(EngineError::Params(
            "the scale or the life at this failure probability is beyond the range of a number: no estimate is given".into(),
        ));
    }
    reply["scale"] = estimate(scale, all_given);
    let mut life = estimate(life_at, all_given);
    life["failure_probability"] = json!(probability);
    reply["life"] = life;
    if let Some(n) = cycles {
        let mut survival = estimate(model.survival(n).map_err(failed)?, all_given);
        survival["cycles"] = json!(n);
        reply["survival"] = survival;
    }
    if !all_given {
        reply["log_likelihood"] = json!(model.log_likelihood());
        reply["confidence"] = json!(confidence);
        reply["method"] = json!("maximum likelihood; two-sided likelihood ratio intervals (approximate, better with more failures)");
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(p: Value) -> Result<Value> {
        Session::default().execute("model.material.life_data", &p)
    }

    fn close(v: &Value, b: f64, tol: f64) -> bool {
        v.as_f64().is_some_and(|a| (a - b).abs() <= tol * b.abs())
    }

    /// #1902's checks: a given model's survival and B10, a scale with a runout, and runouts alone.
    #[test]
    fn specimen_life_data_give_the_hand_values() {
        let r = run(json!({"shape": 2, "scale": 1e5, "cycles": 5e4})).unwrap();
        assert!(close(&r["survival"]["value"], 0.7788007831, 1e-9) && close(&r["life"]["value"], 32459.285, 1e-7), "{r}");
        assert_eq!((&r["scale"]["basis"], &r["life"]["lower"], &r["estimated"]), (&json!("given"), &Value::Null, &json!(false)), "{r}");

        let runout = json!([{"id": "A1", "cycles": 100, "outcome": "failure"}, {"id": "A2", "cycles": 200, "outcome": "runout"}]);
        let r = run(json!({"specimens": runout, "shape": 2, "test": {"level": "R = -1, 300 MPa"}})).unwrap();
        assert!(close(&r["scale"]["value"], 223.606798, 1e-8), "{r}");
        assert_eq!((&r["shape"]["basis"], &r["scale"]["basis"]), (&json!("given"), &json!("estimated")), "{r}");
        assert_eq!((&r["failures"], &r["runouts"]), (&json!(1), &json!(1)), "{r}");
        assert_eq!((&r["specimens"][1]["id"], &r["specimens"][1]["outcome"]), (&json!("A2"), &json!("runout")), "{r}");
        assert_eq!(r["test"]["level"], "R = -1, 300 MPa");
        let (low, high) = (r["scale"]["lower"].as_f64().unwrap(), r["scale"]["upper"].as_f64().unwrap());
        assert!(low < 223.6 && high > 223.7 && r["assumptions"].to_string().contains("censoring"), "{r}");
        let both = json!([{"cycles": 100, "outcome": "failure"}, {"cycles": 200, "outcome": "failure"}]);
        assert!(close(&run(json!({"specimens": both, "shape": 2})).unwrap()["scale"]["value"], 158.113883, 1e-8));

        for shape in [json!(2), Value::Null] {
            let mut p = json!({"specimens": [{"cycles": 1e6, "outcome": "runout"}, {"cycles": 2e6, "outcome": "runout"}]});
            if !shape.is_null() {
                p["shape"] = shape;
            }
            let r = run(p).unwrap();
            assert!(r["estimated"] == false && r["reason"].as_str().unwrap().contains("no finite scale"), "{r}");
            assert!(r.get("life").is_none() && r.get("scale").is_none(), "no fitted B10: {r}");
        }
    }

    #[test]
    fn bad_life_data_are_refused_and_the_model_stays() {
        let one = json!([{"cycles": 100, "outcome": "failure"}]);
        for bad in [
            json!({}),
            json!({"specimens": []}),
            json!({"specimens": one, "scale": 100}),
            json!({"specimens": [{"cycles": 0, "outcome": "failure"}]}),
            json!({"specimens": [{"cycles": 100, "outcome": "stopped"}]}),
            json!({"specimens": one, "shape": 0}),
            json!({"specimens": one, "shape": 2, "failure_probability": 1}),
            json!({"specimens": one, "shape": 2, "confidence": 1}),
            json!({"specimens": one, "shape": 2, "cycles": -5}),
            json!({"specimens": [{"cycles": 100, "outcome": "runout"}], "failure_probability": 2}),
            // The life is about 10⁻⁴⁰⁰ cycles: it underflows to zero, which is no life either.
            json!({"shape": 0.01, "scale": 100000, "failure_probability": 0.0001}),
        ] {
            assert!(run(bad.clone()).is_err(), "{bad}");
        }
        let mut s = Session::default();
        let before = s.model.clone();
        s.execute("model.material.life_data", &json!({"specimens": one, "shape": 2})).unwrap();
        assert!(s.model == before && s.journal.is_empty(), "it only computes");
    }
}
