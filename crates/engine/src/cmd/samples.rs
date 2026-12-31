//! `study.sample` and `study.failure_rate`: a reproducible random sample of a study's uncertain
//! inputs, and what its solved results say about the rate at which a requirement fails (#1877).
//!
//! The two are apart from the solving: every sample has an id before anything runs, its values
//! follow from the seed, the input's name and that id alone ([`draw`]), and the report draws the
//! same sample again to check each result against the inputs it says it was solved with. The
//! rate's limits are exact binomial ones ([`binomial`]). A sample without an answer (an input the
//! model cannot take, a solve that did not converge, a result that is missing or was solved with
//! other inputs) is never a pass: the upper limit counts it as a failure, the lower one as a pass.
//! Results of a chosen table (a sweep, a design of experiments) get counts and no limits: they
//! are no independent trials of one population.

mod binomial;
mod draw;

use std::collections::BTreeMap;

use fieldcraft_io::roots::Access;
use serde::Deserialize;
use serde_json::{Value, json};

use self::draw::{GENERATOR, Input, MAX_SAMPLES, Sample};
use super::results::{Cell, Table};
use super::{opt, req};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const SAMPLE: CommandSpec = CommandSpec {
    id: "study.sample",
    label: "Random Samples",
    params: r#"{"seed": 1, "count": 1000, "inputs": [{"name": "F", "unit": "N", "distribution": {"type": "uniform", "low": 2376, "high": 2424}}, {"name": "t", "unit": "mm", "distribution": {"type": "normal", "mean": 2, "deviation": 0.05, "low": 1.8, "high": 2.2}}], "path"?: "samples.csv"} — draws a study's uncertain inputs, independent of each other and bounded: `uniform` (low, high), `triangular` (low, mode, high) or `normal` (mean, deviation, cut to low and high and scaled back to one). At most 100000 samples, 20 inputs and 500000 values. The same call gives the same table on every machine, and a sample keeps its values whatever the count, the order of solving or the other inputs: they follow from the seed, the input's name and the sample's id. The numbers are in the `unit` named beside them, which is kept as text and never converted: put it with the value in the commands that build each sample's model. Nothing is solved and the model is not used. Replies {generator, seed, count, inputs, samples: [{id, values}]} with the values in the inputs' order, and with `path` writes them as a CSV file (id, then a column per input). study.failure_rate reads the results back by id"#,
    form: Some(super::forms::STUDY_SAMPLE),
    kind: CommandKind::Session,
    requires: &[],
    run: sample,
};

pub const FAILURE_RATE: CommandSpec = CommandSpec {
    id: "study.failure_rate",
    label: "Failure Rate",
    params: r#"{"limit": {"at_most": 0.0615}, "results": [{"id": 1, "value": 0.0601, "values"?: [2400.1, 120000]}, {"id": 2, "status": "not_converged"}], "sample"?: {"seed": 1, "count": 1000, "inputs": […]}, "confidence"?: 0.95} — how often a requirement fails among solved samples. `limit` is what a passing value keeps: `at_most` or `at_least` a number, in the values' own unit. A result's `status` is `solved` (with its `value`; the default), `not_converged` or `invalid` (inputs the model could not take). `sample` is what study.sample was given: it sets the count, so ids without a result are `missing`, and a result with the `values` it was solved with is checked against the sample's own (`mismatched` when they differ by more than a billionth of the input's range). Replies the counts `solved`, `passed`, `failed`, `not_converged`, `invalid`, `missing` and `mismatched`, `failed_ids` (the first 100), `observed_rate` (failed / solved) and, for a random `sample`, the exact one-sided Clopper–Pearson limits of the failure rate at `confidence` over all its `count`: `upper_limit` counts every sample without an answer as a failure, `lower_limit` as a pass. No failure is not a rate of zero: 10000 passes leave an upper limit of 3.0e-4 at 95 %. Without `sample` the results are a chosen table, not random trials, and get no limits. `complete` is false, with a warning, when a sample has no answer. The limits hold for the inputs' stated distributions and say nothing about the model's own error"#,
    form: Some(super::forms::STUDY_FAILURE_RATE),
    kind: CommandKind::Session,
    requires: &[],
    run: failure_rate,
};

/// The most ids a reply lists of one kind.
const LISTED_IDS: usize = 100;

fn sample(s: &mut Session, p: &Value) -> Result<Value> {
    let inputs: Vec<Input> = req(p, "inputs")?;
    let sample = Sample::new("", req(p, "seed")?, req(p, "count")?, inputs)?;
    let path = p.get("path").filter(|v| !v.is_null()).map(|_| super::file_param(s, p, "path", Access::Write)).transpose()?;
    let mut reply = json!({
        "generator": GENERATOR,
        "seed": sample.seed,
        "count": sample.count,
        "inputs": p.get("inputs"),
    });
    if let Some(path) = path {
        let header = std::iter::once("id".to_owned())
            .chain(sample.inputs.iter().map(|i| if i.unit.is_empty() { i.name.clone() } else { format!("{} [{}]", i.name, i.unit) }))
            .collect();
        let rows = sample
            .rows()
            .map(|(id, values)| std::iter::once(Cell::Text(id.to_string())).chain(values.into_iter().map(Cell::Number)).collect())
            .collect();
        fieldcraft_io::fs::write_output(std::path::Path::new(&path), Table { header, rows }.csv().as_bytes())?;
        reply["path"] = json!(path);
    }
    reply["samples"] = sample.rows().map(|(id, values)| json!({"id": id, "values": values})).collect();
    Ok(reply)
}

#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "snake_case")]
enum Limit {
    AtMost(f64),
    AtLeast(f64),
}

impl Limit {
    fn passes(self, value: f64) -> bool {
        match self {
            Limit::AtMost(limit) => value <= limit,
            Limit::AtLeast(limit) => value >= limit,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Deserialize)]
#[serde(rename_all = "snake_case")]
enum Status {
    #[default]
    Solved,
    NotConverged,
    Invalid,
}

/// One sample's result.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
struct Outcome {
    id: u64,
    #[serde(default)]
    status: Status,
    #[serde(default)]
    value: Option<f64>,
    /// The inputs it was solved with.
    #[serde(default)]
    values: Option<Vec<f64>>,
}

/// The sample a study's results are of, as `study.sample` takes it.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
struct Drawn {
    seed: u64,
    count: usize,
    inputs: Vec<Input>,
}

/// How far a result's inputs may be from the drawn ones, over the input's range: what a table
/// written with ten digits loses.
const SAME_INPUT: f64 = 1e-9; // unit-factors: a relative tolerance

fn failure_rate(_: &mut Session, p: &Value) -> Result<Value> {
    let limit: Limit = req(p, "limit")?;
    let (Limit::AtMost(bound) | Limit::AtLeast(bound)) = limit;
    if !bound.is_finite() {
        return Err(EngineError::invalid("limit", "must be a finite number"));
    }
    let confidence = opt::<f64>(p, "confidence")?.unwrap_or(0.95);
    if !(confidence > 0.0 && confidence < 1.0) {
        return Err(EngineError::invalid("confidence", "must be between 0 and 1, neither of them itself"));
    }
    let sample = match opt::<Option<Drawn>>(p, "sample")?.flatten() {
        Some(d) => Some(Sample::new("sample/", d.seed, d.count, d.inputs)?),
        None => None,
    };
    let outcomes: Vec<Outcome> = req(p, "results")?;
    if outcomes.len() > MAX_SAMPLES {
        return Err(EngineError::invalid("results", format!("at most {MAX_SAMPLES}")));
    }
    let mut results: BTreeMap<u64, Outcome> = BTreeMap::new();
    for (i, r) in outcomes.into_iter().enumerate() {
        let at = |key: &str| format!("results/{i}/{key}");
        if sample.as_ref().is_some_and(|s| r.id == 0 || r.id > s.count as u64) {
            return Err(EngineError::invalid(at("id"), format!("sample {} is not in the sample", r.id)));
        }
        if r.status == Status::Solved && r.value.is_none() {
            return Err(EngineError::invalid(at("value"), "a solved sample has a value; name the `status` of one without"));
        }
        if let (Some(values), Some(s)) = (&r.values, &sample)
            && values.len() != s.inputs.len()
        {
            return Err(EngineError::invalid(at("values"), format!("holds {} numbers for {} inputs", values.len(), s.inputs.len())));
        }
        let id = r.id;
        if results.insert(id, r).is_some() {
            return Err(EngineError::invalid(at("id"), format!("sample {id} has two results")));
        }
    }

    // What was solved with other inputs than its sample's is another model's answer.
    let mut mismatched: Vec<u64> = Vec::new();
    if let Some(s) = &sample {
        for (id, drawn) in s.rows() {
            let Some(values) = results.get(&id).and_then(|r| r.values.as_ref()) else { continue };
            let same = s.inputs.iter().zip(&drawn).zip(values).all(|((input, drawn), given)| {
                let (low, high) = input.distribution.bounds();
                (given - drawn).abs() <= SAME_INPUT * (high - low)
            });
            if !same {
                mismatched.push(id);
                results.remove(&id);
            }
        }
    }

    let count = sample.as_ref().map_or(results.len(), |s| s.count);
    let missing = count - results.len() - mismatched.len();
    let (mut passed, mut not_converged, mut invalid) = (0usize, 0usize, 0usize);
    let mut failed: Vec<u64> = Vec::new();
    let mut range: Option<(f64, f64)> = None;
    for (id, r) in &results {
        match (r.status, r.value) {
            (Status::Solved, Some(v)) => {
                range = Some(range.map_or((v, v), |(low, high)| (low.min(v), high.max(v))));
                if limit.passes(v) { passed += 1 } else { failed.push(*id) }
            }
            (Status::Invalid, _) => invalid += 1,
            _ => not_converged += 1,
        }
    }
    let solved = passed + failed.len();
    let unanswered = count - solved;

    let mut warnings: Vec<String> = Vec::new();
    if unanswered > 0 {
        warnings.push(format!(
            "the study is incomplete: {unanswered} of {count} samples have no answer ({not_converged} did not converge, {invalid} invalid, {missing} missing, {} solved with other inputs); none counts as a pass",
            mismatched.len()
        ));
    }
    let limits = if sample.is_some() {
        let settled = |v: Option<f64>| v.ok_or_else(|| EngineError::Params("the binomial limits did not settle for these counts".into()));
        let upper = settled(binomial::upper(failed.len() + unanswered, count, confidence))?;
        let lower = settled(binomial::lower(failed.len(), count, confidence))?;
        Some((lower, upper))
    } else {
        warnings.push("no limits of the failure rate: without `sample` the results are a chosen table, not independent random trials".into());
        None
    };
    Ok(json!({
        "count": count,
        "solved": solved,
        "passed": passed,
        "failed": failed.len(),
        "failed_ids": first(&failed),
        "not_converged": not_converged,
        "invalid": invalid,
        "missing": missing,
        "mismatched": mismatched.len(),
        "mismatched_ids": first(&mismatched),
        "complete": unanswered == 0,
        "observed_rate": (solved > 0).then(|| failed.len() as f64 / solved as f64),
        "smallest": range.map(|r| r.0),
        "largest": range.map(|r| r.1),
        "confidence": confidence,
        "method": limits.map(|_| "one-sided Clopper–Pearson"),
        "lower_limit": limits.map(|l| l.0),
        "upper_limit": limits.map(|l| l.1),
        "generator": sample.as_ref().map(|_| GENERATOR),
        "warnings": warnings,
    }))
}

fn first(ids: &[u64]) -> &[u64] {
    ids.get(..LISTED_IDS).unwrap_or(ids)
}

#[cfg(test)]
mod tests;
