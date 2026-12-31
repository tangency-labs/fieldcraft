//! `model.load_history.check`: the linear and angular impulse of a contact force history, and
//! what is left of them when it is averaged on another time grid ([`crate::impulse`]). It reads
//! its parameters alone and changes nothing.

use serde::Deserialize;
use serde_json::{Value, json};

use super::{opt, req, xyz};
use crate::impulse::{Checked, Impulse, MAX_INTERVALS, Segment, Wrench, check, grid_ends};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const CHECK: CommandSpec = CommandSpec {
    id: "model.load_history.check",
    label: "Check Load History",
    params: r#"{"source": "stop.csv, drop run 3", "forces_on": "Bracket", "reaction_on": "Stop", "report_on"?: "Bracket", "point": [x, y, z], "origin"?: [0, 0, 0], "history": {"type": "impulse", "intervals": [{"start": 0, "end": 0.001, "impulse": [0, 2, 0], "angular_impulse"?: [0, 0, 0]}], "assume_uniform"?: false} | {"type": "mean_force", "intervals": [{"start", "end", "force": [0, 2000, 0], "moment"?}], "assume_uniform"?: false} | {"type": "samples", "points": [{"time", "force", "moment"?}], "interpolation": "linear" | "hold"}, "grid"?: [0, 0.002, 0.004]} — the linear impulse and the angular impulse about `origin` that a contact force history delivers at one fixed point, in the model's fixed axes, and what is left of them as mean forces on the intervals of `grid`. The history says what its numbers are: the impulse of each interval, the mean force over it, or the force at instants (`linear` joins them; `hold` keeps each to the next, the last one ending the history). `angular_impulse` and `moment` are a free couple at the point. `forces_on` names the body the numbers act on, `reaction_on` the other one; `report_on` the other one reverses them. A `grid` boundary inside an interval of impulses or mean forces needs `assume_uniform`: a uniform force, shared by duration. Intervals are in time order; an overlap, a duration that is not positive and a missing source are refused. Replies `total` (`linear_impulse`, `angular_impulse`) over `range` (the grid's, else the history's), `coverage` ({complete, covered, gaps}: what is not covered is unknown, not zero), `centroid` (∫ t F dt / ∫ F dt of a force along one direction over a covered range, else null), and with a grid `averaged`: `cells` ({start, end, linear_impulse, angular_impulse, mean_force, mean_moment about the origin}, the means null where the history does not cover the interval), their `total`, the `difference` from the history's total, the `centroid`, and `outside`, the history's impulse beyond the grid. No load is made. Equal impulses do not mean an equal response. A query: not journalled"#,
    form: Some(super::forms::LOAD_HISTORY_CHECK),
    kind: CommandKind::Model,
    requires: &[],
    run,
};

/// Longest source and body names echoed.
const MAX_TEXT: usize = 200;

/// A force history as given.
#[derive(Debug, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
enum History {
    Impulse {
        intervals: Vec<ImpulseRow>,
        #[serde(default)]
        assume_uniform: bool,
    },
    MeanForce {
        intervals: Vec<ForceRow>,
        #[serde(default)]
        assume_uniform: bool,
    },
    Samples {
        points: Vec<SampleRow>,
        interpolation: Interpolation,
    },
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct ImpulseRow {
    start: f64,
    end: f64,
    impulse: [f64; 3],
    #[serde(default)]
    angular_impulse: [f64; 3],
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct ForceRow {
    start: f64,
    end: f64,
    force: [f64; 3],
    #[serde(default)]
    moment: [f64; 3],
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct SampleRow {
    time: f64,
    force: [f64; 3],
    #[serde(default)]
    moment: [f64; 3],
}

#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "snake_case")]
enum Interpolation {
    Linear,
    Hold,
}

fn wrench(force: [f64; 3], couple: [f64; 3], sign: f64) -> Wrench {
    let ([x, y, z], [mx, my, mz]) = (force, couple);
    [x, y, z, mx, my, mz].map(|v| sign * v)
}

impl History {
    /// The kind of its numbers, and the rule for the force between them.
    fn kind(&self) -> (&'static str, Option<&'static str>) {
        let uniform = |yes: bool| yes.then_some("uniform force in each interval, shared by duration");
        match self {
            History::Impulse { assume_uniform, .. } => ("impulse", uniform(*assume_uniform)),
            History::MeanForce { assume_uniform, .. } => ("mean_force", uniform(*assume_uniform)),
            History::Samples { interpolation: Interpolation::Linear, .. } => ("samples", Some("straight lines between the samples")),
            History::Samples { interpolation: Interpolation::Hold, .. } => ("samples", Some("each sample held to the next")),
        }
    }

    /// Its segments, the forces times `sign`.
    fn segments(&self, sign: f64) -> Result<Vec<Segment>> {
        let out: Vec<Segment> = match self {
            History::Impulse { intervals, .. } => {
                intervals.iter().map(|r| Segment::of_impulse(r.start, r.end, wrench(r.impulse, r.angular_impulse, sign))).collect()
            }
            History::MeanForce { intervals, .. } => intervals
                .iter()
                .map(|r| {
                    let f = wrench(r.force, r.moment, sign);
                    Segment::of_force(r.start, r.end, f, f)
                })
                .collect(),
            History::Samples { points, interpolation } => {
                if points.len() < 2 {
                    return Err(EngineError::invalid("history", "samples need at least two instants: one has no duration, so no impulse"));
                }
                if points.windows(2).any(|w| matches!(w, [a, b] if !(b.time > a.time))) {
                    return Err(EngineError::invalid("history", "the samples' times must rise"));
                }
                points
                    .windows(2)
                    .filter_map(|w| {
                        let [a, b] = w else { return None };
                        let from = wrench(a.force, a.moment, sign);
                        let to = if *interpolation == Interpolation::Hold { from } else { wrench(b.force, b.moment, sign) };
                        Some(Segment::of_force(a.time, b.time, from, to))
                    })
                    .collect()
            }
        };
        if out.len() > MAX_INTERVALS {
            return Err(EngineError::invalid("history", format!("at most {MAX_INTERVALS} intervals")));
        }
        Ok(out)
    }
}

/// A text the check records, refused when blank or too long.
fn said(p: &Value, key: &str) -> Result<String> {
    let text: String = req(p, key)?;
    let text = text.trim();
    if text.is_empty() || text.chars().count() > MAX_TEXT {
        return Err(EngineError::invalid(key, format!("give 1 to {MAX_TEXT} characters")));
    }
    Ok(text.to_string())
}

fn shown(i: &Impulse) -> Value {
    json!({"linear_impulse": i.linear, "angular_impulse": i.angular})
}

fn run(_: &mut Session, p: &Value) -> Result<Value> {
    let point = xyz(p, "point")?;
    let origin = if p.get("origin").is_some_and(|v| !v.is_null()) { xyz(p, "origin")? } else { [0.0; 3] };
    let history: History = req(p, "history")?;
    let source = said(p, "source")?;
    let (forces_on, reaction_on) = (said(p, "forces_on")?, said(p, "reaction_on")?);
    if forces_on == reaction_on {
        return Err(EngineError::invalid("reaction_on", "name the other body of the contact: the reaction acts on it"));
    }
    let report_on = match opt::<Option<String>>(p, "report_on")?.flatten() {
        Some(_) => said(p, "report_on")?,
        None => forces_on.clone(),
    };
    let reversed = report_on == reaction_on;
    if !reversed && report_on != forces_on {
        return Err(EngineError::invalid("report_on", format!("name `{forces_on}` or `{reaction_on}`")));
    }
    let grid: Option<Vec<f64>> = opt::<Option<Vec<f64>>>(p, "grid")?.flatten().filter(|g| !g.is_empty());
    if let Some(g) = &grid {
        if g.len() > MAX_INTERVALS + 1 {
            return Err(EngineError::invalid("grid", format!("at most {} boundaries", MAX_INTERVALS + 1)));
        }
        grid_ends(g).map_err(|e| EngineError::invalid("grid", e))?;
    }

    let (given, between) = history.kind();
    let segments = history.segments(if reversed { -1.0 } else { 1.0 })?;
    let arm = fieldcraft_fem::frame::sub(point, origin);
    let Checked { range, total, gaps, centroid, averaged } =
        check(&segments, arm, grid.as_deref(), between.is_some()).map_err(|e| EngineError::invalid("history", e))?;

    let missing: f64 = gaps.iter().map(|[a, b]| b - a).sum();
    let mut warnings = Vec::new();
    if !gaps.is_empty() {
        warnings.push("the history does not cover the whole range: the total leaves out what is not known".to_string());
    }
    let mut reply = json!({
        "source": source,
        "forces_on": forces_on,
        "report_on": report_on,
        "reversed": reversed,
        "frame": "the model's fixed axes",
        "point": point,
        "origin": origin,
        "given": given,
        "between": between,
        "intervals": segments.len(),
        "range": range,
        "total": shown(&total),
        "coverage": {"complete": gaps.is_empty(), "covered": range[1] - range[0] - missing, "gaps": gaps},
        "centroid": centroid,
    });
    if let Some(a) = averaged {
        if a.outside.linear.iter().chain(&a.outside.angular).any(|v| *v != 0.0) {
            warnings.push("the history goes on outside the grid: `outside` is the impulse the grid leaves out".to_string());
        }
        let cells: Vec<Value> = a
            .cells
            .iter()
            .map(|c| {
                json!({
                    "start": c.start,
                    "end": c.end,
                    "linear_impulse": c.impulse.linear,
                    "angular_impulse": c.impulse.angular,
                    "mean_force": c.mean.map(|m| m.linear),
                    "mean_moment": c.mean.map(|m| m.angular),
                })
            })
            .collect();
        reply["averaged"] = json!({
            "cells": cells,
            "total": shown(&a.total),
            "difference": shown(&a.total.less(&total)),
            "centroid": a.centroid,
            "outside": shown(&a.outside),
        });
    }
    reply["warnings"] = json!(warnings);
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn session() -> Session {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        s
    }

    /// Issue #2180's history: 2 N·s along +Y over 0–1 ms, 3 N·s over 1–4 ms, at x = 0.2 m.
    fn stop() -> Value {
        json!({
            "source": "analytic", "forces_on": "Bracket", "reaction_on": "Stop", "point": [0.2, 0, 0],
            "history": {"type": "impulse", "assume_uniform": true, "intervals": [
                {"start": 0, "end": "1 ms", "impulse": [0, 2, 0]},
                {"start": "1 ms", "end": "4 ms", "impulse": [0, 3, 0]},
            ]},
            "grid": [0, "2 ms", "4 ms"],
        })
    }

    fn with(mut p: Value, key: &str, v: Value) -> Value {
        p[key] = v;
        p
    }

    fn near(v: &Value, expected: f64) -> bool {
        v.as_f64().is_some_and(|v| (v - expected).abs() <= 1e-9 * expected.abs().max(1.0))
    }

    #[test]
    fn the_issues_history_keeps_its_impulse() {
        let mut s = session();
        let journal = s.journal.len();
        let r = s.execute("model.load_history.check", &stop()).unwrap();
        let cells = &r["averaged"]["cells"];
        assert!(near(&cells[0]["linear_impulse"][1], 3.0) && near(&cells[1]["linear_impulse"][1], 2.0), "{r}");
        assert!(near(&cells[0]["mean_force"][1], 1500.0) && near(&cells[1]["mean_force"][1], 1000.0), "{r}");
        for t in [&r["total"], &r["averaged"]["total"]] {
            assert!(near(&t["linear_impulse"][1], 5.0) && near(&t["angular_impulse"][2], 1.0), "{r}");
        }
        assert!(near(&r["averaged"]["difference"]["linear_impulse"][1], 0.0), "{r}");
        assert!((r["centroid"].as_f64().unwrap() - 1.7e-3).abs() < 1e-12, "{r}");
        assert!((r["averaged"]["centroid"].as_f64().unwrap() - 1.8e-3).abs() < 1e-12, "{r}");
        assert_eq!((&r["coverage"]["complete"], &r["warnings"]), (&json!(true), &json!([])));
        assert_eq!(s.journal.len(), journal, "a query");

        // About the application point the angular impulse is nothing.
        let r = s.execute("model.load_history.check", &with(stop(), "origin", json!([0.2, 0, 0]))).unwrap();
        assert!(near(&r["total"]["angular_impulse"][2], 0.0), "{r}");
        // On the other body both reverse.
        let r = s.execute("model.load_history.check", &with(stop(), "report_on", json!("Stop"))).unwrap();
        assert!(near(&r["total"]["linear_impulse"][1], -5.0) && near(&r["total"]["angular_impulse"][2], -1.0), "{r}");
        assert_eq!(r["reversed"], true);
        // Without the second interval the coverage is incomplete.
        let mut p = stop();
        p["history"]["intervals"].as_array_mut().unwrap().pop();
        let r = s.execute("model.load_history.check", &p).unwrap();
        assert_eq!(r["coverage"]["complete"], false, "{r}");
        assert!(near(&r["coverage"]["gaps"][0][0], 1e-3) && near(&r["coverage"]["gaps"][0][1], 4e-3), "{r}");
        assert!(r["averaged"]["cells"][0]["mean_force"].is_null() && r["centroid"].is_null(), "{r}");
    }

    /// Mean forces and samples of the same pulse, in millimetres and milliseconds.
    #[test]
    fn mean_forces_and_samples_convert_and_agree() {
        let mut s = session();
        s.execute("model.units", &json!({"system": "mm-kg-ms-kN-GPa"})).unwrap();
        let ask = |s: &mut Session, history: Value| {
            let p = json!({
                "source": "run 3", "forces_on": "Bracket", "reaction_on": "Stop", "point": [200, 0, 0], "history": history,
            });
            s.execute("model.load_history.check", &p).unwrap()
        };
        let histories = [
            json!({"type": "mean_force", "intervals": [{"start": 0, "end": 1, "force": [0, 2, 0]}, {"start": 1, "end": 4, "force": [0, 1, 0]}]}),
            json!({"type": "samples", "interpolation": "hold", "points": [
                {"time": 0, "force": [0, 2, 0]}, {"time": 1, "force": [0, 1, 0]}, {"time": 4, "force": [0, 0, 0]}]}),
            json!({"type": "samples", "interpolation": "linear", "points": [
                {"time": 0, "force": [0, 1.25, 0]}, {"time": 4, "force": ["0 N", "1250 N", "0 N"]}]}),
        ];
        for history in histories {
            let r = ask(&mut s, history);
            assert!(near(&r["total"]["linear_impulse"][1], 5.0) && near(&r["total"]["angular_impulse"][2], 1000.0), "{r}");
            assert_eq!((&r["units"]["momentum"], &r["units"]["angular_momentum"]), (&json!("kN·ms"), &json!("kN·mm·ms")), "{r}");
        }
    }

    #[test]
    fn what_the_history_does_not_say_is_refused() {
        let mut s = session();
        let mut refused = |p: Value, says: &str| {
            let e = s.execute("model.load_history.check", &p).unwrap_err().to_string();
            assert!(e.contains(says), "{says}: {e}");
        };
        let mut p = stop();
        p["history"]["assume_uniform"] = json!(false);
        refused(p, "assume_uniform");
        refused(with(stop(), "source", json!("  ")), "source");
        refused(with(stop(), "reaction_on", json!("Bracket")), "other body");
        refused(with(stop(), "report_on", json!("Table")), "Bracket");
        refused(with(stop(), "grid", json!([0, 0])), "rise");
        let intervals = |v: Value| with(stop(), "history", json!({"type": "impulse", "intervals": v}));
        refused(intervals(json!([])), "intervals");
        refused(intervals(json!([{"start": 0, "end": 0, "impulse": [0, 1, 0]}])), "after it starts");
        refused(intervals(json!([{"start": 0, "end": 2, "impulse": [0, 1, 0]}, {"start": 1, "end": 3, "impulse": [0, 1, 0]}])), "overlap");
        refused(intervals(json!([{"start": 0, "end": 1, "impulse": ["1 N", 0, 0]}])), "momentum");
        refused(
            with(stop(), "history", json!({"type": "samples", "points": [{"time": 0, "force": [0, 1, 0]}, {"time": 1, "force": [0, 1, 0]}]})),
            "interpolation",
        );
        let one = json!({"type": "samples", "interpolation": "linear", "points": [{"time": 0, "force": [0, 1, 0]}]});
        refused(with(stop(), "history", one), "two instants");
        let mut p = stop();
        p.as_object_mut().unwrap().remove("source");
        refused(p, "source");
    }
}
