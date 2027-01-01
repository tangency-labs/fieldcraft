//! `results.fatigue.trace`: which load cycles do the damage at one node, and where in the load
//! history each of them is ([`crate::fatigue::trace`]).

use fieldcraft_fem::fatigue::{self as method, Closure, Cycle, CycleStress, Occurrence};
use fieldcraft_model::fatigue::Counting;
use fieldcraft_model::{BelowKnee, Loading};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use super::path::current_result;
use super::results::{Want, step_for};
use super::{opt, req};
use crate::requirement::Requirement;
use crate::results::{Quantity, shown, unit_of};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const TRACE: CommandSpec = CommandSpec {
    id: "results.fatigue.trace",
    label: "Trace Fatigue Damage",
    params: r#"{"step": "Load", "node": 12, "material"?: "Steel", "below_knee"?: {…}, "sort"?: "damage" | "amplitude" | "count" | "cycle", "cycle"?: 3, "offset"?: 0, "limit"?: 50, "trace"?: "…"} — what each counted load cycle adds to the damage at one node of a solved linear static step with a fatigue assessment (model.fatigue.set), in one of the node's materials (the worst when left out); `below_knee` as results.fatigue takes it. A page of the `contributions`, most damage first unless `sort` says otherwise: each distinct cycle with its number `cycle` (1 is the largest range), its load factor `range` and `mean`, its `count`, its `stress_range`, `stress_amplitude`, `mean_stress` and `equivalent_amplitude` (after the mean stress correction, "infinite" past its strength), its `life` in cycles, and its `damage` = count/life and `share` of the sum. `total` is how many there are and `next` the `offset` of the next page (null at the end); `damage_sum` is the sum over all of them, not over the page; `static_failure` that a cycle, or the peak stress, is at or past the strength, whatever the sum; `largest_amplitude` and `largest_damage` are the two cycles of most amplitude and of most damage, which need not be the same. With `cycle` the page is of that cycle's `occurrences` instead: in a load history the two samples it is between, `from` and `to` ({sample, factor}, samples numbered from 1), its `count`, its `closure` (`closed`, or the half cycles of a history that happens once: `start`, holding its first sample, and `residual`, left open at its end) and `across_join` (in a repeated block: it or its closing range runs into the next block); in a table of counted cycles the `row` (from 1) with its min, max and count. `trace` in the reply names what the page is of: give it back with the next page, and a page of anything else (the assessment, material data or result has changed) is refused. Cancelling gives an error and no partial page. Stresses in the display units. A query: nothing is changed"#,
    form: Some(super::forms::RESULTS_FATIGUE_TRACE),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: trace,
};

/// Most rows of a page.
pub(crate) const MAX_PAGE: usize = 1000;
const PAGE: usize = 50;

#[derive(Clone, Copy, Default, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
enum Sort {
    #[default]
    Damage,
    Amplitude,
    Count,
    Cycle,
}

/// The damage of a cycle: its count over its life.
fn damage((c, read): &(Cycle, CycleStress)) -> f64 {
    c.count / read.life.cycles
}

/// The rows from `offset`, at most `limit` of them, and where the next page starts.
fn page<T>(rows: Vec<T>, offset: usize, limit: usize) -> (Vec<T>, Option<usize>) {
    let next = offset.checked_add(limit).filter(|n| *n < rows.len());
    (rows.into_iter().skip(offset).take(limit).collect(), next)
}

/// 64-bit FNV-1a (G. Fowler, L. C. Noll, K.-P. Vo): tells whether two pages are of one trace.
fn fingerprint(text: &str) -> String {
    let hash = text.bytes().fold(0xcbf2_9ce4_8422_2325_u64, |h, b| (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3));
    format!("{hash:016x}")
}

fn sample(s: method::Sample) -> Value {
    json!({"sample": s.index + 1, "factor": s.value})
}

fn occurrence(o: &Occurrence) -> Value {
    let closure = match o.closure {
        Closure::Closed => "closed",
        Closure::Start => "start",
        Closure::Residual => "residual",
    };
    json!({"from": sample(o.from), "to": sample(o.to), "count": o.cycle.count, "closure": closure, "across_join": o.across_join})
}

/// Where `loading` has the cycle `c`: its samples, or its rows.
fn occurrences(loading: &Loading, c: &Cycle) -> Vec<Value> {
    let same = |x: &Cycle| x.range == c.range && x.mean == c.mean;
    let traced = |all: Vec<Occurrence>| all.iter().filter(|o| same(&o.cycle)).map(occurrence).collect();
    match loading {
        Loading::History { factors, counting: Counting::Repeated } => traced(method::rainflow_repeated_occurrences(factors)),
        Loading::History { factors, counting: Counting::Once } => traced(method::rainflow_occurrences(factors)),
        Loading::Counted { cycles, .. } => cycles
            .iter()
            .enumerate()
            .filter(|(_, r)| same(&Cycle { range: r.max - r.min, mean: 0.5 * (r.max + r.min), count: r.count }))
            .map(|(i, r)| json!({"row": i + 1, "min": r.min, "max": r.max, "count": r.count}))
            .collect(),
        Loading::ConstantAmplitude { .. } | Loading::StressRatio { .. } => {
            let (max, min) = loading.constant().unwrap_or((0.0, 0.0));
            vec![json!({"min": min, "max": max, "count": 1.0})]
        }
    }
}

fn trace(s: &mut Session, p: &Value) -> Result<Value> {
    let step = step_for(s, p, Want::Any)?;
    let result = current_result(s, &step)?;
    let mut a = crate::fatigue::assessment(&s.model, &step)?.clone();
    let node: u32 = req(p, "node")?;
    let material: Option<String> = opt(p, "material")?;
    let sort: Sort = opt(p, "sort")?.unwrap_or_default();
    let offset: usize = opt(p, "offset")?.unwrap_or(0);
    let limit: usize = opt(p, "limit")?.unwrap_or(PAGE);
    if !(1..=MAX_PAGE).contains(&limit) {
        return Err(EngineError::invalid("limit", format!("must be 1 to {MAX_PAGE}")));
    }
    if let Some(rule) = opt::<BelowKnee>(p, "below_knee")? {
        rule.validate()?;
        a.below_knee = Some(rule);
    }
    let t = crate::fatigue::trace(&s.model, &a, &result, node, material.as_deref())?;
    let display = s.units().clone();
    // The bits of the reference stress stand for the result: a new solve that gives the same
    // stress gives the same trace. The cycles go in too: two stress tensors of one reference stress
    // can differ in their sign tie, which moves every cycle's mean. The sort goes in, so a page of
    // another order is refused rather than repeating or skipping cycles.
    let cycles: Vec<[f64; 3]> = t.cycles.iter().map(|(c, _)| [c.range, c.mean, c.count]).collect();
    let inputs = json!([crate::fatigue::inputs(&s.model, &step), a, node, t.node.material, t.node.reference.to_bits(), cycles, sort]);
    let id = fingerprint(&inputs.to_string());
    if opt::<String>(p, "trace")?.is_some_and(|given| given != id) {
        return Err(EngineError::invalid("trace", "is of an earlier assessment, material data or result: start again from the first page"));
    }

    let stress = |v: f64| if v.is_finite() { json!(shown(Quantity::Pressure, v, &display)) } else { json!("infinite") };
    let sum: f64 = t.cycles.iter().map(damage).sum();
    let row = |number: usize| -> Value {
        let Some(x) = number.checked_sub(1).and_then(|i| t.cycles.get(i)) else { return Value::Null };
        let (c, read) = x;
        json!({
            "cycle": number,
            "range": c.range,
            "mean": c.mean,
            "count": c.count,
            "stress_range": stress(2.0 * read.amplitude),
            "stress_amplitude": stress(read.amplitude),
            "mean_stress": stress(read.mean),
            "equivalent_amplitude": stress(read.equivalent),
            "life": if read.life.cycles.is_finite() { json!(read.life.cycles) } else { json!("infinite") },
            "damage": damage(x),
            "share": if sum > 0.0 { json!(damage(x) / sum) } else { Value::Null },
            "static_failure": read.life.static_failure,
            "extrapolated": read.life.extrapolated,
        })
    };
    // The cycles' numbers by falling `key`, the first of equal ones first.
    let by = |key: &dyn Fn(&(Cycle, CycleStress)) -> f64| -> Vec<usize> {
        let mut keyed: Vec<(usize, f64)> = t.cycles.iter().enumerate().map(|(i, x)| (i + 1, key(x))).collect();
        keyed.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        keyed.into_iter().map(|(number, _)| number).collect()
    };
    let (by_damage, by_amplitude) = (by(&damage), by(&|(_, read)| read.amplitude));
    let largest = |order: &[usize]| order.first().map_or(Value::Null, |n| row(*n));
    let mut reply = json!({
        "step": step,
        "node": node,
        "material": t.node.material,
        "trace": id,
        "damage_sum": sum,
        "static_failure": t.node.point.static_failure,
        "largest_amplitude": largest(&by_amplitude),
        "largest_damage": largest(&by_damage),
        "offset": offset,
        "units": {"stress": unit_of(Quantity::Pressure, &display)},
    });
    let (total, next) = match opt::<usize>(p, "cycle")? {
        Some(number) => {
            let Some((c, _)) = number.checked_sub(1).and_then(|i| t.cycles.get(i)) else {
                return Err(EngineError::invalid("cycle", format!("must be 1 to {}, the distinct cycles counted", t.cycles.len())));
            };
            let all = occurrences(&a.loading, c);
            let total = all.len();
            let (rows, next) = page(all, offset, limit);
            reply["cycle"] = row(number);
            reply["occurrences"] = json!(rows);
            (total, next)
        }
        None => {
            let order = match sort {
                Sort::Damage => by_damage,
                Sort::Amplitude => by_amplitude,
                Sort::Count => by(&|(c, _)| c.count),
                Sort::Cycle => (1..=t.cycles.len()).collect(),
            };
            let total = order.len();
            let (rows, next) = page(order, offset, limit);
            reply["contributions"] = rows.into_iter().map(row).collect();
            (total, next)
        }
    };
    reply["total"] = json!(total);
    reply["next"] = json!(next);
    // Cancellation during the sorting and the occurrence lookups is still an error, not a page.
    fieldcraft_model::progress::check()?;
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::super::fatigue::tests::{assess, bar, give_data};
    use super::*;

    fn close(v: &Value, b: f64) -> bool {
        v.as_f64().is_some_and(|a| (a - b).abs() <= 1e-9 * b.abs())
    }

    fn session(coefficient: f64, exponent: f64) -> Session {
        let mut s = Session::default();
        bar(&mut s);
        give_data(&mut s, None);
        let curve = json!({"type": "basquin", "coefficient": coefficient, "exponent": exponent});
        s.execute("model.material.fatigue", &json!({"name": "Steel", "fatigue": {"curve": curve}})).unwrap();
        s
    }

    fn trace_of(s: &mut Session, extra: Value) -> Value {
        let mut p = json!({"step": "Pull", "node": 1});
        p.as_object_mut().unwrap().extend(extra.as_object().unwrap().clone());
        s.execute("results.fatigue.trace", &p).unwrap_or_else(|e| panic!("{p}: {e}"))
    }

    /// #1900: 0, 1, 0, 2, …, 201, 0 repeated at 0.1 MPa (the bar's 200 MPa times 0.0005) is 201
    /// full cycles of damage 2 (0.05 j/1000)², together 0.013635505 of which the smallest is 5·10⁻⁹:
    /// more than a summary lists, and all of them on the pages.
    #[test]
    fn every_cycle_of_a_long_history_is_on_a_page() {
        let mut s = session(1000.0, -0.5);
        let factors: Vec<f64> = (1..=201).flat_map(|j| [0.0, f64::from(j)]).chain([0.0]).collect();
        let loading = json!({"type": "history", "factors": factors});
        s.execute(
            "model.fatigue.set",
            &json!({"step": "Pull", "loading": loading, "measure": "signed_von_mises", "mean_stress": "none", "stress_factor": 0.0005}),
        )
        .unwrap();
        let (mut rows, mut offset, mut id) = (Vec::new(), json!(0), Value::Null);
        while !offset.is_null() {
            let mut p = json!({"offset": offset, "limit": 60});
            if !id.is_null() {
                p["trace"] = id;
            }
            let r = trace_of(&mut s, p);
            assert!(r["total"] == 201 && close(&r["damage_sum"], 0.013635505), "{}", r["damage_sum"]);
            rows.extend(r["contributions"].as_array().unwrap().clone());
            (offset, id) = (r["next"].clone(), r["trace"].clone());
        }
        assert_eq!(rows.len(), 201);
        for (row, j) in rows.iter().zip((1..=201).rev().map(f64::from)) {
            assert!(row["count"] == 1.0 && close(&row["range"], j) && close(&row["mean"], j / 2.0), "{row}");
            assert!(close(&row["stress_amplitude"], 0.05 * j) && close(&row["damage"], 2.0 * (0.05 * j / 1000.0).powi(2)), "{row}");
        }
        assert!(close(&rows[200]["damage"], 5e-9));
        // The smallest cycle, number 201, turns at the 1, the second sample.
        let r = trace_of(&mut s, json!({"cycle": 201}));
        assert_eq!(r["total"], 1, "{r}");
        let o = &r["occurrences"][0];
        let mut ends = [o["from"]["sample"].as_u64(), o["to"]["sample"].as_u64()];
        ends.sort();
        assert!(ends.contains(&Some(2)) && o["closure"] == "closed" && close(&r["cycle"]["range"], 1.0), "{r}");
        // An edit between two pages is told.
        let curve = json!({"type": "basquin", "coefficient": 900, "exponent": -0.5});
        s.execute("model.material.fatigue", &json!({"name": "Steel", "fatigue": {"curve": curve}})).unwrap();
        let e = s.execute("results.fatigue.trace", &json!({"step": "Pull", "node": 1, "trace": id})).unwrap_err().to_string();
        assert!(e.contains("first page"), "{e}");
    }

    /// 0, 1, −1, 0 once is three half cycles of ranges 1, 2 and 1; repeated, one full cycle of
    /// range 2 across the join.
    #[test]
    fn a_trace_tells_half_cycles_from_a_closed_one() {
        let mut s = session(1000.0, -0.5);
        let history = |counting: &str| json!({"type": "history", "factors": [0, 1, -1, 0], "counting": counting});
        assess(&mut s, history("once"), "none");
        let r = trace_of(&mut s, json!({"sort": "cycle"}));
        let counts: Vec<_> = r["contributions"].as_array().unwrap().iter().map(|c| (c["range"].as_f64(), c["count"].as_f64())).collect();
        assert_eq!(counts, [(Some(2.0), Some(0.5)), (Some(1.0), Some(0.5)), (Some(1.0), Some(0.5))], "{r}");
        let ends = |s: &mut Session, cycle: usize| {
            let r = trace_of(s, json!({"cycle": cycle}));
            let o = r["occurrences"][0].clone();
            (o["from"]["sample"].as_u64().unwrap(), o["to"]["sample"].as_u64().unwrap(), o["closure"].clone(), o["across_join"].clone())
        };
        assert_eq!(ends(&mut s, 1), (2, 3, json!("residual"), json!(false)));
        // Mean −0.5 before mean 0.5.
        assert_eq!(ends(&mut s, 2), (3, 4, json!("residual"), json!(false)));
        assert_eq!(ends(&mut s, 3), (1, 2, json!("start"), json!(false)));
        assess(&mut s, history("repeated"), "none");
        assert_eq!(trace_of(&mut s, json!({}))["total"], 1);
        assert_eq!(ends(&mut s, 1), (2, 3, json!("closed"), json!(true)));
        for bad in [
            json!({"cycle": 2}),
            json!({"cycle": 0}),
            json!({"limit": 0}),
            json!({"limit": MAX_PAGE + 1}),
            json!({"node": 999}),
            json!({"material": "Nope"}),
        ] {
            let mut p = json!({"step": "Pull", "node": 1});
            p.as_object_mut().unwrap().extend(bad.as_object().unwrap().clone());
            assert!(s.execute("results.fatigue.trace", &p).is_err(), "{p}");
        }
    }

    /// Two counted rows of equal damage 0.5 (200 MPa for 16,384 of 32,768 cycles and 100 MPa for
    /// 4,194,304 of 8,388,608) stay with their rows, one to a page; half the second count takes
    /// half its damage.
    #[test]
    fn counted_rows_keep_their_place_at_equal_damage() {
        let mut s = session(800.0, -0.125);
        let table =
            |second: f64| json!({"type": "counted", "cycles": [{"min": -1, "max": 1, "count": 16384}, {"min": -0.5, "max": 0.5, "count": second}]});
        assess(&mut s, table(4_194_304.0), "none");
        for (offset, row, count, range, life) in [(0, 2, 4_194_304.0, 200.0, 8_388_608.0), (1, 1, 16_384.0, 400.0, 32_768.0)] {
            let r = trace_of(&mut s, json!({"sort": "count", "offset": offset, "limit": 1}));
            let c = &r["contributions"][0];
            assert!(r["contributions"].as_array().unwrap().len() == 1 && close(&r["damage_sum"], 1.0), "{r}");
            assert!(close(&c["count"], count) && close(&c["stress_range"], range) && close(&c["stress_amplitude"], range / 2.0), "{c}");
            assert!(close(&c["life"], life) && close(&c["damage"], 0.5) && close(&c["share"], 0.5), "{c}");
            let r = trace_of(&mut s, json!({"cycle": c["cycle"]}));
            assert!(r["occurrences"][0]["row"] == row && close(&r["occurrences"][0]["count"], count), "{r}");
        }
        assess(&mut s, table(2_097_152.0), "none");
        let r = trace_of(&mut s, json!({}));
        assert!(close(&r["damage_sum"], 0.75) && close(&r["largest_damage"]["stress_range"], 400.0), "{r}");
        // Many small cycles can do more than the largest one.
        assess(&mut s, table(8_388_608.0), "none");
        let r = trace_of(&mut s, json!({}));
        assert!(close(&r["largest_damage"]["stress_range"], 200.0) && close(&r["largest_amplitude"]["stress_range"], 400.0), "{r}");
    }
}
