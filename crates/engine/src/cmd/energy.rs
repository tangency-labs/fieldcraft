//! `results.energy_balance`: the energy account of a solved explicit step over the whole run
//! (Belytschko, Liu, Moran & Elkhodary 2014, §6.2.3): where the energy is at the end, how large
//! each part got and when, and how far the account is from closing at its worst.

use fieldcraft_explicit::Energies;
use fieldcraft_model::Procedure;
use serde_json::{Map, Value, json};

use super::results::{Want, step_for};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, StepResult};

pub const ENERGY_BALANCE: CommandSpec = CommandSpec {
    id: "results.energy_balance",
    label: "Energy Balance",
    params: r#"{"step": "Impact"} — the energy account of a solved explicit dynamic step over its history samples. `energies` gives each part's value at the `end`, and its `peak` (the largest magnitude, with its sign) and that peak's `time`: kinetic, internal, hourglass, viscous, external, constraint, contact, added_kinetic, friction, plastic, eroded and balance, the energy the account does not close by. `largest` is the largest energy of the run (internal, hourglass and viscous count as one sum); `end_error` and `worst_error` are the balance over it, at the end and at its worst (`worst_time`). `hourglass_ratio` is the peak hourglass energy over the peak internal energy (null without internal energy). A query: not journalled"#,
    form: Some(super::forms::RESULTS_ENERGY_BALANCE),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: energy_balance,
};

type Part = (&'static str, fn(&Energies) -> f64);

/// The account's parts, by the names solve.explicit replies them under.
const PARTS: [Part; 12] = [
    ("kinetic", |e| e.kinetic),
    ("internal", |e| e.internal),
    ("hourglass", |e| e.hourglass),
    ("viscous", |e| e.viscous),
    ("external", |e| e.external),
    ("constraint", |e| e.constraint),
    ("contact", |e| e.contact),
    ("added_kinetic", |e| e.added_kinetic),
    ("friction", |e| e.friction),
    ("plastic", |e| e.plastic),
    ("eroded", |e| e.eroded),
    ("balance", |e| e.balance),
];

/// The value of largest magnitude and its time; the first of equal ones.
fn peak(samples: &[(f64, Energies)], part: fn(&Energies) -> f64) -> (f64, f64) {
    samples.iter().fold((0.0, 0.0), |(v, t), (time, e)| if part(e).abs() > v.abs() { (part(e), *time) } else { (v, t) })
}

/// The report over the history `samples` (time, account); `None` without one.
fn report(samples: &[(f64, Energies)], initial_kinetic: f64) -> Option<Value> {
    let (_, end) = samples.last()?;
    let mut energies = Map::new();
    for (name, part) in PARTS {
        let (value, time) = peak(samples, part);
        energies.insert(name.to_string(), json!({"end": part(end), "peak": value, "time": time}));
    }
    // Against the run's largest energy, not each sample's own: at the first increments every
    // energy is next to nothing, and so is what the account is compared with.
    let largest = samples.iter().map(|(_, e)| e.largest(initial_kinetic)).fold(0.0, f64::max);
    let error = |balance: f64| if largest > 0.0 { balance.abs() / largest } else { 0.0 };
    let (worst, worst_time) = peak(samples, |e| e.balance);
    let (internal, _) = peak(samples, |e| e.internal);
    let (hourglass, _) = peak(samples, |e| e.hourglass);
    Some(json!({
        "energies": energies,
        "largest": largest,
        "end_error": error(end.balance),
        "worst_error": error(worst),
        "worst_time": worst_time,
        "hourglass_ratio": (internal != 0.0).then(|| (hourglass / internal).abs()),
    }))
}

fn energy_balance(s: &mut Session, p: &Value) -> Result<Value> {
    let step = step_for(s, p, Want::Any)?;
    let result = super::path::current_result(s, &step)?;
    // An implicit step keeps its result in the explicit one's form, without that account.
    let explicit = s.model.step(&step).is_some_and(|x| matches!(x.procedure, Procedure::ExplicitDynamic(_)));
    let (true, StepResult::Explicit(r)) = (explicit, result.as_ref()) else {
        return Err(EngineError::Params(format!(
            "step `{step}` keeps no energy history: only explicit dynamic steps do (solve.implicit_dynamic replies its own energy balance)"
        )));
    };
    let samples: Vec<(f64, Energies)> = r.history.time.iter().copied().zip(r.history.energies.iter().copied()).collect();
    let mut reply =
        report(&samples, r.initial_kinetic).ok_or_else(|| EngineError::invalid("step", format!("step `{step}` kept no history samples")))?;
    reply["step"] = json!(step);
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A body with 10 of kinetic energy that turns into 8 internal and 1 hourglass, with an
    /// account 0.5 short halfway and closed at the end.
    #[test]
    fn the_report_finds_each_peak_and_the_worst_balance() {
        let at = |kinetic: f64, internal: f64, hourglass: f64, external: f64, balance: f64| Energies {
            kinetic,
            internal,
            hourglass,
            external,
            balance,
            ..Energies::default()
        };
        let samples = [
            (0.0, at(10.0, 0.0, 0.0, 0.0, 0.0)),
            (1.0, at(4.0, 5.0, 0.5, 0.0, -0.5)),
            (2.0, at(1.0, 8.0, 1.0, -2.0, 0.0)),
            (3.0, at(2.0, 7.0, 1.0, -1.0, 0.1)),
        ];
        let r = report(&samples, 10.0).unwrap();
        let part = |name: &str| {
            let e = &r["energies"][name];
            [&e["end"], &e["peak"], &e["time"]].map(|v| v.as_f64().unwrap())
        };
        assert_eq!(part("kinetic"), [2.0, 10.0, 0.0]);
        assert_eq!(part("internal"), [7.0, 8.0, 2.0]);
        assert_eq!(part("external"), [-1.0, -2.0, 2.0], "the sign is kept");
        assert_eq!(part("friction"), [0.0, 0.0, 0.0]);
        assert_eq!((r["largest"].as_f64(), r["hourglass_ratio"].as_f64()), (Some(10.0), Some(0.125)));
        assert_eq!((r["worst_error"].as_f64(), r["worst_time"].as_f64()), (Some(0.05), Some(1.0)));
        assert!((r["end_error"].as_f64().unwrap() - 0.01).abs() < 1e-15, "{r}");
        assert_eq!(report(&[], 1.0), None);
        let still = report(&[(0.0, Energies::default())], 0.0).unwrap();
        assert!(still["worst_error"] == 0.0 && still["hourglass_ratio"].is_null(), "{still}");
    }

    /// On a solved step the parts at the end are those solve.explicit replied, in the same units,
    /// and only an explicit step has an account.
    #[test]
    fn the_account_of_a_solved_step_ends_as_the_solve_said() {
        let mut s = Session::default();
        crate::cmd::solve::tests::explicit_impact(&mut s);
        let solved = s.execute("solve.explicit", &json!({})).unwrap();
        let journal = s.journal.len();
        let r = s.execute("results.energy_balance", &json!({"step": solved["step"]})).unwrap();
        for (name, _) in PARTS {
            let (got, want) = (r["energies"][name]["end"].as_f64().unwrap(), solved["energy"][name].as_f64().unwrap());
            assert!((got - want).abs() <= 1e-12 * want.abs(), "{name}: {got} against {want}");
            assert!(r["energies"][name]["peak"].as_f64().unwrap().abs() >= got.abs(), "{name}: {r}");
        }
        assert!(r["worst_error"].as_f64().unwrap() >= r["end_error"].as_f64().unwrap(), "{r}");
        assert_eq!(s.journal.len(), journal, "a query");
        assert!(s.execute("results.energy_balance", &json!({"step": "Nope"})).is_err());

        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.execute("solve.static", &json!({"step": "Bend"})).unwrap();
        let e = s.execute("results.energy_balance", &json!({"step": "Bend"})).unwrap_err().to_string();
        assert!(e.contains("only explicit dynamic steps"), "{e}");
        let implicit = json!({"type": "implicit_dynamic", "end_time": 1.0, "increment": 0.5});
        s.execute("model.step.create", &json!({"name": "Shake", "procedure": implicit, "boundary_conditions": ["clamp"], "loads": ["push"]}))
            .unwrap();
        s.execute("solve.implicit_dynamic", &json!({"step": "Shake"})).unwrap();
        let e = s.execute("results.energy_balance", &json!({"step": "Shake"})).unwrap_err().to_string();
        assert!(e.contains("only explicit dynamic steps"), "{e}");
    }
}
