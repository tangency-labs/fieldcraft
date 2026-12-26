//! `results.buckling_factors`: the load factors of a solved buckling step, which of them is the
//! critical one, and the reserve against a required factor.

use fieldcraft_solver::BucklingResult;
use serde_json::{Value, json};

use super::opt;
use super::results::{Want, step_for};
use crate::requirement::Requirement;
use crate::results::Kind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const BUCKLING_FACTORS: CommandSpec = CommandSpec {
    id: "results.buckling_factors",
    label: "Buckling Factors",
    params: r#"{"step": "Buckle", "required"?: 3 (the load factor the design must reach)} — the load factors of a solved buckling step: its preload, the step's `loads` and its `prescribed` motions together, times a factor is one the model buckles under. `modes` lists each `mode` with its `load_factor`; `critical` is the lowest positive one, or null with `why` when the step's shift may have passed it by or no positive one was found; `reversed` lists the negative ones found, at whose size the reversed loads buckle the model. With `required`, `reserve` is the critical factor over it and `passes` whether that is at least 1 (both null without a critical factor). Linear buckling of the perfect shape: imperfections and yielding lower the real load. A query: not journalled"#,
    form: Some(super::forms::RESULTS_BUCKLING_FACTORS),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::ModalResult],
    run: buckling_factors,
};

/// The mode (from 1) and size of the lowest positive load factor, or why it is not known.
fn critical(r: &BucklingResult) -> std::result::Result<(usize, f64), String> {
    if let Some(shift) = r.found.shift {
        if shift < 0.0 {
            return Err(format!("the step looks near the shift {shift}, which is negative; solve it without a shift for the lowest positive factor"));
        }
        match r.found.below_shift {
            Some(0) => {}
            Some(below) => {
                return Err(format!(
                    "{below} load factor(s) lie between 0 and the shift {shift}, below the modes found; solve the step without a shift"
                ));
            }
            None => return Err(format!("the result does not say how many load factors lie between 0 and its shift {shift}; solve the step again")),
        }
    }
    let positive = r.modes.iter().enumerate().map(|(i, m)| (i + 1, m.eigenvalue)).filter(|(_, f)| *f > 0.0);
    positive.min_by(|a, b| a.1.total_cmp(&b.1)).ok_or_else(|| "no positive load factor was found".to_string())
}

fn report(r: &BucklingResult, required: Option<f64>) -> Result<Value> {
    let factors = r.modes.iter().map(|m| m.eigenvalue);
    if !factors.clone().chain(r.found.negative.iter().copied()).all(f64::is_finite) {
        return Err(EngineError::Params(format!("the result of step `{}` holds a load factor that is no finite number; solve it again", r.step)));
    }
    if r.found.shift.is_some_and(|shift| !shift.is_finite()) {
        return Err(EngineError::Params(format!("the result of step `{}` holds a shift that is no finite number; solve it again", r.step)));
    }
    // A result file's own list may hold anything: only the negative ones are reversed loads'.
    let mut reversed: Vec<f64> = factors.clone().chain(r.found.negative.iter().copied()).filter(|f| *f < 0.0).collect();
    reversed.sort_by(|a, b| b.total_cmp(a));
    let found = critical(r);
    let mut reply = json!({
        "step": r.step,
        "modes": factors.enumerate().map(|(i, f)| json!({"mode": i + 1, "load_factor": f})).collect::<Vec<_>>(),
        "critical": found.as_ref().ok().map(|(mode, f)| json!({"mode": mode, "load_factor": f})),
        "reversed": reversed,
    });
    if let Err(why) = &found {
        reply["why"] = json!(why);
    }
    if let Some(required) = required {
        let reserve = found.ok().map(|(_, f)| f / required);
        if reserve.is_some_and(|r| !r.is_finite()) {
            return Err(EngineError::invalid("required", "is too small: the reserve against it is no finite number"));
        }
        reply["required"] = json!(required);
        reply["reserve"] = json!(reserve);
        reply["passes"] = json!(reserve.map(|r| r >= 1.0));
    }
    Ok(reply)
}

fn buckling_factors(s: &mut Session, p: &Value) -> Result<Value> {
    let step = step_for(s, p, Want::Buckling)?;
    let required = opt::<f64>(p, "required")?;
    if required.is_some_and(|r| !(r.is_normal() && r > 0.0)) {
        return Err(EngineError::invalid("required", "must be a positive load factor"));
    }
    let result = super::path::current_result(s, &step)?;
    let Kind::Buckling(r) = result.kind() else {
        return Err(EngineError::Params(format!("step `{step}` is not a buckling step; its result has no load factors")));
    };
    let mut reply = report(r, required)?;
    // What a factor multiplies: the step's loads and the motions it prescribes.
    let solved = s.model.step(&step);
    let moves = |name: &&String| s.model.boundary_condition(name).is_some_and(|b| b.drives());
    reply["loads"] = json!(solved.map(|st| st.loads.clone()).unwrap_or_default());
    reply["prescribed"] = json!(solved.map(|st| st.boundary_conditions.iter().filter(moves).cloned().collect::<Vec<_>>()).unwrap_or_default());
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The cantilever's bar (10 long, 1 × 1 section, E = 1000) under a unit compression at its
    /// free end: Euler's load is π² E I / (4 L²) = 2.056, the same about both axes of the square.
    /// Buckling takes no incompatible modes, and a plain hex8 bends too stiffly by its parasitic
    /// shear: with ν = 0, by 1 + ½ (a/h)² = 1.5 for one element of length a = 1 over the height
    /// h = 1 (R. D. Cook et al., *Concepts and Applications of Finite Element Analysis*, 4th ed.,
    /// Wiley 2002, on the bilinear rectangle in bending), so this mesh buckles at 1.5 times that.
    fn strut(procedure: &Value) -> Session {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.run_script(&json!([
            {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {}}},
            {"command": "model.load.create", "params": {"name": "compress", "type": "force", "target": {"set": "tip"}, "vector": [-1, 0, 0]}},
            {"command": "model.step.create", "params": {"name": "Buckle", "procedure": procedure, "boundary_conditions": ["clamp"], "loads": ["compress"]}},
            {"command": "solve.buckle", "params": {"step": "Buckle"}},
        ]))
        .unwrap();
        s
    }

    #[test]
    fn a_strut_reports_eulers_load_and_its_reserve() {
        let mut s = strut(&json!({"type": "buckle", "modes": 2}));
        let journal = s.journal.len();
        let r = s.execute("results.buckling_factors", &json!({"step": "Buckle", "required": 1.5})).unwrap();
        let euler = std::f64::consts::PI.powi(2) * (1000.0 / 12.0) / (4.0 * 100.0);
        let factor = r["critical"]["load_factor"].as_f64().unwrap();
        assert!((factor / (1.5 * euler) - 1.0).abs() < 0.01, "{factor} against 1.5 × {euler}: {r}");
        assert_eq!((r["critical"]["mode"].as_u64(), r["modes"].as_array().unwrap().len()), (Some(1), 2), "{r}");
        assert_eq!((r["reserve"].as_f64(), r["passes"].as_bool()), (Some(factor / 1.5), Some(true)), "{r}");
        assert_eq!((&r["loads"], &r["prescribed"]), (&json!(["compress"]), &json!([])));
        assert!(r.get("why").is_none(), "{r}");
        let r = s.execute("results.buckling_factors", &json!({"step": "Buckle", "required": 4})).unwrap();
        assert_eq!(r["passes"], false, "{r}");
        let r = s.execute("results.buckling_factors", &json!({"step": "Buckle"})).unwrap();
        assert!(r.get("required").is_none() && r.get("passes").is_none(), "{r}");
        assert_eq!(s.journal.len(), journal, "a query");
        for p in [
            json!({"step": "Nope"}),
            json!({"step": "Buckle", "required": 0}),
            json!({"step": "Buckle", "required": -2}),
            json!({"step": "Buckle", "required": "many"}),
        ] {
            assert!(s.execute("results.buckling_factors", &p).is_err(), "{p}");
        }
        s.execute("solve.frequency", &json!({"step": "Modes"})).unwrap();
        let e = s.execute("results.buckling_factors", &json!({"step": "Modes"})).unwrap_err().to_string();
        assert!(e.contains("not a buckling step"), "{e}");
    }

    /// A step preloaded by a prescribed motion alone names it: the factor multiplies that motion.
    #[test]
    fn a_prescribed_motion_is_named_as_the_preload() {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.run_script(&json!([
            {"command": "model.section.edit", "params": {"name": "bar", "set": "all", "material": "Mat", "kind": {"type": "solid"}, "formulation": {}}},
            {"command": "model.boundary_condition.create", "params": {"name": "shorten", "type": "displacement", "target": {"set": "tip"}, "values": [-0.01, null, null, null, null, null]}},
            {"command": "model.step.create", "params": {"name": "Buckle", "procedure": {"type": "buckle", "modes": 1}, "boundary_conditions": ["clamp", "shorten"]}},
            {"command": "solve.buckle", "params": {"step": "Buckle"}},
        ]))
        .unwrap();
        let r = s.execute("results.buckling_factors", &json!({"step": "Buckle"})).unwrap();
        assert!(r["critical"]["load_factor"].as_f64().unwrap() > 0.0, "{r}");
        assert_eq!((&r["loads"], &r["prescribed"]), (&json!([]), &json!(["shorten"])), "{r}");
    }

    /// A shift past the first load factor leaves the critical one out of the modes: it is not
    /// replaced by the next one up.
    #[test]
    fn a_shift_past_the_first_factor_names_no_critical_one() {
        let mut s = strut(&json!({"type": "buckle", "modes": 2, "shift": 5}));
        let r = s.execute("results.buckling_factors", &json!({"step": "Buckle", "required": 1})).unwrap();
        assert!(r["critical"].is_null() && r["passes"].is_null() && r["reserve"].is_null(), "{r}");
        assert!(r["why"].as_str().unwrap().contains("between 0 and the shift"), "{r}");
        assert!(r["modes"][0]["load_factor"].as_f64().unwrap() > 5.0, "{r}");
    }

    /// A result that does not say how many factors its shift passed by names no critical one, and a reserve
    /// that is no number is refused.
    #[test]
    fn an_incomplete_result_and_an_overflowing_reserve_are_named() {
        let s = strut(&json!({"type": "buckle", "modes": 2}));
        let result = crate::cmd::path::current_result(&s, "Buckle").unwrap();
        let Kind::Buckling(solved) = result.kind() else { panic!("not a buckling result") };
        let mut r = solved.clone();
        r.modes.iter_mut().for_each(|m| m.eigenvalue = 10.0);
        assert!(report(&r, Some(f64::MIN_POSITIVE)).is_err());
        assert_eq!(report(&r, Some(5.0)).unwrap()["critical"], report(&r, None).unwrap()["critical"]);
        let mut broken = r.clone();
        broken.modes[1].eigenvalue = f64::INFINITY;
        assert!(report(&broken, None).is_err());
        for shift in [f64::NAN, f64::INFINITY] {
            let mut broken = r.clone();
            (broken.found.shift, broken.found.below_shift) = (Some(shift), Some(0));
            assert!(report(&broken, None).unwrap_err().to_string().contains("shift"), "{shift}");
        }
        let mut mixed = r.clone();
        mixed.found.negative = vec![-3.0, 4.0, -2.0];
        assert_eq!(report(&mixed, None).unwrap()["reversed"], json!([-2.0, -3.0]));
        (r.found.shift, r.found.below_shift) = (Some(1.0), None);
        let reply = report(&r, None).unwrap();
        assert!(reply["critical"].is_null() && reply["why"].as_str().unwrap().contains("does not say"), "{reply}");
    }
}
