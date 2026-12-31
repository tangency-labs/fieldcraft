//! `results.bolt_check`: whether preloaded bolts hold, by the formulas of NASA-STD-5020B
//! ([`fieldcraft_fem::bolted_joint`]), on tensile and shear loads given per bolt. It reads no
//! result and changes nothing.

use fieldcraft_fem::bolted_joint::{FRICTION_BARE_METAL, FRICTION_OTHER, Joint, METAL_SETTLING, Tightening};
use serde::Deserialize;
use serde_json::{Map, Value, json};

use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const BOLT_CHECK: CommandSpec = CommandSpec {
    id: "results.bolt_check",
    label: "Bolt Check",
    params: r#"{"loads": [{"name": "B1", "tension": "8 kN", "shear": "6 kN"}, …], "preload": {"nominal": "20 kN", "scatter": 0.25, "tool"?: [0.95, 1.05], "settling"?: 0.05, "loss"?: 0, "gain"?: 0}, "joint": {"load_introduction": 0.5, "stiffness_ratio": 0.2, "threads_in_shear": true, "friction"?: 0.1}, "allowable": {"tension": "40 kN", "shear"?: "24 kN", "source"?: "bolt data sheet"}, "factors": {"fitting": 1.15, "ultimate": 1.4, "separation": 1.2, "slip"?: 1.0}} — whether preloaded bolts hold, by NASA-STD-5020B (2021): `loads` are each bolt's limit loads (`tension` that pulls the joint apart, negative for compression, which counts as none; `shear` the size of the shear force), not the force in a bolt that already shares the load with clamped faces. `preload`: the nominal value, its scatter as a fraction, the tolerance of the tightening tool (default [1, 1]), the fraction lost as the surfaces settle (default 0.05, all-metal parts), and the forces the smallest preload loses and the largest gains in service (creep, temperature). `joint`: n and φ = kb / (kb + kc) of the bolt force P + n φ P_t, whether the threads lie in the shear plane, and the friction coefficient for slip (given together with `factors.slip`). `allowable`: the bolt's ultimate loads, with their source. Every factor is 1 or more. Replies the `preload` (initial_max, initial_min, max, min) and per bolt the bolt force at the largest preload, the loads that open the joint and break the bolt, the margins of safety for tension, shear, combined, separation and slip that its loads call for, each with its equation (negative: it does not hold), the governing one and `holds`; then the `worst` bolt, `holds` for all, the checks left out (`not_checked`) and `warnings`"#,
    form: Some(super::forms::BOLT_CHECK),
    kind: CommandKind::Session,
    requires: &[],
    run: bolt_check,
};

/// Most bolts in one check.
pub const MAX_BOLTS: usize = 10_000;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Params {
    loads: Vec<Load>,
    preload: Preload,
    joint: JointParams,
    allowable: Allowable,
    factors: Factors,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Load {
    name: String,
    #[serde(default)]
    tension: f64,
    #[serde(default)]
    shear: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Preload {
    nominal: f64,
    scatter: f64,
    #[serde(default = "no_tolerance")]
    tool: [f64; 2],
    #[serde(default = "metal_settling")]
    settling: f64,
    #[serde(default)]
    loss: f64,
    #[serde(default)]
    gain: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct JointParams {
    load_introduction: f64,
    stiffness_ratio: f64,
    threads_in_shear: bool,
    friction: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Allowable {
    tension: f64,
    shear: Option<f64>,
    source: Option<String>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Factors {
    fitting: f64,
    ultimate: f64,
    separation: f64,
    slip: Option<f64>,
}

fn no_tolerance() -> [f64; 2] {
    [1.0, 1.0]
}

fn metal_settling() -> f64 {
    METAL_SETTLING
}

fn bolt_check(_: &mut Session, p: &Value) -> Result<Value> {
    let p = Params::deserialize(p).map_err(|e| EngineError::Params(format!("bolt check: {e}")))?;
    if p.loads.is_empty() {
        return Err(EngineError::invalid("loads", "needs at least one bolt"));
    }
    if p.loads.len() > MAX_BOLTS {
        return Err(EngineError::invalid("loads", format!("has {} bolts, more than the {MAX_BOLTS} of one check", p.loads.len())));
    }
    let mut names = std::collections::BTreeSet::new();
    if let Some((i, twice)) = p.loads.iter().enumerate().find(|(_, l)| !names.insert(l.name.as_str())) {
        return Err(EngineError::invalid(format!("loads/{i}/name"), format!("names bolt `{}` twice", twice.name)));
    }
    match (p.joint.friction, p.factors.slip) {
        (Some(_), None) => return Err(EngineError::invalid("factors/slip", "is needed with a friction coefficient, for the margin against slip")),
        (None, Some(_)) => return Err(EngineError::invalid("joint/friction", "is needed with a slip factor, for the margin against slip")),
        _ => {}
    }
    let Preload { nominal, scatter, tool, settling, loss, gain } = p.preload;
    let preload =
        Tightening { nominal, scatter, tool, settling, loss, gain }.preload().map_err(|e| EngineError::invalid("preload", e.to_string()))?;
    let joint = Joint {
        load_introduction: p.joint.load_introduction,
        stiffness_ratio: p.joint.stiffness_ratio,
        friction: p.joint.friction,
        tension: p.allowable.tension,
        shear: p.allowable.shear,
        threads_in_shear: p.joint.threads_in_shear,
        fitting: p.factors.fitting,
        ultimate: p.factors.ultimate,
        separation: p.factors.separation,
        slip: p.factors.slip,
    };
    let mut bolts = Vec::with_capacity(p.loads.len());
    let mut worst: Option<(f64, Value)> = None;
    let (mut holds, mut overtightened) = (true, false);
    for load in &p.loads {
        fieldcraft_model::progress::check()?;
        let a = joint.assess(&preload, load.tension, load.shear).map_err(|e| EngineError::Params(format!("bolt `{}`: {e}", load.name)))?;
        let margins: Map<String, Value> =
            a.margins.iter().map(|m| (m.check.name().to_string(), json!({"margin": m.value, "equation": m.equation}))).collect();
        let governing = a.governing().map(|m| m.check.name());
        if let Some(m) = a.governing()
            && worst.as_ref().is_none_or(|(w, _)| m.value < *w)
        {
            worst = Some((m.value, json!({"bolt": load.name, "check": m.check.name(), "margin": m.value, "equation": m.equation})));
        }
        holds &= a.holds();
        overtightened |= a.overtightened;
        bolts.push(json!({
            "name": load.name,
            "tension": load.tension,
            "shear": load.shear,
            "bolt_force": a.bolt_force,
            "opening_load": a.opening_load,
            "breaking_load": a.breaking_load,
            "interaction": a.interaction,
            "margins": margins,
            "governing": governing,
            "holds": a.holds(),
        }));
    }
    let mut warnings = Vec::new();
    if overtightened {
        warnings.push("the largest preload alone reaches the allowable tensile load: the bolt is overtightened".to_string());
    }
    if let Some(mu) = joint.friction.filter(|mu| *mu > FRICTION_OTHER) {
        warnings.push(if mu > FRICTION_BARE_METAL {
            format!("a friction coefficient of {mu} is above {FRICTION_BARE_METAL}, the most NASA-STD-5020B allows without a test (TFSR 14)")
        } else {
            format!(
                "a friction coefficient of {mu} is allowed without a test only for clean, bare, dry metal; other surfaces take {FRICTION_OTHER} at most (NASA-STD-5020B, TFSR 14)"
            )
        });
    }
    if settling < METAL_SETTLING {
        warnings.push(format!("settling of {settling} is below the {METAL_SETTLING} of NASA-STD-5020B, table 1, for all-metal parts"));
    }
    let mut not_checked = vec!["bolt bending", "thread stripping", "bearing and tear-out of the plates", "yield", "fatigue"];
    if joint.friction.is_none() && p.loads.iter().any(|l| l.shear > 0.0) {
        not_checked.insert(0, "slip (give joint.friction and factors.slip)");
    }
    Ok(json!({
        "method": "NASA-STD-5020B",
        "allowable_source": p.allowable.source,
        "preload": {"initial_max": preload.initial_max, "initial_min": preload.initial_min, "max": preload.max, "min": preload.min},
        "bolts": bolts,
        "worst": worst.map(|(_, w)| w),
        "holds": holds,
        "not_checked": not_checked,
        "warnings": warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn example() -> Value {
        json!({
            "loads": [{"name": "B1", "tension": "8 kN", "shear": "6 kN"}, {"name": "B2", "tension": "2 kN"}, {"name": "B3"}],
            "preload": {"nominal": "20 kN", "scatter": 0.25, "tool": [0.95, 1.05], "settling": 0.05},
            "joint": {"load_introduction": 0.5, "stiffness_ratio": 0.2, "threads_in_shear": true},
            "allowable": {"tension": "40 kN", "shear": "24 kN", "source": "bolt data sheet"},
            "factors": {"fitting": 1.15, "ultimate": 1.4, "separation": 1.2},
        })
    }

    /// The example of #1784 with its loads typed in kN: the numbers its author worked out by hand
    /// (26.25, 13.54, 27.05 and 29.17 kN, margins 0.226 and 2.106, interaction 0.439), read back in
    /// N, and the same margins whatever the display units.
    #[test]
    fn the_example_of_the_issue() {
        let mut margins = Vec::new();
        for system in ["mm-t-s-N-MPa", "m-kg-s-N-Pa"] {
            let mut s = Session::default();
            s.execute("model.units", &json!({"system": system})).unwrap();
            let r = s.execute("results.bolt_check", &example()).unwrap();
            let at = |pointer: &str| r.pointer(pointer).and_then(Value::as_f64).unwrap_or_else(|| panic!("{pointer}: {r}"));
            for (pointer, want, tol) in [
                ("/preload/initial_max", 26250.0, 1e-6),
                ("/preload/initial_min", 14250.0, 1e-6),
                ("/preload/min", 13537.5, 1e-6),
                ("/bolts/0/tension", 8000.0, 1e-6),
                ("/bolts/0/bolt_force", 27050.0, 1e-6),
                ("/bolts/0/opening_load", 29166.67, 0.01),
                ("/bolts/0/breaking_load", 137500.0, 1e-3),
                ("/bolts/0/interaction", 0.439, 5e-4),
                ("/bolts/0/margins/tension/margin", 2.106, 5e-4),
                ("/bolts/0/margins/separation/margin", 0.226, 5e-4),
            ] {
                assert!((at(pointer) - want).abs() < tol, "{pointer}: {} vs {want}", at(pointer));
            }
            assert!(r["bolts"][0]["governing"] == "separation" && r["worst"]["bolt"] == "B1" && r["holds"] == true, "{r}");
            assert!(r["bolts"][1]["margins"].get("shear").is_none() && r["bolts"][2]["governing"].is_null(), "{r}");
            assert!(r["not_checked"][0].as_str().unwrap().starts_with("slip") && r["warnings"] == json!([]), "{r}");
            assert!(s.journal.iter().all(|(id, _)| id != "results.bolt_check"));
            margins.push(r["bolts"][0]["margins"].clone());
        }
        for check in ["tension", "shear", "combined", "separation"] {
            let m = |i: usize| margins[i][check]["margin"].as_f64().unwrap();
            assert!((m(0) - m(1)).abs() < 1e-12, "{check}");
        }
    }

    /// With friction the same joint slips, 0.1 · 13.5375 / (1.15 · 1 · (6 + 0.1 · 8)) − 1 = −0.827,
    /// and the reply says so; what does not fit is refused, naming the parameter.
    #[test]
    fn slip_and_refusals() {
        let mut s = Session::default();
        let mut p = example();
        p["joint"]["friction"] = json!(0.1);
        let e = s.execute("results.bolt_check", &p).unwrap_err().to_string();
        assert!(e.contains("factors/slip"), "{e}");
        p["factors"]["slip"] = json!(1.0);
        let r = s.execute("results.bolt_check", &p).unwrap();
        assert!((r["worst"]["margin"].as_f64().unwrap() - (1.35375 / 7.82 - 1.0)).abs() < 1e-9 && r["worst"]["check"] == "slip", "{r}");
        assert!(r["holds"] == false && r["worst"]["equation"] == "Eq. 86", "{r}");
        p["joint"]["friction"] = json!(0.3);
        let r = s.execute("results.bolt_check", &p).unwrap();
        assert!(r["warnings"][0].as_str().unwrap().contains("TFSR 14"), "{r}");
        let mut refused = |change: &dyn Fn(&mut Value), says: &str| {
            let mut p = example();
            change(&mut p);
            let e = s.execute("results.bolt_check", &p).unwrap_err().to_string();
            assert!(e.contains(says), "{e} should say {says}");
        };
        refused(&|p| p["loads"] = json!([]), "loads");
        refused(&|p| p["loads"][1]["name"] = json!("B1"), "twice");
        refused(&|p| p["loads"][0]["shear"] = json!(-1), "shear");
        refused(&|p| p["allowable"] = json!({"tension": "40 kN"}), "allowable shear");
        refused(&|p| p["preload"]["loss"] = json!("20 kN"), "nothing is left");
        refused(&|p| p["factors"]["ultimate"] = json!(0.5), "ultimate");
        refused(&|p| p["joint"]["stiffness_ratio"] = json!(1), "stiffness");
        refused(&|p| p["loads"][0]["tesnion"] = json!(1), "tesnion");
    }
}
