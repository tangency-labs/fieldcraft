//! `model.material.calibrate`: the constants of a hyperelastic material from test data
//! ([`fieldcraft_model::calibrate`]).

use fieldcraft_model::calibrate::{self, Law, MAX_POINTS, Residuals, TestData, TestMode, TestPoint};
use fieldcraft_model::{Elastic, Hyperelastic, Material};
use serde_json::{Value, json};

use super::{opt, req, wrong};
use crate::schema::ProblemKind;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const CALIBRATE: CommandSpec = CommandSpec {
    id: "model.material.calibrate",
    label: "Calibrate Material",
    params: r#"{"name"?: "Rubber" (the material to create or update; left out: only report), "model": "neo_hookean|mooney_rivlin|yeoh", "poisson": 0.4995 (gives the bulk modulus, which these tests do not measure), "deformation"?: "strain|stretch" (default strain: what the first column of the tables is, nominal strain or stretch = 1 + strain), "uniaxial"?: [[0.1, 0.11], [0.5, 0.42], …], "equibiaxial"?: [[…]], "planar"?: [[…]]} — fit a hyperelastic model to test data: rows of nominal strain (or stretch) and nominal stress (force per undeformed area) in uniaxial, equibiaxial and planar (pure shear) tension, any combination, up to 1000 rows each; below zero strain is compression. Linear least squares in the nominal stress of the incompressible material, every row weighing the same. Reports the constants, the isotropic constants that carry them, the residuals per test, and where the fitted material is unstable (Drucker's condition; nominal stress no longer rising) over the data's range of stretch in all three modes. With `name` the material takes the fitted elastic and hyperelastic behaviour and keeps the rest (density, thermal, …); constants it does not take are refused. Refused too: fewer different points (a stretch in one kind of test) than constants, and data that leave constants undetermined (Mooney–Rivlin from planar data alone)"#,
    form: Some(super::forms::MATERIAL_CALIBRATE),
    kind: CommandKind::Model,
    requires: &[],
    run,
};

/// One test's table: `[deformation, stress]` rows, the deformation plus `offset` being the stretch.
fn read_test(p: &Value, mode: TestMode, offset: f64) -> Result<Option<TestData>> {
    let key = mode.name();
    if p.get(key).and_then(Value::as_array).is_some_and(|rows| rows.len() > MAX_POINTS) {
        return Err(EngineError::param(key, ProblemKind::TooManyRows { max: MAX_POINTS }));
    }
    let rows = opt::<Option<Vec<[f64; 2]>>>(p, key)?.flatten().unwrap_or_default();
    let points: Vec<TestPoint> = rows.into_iter().map(|[deformation, stress]| TestPoint { stretch: offset + deformation, stress }).collect();
    Ok((!points.is_empty()).then_some(TestData { mode, points }))
}

fn residuals(r: &Residuals) -> Value {
    json!({"points": r.points, "rms": r.rms, "largest": r.largest, "relative": r.relative, "r_squared": r.r_squared})
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let name = match p.get("name") {
        None | Some(Value::Null) => None,
        Some(v) => Some(v.as_str().ok_or_else(|| EngineError::param("name", ProblemKind::NotAName))?).filter(|n| !n.is_empty()),
    };
    let law = match p.get("model").and_then(Value::as_str) {
        Some("neo_hookean") => Law::NeoHookean,
        Some("mooney_rivlin") => Law::MooneyRivlin,
        Some("yeoh") => Law::Yeoh,
        _ => return Err(wrong(p, "model", ProblemKind::NotAChoice)),
    };
    let poisson: f64 = req(p, "poisson")?;
    if !(poisson > -1.0 && poisson < 0.5) {
        return Err(EngineError::invalid("poisson", "must be above -1 and below 0.5"));
    }
    let offset = match p.get("deformation") {
        None | Some(Value::Null) => 1.0,
        Some(v) => match v.as_str() {
            Some("strain") => 1.0,
            Some("stretch") => 0.0,
            _ => return Err(EngineError::param("deformation", ProblemKind::NotAChoice)),
        },
    };
    let mut tests = Vec::new();
    for mode in TestMode::ALL {
        tests.extend(read_test(p, mode, offset)?);
    }
    if tests.is_empty() {
        return Err(EngineError::Params("give one of `uniaxial`, `equibiaxial` and `planar`, or several: the test data to fit".into()));
    }

    let fit = calibrate::fit(law, &tests)?;
    let [c10, c01, c20, c30] = fit.constants;
    let constants = match law {
        Law::NeoHookean => json!({"c10": c10}),
        Law::MooneyRivlin => json!({"c10": c10, "c01": c01}),
        Law::Yeoh => json!({"c10": c10, "c20": c20, "c30": c30}),
    };
    let mut warnings = Vec::new();
    if fit.overall.points == law.count() {
        warnings.push(
            "as many points as constants: the curve passes through them whatever the model, so the residuals say nothing about the fit".to_string(),
        );
    }
    if let [only] = tests.as_slice() {
        warnings.push(format!("only {} data: the response in the other modes is the model's extrapolation, not checked by a test", only.mode.name()));
    }
    let stability = fit.stability();
    for m in &stability {
        if let Some(at) = m.unstable_at {
            warnings.push(format!(
                "the fitted material is unstable in {} deformation from a stretch of {at:.3}, or too close to it to tell (Drucker's condition is not shown to hold), within the data's range: a solve reaching it may not converge",
                m.mode.name()
            ));
        }
        if let Some(at) = m.falling_at {
            warnings.push(format!(
                "the fitted nominal stress is not shown to rise with the stretch in {} deformation from a stretch of {at:.3}",
                m.mode.name()
            ));
        }
    }

    let material = fit.material(poisson);
    let mut reply = json!({
        "model": p.get("model"),
        "constants": constants,
        "shear_modulus": fit.shear_modulus(),
        "poisson": poisson,
        "tests": fit.tests.iter().map(|(mode, r)| {
            let mut v = residuals(r);
            v["mode"] = json!(mode.name());
            v
        }).collect::<Vec<_>>(),
        "overall": residuals(&fit.overall),
        "stability": {
            "stable": stability.iter().all(|m| m.is_stable()),
            "stretch_range": [fit.range.0, fit.range.1],
            "modes": stability.iter().map(|m| json!({"mode": m.mode.name(), "unstable_at": m.unstable_at, "falling_at": m.falling_at})).collect::<Vec<_>>(),
        },
        "applied": name.is_some(),
        "basis": "Least squares in the nominal stress of the incompressible material. The bulk modulus is not fitted: it follows from the Poisson's ratio given.",
    });
    if let Ok((Elastic::Isotropic { young, .. }, _)) = &material {
        reply["young"] = json!(young);
        reply["bulk_modulus"] = json!(Hyperelastic::moduli(*young, poisson).1);
    }
    match name {
        Some(n) => {
            let (elastic, hyperelastic) = material?;
            reply["name"] = json!(n);
            let existing = s.model.material(n).cloned();
            reply["created"] = json!(existing.is_none());
            let updating = existing.is_some();
            let m = Material { elastic: Some(elastic), hyperelastic: Some(hyperelastic), ..existing.unwrap_or_default() };
            if updating { s.model.replace_material(n, m)? } else { s.model.add_material(n, m)? }
        }
        // Only a report: say why the constants could not be a material's.
        None => warnings.extend(material.err().map(|e| e.to_string())),
    }
    reply["warnings"] = json!(warnings);
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Nominal stress of an incompressible Mooney–Rivlin sheet, C₁₀ = 0.16 and C₀₁ = 0.03 MPa, in MPa.
    fn stress(mode: &str, l: f64) -> f64 {
        let (f, k) = match mode {
            "uniaxial" => (l - l.powi(-2), 1.0 / l),
            "equibiaxial" => (l - l.powi(-5), l * l),
            _ => (l - l.powi(-3), 1.0),
        };
        2.0 * f * (0.16 + 0.03 * k)
    }

    fn table(mode: &str, offset: f64, scale: f64) -> Value {
        json!([1.1, 1.25, 1.5, 2.0, 2.5].map(|l| [l - offset, scale * stress(mode, l)]))
    }

    fn close(v: &Value, expected: f64) {
        let got = v.as_f64().unwrap_or(f64::NAN);
        assert!((got - expected).abs() <= 1e-9 * expected.abs(), "{got} against {expected}");
    }

    #[test]
    fn it_creates_a_material_in_one_undo_step() {
        let mut s = Session::default();
        let params = json!({"name": "Rubber", "model": "mooney_rivlin", "poisson": 0.4995,
            "uniaxial": table("uniaxial", 1.0, 1.0), "equibiaxial": table("equibiaxial", 1.0, 1.0), "planar": table("planar", 1.0, 1.0)});
        let r = s.execute(CALIBRATE.id, &params).unwrap();
        close(&r["constants"]["c10"], 0.16);
        close(&r["constants"]["c01"], 0.03);
        close(&r["shear_modulus"], 0.38);
        close(&r["young"], 2.0 * 0.38 * 1.4995);
        close(&r["bulk_modulus"], 2.0 * 0.38 * 1.4995 / (3.0 * (1.0 - 2.0 * 0.4995)));
        assert_eq!((&r["applied"], &r["created"]), (&json!(true), &json!(true)));
        assert_eq!(r["stability"]["stable"], true);
        assert_eq!(r["warnings"], json!([]));
        assert_eq!(r["tests"].as_array().map(Vec::len), Some(3));
        assert!(r["overall"]["r_squared"].as_f64().unwrap() > 1.0 - 1e-12);
        // Stored in SI.
        let Some(Hyperelastic::MooneyRivlin { c01 }) = s.model.material("Rubber").unwrap().hyperelastic else { panic!("not Mooney–Rivlin") };
        assert!((c01 - 0.03e6).abs() < 1e-3, "{c01}");
        s.execute("edit.undo", &json!({})).unwrap();
        assert!(s.model.material("Rubber").is_none());
    }

    #[test]
    fn it_updates_a_material_and_keeps_the_rest() {
        let mut s = Session::default();
        s.execute(
            "model.material.create",
            &json!({"name": "Seal", "elastic": {"type": "isotropic", "young": 6, "poisson": 0.49}, "density": "1100 kg/m^3", "hyperelastic": {"type": "yeoh", "c20": 0, "c30": 0}}),
        )
        .unwrap();
        let before = s.model.material("Seal").unwrap().clone();
        let params = json!({"name": "Seal", "model": "neo_hookean", "poisson": 0.49, "uniaxial": table("uniaxial", 1.0, 1.0)});
        let r = s.execute(CALIBRATE.id, &params).unwrap();
        assert_eq!(r["created"], false);
        let after = s.model.material("Seal").unwrap();
        assert_eq!(after.density, before.density);
        assert_eq!(after.hyperelastic, Some(Hyperelastic::NeoHookean {}));
        // Data of another law leave a residual, and one kind of test a warning.
        assert!(r["overall"]["relative"].as_f64().unwrap() > 1e-3);
        assert!(r["warnings"][0].as_str().unwrap().contains("only uniaxial data"), "{r}");
        s.execute("edit.undo", &json!({})).unwrap();
        assert_eq!(s.model.material("Seal"), Some(&before));
    }

    #[test]
    fn without_a_name_it_only_reports() {
        let mut s = Session::default();
        let revision = s.revision();
        // Stretches, and stresses carrying their unit.
        let rows: Vec<Value> = [1.2, 1.6, 2.0].iter().map(|&l| json!([l, format!("{} kPa", 1000.0 * stress("uniaxial", l))])).collect();
        let params = json!({"model": "mooney_rivlin", "poisson": 0.4995, "deformation": "stretch", "uniaxial": rows});
        let r = s.execute(CALIBRATE.id, &params).unwrap();
        close(&r["constants"]["c10"], 0.16);
        close(&r["constants"]["c01"], 0.03);
        assert_eq!(r["applied"], false);
        assert!(s.model.materials().is_empty());
        assert_eq!(s.revision(), revision);
    }

    /// Bare stresses are read, and the reply written, in the display system.
    #[test]
    fn stresses_follow_the_display_units() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "SI"})).unwrap();
        let params = json!({"model": "mooney_rivlin", "poisson": 0.4995,
            "uniaxial": table("uniaxial", 1.0, 1e6), "planar": table("planar", 1.0, 1e6)});
        let r = s.execute(CALIBRATE.id, &params).unwrap();
        close(&r["constants"]["c10"], 0.16e6);
        close(&r["shear_modulus"], 0.38e6);
        assert_eq!(r["units"]["pressure"], "Pa", "{r}");
    }

    #[test]
    fn an_unstable_fit_warns() {
        // Yeoh with C₁₀ = 0.1 and C₂₀ = −0.05 MPa: the stress is zero again where I₁ = 4.
        let rows = [1.2_f64, 1.4, 1.6, 2.0].map(|l| [l - 1.0, 2.0 * (l - l.powi(-2)) * (0.1 - 0.1 * (l * l + 2.0 / l - 3.0))]);
        let mut s = Session::default();
        let r = s.execute(CALIBRATE.id, &json!({"model": "yeoh", "poisson": 0.499, "uniaxial": rows})).unwrap();
        close(&r["constants"]["c20"], -0.05);
        assert_eq!(r["stability"]["stable"], false);
        assert!(r["warnings"].to_string().contains("Drucker"), "{r}");
    }

    #[test]
    fn bad_data_are_refused() {
        let mut s = Session::default();
        let mut refused = |p: Value, why: &str| {
            let e = s.execute(CALIBRATE.id, &p).unwrap_err().to_string();
            assert!(e.contains(why), "{p}: {e}");
            assert!(s.model.materials().is_empty());
        };
        let good = table("uniaxial", 1.0, 1.0);
        refused(json!({"model": "yeoh", "poisson": 0.499}), "give one of");
        refused(json!({"model": "ogden", "poisson": 0.499, "uniaxial": good}), "model");
        refused(json!({"model": "yeoh", "uniaxial": good}), "poisson");
        refused(json!({"model": "yeoh", "poisson": 0.5, "uniaxial": good}), "below 0.5");
        refused(json!({"model": "yeoh", "poisson": 0.499, "deformation": "true", "uniaxial": good}), "deformation");
        refused(json!({"model": "yeoh", "poisson": 0.499, "uniaxial": [[0.1]]}), "uniaxial");
        refused(json!({"model": "yeoh", "poisson": 0.499, "uniaxial": [[-1.0, 1.0], [0.1, 1.0], [0.2, 1.0]]}), "stretch of uniaxial point 1");
        refused(json!({"model": "yeoh", "poisson": 0.499, "uniaxial": [[0.1, 1.0], [0.1, 1.0], [0.1, 1.0]]}), "too few data");
        refused(json!({"model": "mooney_rivlin", "poisson": 0.499, "planar": table("planar", 1.0, 1.0)}), "rank deficient");
        refused(json!({"model": "neo_hookean", "poisson": 0.499, "uniaxial": vec![[0.1, 1.0]; MAX_POINTS + 1]}), "uniaxial");
        // Pulling back when stretched: no material has a negative shear modulus.
        refused(json!({"name": "Bad", "model": "neo_hookean", "poisson": 0.499, "uniaxial": [[0.5, -1.0]]}), "not positive");
    }
}
