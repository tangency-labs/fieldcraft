//! `model.material.homogenise`: a composite's effective material from those of its matrix and its
//! fibres or particles ([`fieldcraft_fem::homogenise`]).

use fieldcraft_fem::homogenise::{Orientation, Phase, homogenise};
use fieldcraft_model::{Directional, Elastic, Material, Thermal};
use serde_json::{Value, json};

use super::{name, opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

/// `orientation`: the material axis the inclusions lie along, or every direction.
pub const ORIENTATIONS: &[(&str, &str)] = &[("x", "Along X"), ("y", "Along Y"), ("z", "Along Z"), ("random", "Random")];

pub const HOMOGENISE: CommandSpec = CommandSpec {
    id: "model.material.homogenise",
    label: "Composite Material",
    params: r#"{"name": "GFRP", "matrix": "Epoxy", "inclusion": "Glass", "fraction": 0.6, "aspect_ratio"?: 20, "orientation"?: "x|y|z|random"} — a new material with the effective properties of a composite: a volume `fraction` of the `inclusion` material as equal spheroids in the `matrix` material (both in the model, the matrix isotropic), by the Mori–Tanaka method. `aspect_ratio` is an inclusion's length along its axis over its diameter: left out for continuous fibres, above 1 short fibres, 1 particles, below 1 platelets (0.0001 to 10000). `orientation` is the material axis the inclusions lie along (default x; the axis 1 of an orthotropic inclusion follows it), or every direction evenly. Gives elastic constants (orthotropic, or isotropic for a random composite or isotropic particles), and density, specific heat, conductivity and expansion where both materials have them. Refused if the name is taken. Replies with the constants, and `warnings` for what is left out"#,
    form: Some(super::forms::MATERIAL_HOMOGENISE),
    kind: CommandKind::Model,
    requires: &[Requirement::Material],
    run,
};

fn constants(elastic: Elastic) -> ([f64; 3], [f64; 3], [f64; 3]) {
    match elastic {
        Elastic::Isotropic { young, poisson } => ([young; 3], [poisson; 3], [young / (2.0 * (1.0 + poisson)); 3]),
        Elastic::EngineeringConstants { young, poisson, shear } => (young, poisson, shear),
    }
}

/// One value when it is the same along every axis.
fn directional(v: [f64; 3]) -> Directional {
    if v[0] == v[1] && v[1] == v[2] { Directional::Isotropic(v[0]) } else { Directional::Orthotropic(v) }
}

/// Whether the material holds behaviour the average leaves out.
fn beyond_linear(m: &Material) -> bool {
    m.plastic.is_some() || m.hyperelastic.is_some() || m.damage.is_some() || m.temperature_dependent.is_some() || m.phase_change.is_some()
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    let new = name(p)?;
    let fraction: f64 = req(p, "fraction")?;
    let aspect: Option<f64> = opt(p, "aspect_ratio")?;
    let orientation = match opt::<String>(p, "orientation")?.as_deref() {
        None | Some("x") => Orientation::Aligned(0),
        Some("y") => Orientation::Aligned(1),
        Some("z") => Orientation::Aligned(2),
        Some("random") => Orientation::Random,
        Some(other) => return Err(EngineError::invalid("orientation", format!("choose x, y, z or random, got `{other}`"))),
    };
    let (matrix_name, inclusion_name): (String, String) = (req(p, "matrix")?, req(p, "inclusion")?);
    let find = |key: &str, n: &str| s.model.material(n).ok_or_else(|| EngineError::invalid(key, format!("material `{n}` does not exist")));
    let (matrix, inclusion) = (find("matrix", &matrix_name)?, find("inclusion", &inclusion_name)?);
    let phase = |key: &str, n: &str, m: &'_ Material| -> Result<Elastic> {
        m.elastic.ok_or_else(|| EngineError::invalid(key, format!("material `{n}` has no elastic constants")))
    };
    let (em, ef) = (phase("matrix", &matrix_name, matrix)?, phase("inclusion", &inclusion_name, inclusion)?);
    let expansion = |m: &Material| m.thermal.and_then(|t| t.expansion).map(Directional::axes);
    let conductivity = |m: &Material| m.thermal.and_then(|t| t.conductivity).map(Directional::axes);
    let c = homogenise(
        &Phase { elastic: &em, expansion: expansion(matrix), conductivity: conductivity(matrix) },
        &Phase { elastic: &ef, expansion: expansion(inclusion), conductivity: conductivity(inclusion) },
        fraction,
        aspect,
        orientation,
    )
    .map_err(|e| EngineError::Params(format!("`{inclusion_name}` in `{matrix_name}`: {e}")))?;

    let densities = matrix.density.zip(inclusion.density);
    let density = densities.map(|(m, f)| (1.0 - fraction) * m + fraction * f);
    let heat = |m: &Material| m.thermal.and_then(|t| t.specific_heat);
    // Heat capacities add by mass.
    let specific_heat = densities
        .zip(density)
        .zip(heat(matrix).zip(heat(inclusion)))
        .map(|(((dm, df), d), (cm, cf))| ((1.0 - fraction) * dm * cm + fraction * df * cf) / d);

    let mut warnings = Vec::new();
    let left_out: Vec<&str> = [
        ("density", density.is_none() && (matrix.density.is_some() || inclusion.density.is_some())),
        ("specific heat (it needs both densities too)", specific_heat.is_none() && (heat(matrix).is_some() || heat(inclusion).is_some())),
        ("conductivity", c.conductivity.is_none() && (conductivity(matrix).is_some() || conductivity(inclusion).is_some())),
        ("expansion", c.expansion.is_none() && (expansion(matrix).is_some() || expansion(inclusion).is_some())),
    ]
    .into_iter()
    .filter_map(|(what, missing)| missing.then_some(what))
    .collect();
    if !left_out.is_empty() {
        warnings.push(format!("left out, because only one of the two materials has it: {}", left_out.join(", ")));
    }
    for (n, m) in [(&matrix_name, matrix), (&inclusion_name, inclusion)] {
        if beyond_linear(m) {
            warnings.push(format!(
                "material `{n}`: the composite is linear and constant with temperature; its plasticity, hyperelasticity, damage, phase change and temperature curves are left out"
            ));
        }
    }
    let reference = |m: &Material| m.thermal.map(|t| t.reference_temperature);
    if let (Some(a), Some(b), true) = (reference(matrix), reference(inclusion), c.expansion.is_some())
        && a != b
    {
        warnings.push(format!(
            "`{matrix_name}` and `{inclusion_name}` are free of thermal strain at different temperatures: the composite takes the matrix's, and the stress between the two is not in it"
        ));
    }

    let thermal = (c.expansion.is_some() || c.conductivity.is_some() || specific_heat.is_some()).then(|| Thermal {
        conductivity: c.conductivity.map(directional),
        specific_heat,
        expansion: c.expansion.map(directional),
        reference_temperature: reference(matrix).unwrap_or_else(|| Thermal::default().reference_temperature),
    });
    s.model.add_material(new, Material { elastic: Some(c.elastic), density, thermal, ..Material::default() })?;

    let (young, poisson, shear) = constants(c.elastic);
    let mut reply = json!({
        "name": new,
        "isotropic": matches!(c.elastic, Elastic::Isotropic { .. }),
        "young": young,
        "poisson": poisson,
        "shear": shear,
        "warnings": warnings,
    });
    for (key, value) in [
        ("density", density.map(|v| json!(v))),
        ("specific_heat", specific_heat.map(|v| json!(v))),
        ("conductivity", c.conductivity.map(|v| json!(v))),
        ("expansion", c.expansion.map(|v| json!(v))),
    ] {
        if let Some(v) = value {
            reply[key] = v;
        }
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn session() -> Session {
        let mut s = Session::default();
        for (n, young, poisson, density, expansion) in [("Epoxy", 3500, 0.35, 1.2e-9, 6e-5), ("Glass", 74000, 0.2, 2.55e-9, 5e-6)] {
            let thermal = json!({"expansion": expansion, "specific_heat": 1e9, "reference_temperature": 20});
            let elastic = json!({"type": "isotropic", "young": young, "poisson": poisson});
            s.execute("model.material.create", &json!({"name": n, "elastic": elastic, "density": density, "thermal": thermal})).unwrap();
        }
        s
    }

    /// Hashin and Rosen's axial modulus of 60 % glass fibres in epoxy, 45.82 GPa, in the units
    /// typed, along the axis asked for; the material it makes is that one.
    #[test]
    fn fibres_make_an_orthotropic_material() {
        let mut s = session();
        let p = json!({"name": "GFRP", "matrix": "Epoxy", "inclusion": "Glass", "fraction": 0.6, "orientation": "y"});
        let r = s.execute(HOMOGENISE.id, &p).unwrap();
        assert!((r["young"][1].as_f64().unwrap() / 45823.5276 - 1.0).abs() < 1e-8, "{r}");
        assert!(r["young"][0].as_f64().unwrap() < 20000.0 && r["isotropic"] == false, "{r}");
        assert!((r["density"].as_f64().unwrap() / 2.01e-9 - 1.0).abs() < 1e-9, "{r}");
        assert!((r["specific_heat"].as_f64().unwrap() / 1e9 - 1.0).abs() < 1e-9, "{r}");
        assert!(r["expansion"][1].as_f64().unwrap() < r["expansion"][0].as_f64().unwrap(), "{r}");
        assert_eq!(r["warnings"], json!([]));
        let m = s.model.material("GFRP").unwrap();
        let Some(Elastic::EngineeringConstants { young, .. }) = m.elastic else { panic!("orthotropic: {m:?}") };
        assert!((young[1] / 45.8235276e9 - 1.0).abs() < 1e-8);
        assert!((m.thermal.unwrap().reference_temperature - 293.15).abs() < 1e-9);
    }

    #[test]
    fn random_short_fibres_make_an_isotropic_material_and_say_what_is_missing() {
        let mut s = session();
        s.execute("model.material.create", &json!({"name": "Bare", "elastic": {"type": "isotropic", "young": 74000, "poisson": 0.2}})).unwrap();
        let p = json!({"name": "SMC", "matrix": "Epoxy", "inclusion": "Bare", "fraction": 0.2, "aspect_ratio": 20, "orientation": "random"});
        let r = s.execute(HOMOGENISE.id, &p).unwrap();
        assert_eq!(r["isotropic"], true);
        assert!(r.get("density").is_none() && r["warnings"][0].as_str().unwrap().contains("density"), "{r}");
        assert!(matches!(s.model.material("SMC").unwrap().elastic, Some(Elastic::Isotropic { .. })));
    }

    #[test]
    fn bad_composites_are_refused_and_leave_the_model() {
        let mut s = session();
        s.execute("model.material.create", &json!({"name": "Air", "density": 1.2e-12})).unwrap();
        let good = json!({"name": "C", "matrix": "Epoxy", "inclusion": "Glass", "fraction": 0.3});
        let count = s.model.materials().len();
        for (key, value) in [
            ("name", json!("Epoxy")),
            ("matrix", json!("Nope")),
            ("inclusion", json!("Air")),
            ("fraction", json!(0)),
            ("fraction", json!(1)),
            ("fraction", json!("lots")),
            ("aspect_ratio", json!(0)),
            ("aspect_ratio", json!(1e30)),
            ("orientation", json!("up")),
        ] {
            let mut bad = good.clone();
            bad[key] = value;
            assert!(s.execute(HOMOGENISE.id, &bad).is_err(), "{bad}");
            assert_eq!(s.model.materials().len(), count);
        }
    }
}
