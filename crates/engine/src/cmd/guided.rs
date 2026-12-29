//! `solve.guided_waves`: the dispersion curves of a layered plate, pipe or rod
//! ([`fieldcraft_solver::guided`]).

use fieldcraft_solver::guided::rotated;
use fieldcraft_solver::{GuidedInput, GuidedLayer, GuidedPipe, GuidedPoint, solve_guided_waves};
use serde::Deserialize;
use serde_json::{Value, json};

use super::solve::{threads, with_threads};
use super::{opt, req};
use crate::requirement::Requirement;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const GUIDED_WAVES: CommandSpec = CommandSpec {
    id: "solve.guided_waves",
    label: "Guided Waves",
    params: r#"{"layers": [{"material": "CFRP", "thickness": 0.125, "angle"?: 0}, …] (from the bottom face to the top one, at most 64), "max_frequency": 1e6, "inner_radius"?: 20, "order"?: 3, "direction"?: 0, "frequency"?: 3e5, "points"?: 50, "branches"?: 20, "threads"?: 8} — the dispersion curves of the waves a flat plate guides along itself (Lamb and shear-horizontal waves), up to `max_frequency`: a layup of perfectly bonded elastic layers, free on both faces and without end in its plane; no mesh or step is needed. `angle` is the angle in degrees from the plate's x axis to the material's axis 1, about the normal (axis 3), and `direction` that of the wave. With `inner_radius` the layers are the wall of a pipe, from the inside out (0 is a solid rod), and the waves run along its axis: `angle` is then from the axis to the material's axis 1, round the pipe, axis 3 is along the radius, and the waves have 0 to `order` whole waves round the circumference. Solved by semi-analytical finite elements: the wave is exact along the plate and fourth-degree spectral elements span the thickness, halved until no frequency moves by more than 1e-6 of `max_frequency` (`mesh_change`; `elements` over the thickness, half of it for a layup that mirrors about its midplane). Replies `thickness`, `symmetric` (the layup mirrors), `coupled` (shear-horizontal motion couples with the rest), `max_wavenumber` (no wave up to `max_frequency` is shorter), `branches_found` and `branches` (the `branches` lowest cut-offs), each with its `name` — S, A (symmetric and antisymmetric about the midplane) and SH from 0, L for the in-plane waves of a layup that does not mirror, M for its waves when all motions couple; in a pipe T(0,m) are the torsional waves, L(0,m) the longitudinal, F(n,m) the flexural with n waves round and m from 1, and wraps that couple torsion have M(0,m) and tell F(-n,m) from F(n,m) —, its `cutoff` (the frequency at zero wavenumber) and its `points`: `wavenumber` (2π over the wavelength), `frequency`, `phase_velocity` (null at zero wavenumber) and `group_velocity` (that of the energy along the wave's direction, negative for a backward wave) at `points` even wavenumber steps, and at `max_frequency`. With `frequency`, `at_frequency` lists every wave there, by name, with its `wavelength` too; two crossings within one wavenumber step are missed, so raise `points` near a branch's lowest frequency"#,
    form: Some(super::forms::SOLVE_GUIDED_WAVES),
    kind: CommandKind::Session,
    requires: &[Requirement::Material],
    run: guided_waves,
};

const DEFAULT_POINTS: usize = 50;
const DEFAULT_BRANCHES: usize = 20;
const DEFAULT_ORDER: u32 = 3;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Ply {
    material: String,
    thickness: f64,
    #[serde(default)]
    angle: f64,
}

/// The layers in the axes of a wave along `direction` (degrees).
fn layers(s: &Session, plies: &[Ply], direction: f64) -> Result<Vec<GuidedLayer>> {
    let bad = |i: usize, what: String| EngineError::invalid("layers", format!("layer {}: {what}", i + 1));
    plies
        .iter()
        .enumerate()
        .map(|(i, ply)| {
            let name = &ply.material;
            let material = s.model.material(name).ok_or_else(|| bad(i, format!("the model has no material `{name}`")))?;
            let elastic = material.elastic.as_ref().ok_or_else(|| bad(i, format!("material `{name}` has no elasticity")))?;
            let density = material.density.ok_or_else(|| bad(i, format!("material `{name}` has no density")))?;
            if !ply.angle.is_finite() {
                return Err(bad(i, "its angle must be a number".into()));
            }
            let elasticity = fieldcraft_fem::material::elasticity(elastic).map_err(|e| bad(i, format!("material `{name}`: {e}")))?;
            Ok(GuidedLayer { elasticity: rotated(&elasticity, (ply.angle - direction).to_radians()), density, thickness: ply.thickness })
        })
        .collect()
}

fn point(p: &GuidedPoint) -> Value {
    json!({
        "wavenumber": p.wavenumber,
        "frequency": p.frequency,
        "phase_velocity": p.phase_velocity,
        "group_velocity": p.group_velocity,
    })
}

fn guided_waves(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let plies: Vec<Ply> = req(p, "layers")?;
    let direction = opt::<f64>(p, "direction")?.unwrap_or(0.0);
    if !direction.is_finite() {
        return Err(EngineError::invalid("direction", "must be a number of degrees"));
    }
    let order = opt::<u32>(p, "order")?;
    let pipe = match opt::<f64>(p, "inner_radius")? {
        Some(inner_radius) => {
            if direction != 0.0 {
                return Err(EngineError::invalid("direction", "the waves of a pipe run along its axis: turn the layers' angles instead"));
            }
            Some(GuidedPipe { inner_radius, max_order: order.unwrap_or(DEFAULT_ORDER) })
        }
        None if order.is_some() => return Err(EngineError::invalid("order", "is of a pipe: give its inner_radius, 0 for a rod")),
        None => None,
    };
    let input = GuidedInput {
        layers: layers(s, &plies, direction)?,
        max_frequency: req(p, "max_frequency")?,
        points: opt(p, "points")?.unwrap_or(DEFAULT_POINTS),
        max_branches: opt(p, "branches")?.unwrap_or(DEFAULT_BRANCHES),
        frequency: opt(p, "frequency")?,
        pipe,
    };
    let r = with_threads(threads(s, p)?, || solve_guided_waves(&input))?;
    let mut warnings = Vec::new();
    if r.branches_found > r.branches.len() {
        warnings.push(format!(
            "{} branches reach below the highest frequency and {} are listed: raise `branches`",
            r.branches_found,
            r.branches.len()
        ));
    }
    if r.more_orders {
        warnings.push("waves with more round the circumference reach below the highest frequency too: raise `order`".to_string());
    }
    let branches: Vec<Value> =
        r.branches.iter().map(|b| json!({"name": b.name, "cutoff": b.cutoff, "points": b.points.iter().map(point).collect::<Vec<_>>()})).collect();
    let mut reply = json!({
        "thickness": r.thickness,
        "symmetric": r.symmetric,
        "coupled": r.coupled,
        "max_wavenumber": r.max_wavenumber,
        "elements": r.elements,
        "mesh_change": r.mesh_change,
        "branches_found": r.branches_found,
        "branches": branches,
        "warnings": warnings,
    });
    if input.frequency.is_some()
        && let Some(o) = reply.as_object_mut()
    {
        let waves = r.at_frequency.iter().map(|(name, w)| {
            let mut row = point(w);
            if let Some(row) = row.as_object_mut() {
                row.insert("name".into(), json!(name));
                row.insert("wavelength".into(), json!(2.0 * std::f64::consts::PI / w.wavenumber));
            }
            row
        });
        o.insert("at_frequency".into(), waves.collect());
    }
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn session() -> Session {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "mm-t-s-N-MPa"})).unwrap();
        s.execute(
            "model.material.create",
            &json!({"name": "Aluminium", "elastic": {"type": "isotropic", "young": 70000.0, "poisson": 0.33}, "density": 2.7e-9}),
        )
        .unwrap();
        s.execute(
            "model.material.create",
            &json!({
                "name": "Ply",
                "elastic": {"type": "engineering_constants", "young": [140000.0, 10000.0, 10000.0], "poisson": [0.3, 0.3, 0.4], "shear": [5000.0, 5000.0, 3800.0]},
                "density": 1.6e-9
            }),
        )
        .unwrap();
        s.execute("model.material.create", &json!({"name": "Bare", "elastic": {"type": "isotropic", "young": 70000.0, "poisson": 0.33}})).unwrap();
        s
    }

    /// The shear-horizontal wave of a plate travels at √(G/ρ) at every frequency, in the display
    /// units, and A1 starts at √(G/ρ) / 2h.
    #[test]
    fn an_aluminium_plate_gives_its_curves_in_display_units() {
        let mut s = session();
        let p = json!({"layers": [{"material": "Aluminium", "thickness": 2.0}], "max_frequency": 1e6, "frequency": 5e5, "points": 20});
        let r = s.execute("solve.guided_waves", &p).unwrap();
        let shear = (70000.0_f64 / (2.0 * 1.33) / 2.7e-9).sqrt();
        assert_eq!((&r["symmetric"], &r["coupled"]), (&json!(true), &json!(false)));
        assert!((r["thickness"].as_f64().unwrap() - 2.0).abs() < 1e-12);
        let find = |name: &str| r["branches"].as_array().unwrap().iter().find(|b| b["name"] == name).unwrap().clone();
        let sh0 = find("SH0");
        for w in sh0["points"].as_array().unwrap().iter().skip(1) {
            for key in ["phase_velocity", "group_velocity"] {
                let v = w[key].as_f64().unwrap();
                assert!((v - shear).abs() < 1e-5 * shear, "{key} {v}, not {shear}");
            }
        }
        assert!(sh0["points"][0]["phase_velocity"].is_null());
        let cutoff = find("A1")["cutoff"].as_f64().unwrap();
        assert!((cutoff - shear / 4.0).abs() < 1e-5 * cutoff, "{cutoff}");
        let listed = r["at_frequency"].as_array().unwrap();
        let mut names: Vec<&str> = listed.iter().map(|w| w["name"].as_str().unwrap()).collect();
        names.sort_unstable();
        assert_eq!(names, ["A0", "S0", "SH0"]);
        let sh = listed.iter().find(|w| w["name"] == "SH0").unwrap();
        assert!((sh["wavelength"].as_f64().unwrap() - shear / 5e5).abs() < 1e-5 * shear / 5e5);
    }

    /// A steel-like rod's first torsional wave is the shear wave, and its first longitudinal one starts at
    /// the bar's speed; the same metal as a pipe has its own flexural waves.
    #[test]
    fn a_rod_and_a_pipe_give_their_curves_in_display_units() {
        let mut s = session();
        let rod = json!({"layers": [{"material": "Aluminium", "thickness": 1.0}], "inner_radius": 0, "order": 1, "max_frequency": 2e4, "points": 4});
        let r = s.execute("solve.guided_waves", &rod).unwrap();
        let speed = |r: &Value, name: &str| {
            let b = r["branches"].as_array().unwrap().iter().find(|b| b["name"] == name).unwrap_or_else(|| panic!("no {name} in {r}"));
            b["points"].as_array().unwrap().last().unwrap()["phase_velocity"].as_f64().unwrap()
        };
        let (bar, shear) = ((70000.0_f64 / 2.7e-9).sqrt(), (70000.0_f64 / (2.0 * 1.33) / 2.7e-9).sqrt());
        assert!((speed(&r, "T(0,1)") / shear - 1.0).abs() < 1e-5 && (speed(&r, "L(0,1)") / bar - 1.0).abs() < 1e-3, "{r}");
        assert!(speed(&r, "F(1,1)") < shear);
        assert_eq!(r["warnings"], json!([]));

        let mut pipe = rod.clone();
        pipe["inner_radius"] = json!("20 mm");
        let r = s.execute("solve.guided_waves", &pipe).unwrap();
        assert!((speed(&r, "T(0,1)") / shear - 1.0).abs() < 1e-5);
        // Its rings bend far below 20 kHz.
        assert!(r["warnings"][0].as_str().unwrap().contains("raise `order`"), "{r}");

        for (key, bad) in [("inner_radius", json!(-1)), ("order", json!(51)), ("order", json!(-1)), ("direction", json!(30))] {
            let mut p = rod.clone();
            p[key] = bad.clone();
            assert!(s.execute("solve.guided_waves", &p).is_err(), "{key} {bad}");
        }
        let flat = json!({"layers": [{"material": "Aluminium", "thickness": 1.0}], "order": 1, "max_frequency": 2e4});
        assert!(s.execute("solve.guided_waves", &flat).is_err());
    }

    /// Turning the wave is turning every ply the other way.
    #[test]
    fn the_direction_of_the_wave_turns_the_plies() {
        let mut s = session();
        let mut run = |angles: [f64; 2], direction: f64| {
            let layers: Vec<Value> = angles.iter().map(|a| json!({"material": "Ply", "thickness": 0.5, "angle": a})).collect();
            s.execute("solve.guided_waves", &json!({"layers": layers, "max_frequency": 5e5, "direction": direction, "points": 5})).unwrap()
        };
        let (a, b) = (run([20.0, 65.0], 0.0), run([50.0, 95.0], 30.0));
        assert_eq!((&a["symmetric"], &a["coupled"]), (&json!(false), &json!(true)));
        let (a, b) = (a["branches"].as_array().unwrap(), b["branches"].as_array().unwrap());
        assert_eq!(a.len(), b.len());
        assert_eq!(a[0]["name"], "M0");
        for (x, y) in a.iter().zip(b) {
            let (x, y) = (x["cutoff"].as_f64().unwrap(), y["cutoff"].as_f64().unwrap());
            assert!((x - y).abs() <= 1e-6 * 5e5, "{x} {y}");
        }
    }

    #[test]
    fn what_has_no_answer_is_refused() {
        let mut s = session();
        let one = |material: &str, thickness: f64| json!([{"material": material, "thickness": thickness}]);
        for (p, says) in [
            (json!({"layers": one("Steel", 1.0), "max_frequency": 1e5}), "no material `Steel`"),
            (json!({"layers": one("Bare", 1.0), "max_frequency": 1e5}), "no density"),
            (json!({"layers": one("Aluminium", 0.0), "max_frequency": 1e5}), "layer 1"),
            (json!({"layers": [], "max_frequency": 1e5}), ""),
            (json!({"layers": one("Aluminium", 1.0)}), "max_frequency"),
            (json!({"layers": one("Aluminium", 1.0), "max_frequency": 1e5, "frequency": 2e5}), "highest frequency"),
            (json!({"layers": one("Aluminium", 1e6), "max_frequency": 1e6}), "lower the frequency"),
        ] {
            let e = s.execute("solve.guided_waves", &p).unwrap_err().to_string();
            assert!(e.contains(says), "{p}: {e}");
        }
    }

    #[test]
    fn a_short_list_says_what_it_leaves_out() {
        let mut s = session();
        let p = json!({"layers": [{"material": "Aluminium", "thickness": 1.0}], "max_frequency": 1e6, "points": 4, "branches": 2});
        let r = s.execute("solve.guided_waves", &p).unwrap();
        assert_eq!((r["branches"].as_array().unwrap().len(), &r["branches_found"]), (2, &json!(3)));
        assert!(r["warnings"][0].as_str().unwrap().contains("raise `branches`"), "{r}");
    }
}
