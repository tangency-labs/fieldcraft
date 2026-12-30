//! Interpolate the containing solid's extrapolated stresses at every faying-plane station.
//! Element-wise sampling preserves jumps at material interfaces. The section, integration
//! and elastic estimates are in [`fieldcraft_fem::weld_faying`].

use fieldcraft_fem::weld_faying::{Allowables, DEFAULT_POINTS_ANGULAR, DEFAULT_POINTS_LENGTH, DEFAULT_POINTS_RADIAL, FayingWeld, Spec};
use fieldcraft_model::{progress, units::Quantity};
use serde_json::Value;

use super::path::{current_result, path_index};
use super::results::{Want, step_for};
use super::{opt, req};
use crate::requirement::Requirement;
use crate::results::{Kind, shown_all};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const WELD_FAYING: CommandSpec = CommandSpec {
    id: "results.weld.faying",
    label: "Faying Weld",
    params: r#"{"step"?: "Load", "center": [0,0,0], "normal": [0,0,1], "diameter": 8, "slot_length"?: length, "length_axis"?: [1,0,0], "weld_kind"?: "plug|slot|spot|stud", "points_radial": 7, "points_angular": 24, "points_length": 11, "allowable_shear"?: stress, "allowable_tension"?: stress, "allowable_equivalent"?: stress} — Assess a faying plane inside undeformed 3D solids in a current linear static mesh result. Use display units. Enter a plug, nugget or shank diameter, or a slot width and overall length including rounded ends. A longer slot requires a length_axis perpendicular to the normal (absolute cosine at most 0.001). The kind defaults to plug for a disk or slot for an elongated weld. Positive normal stress is tensile peel. Use odd radial (3–51) and length (3–101) counts and an even angular count (16–128). All stations share a 2,000,000-visit path-index budget. Returns section properties, integrated forces and moments about the centre, mean stresses, sampled FE peaks and elastic perimeter estimates. Positive allowables check the sampled peaks. Shear and tension limits together also check their elliptical interaction at each station. Highest utilisation governs. Safety factors are null for zero demand. The peel-to-shear ratio is null when shear is at most 1% of peak equivalent stress. No strengths are assumed."#,
    form: Some(super::forms::WELD_FAYING),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::LinearStaticResult],
    run,
};

// Keep cancellation and path errors intact. Only this assessment maps FEM errors to bad parameters.
enum AssessError {
    Fem(fieldcraft_fem::Error),
    Sample(EngineError),
}

impl From<fieldcraft_fem::Error> for AssessError {
    fn from(e: fieldcraft_fem::Error) -> Self {
        Self::Fem(e)
    }
}

fn run(s: &mut Session, p: &Value) -> Result<Value> {
    progress::check()?;
    let step = step_for(s, p, Want::LinearStaticMesh(WELD_FAYING.id))?;
    let result = current_result(s, &step)?;
    let Kind::Static(r) = result.kind() else {
        return Err(EngineError::invalid("step", "select a linear static result"));
    };
    if s.model.sections().values().any(|section| section.kind.extent().is_some()) {
        return Err(EngineError::invalid("step", "faying welds require 3D solids and cannot use 2D or axisymmetric sections"));
    }
    if r.elements.is_empty() || !r.elements.is_sorted_by(|a, b| a.label < b.label) {
        return Err(EngineError::invalid("step", "missing or unordered element stresses, solve the step again with stress output"));
    }
    if let Some(problem) = crate::schema::problems(super::forms::WELD_FAYING, p).into_iter().next() {
        return Err(EngineError::Param(problem));
    }
    let weld = FayingWeld::new(Spec {
        center: req(p, "center")?,
        normal: req(p, "normal")?,
        diameter: req(p, "diameter")?,
        slot_length: opt(p, "slot_length")?,
        length_axis: opt(p, "length_axis")?,
        weld_kind: opt(p, "weld_kind")?,
        points_radial: opt(p, "points_radial")?.unwrap_or(DEFAULT_POINTS_RADIAL),
        points_angular: opt(p, "points_angular")?.unwrap_or(DEFAULT_POINTS_ANGULAR),
        points_length: opt(p, "points_length")?.unwrap_or(DEFAULT_POINTS_LENGTH),
        allowables: Allowables {
            shear: opt(p, "allowable_shear")?,
            tension: opt(p, "allowable_tension")?,
            equivalent: opt(p, "allowable_equivalent")?,
        },
    })
    .map_err(|e| EngineError::Params(e.to_string()))?;
    let index = path_index(s, &step, &result)?;
    let sample = |points: &[[f64; 3]]| -> Result<_> {
        let samples = index.tensors(&s.model, points, |label| {
            r.elements.binary_search_by_key(&label, |e| e.label).ok().and_then(|k| r.elements.get(k)).map(|e| e.nodal.as_slice())
        })?;
        points
            .iter()
            .zip(samples)
            .enumerate()
            .map(|(i, (&point, sample))| {
                sample.map(|(_, stress)| stress).ok_or_else(|| {
                    let [x, y, z] = shown_all(Quantity::Length, point, s.units());
                    let unit = s.units().symbol(Quantity::Length);
                    EngineError::invalid(
                        "center",
                        format!("faying weld station {} at [{x}, {y}, {z}] {unit} is outside the solid elements or lacks stresses", i + 1),
                    )
                })
            })
            .collect()
    };
    let assessment = weld.assess(|points| sample(points).map_err(AssessError::Sample)).map_err(|e| match e {
        AssessError::Fem(e) => EngineError::Params(e.to_string()),
        AssessError::Sample(e) => e,
    })?;
    progress::check()?;
    let mut reply = serde_json::to_value(assessment).map_err(|e| EngineError::Params(e.to_string()))?;
    let fields = reply.as_object_mut().ok_or_else(|| EngineError::Params("invalid faying weld reply".into()))?;
    fields.insert("step".into(), Value::String(step));
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use super::*;
    use fieldcraft_model::units::{DisplaySystem, Preset};
    use serde_json::json;

    // With z guided at the top, an ordinary brick gives constant xz shear.
    // For bending at ν = 0 the incompatible z² mode gives the quadratic x
    // displacement needed to cancel parasitic shear in a single brick.
    fn block(bending: bool) -> Session {
        let mut s = Session::default();
        s.limits.threads = 1;
        s.limits.max_hex_elements = 1;
        let x = if bending { 10 } else { 5 };
        s.run_script(&json!([
            {"command":"mesh.block","params":{"body":"Bar","kind":"hex8","divisions":[1,1,1],
                "corners":[[-x,-5,-10],[x,-5,-10],[x,5,-10],[-x,5,-10],[-x,-5,10],[x,-5,10],[x,5,10],[-x,5,10]],
                "faces":{"1":"base","2":"top"},"edges":[{"corners":[5,8],"name":"left"},{"corners":[6,7],"name":"right"}]}},
            {"command":"model.set.create","params":{"name":"Bar","geometry":[{"body":"Bar"}]}},
            {"command":"model.set.create","params":{"name":"Base","geometry":[{"body":"Bar","face":"base"}]}},
            {"command":"model.material.create","params":{"name":"Elastic","elastic":{"type":"isotropic","young":200000,"poisson":0}}},
            {"command":"model.section.create","params":{"name":"Solid","set":"Bar","material":"Elastic","kind":{"type":"solid"},"formulation":{"incompatible_modes":bending}}},
            {"command":"model.boundary_condition.create","params":{"name":"Clamp","type":"fixed","target":{"set":"Base"}}}
        ])).unwrap();
        if bending {
            // Consistent corner forces for σzz = 18 + 1.5 x on the top face:
            // ∫ Ni σzz dA = (200/4)(18 ± 1.5 × 10/3) N.
            for (name, force) in [("left", 650), ("right", 1150)] {
                s.execute("model.set.create", &json!({"name":name,"geometry":[{"body":"Bar","edge":name}]})).unwrap();
                s.execute(
                    "model.load.create",
                    &json!({"name":name,"type":"force","target":{"set":name},"vector":[0,0,force],"distribution":"per_node"}),
                )
                .unwrap();
            }
            s.execute(
                "model.step.create",
                &json!({"name":"Load","procedure":{"type":"static"},"boundary_conditions":["Clamp"],"loads":["left","right"]}),
            )
            .unwrap();
        } else {
            s.run_script(&json!([
                {"command":"model.set.create","params":{"name":"Top","geometry":[{"body":"Bar","face":"top"}]}},
                {"command":"model.boundary_condition.create","params":{"name":"Guide","type":"symmetry","target":{"set":"Top"},"plane":"z"}},
                {"command":"model.load.create","params":{"name":"Slide","type":"traction","set":"Top","vector":[10,0,0]}},
                {"command":"model.step.create","params":{"name":"Load","procedure":{"type":"static"},"boundary_conditions":["Clamp","Guide"],"loads":["Slide"]}}
            ])).unwrap();
        }
        s.execute("solve.static", &json!({"step":"Load"})).unwrap();
        s
    }

    fn close(v: &Value, path: &str, expected: f64) {
        let x = v.pointer(path).and_then(Value::as_f64).unwrap_or_else(|| panic!("missing {path}"));
        assert!((x - expected).abs() <= 1e-10 * expected.abs().max(1e-18), "{path} gave {x}, expected {expected}");
    }

    #[test]
    fn guided_shear_recovers_plug_and_spot_without_journalling() {
        let mut s = block(false);
        let journal = s.journal.len();
        let mut p = json!({"center":[0,0,0],"normal":[0,0,2],"diameter":8,"allowable_shear":20});
        for kind in ["plug", "spot"] {
            let v = s.execute(WELD_FAYING.id, &p).unwrap();
            assert_eq!(v["weld_kind"], kind);
            assert_eq!(v["shape"], "circle");
            close(&v, "/area", 16.0 * PI);
            close(&v, "/j_polar", 128.0 * PI);
            close(&v, "/shear_force", 160.0 * PI);
            close(&v, "/mean/shear", 10.0);
            close(&v, "/peak/shear/value", 10.0);
            close(&v, "/peak/equivalent/value", 10.0 * 3.0_f64.sqrt());
            close(&v, "/checks/shear/utilisation", 0.5);
            assert_eq!(v["peel_present"], false);
            assert_eq!(v["interaction"], Value::Null);
            p["weld_kind"] = json!("spot");
        }
        assert_eq!(s.journal.len(), journal);
    }

    #[test]
    fn slot_recovers_axial_load_signed_bending_and_tip_peel() {
        let mut s = block(true);
        let p = json!({"step":"Load","center":[0,0,0],"normal":[0,0,1],"diameter":6,"slot_length":16,
            "length_axis":[2,0,0.0008],"allowable_shear":10,"allowable_tension":40});
        let v = s.execute(WELD_FAYING.id, &p).unwrap();
        let area = 60.0 + 9.0 * PI;
        let i = 860.0 + 981.0 * PI / 4.0;
        assert_eq!(v["weld_kind"], "slot");
        close(&v, "/area", area);
        close(&v, "/i_vv", i);
        close(&v, "/normal_force", 18.0 * area);
        close(&v, "/bending_moment_v", -1.5 * i);
        close(&v, "/elastic/peak_peel_tension", 30.0);
        close(&v, "/peak/peel_tension/value", 30.0);
        close(&v, "/peak/peel_tension/position/0", 8.0);
        assert_eq!(v["peel_present"], true);
        assert_eq!(v["peel_to_shear_ratio"], Value::Null);
        close(&v, "/interaction/utilisation", 0.75);
        close(&v, "/interaction/position/0", 8.0);
        assert_eq!(v["governing"], "tension");
    }

    #[test]
    fn all_dimensions_round_trip_between_mm_and_si() {
        use Quantity::*;
        let mut s = block(true);
        // Oblique off-centre slot so both shear components, both bending
        // components, torque and all three position coordinates are exercised.
        let p = json!({"center":[1,-1,2],"normal":[1,2,4],"diameter":2,"slot_length":6,"length_axis":[2,1,-1],
            "allowable_shear":13,"allowable_tension":17,"allowable_equivalent":31});
        let mm = s.execute(WELD_FAYING.id, &p).unwrap();
        let typed = s.params_with_units(WELD_FAYING.id, &p);
        let display = s.units().clone();
        s.default_units = DisplaySystem::new(Preset::MKgS);
        let si = s.execute(WELD_FAYING.id, &typed).unwrap();
        assert_eq!(mm["units"]["section_modulus"], "mm³");
        assert_eq!(si["units"]["section_modulus"], "m³");
        assert_eq!(mm["units"]["second_moment_of_area"], "mm⁴");
        assert_eq!(si["units"]["second_moment_of_area"], "m⁴");
        // Also use a preset whose force differs from N to catch missing force conversions.
        s.default_units = DisplaySystem::new(Preset::InLbfS);
        let inch = s.execute(WELD_FAYING.id, &typed).unwrap();
        let check = |path: &str, q| {
            let x = mm.pointer(path).unwrap().as_f64().unwrap();
            let y = display.to_si(q, x).unwrap();
            close(&si, path, y);
            close(&inch, path, s.units().express(q, y).unwrap());
            close(&mm, path, display.express(q, si.pointer(path).unwrap().as_f64().unwrap()).unwrap());
        };
        for (q, keys) in [
            (Length, &["diameter", "slot_length"][..]),
            (Area, &["area"]),
            (SecondMomentOfArea, &["i_uu", "i_vv", "j_polar"]),
            (SectionModulus, &["z_u", "z_v"]),
            (Force, &["shear_force_u", "shear_force_v", "shear_force", "normal_force"]),
            (Moment, &["bending_moment_u", "bending_moment_v", "bending_moment", "torque"]),
        ] {
            for key in keys {
                check(&format!("/{key}"), q);
            }
        }
        for (key, q) in [("center", Length), ("global_force", Force), ("global_moment_center", Moment), ("interaction/position", Length)] {
            for i in 0..3 {
                check(&format!("/{key}/{i}"), q);
            }
        }
        for group in ["mean", "elastic"] {
            for key in mm[group].as_object().unwrap().keys() {
                check(&format!("/{group}/{key}"), Pressure);
            }
        }
        for key in mm["peak"].as_object().unwrap().keys() {
            check(&format!("/peak/{key}/value"), Pressure);
            for i in 0..3 {
                check(&format!("/peak/{key}/position/{i}"), Length);
            }
        }
        for key in ["shear", "tension", "equivalent"] {
            check(&format!("/checks/{key}/allowable"), Pressure);
            assert_eq!(mm["checks"][key]["utilisation"], si["checks"][key]["utilisation"]);
        }
        for key in ["u_axis", "v_axis", "normal", "peel_to_shear_ratio", "governing"] {
            assert_eq!(mm[key], si[key]);
        }
        for key in ["utilisation", "safety_factor"] {
            assert_eq!(mm["interaction"][key], si["interaction"][key]);
        }
    }

    #[test]
    fn implicit_step_skips_modes_and_stale_stresses_are_refused() {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.execute("solve.static", &json!({"step":"Bend"})).unwrap();
        s.execute("solve.frequency", &json!({"step":"Modes"})).unwrap();
        s.execute("results.modes", &json!({"step":"Modes","mode":1})).unwrap();
        let mut p = json!({"center":[1.5,0.5,0.5],"normal":[1,0,0],"diameter":0.5});
        let v = s.execute(WELD_FAYING.id, &p).unwrap();
        assert_eq!(v["step"], "Bend");
        assert_eq!(v["governing"], Value::Null);
        p["step"] = json!("Modes");
        assert!(s.execute(WELD_FAYING.id, &p).unwrap_err().to_string().contains("linear static"));
        p["step"] = json!("Bend");
        s.execute("model.material.edit", &json!({"name":"Mat","elastic":{"type":"isotropic","young":1200,"poisson":0.25},"density":1})).unwrap();
        assert!(s.execute(WELD_FAYING.id, &p).unwrap_err().to_string().contains("stale"));
    }

    #[test]
    fn planar_sections_and_incomplete_or_unordered_stresses_are_refused() {
        let p = json!({"center":[1.5,0.5,0.5],"normal":[1,0,0],"diameter":0.5});
        for recipe in [
            include_str!("../../../../tests/oracle/lame-cylinder-axisymmetric/recipe.json"),
            include_str!("../../../../tests/oracle/lame-cylinder-plane-strain/recipe.json"),
        ] {
            let mut s = Session::default();
            s.run_script(&serde_json::from_str(recipe).unwrap()).unwrap();
            let err = s.execute(WELD_FAYING.id, &p).unwrap_err().to_string();
            assert!(err.contains("3D solids"), "{err}");
        }
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.execute("solve.static", &json!({"step":"Bend"})).unwrap();
        for empty in [false, true] {
            let (_, result) = s.results.get_mut("Bend").unwrap();
            let crate::StepResult::Implicit(fieldcraft_solver::StepResult::Static(r)) = std::sync::Arc::make_mut(result) else {
                panic!("expected a static step");
            };
            if empty {
                r.elements.clear();
            } else {
                r.elements.reverse();
            }
            let err = s.execute(WELD_FAYING.id, &p).unwrap_err().to_string();
            assert!(err.contains("missing or unordered element stresses"), "{err}");
        }
    }

    #[test]
    fn hostile_parameters_and_outside_stations_report_errors() {
        let mut s = block(false);
        let before = s.model.clone();
        let p = json!({"center":[0,0,0],"normal":[0,0,1],"diameter":8});
        for (key, bad) in [
            ("normal", json!([0, 0, 0])),
            ("diameter", json!(0)),
            ("slot_length", json!(7)),
            ("slot_length", json!(10)),
            ("points_radial", json!(4)),
            ("points_angular", json!(u64::MAX)),
            ("points_length", json!(2)),
            ("weld_kind", json!("unknown")),
            ("allowable_shear", json!(-1)),
            ("allowable_tension", json!(0)),
            ("allowable_equivalent", json!("NaN")),
        ] {
            let mut input = p.clone();
            input[key] = bad;
            let err = s.execute(WELD_FAYING.id, &input).unwrap_err();
            assert!(matches!(err, EngineError::Param(_) | EngineError::Params(_)), "{key} gave {err}");
        }
        let outside = json!({"center":[12,0,0],"normal":[0,0,1],"diameter":2});
        let err = s.execute(WELD_FAYING.id, &outside).unwrap_err().to_string();
        assert!(err.contains("station 1") && err.contains("12") && err.contains("mm") && err.contains("outside"), "{err}");
        assert_eq!(s.model, before);
    }
}
