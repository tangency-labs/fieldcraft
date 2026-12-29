//! Integrate a solved solid stress field over a straight fillet weld's throat.
//! See [fieldcraft_fem::weld_throat] for the section geometry and stress measures.

use fieldcraft_fem::frame::{Vec3, add, scale};
use fieldcraft_fem::weld_throat::{
    DEFAULT_POINTS_ALONG, DEFAULT_POINTS_THROAT, MAX_POINTS_ALONG, MAX_POINTS_THROAT, MIN_POINTS_ALONG, MIN_POINTS_THROAT, ThroatAllowables,
    evaluate_throat, throat_frame,
};
use fieldcraft_model::units::Quantity;
use serde_json::{Value, json};

use super::mesh::optional_count;
use super::path::{current_result, path_index, solid_stresses};
use super::results::{Want, step_for};
use super::{opt, xyz};
use crate::requirement::Requirement;
use crate::results::shown_all;
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const WELD_THROAT: CommandSpec = CommandSpec {
    id: "results.weld.throat",
    label: "Weld Throat",
    params: r#"{"step":"Pull","root_start":[0,0,0],"root_end":[0,0,16],"throat_end":[4,4,0],"points_along":11,"points_throat":7,"allowable_shear":90,"allowable_equivalent":140,"allowable_normal":80} — assess a straight fillet weld in a solved linear static solid mesh. Give the root endpoints and the point across the throat from root_start in undeformed coordinates. The throat direction must be perpendicular to the root (absolute cosine at most 0.001). The cut uses the perpendicular projection of throat_end. The normal is the throat direction crossed with the root direction. Simpson integration uses each containing element's own extrapolated nodal stresses at equally spaced stations including both ends. On shared faces the lowest-labelled containing element supplies the stress, so a root sample may read an adjoining plate instead of the weld bead. Counts must be odd (along 3 to 201, default 11, across 3 to 101, default 7). A station outside the solids or in a gap is refused. Returns signed mean tractions, integrated forces, resultant shear (magnitude of the mean traction), EN 1993-1-8 §4.5.3.2 directional equivalent, station means and peaks with distances along the root. Step and all three positive stress limits are optional. Each check uses the governing station along the root. From the through-throat mean at each station, it takes the peak resultant shear (EN 1993-1-8 §4.5.3.3), directional equivalent or absolute normal stress for the corresponding limit. Safety factor is null at zero peak stress."#,
    form: Some(super::forms::RESULTS_WELD_THROAT),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::LinearStaticResult],
    run: weld_throat,
};

fn count(p: &Value, key: &str, default: usize, min: usize, max: usize) -> Result<usize> {
    let n = optional_count(p, key, default as u64, min as u64..=max as u64)?;
    if n.is_multiple_of(2) {
        return Err(EngineError::invalid(key, "must be odd for Simpson integration"));
    }
    Ok(n)
}

fn traction([sigma_perp, tau_perp, tau_parallel]: Vec3) -> Value {
    json!({"sigma_perp": sigma_perp, "tau_perp": tau_perp, "tau_parallel": tau_parallel})
}

fn weld_throat(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let step = step_for(s, p, Want::Mesh("results.weld.throat"))?;
    let result = current_result(s, &step)?;
    let nodal = solid_stresses(s, &step, &result, "weld throat assessment")?;
    let root_start = xyz(p, "root_start")?;
    let root_end = xyz(p, "root_end")?;
    let throat_end = xyz(p, "throat_end")?;
    let frame = throat_frame(root_start, root_end, throat_end)
        .map_err(|e| EngineError::invalid(if root_start == root_end { "root_end" } else { "throat_end" }, e.to_string()))?;
    let along = count(p, "points_along", DEFAULT_POINTS_ALONG, MIN_POINTS_ALONG, MAX_POINTS_ALONG)?;
    let across = count(p, "points_throat", DEFAULT_POINTS_THROAT, MIN_POINTS_THROAT, MAX_POINTS_THROAT)?;
    let allowable = |key| {
        let limit = opt::<f64>(p, key)?;
        if limit.is_some_and(|x| x <= 0.0 || !x.is_finite()) {
            return Err(EngineError::param(key, crate::schema::ProblemKind::NotPositive));
        }
        Ok(limit)
    };
    let allowables = ThroatAllowables {
        shear: allowable("allowable_shear")?,
        equivalent: allowable("allowable_equivalent")?,
        normal: allowable("allowable_normal")?,
    };

    // Use the polished frame for both sampling and stress resolution. A single query
    // charges every station to the same path search budget.
    let [normal, transverse, parallel] = frame.axes;
    let mut grid = Vec::with_capacity(along * across);
    for i in 0..along {
        let root = add(root_start, scale(parallel, frame.length * (i as f64 / (along - 1) as f64)));
        for j in 0..across {
            let point = add(root, scale(transverse, frame.throat * (j as f64 / (across - 1) as f64)));
            if !point.iter().all(|x| x.is_finite()) {
                return Err(EngineError::invalid("throat_end", format!("station ({i}, {j}) has non-finite coordinates")));
            }
            grid.push(point);
        }
    }
    let sampled = path_index(s, &step, &result).and_then(|index| index.tensors(&s.model, &grid, nodal)).map_err(|mut error| {
        if let EngineError::Param(problem) = &mut error
            && problem.path == "points"
        {
            problem.path = "points_along".into();
        }
        error
    })?;
    let mut samples = Vec::with_capacity(grid.len());
    for (k, (point, sample)) in grid.into_iter().zip(sampled).enumerate() {
        let Some((_, stress)) = sample else {
            let [x, y, z] = shown_all(Quantity::Length, point, s.units());
            let unit = s.units().symbol(Quantity::Length);
            let (i, j) = (k / across, k % across);
            return Err(EngineError::invalid(
                if j != 0 {
                    "throat_end"
                } else if i != 0 {
                    "root_end"
                } else {
                    "root_start"
                },
                format!("station ({i}, {j}) at [{x}, {y}, {z}] {unit} is outside the solid elements or in a gap in the stress field"),
            ));
        };
        samples.push(stress);
    }
    let out = evaluate_throat(&frame, along, across, &samples, allowables).map_err(|e| EngineError::Params(e.to_string()))?;
    let [force_normal, shear_transverse, shear_parallel] = out.forces;
    let stations = out
        .stations
        .iter()
        .map(|station| {
            json!({
                "s": station.s,
                "mean": traction(station.mean),
                "resultant_shear": station.resultant_shear,
                "directional_equivalent": station.directional_equivalent,
            })
        })
        .collect::<Vec<_>>();
    Ok(json!({
        "step": step,
        "root_start": root_start,
        "root_end": root_end,
        "throat_end": throat_end,
        "points_along": along,
        "points_throat": across,
        "frame": {"n_perp": normal, "t_perp": transverse, "l_axis": parallel},
        "length": frame.length,
        "throat": frame.throat,
        "area": frame.area,
        "mean": traction(out.mean),
        "forces": {
            "normal": force_normal,
            "shear_transverse": shear_transverse,
            "shear_parallel": shear_parallel,
            "resultant": out.resultant_force,
        },
        "resultant_shear": out.resultant_shear,
        "directional_equivalent": out.directional_equivalent,
        "peak_resultant_shear": out.peak.resultant_shear,
        "peak_resultant_shear_s": out.peak.resultant_shear_s,
        "peak_directional_equivalent": out.peak.directional_equivalent,
        "peak_directional_equivalent_s": out.peak.directional_equivalent_s,
        "peak_normal_abs": out.peak.normal_abs,
        "peak_normal_abs_s": out.peak.normal_abs_s,
        "stations": stations,
        "checks": out.checks,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::SQRT_2;

    const ID: &str = WELD_THROAT.id;

    fn throat() -> Value {
        json!({"root_start": [0,0,0], "root_end": [0,0,16], "throat_end": [4,4,0]})
    }

    // The diagonal of a 4 × 4 mm patch is the throat of an 8 mm equal-leg weld.
    // Four cubes along Z. Both load cases admit an exactly affine displacement.
    fn block(parallel: bool) -> Session {
        let mut s = Session { limits: crate::Limits { threads: 1, max_hex_elements: 4, ..crate::Limits::default() }, ..Session::default() };
        s.execute(
            "mesh.block",
            &json!({
                "body":"Patch", "kind":"hex20", "divisions":[1,1,4],
                "corners":[[0,0,0],[4,0,0],[4,4,0],[0,4,0],[0,0,16],[4,0,16],[4,4,16],[0,4,16]],
                "faces":{"1":"base","2":"top","3":"y0","4":"x1","5":"y1","6":"x0"}
            }),
        )
        .unwrap();
        for face in ["base", "top", "x0", "x1", "y0", "y1"] {
            s.execute("model.set.create", &json!({"name":face,"geometry":[{"body":"Patch","face":face}]})).unwrap();
        }
        s.execute("model.set.create", &json!({"name":"all","geometry":[{"body":"Patch"}]})).unwrap();
        s.execute("model.material.create", &json!({"name":"Mat","elastic":{"type":"isotropic","young":200000,"poisson":0}})).unwrap();
        s.execute("model.section.create", &json!({"name":"Solid","set":"all","material":"Mat","kind":{"type":"solid"}})).unwrap();
        let fixed = if parallel { "base" } else { "x0" };
        s.execute("model.boundary_condition.create", &json!({"name":"Clamp","type":"fixed","target":{"set":fixed}})).unwrap();
        let mut loads = Vec::new();
        if parallel {
            // σxz = 50, σyz = −50 MPa. Include the complementary shear on the top.
            for (face, vector) in [("x0", [0, 0, -50]), ("x1", [0, 0, 50]), ("y0", [0, 0, 50]), ("y1", [0, 0, -50]), ("top", [50, -50, 0])] {
                s.execute("model.load.create", &json!({"name":face,"type":"traction","set":face,"vector":vector})).unwrap();
                loads.push(face);
            }
        } else {
            // With ν = 0, clamping x0 leaves the uniform uniaxial field undisturbed.
            s.execute("model.load.create", &json!({"name":"Pull","type":"force","target":{"set":"x1"},"vector":[6400,0,0]})).unwrap();
            loads.push("Pull");
        }
        s.execute("model.step.create", &json!({"name":"Load","procedure":{"type":"static"},"boundary_conditions":["Clamp"],"loads":loads})).unwrap();
        s.execute("solve.static", &json!({"step":"Load"})).unwrap();
        s
    }

    fn near(reply: &Value, pointer: &str, expected: f64) {
        let got = reply.pointer(pointer).and_then(Value::as_f64).unwrap_or_else(|| panic!("missing {pointer} in {reply}"));
        assert!((got - expected).abs() <= 1e-10 * expected.abs().max(1.0), "{pointer}: {got} vs {expected}");
    }

    #[test]
    fn transverse_pull_recovers_the_force_and_both_components_without_an_edit() {
        let mut s = block(false);
        let before = (s.revision(), s.journal.len());
        let reply = s.execute(ID, &throat()).unwrap();
        assert_eq!(before, (s.revision(), s.journal.len()));
        assert_eq!(reply["step"], "Load");
        assert_eq!(reply["points_along"], 11);
        assert_eq!(reply["points_throat"], 7);
        assert_eq!(reply["stations"].as_array().unwrap().len(), 11);
        assert_eq!(reply["checks"], json!({}));
        near(&reply, "/throat", 8.0 / SQRT_2);
        near(&reply, "/area", 64.0 * SQRT_2);
        near(&reply, "/forces/resultant", 6400.0);
        near(&reply, "/forces/normal", 6400.0 / SQRT_2);
        near(&reply, "/forces/shear_transverse", 6400.0 / SQRT_2);
        near(&reply, "/mean/sigma_perp", 50.0);
        near(&reply, "/mean/tau_perp", 50.0);
        near(&reply, "/mean/tau_parallel", 0.0);
        near(&reply, "/resultant_shear", SQRT_2 * 50.0);
        near(&reply, "/directional_equivalent", 100.0);
        near(&reply, "/peak_directional_equivalent", 100.0);
        near(&reply, "/peak_normal_abs", 50.0);
    }

    #[test]
    fn an_oblique_endpoint_on_the_weld_face_keeps_the_projected_cut_inside() {
        let mut s = block(false);
        let mut p = throat();
        // A 0.004 mm shift along the root is within tolerance. The slanted
        // length would put the last sample beyond both the x and y faces.
        p["throat_end"] = json!([4, 4, 0.004]);
        let reply = s.execute(ID, &p).unwrap();
        near(&reply, "/throat", 4.0 * SQRT_2);
        near(&reply, "/area", 64.0 * SQRT_2);
        near(&reply, "/forces/resultant", 6400.0);
    }

    #[test]
    fn longitudinal_shear_recovers_the_force_parallel_to_the_root() {
        let mut s = block(true);
        let mut p = throat();
        p["step"] = json!("Load");
        p["points_along"] = json!(9);
        p["points_throat"] = json!(3);
        p["allowable_shear"] = json!("100 MPa");
        let reply = s.execute(ID, &p).unwrap();
        near(&reply, "/forces/resultant", 6400.0);
        near(&reply, "/forces/shear_parallel", 6400.0);
        near(&reply, "/mean/sigma_perp", 0.0);
        near(&reply, "/mean/tau_perp", 0.0);
        near(&reply, "/mean/tau_parallel", SQRT_2 * 50.0);
        near(&reply, "/resultant_shear", SQRT_2 * 50.0);
        near(&reply, "/peak_resultant_shear", SQRT_2 * 50.0);
        near(&reply, "/directional_equivalent", 6.0_f64.sqrt() * 50.0);
        near(&reply, "/stations/8/s", 16.0);
        near(&reply, "/checks/shear/safety_factor", SQRT_2);
        assert_eq!(reply["checks"].as_object().unwrap().len(), 1);
    }

    #[test]
    fn inputs_station_values_forces_and_limits_follow_display_units() {
        let mut s = block(false);
        let mut p = throat();
        p["allowable_normal"] = json!(100);
        p["allowable_equivalent"] = json!(125);
        let mm = s.execute(ID, &p).unwrap();
        near(&mm, "/checks/normal/utilisation", 0.5);
        near(&mm, "/checks/equivalent/safety_factor", 1.25);
        assert_eq!(mm["units"]["pressure"], "MPa");
        assert_eq!(mm["units"]["length"], "mm");
        let input = s.units().clone();
        s.execute("model.units", &json!({"system":"m-kg-s-N-Pa"})).unwrap();
        let si = s
            .execute(
                ID,
                &json!({
                    "root_start":[0,0,0],"root_end":[0,0,0.016],"throat_end":[0.004,0.004,0],
                    "allowable_normal":100000000,"allowable_equivalent":"125 MPa"
                }),
            )
            .unwrap();
        assert_eq!(si["units"]["pressure"], "Pa");
        assert_eq!(si["units"]["length"], "m");
        assert_eq!(si["frame"], mm["frame"]);
        for (q, paths) in [
            (
                Quantity::Length,
                &[
                    "/length",
                    "/throat",
                    "/root_end/2",
                    "/throat_end/1",
                    "/stations/5/s",
                    "/peak_resultant_shear_s",
                    "/peak_directional_equivalent_s",
                    "/peak_normal_abs_s",
                ][..],
            ),
            (Quantity::Area, &["/area"]),
            (
                Quantity::Pressure,
                &[
                    "/mean/sigma_perp",
                    "/resultant_shear",
                    "/directional_equivalent",
                    "/stations/5/mean/tau_perp",
                    "/stations/5/resultant_shear",
                    "/stations/5/directional_equivalent",
                    "/peak_resultant_shear",
                    "/peak_directional_equivalent",
                    "/peak_normal_abs",
                    "/checks/normal/allowable",
                    "/checks/equivalent/allowable",
                ],
            ),
        ] {
            for &path in paths {
                near(&si, path, input.to_si(q, mm.pointer(path).unwrap().as_f64().unwrap()).unwrap());
            }
        }
        near(&si, "/checks/equivalent/utilisation", 0.8);
        near(&si, "/checks/normal/safety_factor", 2.0);
        s.execute("model.units", &json!({"system":"mm-kg-ms-kN-GPa"})).unwrap();
        let kn = s.execute(ID, &throat()).unwrap();
        assert_eq!(kn["units"]["force"], "kN");
        near(&kn, "/forces/resultant", 6.4);
        near(&kn, "/mean/sigma_perp", 0.05);
    }

    fn refuse(s: &mut Session, changes: Value, reason: &str) {
        let before = (s.revision(), s.journal.len());
        let mut p = throat();
        for (key, value) in changes.as_object().unwrap() {
            p[key] = value.clone();
        }
        let err = s.execute(ID, &p).unwrap_err();
        assert!(!matches!(err, EngineError::Internal { .. }) && err.to_string().contains(reason), "{p}: {err}");
        assert_eq!(before, (s.revision(), s.journal.len()));
    }

    #[test]
    fn bad_geometry_counts_allowables_and_stale_results_are_refused() {
        let mut s = block(false);
        refuse(&mut s, json!({"root_end":[0,0,0]}), "coincide");
        refuse(&mut s, json!({"throat_end":[0,0,0]}), "coincide");
        refuse(&mut s, json!({"throat_end":[4,4,1]}), "perpendicular");
        refuse(&mut s, json!({"points_along":4}), "odd");
        refuse(&mut s, json!({"points_throat":8}), "odd");
        refuse(&mut s, json!({"points_along":u64::MAX}), "3..=201");
        refuse(&mut s, json!({"points_throat":103}), "3..=101");
        refuse(&mut s, json!({"points_throat":2.5}), "3..=101");
        refuse(&mut s, json!({"allowable_normal":-1}), "allowable_normal");
        refuse(&mut s, json!({"allowable_shear":"NaN"}), "allowable_shear");
        refuse(&mut s, json!({"allowable_equivalent":0}), "allowable_equivalent");
        refuse(&mut s, json!({"allowable_equivalent":null}), "allowable_equivalent");
        refuse(&mut s, json!({"root_end":[0,0,20],"points_along":5}), "station (4, 0) at [0, 0, 20] mm");
        refuse(&mut s, json!({"throat_end":[6,0,0],"points_throat":3}), "station (0, 2) at [6, 0, 0] mm");
        s.execute("model.material.edit", &json!({"name":"Mat","elastic":{"type":"isotropic","young":100000,"poisson":0}})).unwrap();
        refuse(&mut s, json!({"step":"Load"}), "stale");
    }

    #[test]
    fn path_index_errors_name_the_weld_sampling_parameter() {
        let mut s = block(false);
        let mut result = s.result("Load").unwrap().as_ref().clone();
        let crate::StepResult::Implicit(fieldcraft_solver::StepResult::Static(r)) = &mut result else {
            panic!("expected a static patch result");
        };
        // Trigger the index's label check without building a budget-sized mesh.
        r.nodes.swap(0, 1);
        s.store_result(result);
        let error = s.execute(ID, &throat()).unwrap_err();
        assert!(matches!(&error, EngineError::Param(problem) if problem.path == "points_along"), "{error}");
        assert!(error.to_string().contains("strictly increasing"));
    }

    #[test]
    fn a_stress_jump_keeps_the_containing_elements_values() {
        let mut s = block(false);
        // Leave the shared nodal field unchanged. Unload the second element
        // and double and reverse the stress in the last. Faces use the lower label.
        let mut result = s.result("Load").unwrap().as_ref().clone();
        let crate::StepResult::Implicit(fieldcraft_solver::StepResult::Static(r)) = &mut result else {
            panic!("expected a static patch result");
        };
        r.elements[1].nodal.fill([0.0; 6]);
        for stress in &mut r.elements[3].nodal {
            *stress = stress.map(|x| -2.0 * x);
        }
        s.store_result(result);
        let mut p = throat();
        p["points_along"] = json!(9);
        p["allowable_normal"] = json!(100);
        let reply = s.execute(ID, &p).unwrap();
        near(&reply, "/stations/2/mean/sigma_perp", 50.0);
        near(&reply, "/stations/3/mean/sigma_perp", 0.0);
        near(&reply, "/stations/4/mean/sigma_perp", 0.0);
        near(&reply, "/stations/5/mean/sigma_perp", 50.0);
        // With only the element boundaries sampled, just the last station
        // lies in the compressive element. Its distance is in display units.
        p["points_along"] = json!(5);
        let end = s.execute(ID, &p).unwrap();
        near(&end, "/stations/4/mean/sigma_perp", -100.0);
        near(&end, "/peak_normal_abs", 100.0);
        near(&end, "/peak_normal_abs_s", 16.0);
        near(&end, "/checks/normal/utilisation", 1.0);
        let zero = s
            .execute(
                ID,
                &json!({
                    "root_start":[0,0,5], "root_end":[0,0,7], "throat_end":[4,4,5], "allowable_shear":100
                }),
            )
            .unwrap();
        near(&zero, "/checks/shear/utilisation", 0.0);
        assert_eq!(zero.pointer("/checks/shear/safety_factor"), Some(&Value::Null));
    }

    #[test]
    fn a_missing_interior_layer_reports_the_first_station_in_the_gap() {
        let mut s = block(false);
        let result = s.result("Load").unwrap().as_ref().clone();
        s.execute("mesh.element.remove", &json!({"label":2})).unwrap();
        s.store_result(result);
        refuse(&mut s, json!({"points_along":9}), "station (3, 0) at [0, 0, 6] mm");
    }

    #[test]
    fn refuses_modal_nonlinear_and_planar_results() {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.execute(
            "model.step.create",
            &json!({
                "name":"NL","procedure":{"type":"nonlinear_static","initial_increment":0.5},
                "boundary_conditions":["clamp"],"loads":["push"]
            }),
        )
        .unwrap();
        s.execute("solve.frequency", &json!({"step":"Modes"})).unwrap();
        refuse(&mut s, json!({"step":"Modes"}), "no linear static stresses");
        s.execute("solve.static", &json!({"step":"Bend"})).unwrap();
        refuse(&mut s, json!({"step":"Modes"}), "not a linear static step");
        s.execute("solve.nonlinear", &json!({"step":"NL"})).unwrap();
        refuse(&mut s, json!({"step":"NL"}), "nonlinear static steps");
        for (recipe, expected) in [
            (include_str!("../../../../tests/oracle/lame-cylinder-axisymmetric/recipe.json"), "axisymmetric"),
            (include_str!("../../../../tests/oracle/lame-cylinder-plane-strain/recipe.json"), "2D plane"),
        ] {
            let mut s = Session::default();
            s.run_script(&serde_json::from_str(recipe).unwrap()).unwrap();
            refuse(&mut s, json!({}), expected);
        }
    }
}
