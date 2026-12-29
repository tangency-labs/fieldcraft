//! Sample a solid butt weld on its undeformed fused rectangle. Each element
//! supplies its own extrapolated stresses to the common path locator. Section
//! integration and the transverse misalignment factors are in
//! [`fieldcraft_fem::weld_groove`].

use fieldcraft_fem::frame::{add, norm, scale, sub};
use fieldcraft_fem::weld_groove::{self as groove, GrooveAllowables, evaluate_groove, groove_frame};
use fieldcraft_model::units::Quantity;
use serde_json::{Value, json};

use super::path::{current_result, path_index};
use super::results::{Want, step_for};
use super::{opt, xyz};
use crate::requirement::Requirement;
use crate::results::{Kind, shown_all};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session};

pub const WELD_GROOVE: CommandSpec = CommandSpec {
    id: "results.weld.groove",
    label: "Groove Weld",
    params: r#"{"step":"Pull","root_start":[x,y,z],"root_end":[x,y,z],"face_end":[x,y,z],"points_along":11,"points_depth":11,"allowable_membrane":120,"allowable_bending":160,"allowable_shear":80} — assess a solid butt weld in a solved linear static step (step optional). In undeformed coordinates run the straight fused root from root_start to root_end. Pick face_end across the depth from root_start, perpendicular to the root (absolute cosine up to 0.001 is projected out). Use the full plate thickness for CJP and only the fused depth above the unfused root for PJP. Simpson integration uses odd counts along the root (3 to 201) and through depth (5 to 101), both default 11. Increase points_depth to check convergence across element boundaries. Each sample uses its solid element's own extrapolated nodal stresses. On a shared face the lowest-labelled containing element wins. Samples outside solids or in a gap are refused. Tractions and forces are ordered across the joint, through depth, along the root. Reports signed means, forces, bending moment, stations at distances s from root_start, ASME VIII-2 Annex 5-A linearised root and face normals, nonlinear residual peaks and maxima with locations. Positive bending adds tension at the root. Magnification km = 1 + |sigma_b| / |sigma_m| is reported only when the membrane stress |sigma_m| > 1% of (|sigma_m| + |sigma_b|), so km < 100. Otherwise km and km_eff are both null. For general transverse butt welds, km_eff = max(1, km / 1.30) follows the IIW recommendations (Hobbacher 1996, Sec. 3.8.2, Table {3.8}-2). Flat-position shop welds require a lower allowance (IIW-1823-07, Table {3.8}-2). Each optional positive allowable checks its governing station, using absolute membrane normal, extreme absolute linearised surface normal for bending, or resultant membrane shear. No code limits are assumed. Read-only."#,
    form: Some(super::forms::WELD_GROOVE),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::LinearStaticResult],
    run: weld_groove,
};

fn count(p: &Value, key: &str, default: usize, min: usize, max: usize) -> Result<usize> {
    let n = super::mesh::optional_count(p, key, default as u64, min as u64..=max as u64)?;
    if n.is_multiple_of(2) {
        return Err(EngineError::invalid(key, "must be odd for Simpson integration"));
    }
    Ok(n)
}

fn allowable(p: &Value, key: &str) -> Result<Option<f64>> {
    let limit = opt::<f64>(p, key)?;
    if limit.is_some_and(|v| !v.is_finite() || v <= 0.0) {
        return Err(EngineError::invalid(key, "must be a finite positive stress"));
    }
    Ok(limit)
}

/// The path index reports its shared work budget against the path's points.
fn sampling_error(error: EngineError) -> EngineError {
    match error {
        EngineError::Param(problem) if problem.path == "points" => EngineError::param("points_along", problem.kind),
        other => other,
    }
}

fn weld_groove(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let step = step_for(s, p, Want::LinearStaticMesh(WELD_GROOVE.id))?;
    let result = current_result(s, &step)?;
    let Kind::Static(r) = result.kind() else {
        return Err(EngineError::invalid("step", "groove welds require a linear static result"));
    };
    if s.model.sections().values().any(|section| section.kind.extent().is_some()) {
        return Err(EngineError::invalid("step", "groove welds require 3D solids, not 2D or axisymmetric sections"));
    }
    if r.elements.is_empty() || !r.elements.is_sorted_by_key(|e| e.label) {
        return Err(EngineError::invalid("step", format!("step `{step}` needs element stresses in label order. Solve it again")));
    }

    let root_start = xyz(p, "root_start")?;
    let root_end = xyz(p, "root_end")?;
    let face_end = xyz(p, "face_end")?;
    let frame = groove_frame(root_start, root_end, face_end)
        .map_err(|e| EngineError::invalid(if root_start == root_end { "root_end" } else { "face_end" }, e.to_string()))?;
    let along = count(p, "points_along", groove::DEFAULT_POINTS_ALONG, groove::MIN_POINTS_ALONG, groove::MAX_POINTS_ALONG)?;
    let depth = count(p, "points_depth", groove::DEFAULT_POINTS_DEPTH, groove::MIN_POINTS_DEPTH, groove::MAX_POINTS_DEPTH)?;
    let limits = GrooveAllowables {
        membrane: allowable(p, "allowable_membrane")?,
        bending: allowable(p, "allowable_bending")?,
        shear: allowable(p, "allowable_shear")?,
    };
    let index = path_index(s, &step, &result).map_err(sampling_error)?;
    // Use the same minimum resolvable line as results.linearize.
    const MIN_SHARE: f64 = 1e-9; // unit-factors: fraction of the solid bounds diagonal
    let minimum = index.bounds().map_or(0.0, |b| MIN_SHARE * norm(sub(b.max, b.min)));
    for (key, size) in [("root_end", frame.length), ("face_end", frame.depth)] {
        if size < minimum {
            return Err(EngineError::invalid(key, "weld length and depth must each span at least 1e-9 of the solid bounds diagonal"));
        }
    }
    let [normal, through, longitudinal] = frame.axes;
    let mut points = Vec::with_capacity(along * depth);
    for i in 0..along {
        let root = add(root_start, scale(longitudinal, frame.length * (i as f64 / (along - 1) as f64)));
        for j in 0..depth {
            let point = add(root, scale(through, frame.depth * (j as f64 / (depth - 1) as f64)));
            if !point.iter().all(|v| v.is_finite()) {
                return Err(EngineError::invalid("face_end", "the sampling rectangle exceeds the coordinate range"));
            }
            points.push(point);
        }
    }
    // One query for the whole rectangle keeps both locator budgets global.
    let sampled = index
        .tensors(&s.model, &points, |label| {
            r.elements.binary_search_by_key(&label, |e| e.label).ok().and_then(|k| r.elements.get(k)).map(|e| e.nodal.as_slice())
        })
        .map_err(sampling_error)?;
    let mut stresses = Vec::with_capacity(points.len());
    for (k, (point, sample)) in points.into_iter().zip(sampled).enumerate() {
        let Some((_, stress)) = sample else {
            let (i, j) = (k / depth, k % depth);
            let key = if j > 0 {
                "face_end"
            } else if i > 0 {
                "root_end"
            } else {
                "root_start"
            };
            let [x, y, z] = shown_all(Quantity::Length, point, s.units());
            let unit = s.units().symbol(Quantity::Length);
            return Err(EngineError::invalid(
                key,
                format!("station {i}, depth sample {j} at [{x}, {y}, {z}] {unit} is outside the stressed solids or in a gap"),
            ));
        };
        stresses.push(stress);
    }
    let out = evaluate_groove(frame, along, depth, &stresses, limits).map_err(|e| EngineError::invalid("step", e.to_string()))?;
    Ok(json!({
        "step": step, "root_start": root_start, "root_end": root_end, "face_end": face_end,
        "points_along": along, "points_depth": depth,
        "length": frame.length, "depth": frame.depth, "area": frame.area,
        "frame": {"n_perp": normal, "t_perp": through, "l_axis": longitudinal},
        "mean_membrane": out.mean_membrane, "mean_bending_normal": out.mean_bending_normal,
        "forces": out.forces, "resultant_force": out.resultant_force, "bending_moment": out.bending_moment,
        "peak": out.peak, "checks": out.checks, "stations": out.stations,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    const ID: &str = WELD_GROOVE.id;

    enum Joint {
        Cjp { traction: i32, poisson: f64, width: usize },
        Pjp,
    }

    // With ν = 0 the fixed end admits the exact quadratic displacement field.
    const TENSION_BENDING: Joint = Joint::Cjp { traction: 16, poisson: 0.0, width: 1 };

    fn plate(joint: Joint, nx: usize) -> Session {
        let mut s = Session::default();
        let mut block = |body: &str, x: i32, end: i32, z: i32, divisions: [usize; 3]| {
            let params = json!({
                "body": body, "kind": "hex20", "divisions": divisions, "faces": {"6":"left","4":"right"},
                "corners": [[x,0,z], [end,0,z], [end,12,z], [x,12,z], [x,0,12], [end,0,12], [end,12,12], [x,12,12]]
            });
            s.execute("mesh.block", &params).unwrap();
        };
        let (plates, right, traction, poisson) = if let Joint::Cjp { traction, poisson, width } = joint {
            block("Left", 0, 48, 0, [nx, width, 2]);
            (json!([{"body":"Left"}]), "Left", traction, poisson)
        } else {
            // Only the top half bridges the 6 mm open root. Shared blocks
            // merge their coincident nodes on the upper faces of the slit.
            // Refine along the load and across the width, always keeping
            // the integration plane at the centre of a column of weld elements.
            let (width, weld) = if nx == 4 { (1, 1) } else { (2, 3) };
            block("Left", 0, 21, 0, [nx, width, 2]);
            block("Weld", 21, 27, 6, [weld, width, 1]);
            block("Right", 27, 48, 0, [nx, width, 2]);
            (json!([{"body":"Left"},{"body":"Right"}]), "Right", 10, 0.0)
        };
        s.run_script(&json!([
            {"command":"model.set.create","params":{"name":"plates","geometry":plates}},
            {"command":"model.set.create","params":{"name":"held","geometry":[{"body":"Left","face":"left"}]}},
            {"command":"model.set.create","params":{"name":"end","geometry":[{"body":right,"face":"right"}]}},
            {"command":"model.material.create","params":{"name":"Mat","elastic":{"type":"isotropic","young":210000,"poisson":poisson}}},
            {"command":"model.section.create","params":{"name":"plate","set":"plates","material":"Mat","kind":{"type":"solid"}}},
            {"command":"model.boundary_condition.create","params":{"name":"fix","type":"fixed","target":{"set":"held"}}},
            {"command":"model.load.create","params":{"name":"pull","type":"traction","set":"end","vector":[traction,0,0]}}
        ]))
        .unwrap();
        let loads = if matches!(joint, Joint::Pjp) {
            s.run_script(&json!([
                {"command":"model.set.create","params":{"name":"ligament","geometry":[{"body":"Weld"}]}},
                {"command":"model.section.create","params":{"name":"fused","set":"ligament","material":"Mat","kind":{"type":"solid"},"formulation":{"integration":"reduced"}}}
            ])).unwrap();
            json!(["pull"])
        } else {
            // A linear counter-pressure z MPa gives σxx = traction − z MPa (z in mm).
            s.execute(
                "model.load.create",
                &json!({"name":"gradient","type":"hydrostatic_pressure","set":"end","density":1,"gravity":1,"up":[0,0,-1],"level":0}),
            )
            .unwrap();
            json!(["pull", "gradient"])
        };
        s.execute("model.step.create", &json!({"name":"Pull","procedure":{"type":"static"},"boundary_conditions":["fix"],"loads":loads})).unwrap();
        s.execute("solve.static", &json!({"step":"Pull"})).unwrap();
        s
    }

    fn section(z: i32) -> Value {
        json!({"root_start":[24,12,z],"root_end":[24,0,z],"face_end":[24,12,12]})
    }

    fn near(v: &Value, path: &str, expected: f64) {
        let actual = v.pointer(path).and_then(Value::as_f64).unwrap_or_else(|| panic!("missing {path} in {v}"));
        assert!((actual - expected).abs() < 1e-8 * expected.abs().max(1.0), "{path}: {actual} vs {expected}");
    }

    #[test]
    fn cjp_tension_and_bending_and_a_projected_face_pick() {
        let mut s = plate(TENSION_BENDING, 8);
        let before = (s.journal.len(), s.revision());
        let mut p = section(0);
        p["allowable_membrane"] = json!(20);
        p["allowable_bending"] = json!(12);
        for y in [12.0, 11.99] {
            p["face_end"] = json!([24, y, 12]);
            let v = s.execute(ID, &p).unwrap();
            assert_eq!(v["step"], "Pull");
            assert_eq!(v["points_along"], 11);
            assert_eq!(v["points_depth"], 11);
            near(&v, "/depth", 12.0);
            near(&v, "/area", 144.0);
            near(&v, "/mean_membrane/0", 10.0);
            near(&v, "/mean_bending_normal", 6.0);
            near(&v, "/forces/0", 1440.0);
            near(&v, "/bending_moment", 1728.0);
            near(&v, "/peak/magnification_km", 1.6);
            near(&v, "/peak/magnification_km_eff", 1.6 / 1.30);
            near(&v, "/stations/5/root_normal", 16.0);
            near(&v, "/stations/5/face_normal", 4.0);
            near(&v, "/checks/membrane/utilisation", 0.5);
            near(&v, "/checks/bending/safety_factor", 0.75);
            assert!(v["checks"]["shear"].is_null());
        }
        assert_eq!(before, (s.journal.len(), s.revision()));
    }

    #[test]
    fn cjp_pure_bending_with_poisson_coupling_has_no_magnification() {
        // The end traction 6 − z MPa has zero resultant over the 12 mm depth.
        let mut s = plate(Joint::Cjp { traction: 6, poisson: 0.3, width: 2 }, 8);
        let v = s.execute(ID, &section(0)).unwrap();
        let stations = v["stations"].as_array().unwrap();
        assert_eq!(stations.len(), 11);
        for row in stations {
            assert!(row["root_normal"].as_f64().unwrap() > 0.0);
            assert!(row["face_normal"].as_f64().unwrap() < 0.0);
            assert_eq!(row.get("km"), Some(&Value::Null));
            assert_eq!(row.get("km_eff"), Some(&Value::Null));
        }
        for key in ["magnification_km", "magnification_km_eff", "magnification_km_s"] {
            assert_eq!(v["peak"].get(key), Some(&Value::Null), "{key}");
        }
    }

    #[test]
    fn pjp_open_root_doubles_membrane_and_bends_toward_the_root() {
        for nx in [4, 8] {
            let mut s = plate(Joint::Pjp, nx);
            let err = s.execute(ID, &section(0)).unwrap_err().to_string();
            assert!(err.contains("gap") && err.contains("root_start"), "{err}");
            let v = s.execute(ID, &section(6)).unwrap();
            near(&v, "/depth", 6.0);
            near(&v, "/forces/0", 1440.0);
            near(&v, "/mean_membrane/0", 20.0);
            // The free-end force acts 3 mm below the ligament centroid.
            near(&v, "/bending_moment", 4320.0);
            near(&v, "/mean_bending_normal", 60.0);
            near(&v, "/stations/5/root_normal", 80.0);
            near(&v, "/peak/magnification_km", 4.0);
        }
    }

    #[test]
    fn display_units_cover_the_section_stations_peaks_and_allowables() {
        use fieldcraft_model::units::Quantity::{Area, Force, Length, Moment, Pressure};
        let mut s = plate(TENSION_BENDING, 4);
        let mut p = section(0);
        p["step"] = json!("Pull");
        p["allowable_membrane"] = json!(20);
        p["allowable_bending"] = json!(32);
        p["allowable_shear"] = json!(50);
        let mm = s.execute(ID, &p).unwrap();
        assert_eq!(mm["units"]["pressure"], "MPa");
        let display = s.units().clone();
        let input = crate::units::convert_params(crate::cmd::forms::WELD_GROOVE, &p, &display, crate::units::si()).unwrap();
        s.execute("model.units", &json!({"system":"m-kg-s-N-Pa"})).unwrap();
        let si = s.execute(ID, &input).unwrap();
        assert_eq!(si["units"]["pressure"], "Pa");
        for (q, paths) in [
            (Length, &["/root_start/0", "/root_end/0", "/face_end/2", "/length", "/depth", "/stations/10/s", "/peak/magnification_km_s"][..]),
            (Area, &["/area"][..]),
            (Force, &["/forces/0", "/resultant_force"][..]),
            (Moment, &["/bending_moment"][..]),
            (
                Pressure,
                &[
                    "/mean_membrane/0",
                    "/mean_bending_normal",
                    "/stations/3/membrane/0",
                    "/stations/0/bending_normal",
                    "/stations/5/root_normal",
                    "/stations/9/face_normal",
                    "/peak/membrane_normal_abs",
                    "/peak/surface_normal_abs",
                    "/checks/membrane/allowable",
                    "/checks/bending/stress",
                    "/checks/shear/allowable",
                ][..],
            ),
        ] {
            for path in paths {
                let expected = display.to_si(q, mm.pointer(path).unwrap().as_f64().unwrap()).unwrap();
                near(&si, path, expected);
            }
        }
        near(&si, "/checks/bending/utilisation", 0.5);
        near(&si, "/peak/magnification_km", 1.6);
    }

    #[test]
    fn invalid_geometry_counts_limits_and_stale_results_are_refused() {
        let mut s = plate(TENSION_BENDING, 4);
        let before = (s.journal.len(), s.revision());
        for (key, value) in [
            ("points_along", json!(usize::MAX)),
            ("points_along", json!(4)),
            ("points_depth", json!(3)),
            ("points_depth", json!(6)),
            ("points_depth", json!(103)),
            ("points_depth", json!(5.5)),
            ("root_end", json!([24, 12, 0])),
            ("root_start", json!([24, 13])),
            ("face_end", json!([24, 12, 13])),
            ("face_end", json!([24, 10, 12])),
            ("face_end", json!([24, 12, 1e-15])),
            ("allowable_membrane", json!(-1)),
            ("allowable_bending", json!(0)),
            ("allowable_shear", json!("1 mm")),
        ] {
            let mut p = section(0);
            p[key] = value;
            let err = s.execute(ID, &p).unwrap_err();
            assert!(matches!(&err, EngineError::Param(problem) if problem.path == key), "{p}: {err}");
        }
        assert_eq!(before, (s.journal.len(), s.revision()));
        let err = sampling_error(EngineError::invalid("points", "work budget"));
        assert!(matches!(err, EngineError::Param(problem) if problem.path == "points_along"));
        s.execute("model.material.edit", &json!({"name":"Mat","elastic":{"type":"isotropic","young":200000,"poisson":0}})).unwrap();
        assert!(s.execute(ID, &section(0)).unwrap_err().to_string().contains("stale"));
    }

    #[test]
    fn only_linear_static_solid_results_apply() {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.execute("solve.frequency", &json!({"step":"Modes"})).unwrap();
        assert!(s.execute(ID, &section(0)).unwrap_err().to_string().contains("no linear static stresses"));
        s.execute("solve.static", &json!({"step":"Bend"})).unwrap();
        let mut p = json!({"root_start":[5,0,0],"root_end":[5,1,0],"face_end":[5,0,1]});
        s.execute("results.modes", &json!({"step":"Modes","mode":1})).unwrap();
        assert_eq!(s.execute(ID, &p).unwrap()["step"], "Bend");
        p["step"] = json!("Modes");
        assert!(s.execute(ID, &p).unwrap_err().to_string().contains("linear static"));
        s.execute(
            "model.step.create",
            &json!({"name":"NL","procedure":{"type":"nonlinear_static","initial_increment":0.5},"boundary_conditions":["clamp"],"loads":["push"]}),
        )
        .unwrap();
        s.execute("solve.nonlinear", &json!({"step":"NL"})).unwrap();
        p["step"] = json!("NL");
        assert!(s.execute(ID, &p).unwrap_err().to_string().contains("linear static"));
    }
}
