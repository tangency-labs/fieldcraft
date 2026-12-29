//! A single solid stress query for the fused ligament and all reinforcing
//! throats. [fieldcraft_fem::weld_compound] owns the section mechanics.

use fieldcraft_fem::frame::{norm, sub};
use fieldcraft_fem::weld_compound::{self as weld, CompoundAllowables, Fillet, Section};
use fieldcraft_model::units::Quantity;
use serde_json::{Value, json};

use super::path::{current_result, path_index};
use super::results::{Want, step_for};
use super::{name, opt, xyz};
use crate::requirement::Requirement;
use crate::results::{Kind, shown_all};
use crate::{CommandKind, CommandSpec, EngineError, Result, Session, schema};

pub const WELD_COMPOUND: CommandSpec = CommandSpec {
    id: "results.weld.compound",
    label: "Compound Weld",
    params: r#"{"step":"Pull","groove":{"root_start":[0,10,0],"root_end":[0,0,0],"face_end":[0,10,6],"points_along":11,"points_depth":11},"fillets":[{"name":"Back","root_start":[0,0,0],"root_end":[0,10,0],"throat_end":[3,0,-3],"points_along":11,"points_throat":7}],"allowables":{"groove_membrane":120,"groove_bending":160,"groove_shear":80,"fillet_shear":80,"fillet_equivalent":140,"fillet_normal":100}} — assess one fused groove and one to four uniquely named fillets in a solved linear static solid step (step optional). The name groove is reserved in any letter case. In undeformed coordinates pick each straight root and the span from root_start to face_end or throat_end perpendicular to it (absolute cosine up to 0.001 projected out). Include only fused depth for partial penetration. Count each load path once. Orient the roots so span × root points out of the same free body. Local axes and traction components are normal, across, along. Odd Simpson counts are 3 to 201 along each root (default 11), 5 to 101 through depth (11) and 3 to 101 through each throat (7). Increase points_depth to check convergence across element boundaries. Each solid supplies its own extrapolated nodal stresses. On shared faces the lowest-labelled containing element wins, which may be an adjoining plate. A sample in a gap or outside solids is refused. Signed global forces sum to total_force. Each signed force share is the projection of a part's force along the resultant divided by the resultant magnitude. Fillet shares follow input order and sum to fillets_total_force_share. All force shares are null unless the resultant magnitude exceeds 1% of the sum of each cut's area times its peak traction. For the groove use the maximum of √(surface_normal_abs² + shear²) over stations. For each fillet use peak resultant_shear. Stations give distance s from each root start. Positive groove bending adds tension at the root. Report km only when |σm| exceeds 1% of |σm| + |σb| (km < 100), otherwise both factors are null. For general transverse butt welds km_eff = max(1, km / 1.30) follows Hobbacher 1996, Sec. 3.8.2, Table {3.8}-2. Flat-position shop welds have a lower allowance. Each optional positive allowable checks its worst station. Groove bending includes membrane at the extreme linearised surface. Fillet shear uses the entire mean traction, equivalent uses EN 1993-1-8 §4.5.3.2. The highest utilisation governs. Read-only."#,
    form: Some(super::forms::WELD_COMPOUND),
    kind: CommandKind::Session,
    requires: &[Requirement::Result, Requirement::LinearStaticResult],
    run: assess,
};

// The form checks bounds and types before any sampling work. Only odd
// counts admit composite Simpson integration.
fn section(p: &Value, path: &str) -> Result<Section> {
    let (end, points, default) = if path == "groove" {
        ("face_end", "points_depth", weld::DEFAULT_POINTS_DEPTH)
    } else {
        ("throat_end", "points_throat", weld::DEFAULT_POINTS_THROAT)
    };
    let count = |key: &str, default| {
        let n = p.get(key).and_then(Value::as_u64).and_then(|n| usize::try_from(n).ok()).unwrap_or(default);
        if n.is_multiple_of(2) {
            return Err(EngineError::invalid(schema::join(path, key), "must be odd for Simpson integration"));
        }
        Ok(n)
    };
    let start = xyz(p, "root_start")?;
    let root_end = xyz(p, "root_end")?;
    Section::new(start, root_end, xyz(p, end)?, count("points_along", weld::DEFAULT_POINTS_ALONG)?, count(points, default)?)
        .map_err(|e| EngineError::invalid(schema::join(path, if start == root_end { "root_end" } else { end }), e.to_string()))
}

fn sampling_error(e: EngineError, key: &str) -> EngineError {
    match e {
        EngineError::Param(mut problem) if problem.path == "points" => {
            problem.path = key.into();
            problem.field = schema::field_at(super::forms::WELD_COMPOUND, key);
            EngineError::Param(problem)
        }
        other => other,
    }
}

fn assess(s: &mut Session, p: &Value) -> Result<Value> {
    fieldcraft_model::progress::check()?;
    let step = step_for(s, p, Want::LinearStaticMesh(WELD_COMPOUND.id))?;
    let result = current_result(s, &step)?;
    let Kind::Static(r) = result.kind() else {
        return Err(EngineError::invalid("step", "a linear static result is required"));
    };
    if s.model.sections().values().any(|section| section.kind.extent().is_some()) {
        return Err(EngineError::invalid("step", "compound welds require 3D solid sections"));
    }
    if r.elements.is_empty() || !r.elements.is_sorted_by_key(|e| e.label) {
        return Err(EngineError::invalid("step", "element stresses in label order are required. Solve the step again"));
    }
    if let Some(problem) = schema::problems(super::forms::WELD_COMPOUND, p).into_iter().next() {
        return Err(EngineError::Param(problem));
    }
    let groove = section(p.get("groove").ok_or_else(|| EngineError::invalid("groove", "required"))?, "groove")?;
    let rows = p.get("fillets").and_then(Value::as_array).ok_or_else(|| EngineError::invalid("fillets", "expected a list of fillets"))?;
    let fillets = rows
        .iter()
        .enumerate()
        .map(|(i, row)| {
            let name = name(row)?.trim();
            if name.len() > fieldcraft_model::MAX_NAME_LEN {
                return Err(EngineError::invalid(format!("fillets/{i}/name"), format!("use at most {} bytes", fieldcraft_model::MAX_NAME_LEN)));
            }
            Ok(Fillet { name: name.into(), section: section(row, &format!("fillets/{i}"))? })
        })
        .collect::<Result<Vec<_>>>()?;
    weld::validate_parts(&groove, &fillets).map_err(|e| EngineError::invalid("fillets", e.to_string()))?;
    let limits = opt::<CompoundAllowables>(p, "allowables")?.unwrap_or_default();

    let index = path_index(s, &step, &result).map_err(|e| sampling_error(e, "groove/points_along"))?;
    // The same relative resolution as results.linearize.
    const MIN_SPAN: f64 = 1e-9; // unit-factors: fraction of the solid bounds diagonal
    let minimum = index.bounds().map_or(0., |b| MIN_SPAN * norm(sub(b.max, b.min)));
    let mut points = Vec::new();
    let mut ranges = Vec::with_capacity(1 + fillets.len());
    for (path, cut) in
        std::iter::once(("groove".to_string(), &groove)).chain(fillets.iter().enumerate().map(|(i, f)| (format!("fillets/{i}"), &f.section)))
    {
        let (length, width) = cut.dimensions();
        if length.min(width) < minimum {
            return Err(EngineError::invalid(path, "both spans must reach 1e-9 of the solid bounds diagonal"));
        }
        let start = points.len();
        for point in cut.points() {
            if point.iter().any(|x| !x.is_finite()) {
                return Err(EngineError::invalid(path, "section exceeds the coordinate range"));
            }
            points.push(point);
        }
        ranges.push((path, start..points.len()));
    }
    // One query keeps the locator's traversal and inverse-map budgets shared.
    let sampled = index
        .tensors(&s.model, &points, |label| {
            r.elements.binary_search_by_key(&label, |e| e.label).ok().and_then(|i| r.elements.get(i)).map(|e| e.nodal.as_slice())
        })
        .map_err(|e| sampling_error(e, "fillets"))?;
    let mut stresses = Vec::with_capacity(points.len());
    for (i, (point, sample)) in points.into_iter().zip(sampled).enumerate() {
        let Some((_, stress)) = sample else {
            let path = ranges.iter().find(|(_, range)| range.contains(&i)).map_or("fillets", |(path, _)| path.as_str());
            let [x, y, z] = shown_all(Quantity::Length, point, s.units());
            let unit = s.units().symbol(Quantity::Length);
            return Err(EngineError::invalid(path, format!("sample at [{x}, {y}, {z}] {unit} is outside the stressed solids or in a gap")));
        };
        stresses.push(stress);
    }
    let assessment = weld::evaluate_compound(&groove, &fillets, &stresses, limits).map_err(|e| EngineError::invalid("step", e.to_string()))?;
    let mut reply = json!(assessment);
    reply["step"] = json!(step);
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;

    const ID: &str = WELD_COMPOUND.id;
    // An equal-leg 1/4 inch fillet. The throat projects half a leg onto z.
    const H: f64 = 3.175;

    fn block(s: &mut Session, z0: f64, z1: f64, end: f64, divisions: [usize; 3]) {
        s.execute(
            "mesh.block",
            &json!({
                "body":"Joint","kind":"hex20","divisions":divisions,"faces":{"6":"held","4":"end"},
                "corners":[[0,0,z0],[end,0,z0],[end,12,z0],[0,12,z0],[0,0,z1],[end,0,z1],[end,12,z1],[0,12,z1]]
            }),
        )
        .unwrap();
    }

    fn material_and_support(s: &mut Session, poisson: f64) {
        s.run_script(&json!([
            {"command":"model.set.create","params":{"name":"all","geometry":[{"body":"Joint"}]}},
            {"command":"model.set.create","params":{"name":"held","geometry":[{"body":"Joint","face":"held"}]}},
            {"command":"model.set.create","params":{"name":"end","geometry":[{"body":"Joint","face":"end"}]}},
            {"command":"model.material.create","params":{"name":"Mat","elastic":{"type":"isotropic","young":210000,"poisson":poisson}}},
            {"command":"model.section.create","params":{"name":"Weld","set":"all","material":"Mat","kind":{"type":"solid"}}},
            {"command":"model.boundary_condition.create","params":{"name":"fix","type":"fixed","target":{"set":"held"}}}
        ]))
        .unwrap();
    }

    fn solve(s: &mut Session, loads: &[&str]) {
        s.execute("model.step.create", &json!({"name":"Load","procedure":{"type":"static"},"boundary_conditions":["fix"],"loads":loads})).unwrap();
        s.execute("solve.static", &json!({"step":"Load"})).unwrap();
    }

    // End plates are rigid. One axial load at the right reference point
    // lets the two ligaments find their own load split and curvature.
    fn joint(partial: bool, reinforced: bool) -> Session {
        let mut s = Session::default();
        if partial {
            block(&mut s, H, 2. * H, 12.7, [4, 2, 1]);
        } else {
            block(&mut s, 0., 2. * H, 12.7, [4, 2, 2]);
        }
        if reinforced {
            block(&mut s, -H, 0., 12.7, [4, 2, 1]);
        }
        material_and_support(&mut s, 0.);
        let (z, force) = if partial { (0., 762) } else { (H / 2., 1143) };
        s.run_script(&json!([
            {"command":"model.reference_point.create","params":{"name":"RP","xyz":[12.7,6,z]}},
            {"command":"model.coupling.create","params":{"name":"plate","reference_point":"RP","set":"end","kind":"kinematic"}},
            {"command":"model.load.create","params":{"name":"pull","type":"force","target":{"reference_point":"RP"},"vector":[force,0,0]}}
        ]))
        .unwrap();
        solve(&mut s, &["pull"]);
        s
    }

    fn cuts(z: f64) -> Value {
        json!({
            "groove":{"root_start":[6.35,12,z],"root_end":[6.35,0,z],"face_end":[6.35,12,6.35]},
            "fillets":[{"name":"Back","root_start":[6.35,0,0],"root_end":[6.35,12,0],"throat_end":[9.525,0,-H]}]
        })
    }

    fn read(v: &Value, path: &str) -> f64 {
        v.pointer(path).and_then(Value::as_f64).unwrap_or_else(|| panic!("missing {path}"))
    }

    fn near(v: &Value, path: &str, expected: f64) {
        let actual = read(v, path);
        assert!((actual - expected).abs() <= 1e-8 * expected.abs().max(1.), "{path}: {actual} vs {expected}");
    }

    fn equilibrium(v: &Value, force: f64) {
        near(v, "/resultant_force", force);
        near(v, "/total_force/0", force);
        near(v, "/total_force/1", 0.);
        near(v, "/total_force/2", 0.);
        near(v, "/fillets_total_force_share", read(v, "/fillet_force_shares/0"));
        assert!((read(v, "/groove_force_share") + read(v, "/fillet_force_shares/0") - 1.).abs() < 1e-12);
    }

    #[test]
    fn cjp_and_quarter_inch_fillet_with_projected_endpoints() {
        let mut s = joint(false, true);
        let before = (s.revision(), s.journal.len());
        for offset in [0., 0.003] {
            let mut p = cuts(0.);
            p["groove"]["face_end"][1] = json!(12. - offset);
            p["fillets"][0]["throat_end"][1] = json!(offset);
            let v = s.execute(ID, &p).unwrap();
            assert_eq!(v["step"], "Load");
            assert_eq!(v["governing"], Value::Null);
            equilibrium(&v, 1143.);
            near(&v, "/groove/depth", 6.35);
            near(&v, "/groove/mean_membrane/0", 10.);
            near(&v, "/groove/mean_bending_normal", 0.);
            near(&v, "/groove_force_share", 2. / 3.);
            near(&v, "/fillet_force_shares/0", 1. / 3.);
            near(&v, "/fillets/0/throat", H * std::f64::consts::SQRT_2);
            near(&v, "/fillets/0/mean/0", 5.);
            near(&v, "/fillets/0/mean/1", 5.);
            near(&v, "/fillets/0/mean/2", 0.);
            near(&v, "/fillets/0/resultant_shear", 5. * std::f64::consts::SQRT_2);
            near(&v, "/fillets/0/peak/directional_equivalent", 10.);
            near(&v, "/fillets/0/global_force/0", 381.);
        }
        assert_eq!(before, (s.revision(), s.journal.len()));
    }

    #[test]
    fn pjp_open_slit_and_opposite_fillet_redistribute_one_eccentric_pull() {
        let mut s = joint(true, true);
        assert!(s.execute(ID, &cuts(0.)).unwrap_err().to_string().contains("gap"));
        let mut p = cuts(H);
        p["allowables"] = json!({"groove_bending":10,"fillet_equivalent":12});
        let v = s.execute(ID, &p).unwrap();
        equilibrium(&v, 762.);
        // Centroid h/2, I/A = 13 h²/12, eccentricity -h/2.
        // The axial stress gradient is -60/(13 h) and the centroids
        // are ±h away from the combined centroid.
        near(&v, "/groove_force_share", 7. / 26.);
        near(&v, "/fillet_force_shares/0", 19. / 26.);
        near(&v, "/groove/mean_membrane/0", 70. / 13.);
        near(&v, "/groove/mean_bending_normal", 30. / 13.);
        near(&v, "/groove/peak/magnification_km", 10. / 7.);
        near(&v, "/groove/peak/magnification_km_eff", 100. / 91.);
        near(&v, "/fillets/0/peak/directional_equivalent", 190. / 13.);
        assert_eq!(v["governing"]["part"], "Back");
        assert_eq!(v["governing"]["check"], "equivalent");
        near(&v, "/governing/utilisation", 190. / 156.);
        p["allowables"]["groove_bending"] = json!(5);
        let worst = s.execute(ID, &p).unwrap();
        assert_eq!(worst["governing"]["part"], "groove");
        assert_eq!(worst["governing"]["check"], "bending");
        near(&worst, "/governing/safety_factor", 0.65);

        // Remove the reinforcement, retain the same force and line of action.
        let mut bare = joint(true, false);
        let line = bare.execute("results.linearize", &json!({"from":[6.35,6,H],"to":[6.35,6,6.35]})).unwrap();
        near(&line, "/membrane/1", 20.);
        assert!(read(&v, "/groove/mean_membrane/0") < read(&line, "/membrane/1"));
    }

    #[test]
    fn pure_bending_with_poisson_contraction_omits_magnification() {
        let mut s = Session::default();
        block(&mut s, 0., 12., 48., [8, 2, 2]);
        material_and_support(&mut s, 0.3);
        // Net traction is 6 − z MPa, antisymmetric about the mid-depth.
        s.run_script(&json!([
            {"command":"model.load.create","params":{"name":"pull","type":"traction","set":"end","vector":[6,0,0]}},
            {"command":"model.load.create","params":{"name":"gradient","type":"hydrostatic_pressure","set":"end","density":1,"gravity":1,"up":[0,0,-1],"level":0}}
        ])).unwrap();
        solve(&mut s, &["pull", "gradient"]);
        let v = s
            .execute(
                ID,
                &json!({
                    "groove":{"root_start":[24,12,0],"root_end":[24,6,0],"face_end":[24,12,12]},
                    "fillets":[{"name":"Side","root_start":[24,6,0],"root_end":[24,0,0],"throat_end":[24,6,12]}]
                }),
            )
            .unwrap();
        assert!(read(&v, "/groove/peak/bending_normal_abs") > 5.);
        assert_eq!(v.get("groove_force_share"), Some(&Value::Null));
        assert_eq!(v["fillet_force_shares"], json!([null]));
        assert_eq!(v.get("fillets_total_force_share"), Some(&Value::Null));
        for key in ["magnification_km", "magnification_km_s", "magnification_km_eff", "magnification_km_eff_s"] {
            assert_eq!(v["groove"]["peak"].get(key), Some(&Value::Null));
        }
        for row in v["groove"]["stations"].as_array().unwrap() {
            assert_eq!(row.get("km"), Some(&Value::Null));
            assert_eq!(row.get("km_eff"), Some(&Value::Null));
        }
    }

    #[test]
    fn nested_sections_limits_and_results_follow_display_units() {
        use Quantity::{Area, Force, Length, Moment, Pressure};
        let mut s = joint(true, true);
        let mut p = cuts(H);
        p["allowables"] =
            json!({"groove_membrane":10,"groove_bending":15,"groove_shear":5,"fillet_shear":12,"fillet_equivalent":13,"fillet_normal":8});
        let mm = s.execute(ID, &p).unwrap();
        let display = s.units().clone();
        let input = crate::units::convert_params(super::super::forms::WELD_COMPOUND, &p, &display, crate::units::si()).unwrap();
        s.execute("model.units", &json!({"system":"m-kg-s-N-Pa"})).unwrap();
        let si = s.execute(ID, &input).unwrap();
        assert_eq!(mm["units"]["pressure"], "MPa");
        assert_eq!(si["units"]["pressure"], "Pa");
        for (q, paths) in [
            (
                Length,
                &[
                    "/groove/depth",
                    "/groove/length",
                    "/groove/stations/4/s",
                    "/groove/peak/magnification_km_s",
                    "/fillets/0/stations/7/s",
                    "/fillets/0/throat",
                    "/fillets/0/peak/directional_equivalent_s",
                ][..],
            ),
            (Area, &["/total_area", "/groove/area", "/fillets/0/area"][..]),
            (Force, &["/total_force/0", "/groove/forces/0", "/fillets/0/global_force/0"][..]),
            (Moment, &["/groove/bending_moment"][..]),
            (
                Pressure,
                &[
                    "/groove/mean_membrane/0",
                    "/groove/mean_bending_normal",
                    "/groove/peak/surface_normal_abs",
                    "/groove/stations/1/root_normal",
                    "/groove/stations/4/face_normal",
                    "/fillets/0/peak/normal_abs",
                    "/fillets/0/stations/6/mean/1",
                    "/fillets/0/peak/resultant_shear",
                    "/fillets/0/directional_equivalent",
                    "/groove/checks/membrane/allowable",
                    "/groove/checks/bending/allowable",
                    "/groove/checks/shear/allowable",
                    "/fillets/0/checks/shear/allowable",
                    "/fillets/0/checks/equivalent/allowable",
                    "/fillets/0/checks/normal/allowable",
                    "/fillets/0/checks/normal/stress",
                ][..],
            ),
        ] {
            for path in paths {
                near(&si, path, display.to_si(q, read(&mm, path)).unwrap());
            }
        }
        for path in ["/groove/peak/magnification_km_eff", "/fillet_force_shares/0", "/groove_area_share", "/governing/utilisation"] {
            near(&si, path, read(&mm, path));
        }
    }

    #[test]
    fn only_linear_static_results_on_the_solid_mesh_apply() {
        let mut s = Session::default();
        crate::cmd::solve::tests::cantilever(&mut s);
        s.execute("solve.frequency", &json!({"step":"Modes"})).unwrap();
        assert!(s.execute(ID, &cuts(0.)).unwrap_err().to_string().contains("no linear static stresses"));
        s.execute("solve.static", &json!({"step":"Bend"})).unwrap();
        s.execute("results.modes", &json!({"step":"Modes","mode":1})).unwrap();
        // The two fillets divide the lower half along the root. Deliberately
        // give them different grids and names in reverse alphabetical order.
        let mut p = json!({
            "groove":{"root_start":[5,1,0.5],"root_end":[5,0,0.5],"face_end":[5,1,1]},
            "fillets":[
                {"name":"West","root_start":[5,0,0.5],"root_end":[5,0.5,0.5],"throat_end":[5,0,0],"points_along":3},
                {"name":"East","root_start":[5,0.5,0.5],"root_end":[5,1,0.5],"throat_end":[5,0.5,0],"points_along":5,"points_throat":5}
            ]
        });
        let v = s.execute(ID, &p).unwrap();
        assert_eq!(v["step"], "Bend");
        assert_eq!(v["fillets"][0]["name"], "West");
        assert_eq!(v["fillets"][0]["stations"].as_array().unwrap().len(), 3);
        assert_eq!(v["fillets"][1]["stations"].as_array().unwrap().len(), 5);
        near(&v, "/total_area", 1.);
        near(&v, "/fillet_area_shares/1", 0.25);
        p["step"] = json!("Modes");
        assert!(s.execute(ID, &p).unwrap_err().to_string().contains("linear static"));
    }

    #[test]
    fn bad_sampling_parts_allowables_and_stale_results_are_refused() {
        let mut s = joint(false, true);
        s.limits = crate::Limits {
            max_import_nodes: 100,
            max_import_elements: 100,
            max_import_members: 100,
            max_steiner: 10,
            max_tets: 100,
            max_hex_elements: 100,
            threads: 1,
            memory: 0,
        };
        let before = (s.revision(), s.journal.len());
        let f = cuts(0.)["fillets"][0].clone();
        for (pointer, bad) in [
            ("/groove/points_along", json!(usize::MAX)),
            ("/groove/points_depth", json!(4)),
            ("/groove/points_depth", json!(6)),
            ("/groove/face_end", json!([6.35, 10, 6.35])),
            ("/groove/root_end", json!([6.35, 12, 0])),
            ("/groove/face_end", json!([6.35, 12, 1e-15])),
            ("/fillets", json!([])),
            ("/fillets", json!([f, f])),
            ("/fillets", json!([f, f, f, f, f])),
            ("/fillets/0/name", json!(" ")),
            ("/fillets/0/points_throat", json!(4)),
            ("/fillets/0/points_along", json!(0)),
            ("/fillets/0/root_end", json!([1, 2])),
            ("/fillets/0/throat_end", json!([9.525, 0, -5])),
            ("/allowables", json!({"fillet_shear":-1})),
            ("/allowables", json!({"groove_membrane":0})),
            ("/allowables", json!({"fillet_normal":"3 mm"})),
        ] {
            let mut p = cuts(0.);
            let (parent, key) = pointer.rsplit_once('/').unwrap();
            p.pointer_mut(parent).unwrap()[key] = bad;
            let err = s.execute(ID, &p).unwrap_err();
            assert!(
                matches!(&err,EngineError::Param(problem) if schema::field_at(super::super::forms::WELD_COMPOUND,&problem.path).is_some()),
                "{p}: {err}"
            );
        }
        assert_eq!(before, (s.revision(), s.journal.len()));
        for key in ["groove/points_along", "fillets"] {
            let err = sampling_error(EngineError::invalid("points", "work limit"), key);
            assert!(matches!(err,EngineError::Param(problem) if problem.path==key && problem.field.is_some()));
        }
        s.execute("model.material.edit", &json!({"name":"Mat","elastic":{"type":"isotropic","young":200000,"poisson":0}})).unwrap();
        assert!(s.execute(ID, &cuts(0.)).unwrap_err().to_string().contains("stale"));
    }
}
