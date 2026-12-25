use super::*;
use fieldcraft_solver::{StaticResult, StepResult as ImplicitResult};

/// Hoop and radial stress at the bore of the tube (Lamé: p (b² + a²)/(b² − a²) and −p for
/// a = 20 mm, b = 40 mm, p = 10 MPa), MPa.
const HOOP: f64 = 50.0 / 3.0;
const RADIAL: f64 = -10.0;

/// A quarter of a tube, 20 to 40 mm, 10 mm long, under 10 MPa inside, held axially: hex20,
/// `divisions` through the wall and round the quarter.
fn tube(divisions: [u32; 2]) -> Session {
    let mut s = Session::default();
    let run = |s: &mut Session, id: &str, p: Value| {
        s.execute(id, &p).unwrap_or_else(|e| panic!("{id}: {e}"));
    };
    run(&mut s, "model.units", json!({"system": "mm-t-s-N-MPa"}));
    run(
        &mut s,
        "mesh.block",
        json!({"body": "Tube", "kind": "hex20", "corners": [[20, 0, 0], [40, 0, 0], [0, 40, 0], [0, 20, 0], [20, 0, 10], [40, 0, 10], [0, 40, 10], [0, 20, 10]],
            "divisions": [divisions[0], divisions[1], 1],
            "edges": [{"corners": [2, 3], "arc": {"center": [0, 0, 0]}}, {"corners": [1, 4], "arc": {"center": [0, 0, 0]}},
                {"corners": [6, 7], "arc": {"center": [0, 0, 10]}}, {"corners": [5, 8], "arc": {"center": [0, 0, 10]}}],
            "faces": {"1": "bot", "2": "top", "3": "y0", "5": "x0", "6": "bore"}}),
    );
    run(&mut s, "model.set.create", json!({"name": "all", "geometry": [{"body": "Tube"}]}));
    for face in ["bot", "top", "y0", "x0", "bore"] {
        run(&mut s, "model.set.create", json!({"name": face, "geometry": [{"body": "Tube", "face": face}]}));
    }
    run(&mut s, "model.material.create", json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}));
    run(&mut s, "model.section.create", json!({"name": "S", "set": "all", "material": "Steel", "kind": {"type": "solid"}}));
    for (set, plane) in [("bot", "z"), ("top", "z"), ("y0", "y"), ("x0", "x")] {
        run(
            &mut s,
            "model.boundary_condition.create",
            json!({"name": format!("b{set}"), "type": "symmetry", "target": {"set": set}, "plane": plane}),
        );
    }
    run(&mut s, "model.load.create", json!({"name": "P", "type": "pressure", "set": "bore", "magnitude": 10}));
    let held = ["bbot", "btop", "by0", "bx0"];
    run(&mut s, "model.step.create", json!({"name": "Load", "procedure": {"type": "static"}, "boundary_conditions": held, "loads": ["P"]}));
    run(&mut s, "solve.static", json!({"step": "Load"}));
    run(&mut s, "model.coordinate_system.create", json!({"name": "Bore", "type": "cylindrical"}));
    s
}

fn numbers<const N: usize>(v: &Value) -> [f64; N] {
    serde_json::from_value::<Vec<f64>>(v.clone()).ok().and_then(|x| x.try_into().ok()).unwrap_or_else(|| panic!("{v}: not {N} numbers"))
}

/// At every node of the bore, whatever its angle, the probe reads the hoop, axial and radial
/// stress of this tube, which are its principal stresses, to round-off and no shear. They
/// converge to Lamé's: twice the elements bring them at least three times closer (the averaged
/// nodal stress of hex20 is second order), to half a percent.
#[test]
fn a_tubes_bore_reads_lame_at_every_angle() {
    let errors = [[6, 8], [12, 16]].map(|divisions| {
        let mut s = tube(divisions);
        let global = s.execute("solve.probe", &json!({"step": "Load", "set": "bore"})).unwrap();
        let local = s.execute("solve.probe", &json!({"step": "Load", "set": "bore", "axes": "Bore"})).unwrap();
        assert_eq!(local["axes"], json!({"name": "Bore", "type": "cylindrical", "components": ["r", "t", "z"], "without_directions": []}));
        let entries = |v: &Value| v["nodes"].as_array().unwrap().clone();
        let mut worst = 0.0f64;
        for (g, l) in entries(&global).iter().zip(&entries(&local)) {
            let (t, principal): ([f64; 6], [f64; 3]) = (numbers(&l["stress"]), numbers(&l["principal"]));
            assert_eq!((&g["principal"], &g["von_mises"]), (&l["principal"], &l["von_mises"]));
            // Shears of the mesh's error turn the principal axes by it: second order in them.
            let shear = t[3].abs().max(t[4].abs()).max(t[5].abs());
            assert!(shear < 5e-3 * HOOP, "{l}");
            let off = (t[1] - principal[0]).abs().max((t[2] - principal[1]).abs()).max((t[0] - principal[2]).abs());
            assert!(off < 1e-9 * HOOP + shear * shear / HOOP * 10.0, "{off:e}: {l}");
            worst = worst.max((t[1] - HOOP).abs()).max((t[0] - RADIAL).abs());
            // The plane strain radial displacement at r = a:
            // (1 + ν) p a² / (E (b² − a²)) ((1 − 2ν) a + b²/a).
            let u: [f64; 3] = numbers(&l["displacement"]);
            let want = 1.3 * 10.0 * 400.0 / (210000.0 * 1200.0) * (0.4 * 20.0 + 1600.0 / 20.0);
            assert!((u[0] - want).abs() < 1e-3 * want && u[1].abs() < 1e-3 * want, "{u:?} vs {want}");
        }
        worst / HOOP
    });
    assert!(errors[1] < 5e-3 && errors[0] > 3.0 * errors[1], "{errors:?}");
}

/// The contour, the path, the CSV file and a saved view read the same components.
#[test]
fn contours_paths_files_and_views_take_the_axes() {
    let mut s = tube([12, 16]);
    let r = s.execute("results.contour", &json!({"step": "Load", "field": "stress_tt", "axes": "Bore"})).unwrap();
    assert_eq!((r["contour"]["field"].as_str(), r["contour"]["label"].as_str()), (Some("stress_tt"), Some("Hoop stress TT, Bore")), "{r}");
    assert_eq!(r["contour"]["axes"]["without_directions"], 0);
    let max = r["contour"]["range"]["max"]["value"].as_f64().unwrap();
    assert!((max - HOOP).abs() < 1e-3 * HOOP, "{max}");

    s.execute("view.save", &json!({"name": "Hoop"})).unwrap();
    s.execute("results.contour", &json!({"step": "Load", "field": "von_mises"})).unwrap();
    s.execute("view.restore", &json!({"name": "Hoop"})).unwrap();
    assert_eq!(s.results_report()["contour"]["range"]["max"]["value"].as_f64(), Some(max));
    // A rename is followed by what is shown.
    s.execute("model.rename", &json!({"kind": "coordinate_system", "from": "Bore", "to": "Tube"})).unwrap();
    assert_eq!(s.results_report()["contour"]["label"], "Hoop stress TT, Tube");

    // Along a radius at 45°, σ_θ = p a²/(b² − a²) (1 + b²/r²).
    let h = 0.5f64.sqrt();
    let points = json!([[20.5 * h, 20.5 * h, 5], [39.5 * h, 39.5 * h, 5]]);
    let r = s.execute("results.path", &json!({"step": "Load", "field": "stress_tt", "axes": "Tube", "points": points, "samples": 5})).unwrap();
    assert_eq!(r["field_title"], "Hoop stress TT, Tube [MPa]");
    for (xyz, v) in r["xyz"].as_array().unwrap().iter().zip(r["values"].as_array().unwrap()) {
        let x: [f64; 3] = numbers(xyz);
        let want = 10.0 * 400.0 / 1200.0 * (1.0 + 1600.0 / (x[0] * x[0] + x[1] * x[1]));
        let got = v.as_f64().unwrap();
        assert!((got - want).abs() < 5e-3 * want, "{got} vs {want} at {x:?}");
    }

    let dir = crate::tests::TempDir::new();
    let file = dir.path().join("bore.csv");
    s.execute("results.export.csv", &json!({"what": "probe", "path": file.to_str().unwrap(), "step": "Load", "set": "bore", "axes": "Tube"}))
        .unwrap();
    let text = std::fs::read_to_string(&file).unwrap();
    let header = text.lines().next().unwrap();
    assert!(header.contains("s_tt [MPa]") && header.contains("ur [mm]") && !header.contains("s_yy"), "{header}");
}

/// The tube, its solution and its system turned together by any rotation read the same r, θ, z
/// values to 1e-10.
#[test]
fn a_turned_model_reads_the_same_values() {
    let s = tube([3, 4]);
    let result = s.result("Load").unwrap().clone();
    let bore = ViewAxes { name: "Bore".into(), kind: CoordinateSystemKind::Cylindrical };
    // An axis and an angle of no special kind, and a shift.
    let axis = fieldcraft_model::cyclic::axis_unit([1.0, -2.0, 0.7]).unwrap();
    let turn = |v: [f64; 3]| fieldcraft_model::cyclic::rotate_about(v, [0.0; 3], axis, 1.234);
    let q = [turn([1.0, 0.0, 0.0]), turn([0.0, 1.0, 0.0]), turn([0.0, 0.0, 1.0])];
    // The rows of the change of components are the global axes seen from the turned model.
    let back = [0, 1, 2].map(|k| [q[0][k], q[1][k], q[2][k]]);

    let StepResult::Implicit(ImplicitResult::Static(r)) = result.as_ref() else { panic!("a static result") };
    let mut r: StaticResult = r.clone();
    r.displacement.iter_mut().for_each(|u| *u = turn(*u));
    r.stress.iter_mut().for_each(|t| *t = tensor(&back, t));
    let turned_result = std::sync::Arc::new(StepResult::Implicit(ImplicitResult::Static(r)));
    let mut t = Session { model: s.model.clone(), ..Session::default() };
    let at: Vec<(u32, [f64; 3])> = s.model.nodes().iter().map(|(l, n)| (*l, n.xyz)).collect();
    let shift = [0.01, 0.02, -0.03];
    for (label, x) in at {
        let y = turn(x);
        t.model.set_node(label, [0, 1, 2].map(|k| y[k] + shift[k])).unwrap();
    }
    let system = CoordinateSystem::new(CoordinateSystemKind::Cylindrical, shift, turn([0.0, 0.0, 1.0]), None).unwrap();
    t.model.replace_coordinate_system("Bore", system).unwrap();

    for (field, id, _) in CYLINDRICAL {
        let a = values_in(&s, &result, field, Some(&bore), Pick::default()).unwrap();
        let b = values_in(&t, &turned_result, field, Some(&bore), Pick::default()).unwrap();
        let scale = if id.starts_with("stress") { 1e7 } else { a.iter().fold(1e-6f64, |m, v| m.max(v.abs())) };
        let worst = a.iter().zip(&b).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
        assert!(worst < 1e-10 * scale, "{id}: {worst:e} of {scale:e}");
    }
}

/// A uniform plane stress state read in axes turned by φ about Z: Mohr's circle.
#[test]
fn a_turned_rectangular_system_reads_mohrs_circle() {
    let (sx, sy, txy) = (80.0, -30.0, 25.0);
    for degrees in [0.0f64, 17.0, 45.0, 90.0, 133.0] {
        let phi = degrees.to_radians();
        let c = CoordinateSystem::new(CoordinateSystemKind::Rectangular, [0.0; 3], [0.0, 0.0, 1.0], Some([phi.cos(), phi.sin(), 0.0])).unwrap();
        let r = c.directions_at([1.0, 2.0, 3.0], 1.0).unwrap();
        let t = tensor(&r, &[sx, sy, 0.0, txy, 0.0, 0.0]);
        let (mean, half) = (0.5 * (sx + sy), 0.5 * (sx - sy));
        let (c2, s2) = ((2.0 * phi).cos(), (2.0 * phi).sin());
        let want = [mean + half * c2 + txy * s2, mean - half * c2 - txy * s2, 0.0, -half * s2 + txy * c2, 0.0, 0.0];
        assert!(t.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-12), "{degrees}°: {t:?} vs {want:?}");
    }
}

/// Nodes on the axis have no value: left out of the contour's range, null in the probe, counted.
#[test]
fn nodes_on_the_axis_have_no_value_and_are_counted() {
    let mut s = tube([2, 2]);
    // An axis along the edge x = 20, y = 0 of the bore: the nodes on it.
    s.execute("model.coordinate_system.create", &json!({"name": "Edge", "type": "cylindrical", "origin": [20, 0, 0]})).unwrap();
    let r = s.execute("results.contour", &json!({"step": "Load", "field": "stress_rr", "axes": "Edge"})).unwrap();
    // A hex20 edge: two ends and the middle.
    assert_eq!(r["contour"]["axes"]["without_directions"], 3, "{r}");
    assert!(r["contour"]["range"]["max"]["value"].is_number(), "{r}");
    let r = s.execute("solve.probe", &json!({"step": "Load", "at": [[20, 0, 0], [40, 0, 0]], "axes": "Edge"})).unwrap();
    assert!(r["nodes"][0]["stress"].is_null() && r["nodes"][0]["displacement"].is_null() && r["nodes"][0]["von_mises"].is_number(), "{r}");
    assert!(r["nodes"][1]["stress"].is_array(), "{r}");
    assert_eq!(r["axes"]["without_directions"].as_array().map(Vec::len), Some(1), "{r}");
    // The axial component is refused with the others: the node has no axes to read it in.
    let path = json!({"step": "Load", "field": "stress_rr", "axes": "Edge", "points": [[20.1, 0.1, 5], [39, 0.1, 5]], "samples": 3});
    let r = s.execute("results.path", &path).unwrap();
    assert!(r["values"][0].is_null() && r["values"][2].is_number(), "{r}");
}

#[test]
fn the_directions_of_principal_stresses() {
    let s = [40.0, -10.0, 25.0, 12.0, -7.0, 18.0];
    let values = fieldcraft_fem::principal(&s);
    let directions = principal_directions(&s);
    for (value, d) in values.iter().zip(directions) {
        let d = d.unwrap();
        // σ d = σₖ d.
        let sd = [s[0] * d[0] + s[3] * d[1] + s[4] * d[2], s[3] * d[0] + s[1] * d[1] + s[5] * d[2], s[4] * d[0] + s[5] * d[1] + s[2] * d[2]];
        assert!((0..3).all(|k| (sd[k] - value * d[k]).abs() < 1e-12 * 60.0), "{value}: {d:?}");
    }
    // Uniaxial: one direction is unique, any across it is principal too. Hydrostatic, none: none.
    assert_eq!(principal_directions(&[5.0, 0.0, 0.0, 0.0, 0.0, 0.0]), [Some([1.0, 0.0, 0.0]), None, None]);
    assert_eq!(principal_directions(&[3.0, 3.0, 3.0, 0.0, 0.0, 0.0]), [None; 3]);
    assert_eq!(principal_directions(&[0.0; 6]), [None; 3]);
    assert_eq!(principal_directions(&[f64::NAN; 6]), [None; 3]);
}

/// Ids that do not fit the axes, a missing system, and one that changed kind are refused by name.
#[test]
fn fields_that_do_not_fit_the_axes_are_refused() {
    let mut s = tube([2, 2]);
    s.execute("model.coordinate_system.create", &json!({"name": "Plate", "type": "rectangular", "zero": [1, 1, 0]})).unwrap();
    for (p, says) in [
        (json!({"field": "stress_tt"}), "needs a cylindrical"),
        (json!({"field": "stress_tt", "axes": "Plate"}), "needs a cylindrical"),
        (json!({"field": "stress_xx", "axes": "Bore"}), "use stress_rr"),
        (json!({"field": "stress_tt", "axes": "None"}), "`None`"),
        (json!({"field": "stress_tt", "axes": 3}), "axes"),
    ] {
        let e = s.execute("results.contour", &p).unwrap_err().to_string();
        assert!(e.contains(says), "{p}: {e}");
    }
    assert!(s.execute("solve.probe", &json!({"step": "Load", "nodes": [1], "axes": "None"})).is_err());
    s.execute("results.contour", &json!({"field": "stress_xx", "axes": "Plate"})).unwrap();
    s.execute("model.coordinate_system.edit", &json!({"name": "Plate", "type": "cylindrical"})).unwrap();
    let r = s.results_report();
    assert!(r["contour_unavailable"].as_str().is_some_and(|e| e.contains("choose the field again")), "{r}");
    // Deleted while shown: said, never drawn in other axes.
    s.execute("model.coordinate_system.delete", &json!({"name": "Plate"})).unwrap();
    assert!(s.results_report()["contour_unavailable"].is_string());
}
