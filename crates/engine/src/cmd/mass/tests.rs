use fieldcraft_model::units::{DisplaySystem, Preset, Quantity};
use serde_json::{Value, json};

use crate::cmd::datum::tests::scripted;
use crate::{EngineError, Session};

#[test]
fn a_failed_volume_conversion_names_the_body_but_a_surface_is_silent() {
    let mut warnings = Vec::new();
    assert_eq!(super::solid_volume("Sheet", 0.0, &mut warnings), None);
    assert!(warnings.is_empty());
    assert_eq!(super::solid_volume("Hub", f64::NAN, &mut warnings), None);
    assert_eq!(warnings.len(), 1);
    assert!(warnings[0].contains("body `Hub`") && warnings[0].contains("volume"), "{warnings:?}");
}

/// A block mesh of `size` at `at`, tagged as `body`.
fn block(s: &mut Session, body: &str, kind: &str, at: [f64; 3], size: [f64; 3], divisions: [u32; 3]) {
    let corners: Vec<[f64; 3]> = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]
        .iter()
        .map(|c| std::array::from_fn(|k| at[k] + size[k] * f64::from(c[k])))
        .collect();
    s.execute("mesh.block", &json!({"body": body, "kind": kind, "corners": corners, "divisions": divisions})).unwrap();
}

fn section(s: &mut Session, body: &str, material: &str) {
    s.execute("model.set.create", &json!({"name": body, "geometry": [{"body": body}]})).unwrap();
    s.execute("model.section.create", &json!({"name": body, "set": body, "material": material, "kind": {"type": "solid"}})).unwrap();
}

/// The block of the issue, 200 × 20 × 20 mm of steel, in mm-t-s: no step, no elastic constants.
fn steel_block() -> Session {
    let mut s = Session::default();
    block(&mut s, "Bar", "hex8", [0.0; 3], [200.0, 20.0, 20.0], [10, 2, 2]);
    s.execute("model.material.create", &json!({"name": "Steel", "density": 7.85e-9})).unwrap();
    section(&mut s, "Bar", "Steel");
    s
}

fn mass(s: &mut Session, params: Value) -> Value {
    s.execute("model.mass", &params).unwrap()
}

fn numbers(v: &Value) -> Vec<f64> {
    v.as_array().unwrap_or_else(|| panic!("{v}")).iter().map(|x| x.as_f64().unwrap()).collect()
}

#[track_caller]
fn close(got: &Value, want: &[f64], tolerance: f64) {
    let got = if got.is_array() { numbers(got) } else { vec![got.as_f64().unwrap()] };
    let scale = want.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    assert_eq!(got.len(), want.len());
    assert!(got.iter().zip(want).all(|(g, w)| (g - w).abs() <= tolerance * scale), "{got:?} for {want:?}");
}

/// m (b² + c²)/12 and so on (Meriam & Kraige, table D/4).
const INERTIA: [f64; 3] = [6.28e-4 * 800.0 / 12.0, 6.28e-4 * 40_400.0 / 12.0, 6.28e-4 * 40_400.0 / 12.0];

#[test]
fn a_steel_block_weighs_what_it_should_without_a_step() {
    let mut s = steel_block();
    let before = s.model.clone();
    let r = mass(&mut s, json!({"about": [0, 0, 0]}));
    close(&r["mass"], &[6.28e-4], 1e-12);
    close(&r["volume"], &[80_000.0], 1e-12);
    close(&r["center_of_mass"], &[100.0, 10.0, 10.0], 1e-12);
    let [xx, yy, zz] = INERTIA;
    close(&r["inertia"], &[xx, yy, zz, 0.0, 0.0, 0.0], 1e-12);
    assert_eq!(numbers(&r["inertia"])[3..], [0.0; 3], "round-off is not a product of inertia");
    close(&r["principal_inertia"], &[xx, yy, zz], 1e-12);
    let axes: Vec<f64> = r["principal_axes"].as_array().unwrap().iter().flat_map(numbers).collect();
    assert!(axes[0] == 1.0 && axes.iter().all(|v| [0.0, 1.0].contains(&v.abs())), "along the block's edges: {axes:?}");
    // About the corner: m (b² + c²)/3, and Ixy = −∫ x y dm < 0.
    let m = 6.28e-4;
    let corner = [m * 800.0 / 3.0, m * 40_400.0 / 3.0, m * 40_400.0 / 3.0, -m * 1000.0, -m * 1000.0, -m * 100.0];
    close(&r["inertia_about"], &corner, 1e-12);
    assert_eq!((&r["complete"], &r["elements"], &r["warnings"]), (&json!(true), &json!(40), &json!([])));
    assert_eq!((&r["units"]["mass"], &r["units"]["length"]), (&json!("t"), &json!("mm")));
    assert!(r.get("design").is_none(), "no design is open");
    assert_eq!(s.model, before, "the command only reads");
}

/// The same body in every unit preset: the numbers are the SI ones in its units.
#[test]
fn every_unit_preset_shows_the_same_mass() {
    let mut s = steel_block();
    let params = |d: &DisplaySystem| json!({"by": "section", "about": [0, 0, 0], "expected": {"mass": d.express(Quantity::Mass, 0.628).unwrap(), "tolerance": 1e-9}});
    for preset in Preset::ALL {
        s.execute("model.units", &json!({"system": preset.label()})).unwrap();
        let d = DisplaySystem::new(preset);
        let r = mass(&mut s, params(&d));
        let shown = |q, v: &[f64]| v.iter().map(|v| d.express(q, *v).unwrap()).collect::<Vec<_>>();
        let inertia: Vec<f64> = INERTIA.iter().map(|v| v * 1e-3).collect();
        for body in [&r, &r["groups"][0]] {
            close(&body["mass"], &shown(Quantity::Mass, &[0.628]), 1e-12);
            close(&body["volume"], &shown(Quantity::Volume, &[8e-5]), 1e-12);
            close(&body["center_of_mass"], &shown(Quantity::Length, &[0.1, 0.01, 0.01]), 1e-12);
            close(&body["principal_inertia"], &shown(Quantity::RotaryInertia, &inertia), 1e-12);
            close(&json!(numbers(&body["inertia_about"])[3..]), &shown(Quantity::RotaryInertia, &[-6.28e-4, -6.28e-4, -6.28e-5]), 1e-12);
        }
        assert_eq!(r["expected"]["agrees"], true, "{preset:?}: {}", r["expected"]);
        assert!(r["expected"]["difference"].as_f64().unwrap().abs() <= 1e-12 * r["mass"].as_f64().unwrap(), "{r}");
    }
}

/// A unit of its own for a quantity (#1592): the numbers, their units and the bare numbers of the
/// parameters are in it, and the inertia keeps the preset's until it is given one too.
#[test]
fn units_of_their_own_are_shown_and_read() {
    let mut s = steel_block();
    s.execute("model.units", &json!({"system": "mm-t-s-N-MPa", "overrides": {"mass": "g", "length": "cm", "density": "g/cm³"}})).unwrap();
    let r = mass(&mut s, json!({"about": [10, 1, 1], "expected": {"mass": 628, "tolerance": 1e-9}}));
    close(&r["mass"], &[628.0], 1e-12);
    close(&r["center_of_mass"], &[10.0, 1.0, 1.0], 1e-12);
    close(&r["volume"], &[80_000.0], 1e-12);
    close(&r["inertia_about"], &[INERTIA[0], INERTIA[1], INERTIA[2], 0.0, 0.0, 0.0], 1e-12);
    assert_eq!(r["units"], json!({"length": "cm", "mass": "g", "volume": "mm³", "rotary_inertia": "t·mm²"}));
    assert_eq!(r["expected"]["agrees"], true, "{}", r["expected"]);

    s.execute("model.units", &json!({"system": "mm-t-s-N-MPa", "overrides": {"mass": "lb", "volume": "cm³", "rotary_inertia": "g·cm²"}})).unwrap();
    // A parameter with a unit is read in it, whatever the model shows.
    let r = mass(&mut s, json!({"about": ["10 cm", "0.01 m", 10], "expected": {"mass": "0.628 kg", "tolerance": 1e-9}}));
    let pounds = DisplaySystem::new(Preset::MmTonneS).with_override(Quantity::Mass, "lb").unwrap().express(Quantity::Mass, 0.628).unwrap();
    close(&r["mass"], &[pounds], 1e-12);
    close(&r["volume"], &[80.0], 1e-12);
    // 628 g of 20 x 2 x 2 cm.
    close(&r["inertia"], &[628.0 * 8.0 / 12.0, 628.0 * 404.0 / 12.0, 628.0 * 404.0 / 12.0, 0.0, 0.0, 0.0], 1e-12);
    close(&r["inertia_about"], &numbers(&r["inertia"]), 1e-12);
    assert_eq!(r["units"], json!({"length": "mm", "mass": "lb", "volume": "cm³", "rotary_inertia": "g·cm²"}));
    assert_eq!(r["expected"]["agrees"], true, "{}", r["expected"]);
}

/// The values `solve.frequency` gives, with either mass matrix, to the last digit.
#[test]
fn a_frequency_solve_gives_the_same_mass() {
    let mut s = steel_block();
    block(&mut s, "Foot", "tet10", [0.0, 30.0, 0.0], [20.0, 20.0, 50.0], [1, 1, 2]);
    s.execute(
        "model.material.create",
        &json!({"name": "Aluminium", "elastic": {"type": "isotropic", "young": 70000, "poisson": 0.33}, "density": 2.7e-9}),
    )
    .unwrap();
    s.execute(
        "model.material.edit",
        &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}, "density": 7.85e-9}),
    )
    .unwrap();
    section(&mut s, "Foot", "Aluminium");
    s.execute("model.step.create", &json!({"name": "Modes", "procedure": {"type": "frequency", "modes": 2}})).unwrap();
    let mut inertia = Vec::new();
    for kind in ["consistent", "lumped"] {
        let r = mass(&mut s, json!({"mass": kind}));
        let solved = s.execute("solve.frequency", &json!({"mass": kind})).unwrap();
        assert_eq!((&r["mass"], &r["center_of_mass"]), (&solved["total_mass"], &solved["center_of_mass"]), "{kind}");
        assert_eq!(numbers(&r["inertia"])[..3], numbers(&solved["total_inertia"]), "{kind}");
        inertia.push(numbers(&r["inertia"])[0]);
    }
    assert!(inertia[1] > inertia[0], "the mass at the nodes is further out: {inertia:?}");
}

#[test]
fn sections_bodies_and_point_masses_are_listed_apart() {
    let mut s = steel_block();
    block(&mut s, "Foot", "tet4", [0.0, 0.0, -60.0], [20.0, 20.0, 50.0], [1, 1, 2]);
    s.execute("model.material.create", &json!({"name": "Aluminium", "density": 2.7e-9})).unwrap();
    section(&mut s, "Foot", "Aluminium");
    s.execute("mesh.node.add", &json!({"label": 9000, "xyz": [500, 0, 0]})).unwrap();
    s.execute("mesh.node.add", &json!({"label": 9001, "xyz": [600, 0, 0]})).unwrap();
    s.execute("mesh.element.add", &json!({"label": 9000, "kind": "rod2", "nodes": [9000, 9001]})).unwrap();
    s.execute("model.set.create", &json!({"name": "wire", "elements": [9000]})).unwrap();
    s.execute("model.section.create", &json!({"name": "Wire", "set": "wire", "material": "Steel", "kind": {"type": "rod", "area": 4}})).unwrap();
    s.execute("model.reference_point.create", &json!({"name": "RP", "xyz": [0, 100, 0]})).unwrap();
    s.execute("model.mass.create", &json!({"name": "Motor", "target": {"reference_point": "RP"}, "mass": 2e-3, "inertia": [1, 2, 2.5, 0.1, 0, 0]}))
        .unwrap();

    let (bar, foot, wire) = (6.28e-4, 2.7e-9 * 20_000.0, 7.85e-9 * 400.0);
    for (by, names) in [("section", vec![json!("Bar"), json!("Foot"), json!("Wire")]), ("body", vec![json!("Bar"), json!("Foot"), Value::Null])] {
        let r = mass(&mut s, json!({"by": by}));
        close(&r["mass"], &[bar + foot + wire + 2e-3], 1e-12);
        assert_eq!(r["by"], by);
        let groups = r["groups"].as_array().unwrap();
        assert_eq!(groups.iter().map(|g| g["name"].clone()).collect::<Vec<_>>(), names, "{by}");
        for (g, (m, volume, center)) in
            groups.iter().zip([(bar, 80_000.0, [100.0, 10.0, 10.0]), (foot, 20_000.0, [10.0, 10.0, -35.0]), (wire, 400.0, [550.0, 0.0, 0.0])])
        {
            close(&g["mass"], &[m], 1e-12);
            close(&g["volume"], &[volume], 1e-12);
            close(&g["center_of_mass"], &center, 1e-12);
        }
        let motor = &r["point_masses"][0];
        assert_eq!((&motor["name"], &motor["nodes"]), (&json!("Motor"), &json!(1)));
        close(&motor["mass"], &[2e-3], 1e-12);
        close(&motor["inertia"], &[1.0, 2.0, 2.5, 0.1, 0.0, 0.0], 1e-12);
    }
}

/// Two instances of a part weigh the same, apart.
#[test]
fn part_instances_are_listed_apart() {
    let (_dir, mut s) = scripted(json!([
        {"command": "component.create", "params": {"name": "Jaw"}},
        {"command": "solid.box", "params": {"length": 10, "width": 4, "height": 2, "body_name": "B"}},
        {"command": "component.activate", "params": {"component": "root"}},
        {"command": "occurrence.copy", "params": {"component": "Jaw", "translate": [100, 0, 0]}}
    ]));
    s.execute("mesh.hex.generate", &json!({"size": 2})).unwrap();
    s.execute("model.material.create", &json!({"name": "Steel", "density": 7.85e-9})).unwrap();
    let all: Vec<u32> = s.model.elements().keys().copied().collect();
    s.execute("model.set.create", &json!({"name": "all", "elements": all})).unwrap();
    s.execute("model.section.create", &json!({"name": "all", "set": "all", "material": "Steel", "kind": {"type": "solid"}})).unwrap();
    let r = mass(&mut s, json!({"by": "instance"}));
    let groups = r["groups"].as_array().unwrap();
    assert_eq!(groups.iter().map(|g| g["name"].as_str().unwrap()).collect::<Vec<_>>(), ["Jaw:1", "Jaw:2"], "{r}");
    let centers: Vec<Vec<f64>> = groups.iter().map(|g| numbers(&g["center_of_mass"])).collect();
    assert!((centers[1][0] - centers[0][0] - 100.0).abs() < 1e-9, "{centers:?}");
    for g in groups {
        close(&g["mass"], &[7.85e-9 * 80.0], 1e-12);
    }
}

/// Beside an open design: a bar its mesh fills, a pin whose mesh is only the square prism inside its
/// circle, 2/π of it, and a body with no mesh.
#[test]
fn the_design_stands_beside_its_mesh() {
    let (_dir, mut s) = scripted(json!([
        {"command": "solid.box", "params": {"corner": [0, 0, 0], "length": 200, "width": 20, "height": 20, "body_name": "Bar"}},
        {"command": "solid.cylinder", "params": {"base": [100, 10, 40], "radius": 10, "height": 30, "body_name": "Pin", "operation": "new"}},
        {"command": "solid.box", "params": {"corner": [0, 0, 100], "length": 5, "width": 5, "height": 5, "body_name": "Spare", "operation": "new"}},
    ]));
    s.execute("mesh.hex.generate", &json!({"body": "Bar", "size": 10})).unwrap();
    let half = 10.0 * std::f64::consts::FRAC_1_SQRT_2;
    block(&mut s, "Pin", "hex8", [100.0 - half, 10.0 - half, 40.0], [2.0 * half, 2.0 * half, 30.0], [2, 2, 3]);
    s.execute("model.material.create", &json!({"name": "Steel", "density": 7.85e-9})).unwrap();
    s.execute("model.material.create", &json!({"name": "Glass", "elastic": {"type": "isotropic", "young": 70000, "poisson": 0.22}})).unwrap();
    section(&mut s, "Bar", "Steel");
    section(&mut s, "Pin", "Glass");
    let short = 2.0 / std::f64::consts::PI - 1.0;

    // Without a density there is a volume to compare and no mass.
    let r = mass(&mut s, json!({}));
    let pin = &r["design"]["bodies"][1];
    assert_eq!((&pin["name"], &pin["mass"], &pin["mesh_mass"], &r["design"]["mass"]), (&json!("Pin"), &Value::Null, &Value::Null, &Value::Null));
    close(&pin["volume_difference"], &[short], 1e-6);

    s.execute("model.material.edit", &json!({"name": "Glass", "density": 2.5e-9})).unwrap();
    let r = mass(&mut s, json!({"by": "section"}));
    let d = &r["design"];
    assert_eq!(d["without_mesh"], json!(["Spare"]));
    let (bar, pin) = (&d["bodies"][0], &d["bodies"][1]);
    close(&bar["volume"], &[80_000.0], 1e-9);
    close(&bar["mass"], &[6.28e-4], 1e-9);
    close(&bar["center_of_mass"], &[100.0, 10.0, 10.0], 1e-9);
    for key in ["volume_difference", "mass_difference", "center_distance"] {
        assert!(bar[key].as_f64().unwrap().abs() < 1e-9, "{key}: {bar}");
    }
    let volume = std::f64::consts::PI * 3000.0;
    close(&pin["volume"], &[volume], 1e-6);
    close(&pin["mass"], &[2.5e-9 * volume], 1e-6);
    close(&pin["center_of_mass"], &[100.0, 10.0, 55.0], 1e-6);
    close(&pin["mesh_volume"], &[6000.0], 1e-9);
    close(&pin["mesh_mass"], &[2.5e-9 * 6000.0], 1e-9);
    close(&pin["mass_difference"], &[short], 1e-6);
    // Together: the design's sum, and the mesh's, which is the model's mass.
    close(&d["mass"], &[6.28e-4 + 2.5e-9 * volume], 1e-6);
    close(&d["mesh_mass"], &[r["mass"].as_f64().unwrap()], 1e-12);
    close(&d["mesh_center_of_mass"], &numbers(&r["center_of_mass"]), 1e-12);
}

/// Beams along an edge of a body (`mesh.line.generate`) are elements of the body, and not the mesh
/// of its volume: they do not stand beside the design's.
#[test]
fn stiffeners_on_a_body_are_not_its_volume() {
    let (_dir, mut s) = scripted(json!([
        {"command": "solid.box", "params": {"corner": [0, 0, 0], "length": 200, "width": 20, "height": 20, "body_name": "Bar"}},
    ]));
    s.execute("mesh.hex.generate", &json!({"body": "Bar", "size": 10})).unwrap();
    s.execute("model.material.create", &json!({"name": "Steel", "density": 7.85e-9})).unwrap();
    let solid: Vec<u32> = s.model.elements().keys().copied().collect();
    s.execute("model.set.create", &json!({"name": "solid", "elements": solid})).unwrap();
    s.execute("model.section.create", &json!({"name": "Solid", "set": "solid", "material": "Steel", "kind": {"type": "solid"}})).unwrap();
    let edges = s.design.as_deref().unwrap().bodies[0].edges().unwrap();
    let edge = edges.iter().find(|e| (e.length - 200.0).abs() < 1e-6).unwrap().name.clone();
    s.execute("mesh.line.generate", &json!({"body": "Bar", "edges": [edge], "kind": "rod2"})).unwrap();
    let rods: Vec<u32> = s.model.elements().keys().filter(|l| !solid.contains(l)).copied().collect();
    s.execute("model.set.create", &json!({"name": "rods", "elements": rods})).unwrap();
    s.execute("model.section.create", &json!({"name": "Rods", "set": "rods", "material": "Steel", "kind": {"type": "rod", "area": 100}})).unwrap();

    let r = mass(&mut s, json!({"by": "body"}));
    assert_eq!(r["complete"], true);
    close(&r["mass"], &[1.25 * 6.28e-4], 1e-9);
    close(&r["groups"][0]["volume"], &[100_000.0], 1e-9);
    let bar = &r["design"]["bodies"][0];
    close(&bar["mesh_volume"], &[80_000.0], 1e-9);
    close(&bar["mass"], &[6.28e-4], 1e-9);
    assert!(bar["volume_difference"].as_f64().unwrap().abs() < 1e-9 && bar["center_distance"].as_f64().unwrap() < 1e-6, "{bar}");
}

/// A body with a section on half of its elements has half its mesh beside the whole design body: the
/// row says so. Elements that do not stand for the volume, rods along an edge, make no difference.
#[test]
fn a_body_with_elements_of_no_section_is_marked_beside_its_design() {
    let (_dir, mut s) = scripted(json!([
        {"command": "solid.box", "params": {"corner": [0, 0, 0], "length": 200, "width": 20, "height": 20, "body_name": "Bar"}},
    ]));
    s.execute("mesh.hex.generate", &json!({"body": "Bar", "size": 10})).unwrap();
    s.execute("model.material.create", &json!({"name": "Steel", "density": 7.85e-9})).unwrap();
    let solid: Vec<u32> = s.model.elements().keys().copied().collect();
    let (half, rest) = solid.split_at(solid.len() / 2);
    s.execute("model.set.create", &json!({"name": "half", "elements": half})).unwrap();
    s.execute("model.section.create", &json!({"name": "Half", "set": "half", "material": "Steel", "kind": {"type": "solid"}})).unwrap();

    let r = mass(&mut s, json!({}));
    let bar = &r["design"]["bodies"][0];
    assert_eq!((&r["complete"], &bar["without_section"], &r["design"]["without_section"]), (&json!(false), &json!(rest.len()), &json!(rest.len())));
    close(&bar["volume_difference"], &[half.len() as f64 / solid.len() as f64 - 1.0], 1e-9);
    let warnings = r["warnings"].to_string();
    assert!(warnings.contains(&format!("body `Bar`: {} elements of its mesh have no section", rest.len())), "{warnings}");

    s.execute("model.set.create", &json!({"name": "rest", "elements": rest})).unwrap();
    s.execute("model.section.create", &json!({"name": "Rest", "set": "rest", "material": "Steel", "kind": {"type": "solid"}})).unwrap();
    let edges = s.design.as_deref().unwrap().bodies[0].edges().unwrap();
    let edge = edges.iter().find(|e| (e.length - 200.0).abs() < 1e-6).unwrap().name.clone();
    s.execute("mesh.line.generate", &json!({"body": "Bar", "edges": [edge], "kind": "rod2"})).unwrap();
    let r = mass(&mut s, json!({}));
    assert!(r["without_section"]["count"].as_u64().unwrap() > 0, "{r}");
    let bar = &r["design"]["bodies"][0];
    assert_eq!((&bar["without_section"], &r["design"]["without_section"]), (&json!(0), &json!(0)));
    close(&bar["mesh_volume"], &[80_000.0], 1e-9);
    assert!(!r["warnings"].to_string().contains("body `Bar`"), "{r}");
}

#[test]
fn the_expected_mass_agrees_within_its_tolerance_only() {
    let mut s = steel_block();
    // 6.28e-4 t against 6.2e-4 t is 1.290 % more, against 6.4e-4 t 1.875 % less.
    for (expected, tolerance, agrees) in [(6.2e-4, 0.0130, true), (6.2e-4, 0.0129, false), (6.4e-4, 0.0188, true), (6.4e-4, 0.0187, false)] {
        let r = mass(&mut s, json!({"expected": {"mass": expected, "tolerance": tolerance}}));
        let e = &r["expected"];
        assert_eq!(e["agrees"], agrees, "{e}");
        close(&e["difference"], &[6.28e-4 - expected], 1e-9);
        close(&e["relative_difference"], &[6.28e-4 / expected - 1.0], 1e-9);
        assert_eq!((&e["mass"], &e["tolerance"]), (&json!(expected), &json!(tolerance)));
    }
    // A sum with something missing agrees with nothing.
    s.execute("mesh.node.add", &json!({"label": 9000, "xyz": [500, 0, 0]})).unwrap();
    s.execute("mesh.node.add", &json!({"label": 9001, "xyz": [600, 0, 0]})).unwrap();
    s.execute("mesh.element.add", &json!({"label": 9000, "kind": "rod2", "nodes": [9000, 9001]})).unwrap();
    let r = mass(&mut s, json!({"expected": {"mass": 6.28e-4, "tolerance": 0.01}}));
    assert_eq!((&r["complete"], &r["expected"]["agrees"]), (&json!(false), &json!(false)));
}

#[test]
fn what_is_missing_is_named_and_counted() {
    let mut s = steel_block();
    block(&mut s, "Glue", "hex8", [0.0, 0.0, 30.0], [200.0, 20.0, 1.0], [3, 1, 1]);
    block(&mut s, "Lid", "hex8", [0.0, 0.0, 40.0], [200.0, 20.0, 5.0], [2, 1, 1]);
    s.execute("model.material.create", &json!({"name": "Epoxy", "elastic": {"type": "isotropic", "young": 3000, "poisson": 0.35}})).unwrap();
    section(&mut s, "Glue", "Epoxy");
    let r = mass(&mut s, json!({"by": "section"}));
    assert_eq!(r["complete"], false);
    close(&r["mass"], &[6.28e-4], 1e-12);
    close(&r["volume"], &[84_000.0], 1e-12);
    assert_eq!(r["without_density"], json!([{"material": "Epoxy", "elements": {"count": 3, "labels": [41, 42, 43]}}]));
    assert_eq!(r["without_section"], json!({"count": 2, "labels": [44, 45]}));
    let glue = &r["groups"][1];
    assert_eq!((&glue["without_density"], &glue["mass"], &glue["center_of_mass"]), (&json!(3), &json!(0.0), &Value::Null));
    let warnings = r["warnings"].to_string();
    assert!(warnings.contains("`Epoxy` has no density") && warnings.contains("2 elements have no section (44, 45)"), "{warnings}");

    // A material in use is not deleted; once its section is gone its elements are named instead.
    assert!(s.execute("model.material.delete", &json!({"name": "Epoxy"})).is_err());
    s.execute("model.section.delete", &json!({"name": "Glue"})).unwrap();
    s.execute("model.material.delete", &json!({"name": "Epoxy"})).unwrap();
    let r = mass(&mut s, json!({}));
    assert_eq!((&r["without_density"], &r["without_section"]["count"]), (&json!([]), &json!(5)));
}

/// A section on labels whose mesh a remesh replaced (#1599) weighs other elements: the sum is not
/// complete, agrees with nothing and says so, as `model.check` does.
#[test]
fn a_section_on_a_replaced_mesh_is_named() {
    let (_dir, mut s) = scripted(json!([
        {"command": "solid.box", "params": {"corner": [0, 0, 0], "length": 200, "width": 20, "height": 20, "body_name": "Bar"}},
    ]));
    s.execute("mesh.hex.generate", &json!({"body": "Bar", "size": 10})).unwrap();
    s.execute("model.material.create", &json!({"name": "Steel", "density": 7.85e-9})).unwrap();
    let labels: Vec<u32> = s.model.elements().keys().copied().collect();
    s.execute("model.set.create", &json!({"name": "picked", "elements": labels})).unwrap();
    s.execute("model.section.create", &json!({"name": "Bar", "set": "picked", "material": "Steel", "kind": {"type": "solid"}})).unwrap();
    let expected = json!({"expected": {"mass": 6.28e-4, "tolerance": 0.01}});
    assert_eq!(mass(&mut s, expected.clone())["expected"]["agrees"], true);

    s.execute("mesh.hex.generate", &json!({"body": "Bar", "size": 20})).unwrap();
    let r = mass(&mut s, expected);
    assert_eq!((&r["complete"], &r["expected"]["agrees"]), (&json!(false), &json!(false)), "{r}");
    assert_eq!(r["stale_sets"], json!(["picked"]));
    let warnings = r["warnings"].to_string();
    assert!(warnings.contains("set `picked` of section `Bar`") && warnings.contains("define it again"), "{warnings}");
    s.execute("model.set.edit", &json!({"name": "picked", "geometry": [{"body": "Bar"}]})).unwrap();
    let r = mass(&mut s, json!({}));
    assert_eq!((&r["complete"], &r["stale_sets"]), (&json!(true), &json!([])));
}

/// A point mass on a node that is gone, and a section on a body that is not meshed: the sum lacks
/// what they carry, so it is not complete, agrees with nothing and names the set. A point mass
/// with no node left is refused.
#[test]
fn a_set_with_members_off_the_mesh_is_named() {
    let mut s = steel_block();
    for (label, x) in [(9000, 300), (9001, 400)] {
        s.execute("mesh.node.add", &json!({"label": label, "xyz": [x, 0, 0]})).unwrap();
    }
    s.execute("model.set.create", &json!({"name": "tip", "nodes": [9000, 9001]})).unwrap();
    s.execute("model.mass.create", &json!({"name": "Bolts", "target": {"set": "tip"}, "mass": 1e-4})).unwrap();
    let whole = json!({"expected": {"mass": 8.28e-4, "tolerance": 0.5}});
    let r = mass(&mut s, whole.clone());
    assert_eq!((&r["complete"], &r["expected"]["agrees"], &r["missing_members"]), (&json!(true), &json!(true), &json!([])));
    close(&r["mass"], &[8.28e-4], 1e-12);

    s.execute("mesh.node.remove", &json!({"label": 9001})).unwrap();
    let r = mass(&mut s, whole);
    close(&r["mass"], &[7.28e-4], 1e-12);
    assert_eq!((&r["complete"], &r["expected"]["agrees"]), (&json!(false), &json!(false)), "{r}");
    assert_eq!(r["missing_members"], json!([{"set": "tip", "used_by": ["point mass `Bolts`"], "missing": ["node 9001 is not in the mesh"]}]));
    assert_eq!(r["point_masses"][0]["nodes"], 1);
    let warnings = r["warnings"].to_string();
    assert!(warnings.contains("set `tip` of point mass `Bolts`: node 9001 is not in the mesh"), "{warnings}");

    s.execute("mesh.node.remove", &json!({"label": 9000})).unwrap();
    let error = s.execute("model.mass", &json!({})).unwrap_err().to_string();
    assert!(error.contains("point mass `Bolts`: set `tip` has no nodes"), "{error}");
    s.execute("model.mass.delete", &json!({"name": "Bolts"})).unwrap();
    assert_eq!(mass(&mut s, json!({}))["complete"], true, "a set nothing weighs is not in the sum");

    section(&mut s, "Lid", "Steel");
    let r = mass(&mut s, json!({}));
    assert_eq!((&r["complete"], &r["missing_members"][0]["used_by"]), (&json!(false), &json!(["section `Lid`"])), "{r}");
}

/// `model.check` names a missing density when a load needs one, before any step does.
#[test]
fn model_check_names_a_missing_density_under_gravity_and_spin() {
    for load in [
        json!({"type": "gravity", "acceleration": [0, 0, -9810]}),
        json!({"type": "centrifugal", "point": [0, 0, 0], "axis": [1, 0, 0], "angular_velocity": 100}),
    ] {
        let mut s = steel_block();
        s.execute("model.material.edit", &json!({"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}})).unwrap();
        s.execute("model.step.create", &json!({"name": "Static", "procedure": {"type": "static"}})).unwrap();
        let mut params = load.clone();
        params["name"] = json!("Body");
        s.execute("model.load.create", &params).unwrap_or_else(|e| panic!("{load}: {e}"));
        let check = s.execute("model.check", &json!({})).unwrap().to_string();
        assert!(check.contains("has no density, and load `Body` is"), "{check}");
        assert_eq!(mass(&mut s, json!({}))["complete"], false);
    }
}

#[test]
fn mass_hostile_params_never_panic() {
    let mut empty = Session::default();
    let error = empty.execute("model.mass", &json!({})).unwrap_err().to_string();
    assert!(error.contains("a mesh"), "{error}");

    let mut s = steel_block();
    let before = s.model.clone();
    for bad in [
        json!({"by": "material"}),
        json!({"by": 3}),
        json!({"about": [0, 0]}),
        json!({"about": [0, 0, "x"]}),
        json!({"about": [0, 0, null]}),
        json!({"mass": "exact"}),
        json!({"expected": 1.0}),
        json!({"expected": {"mass": 1.0}}),
        json!({"expected": {"tolerance": 0.1}}),
        json!({"expected": {"mass": 0, "tolerance": 0.1}}),
        json!({"expected": {"mass": -1, "tolerance": 0.1}}),
        json!({"expected": {"mass": 1, "tolerance": 0}}),
        json!({"expected": {"mass": 1, "tolerance": -0.1}}),
        json!({"expected": {"mass": 1, "tolerance": 2}}),
        json!({"expected": {"mass": 1, "tolerance": 0.1, "volume": 3}}),
        json!({"unknown": 1}),
    ] {
        assert!(s.execute("model.mass", &bad).is_err(), "{bad}");
        assert_eq!(s.model, before, "{bad}");
    }
    let error = s.execute("model.mass", &json!({"expected": {"mass": 0, "tolerance": 0.1}})).unwrap_err().to_string();
    assert!(error.contains("`expected.mass` must be a positive number"), "{error}");
    // Numbers at the ends of the range give an answer without a `null` or a refusal with a reason.
    s.execute("mesh.node.add", &json!({"label": 9000, "xyz": [300, 0, 0]})).unwrap();
    s.execute("model.set.create", &json!({"name": "tip", "nodes": [9000]})).unwrap();
    s.execute("model.mass.create", &json!({"name": "Motor", "target": {"set": "tip"}, "mass": 1e-4})).unwrap();
    for far in [json!([1e300, -1e300, 1e300]), json!([1e200, 0, 0]), json!([0, 0, -1e160])] {
        for by in [json!({}), json!({"by": "section"})] {
            let mut params = by;
            params["about"] = far.clone();
            let error = s.execute("model.mass", &params).unwrap_err().to_string();
            assert!(error.contains("`about` is too far from the model"), "{params}: {error}");
        }
    }
    let r = mass(&mut s, json!({"about": [1e120, 0, 0], "by": "section"}));
    for row in [&r, &r["groups"][0], &r["point_masses"][0]] {
        assert!(numbers(&row["inertia_about"])[1] > 1e236, "{row}");
    }
    let error = s.execute("model.mass", &json!({"expected": {"mass": 5e-324, "tolerance": 0.1}})).unwrap_err().to_string();
    assert!(error.contains("`expected.mass`"), "{error}");
    mass(&mut s, json!({"expected": {"mass": 1e-300, "tolerance": 1e-300}}));
    let metres = || {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
        s
    };
    // A tetrahedron whose volume is below the smallest number, one of 1 m³/6 as dense as numbers go,
    // and one as large as coordinates may be, whose mass is beyond the largest number. Each is
    // built without a refusal, so a finite answer or the refusal with its reason is of `model.mass`.
    // A panic, which the session turns into an internal error, is neither.
    for (size, refusal) in [(1e-120, Some("inverted or degenerate")), (1.0, None), (1e9, Some("the mass or inertia of the model is not finite"))] {
        let mut s = metres();
        for (label, xyz) in [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]].iter().enumerate() {
            let xyz = xyz.map(|c| f64::from(c) * size);
            s.execute("mesh.node.add", &json!({"label": label + 1, "xyz": xyz})).unwrap_or_else(|e| panic!("a node at {size:e}: {e}"));
        }
        for (id, params) in [
            ("mesh.element.add", json!({"label": 1, "kind": "tet4", "nodes": [1, 2, 3, 4]})),
            ("model.material.create", json!({"name": "M", "density": 1e300})),
            ("model.set.create", json!({"name": "all", "elements": [1]})),
            ("model.section.create", json!({"name": "all", "set": "all", "material": "M", "kind": {"type": "solid"}})),
        ] {
            s.execute(id, &params).unwrap_or_else(|e| panic!("{id} at {size:e}: {e}"));
        }
        match (s.execute("model.mass", &json!({"by": "section", "about": [size, size, size]})), refusal) {
            (Ok(r), None) => {
                for body in [&r, &r["groups"][0]] {
                    assert!(body["mass"].as_f64().is_some_and(|m| m.is_finite() && m > 0.0), "{body}");
                    for (key, count) in [("center_of_mass", 3), ("inertia", 6), ("inertia_about", 6), ("principal_inertia", 3)] {
                        let values = numbers(&body[key]);
                        assert!(values.len() == count && values.iter().all(|v| v.is_finite()), "{key}: {body}");
                    }
                }
            }
            (Err(e), Some(why)) => assert!(!matches!(e, EngineError::Internal { .. }) && e.to_string().contains(why), "at {size:e}: {e}"),
            (reply, _) => panic!("at {size:e}: {reply:?}"),
        }
    }
    // Beyond the largest coordinate there is no model to weigh: the node is refused.
    let mut s = metres();
    let e = s.execute("mesh.node.add", &json!({"label": 1, "xyz": [1e120, 0, 0]})).unwrap_err();
    assert!(!matches!(e, EngineError::Internal { .. }) && e.to_string().contains("is not a finite number within"), "{e}");
    assert!(s.model.nodes().is_empty());
}
