//! `solve.static.grid` on several bodies held to each other by bonds, the model's or those found
//! where faces touch: two blocks stacked and pulled apart (a closed-form case), and what is
//! refused.

use super::*;

/// Two blocks of 20 × 10 × 10 mm, `Base` from (0, 0, 0) and `Cap` on it from (0, 0, 10), and
/// a 5 mm cube `Away` apart from them.
const STACK: &str = r#"{"commands": [
    {"command": "solid.box", "params": {"length": 20, "width": 10, "height": 10, "body_name": "Base"}},
    {"command": "solid.box", "params": {"length": 20, "width": 10, "height": 10, "corner": [0, 0, 10], "operation": "new_body", "touching": "separate", "body_name": "Cap"}},
    {"command": "solid.box", "params": {"length": 5, "width": 5, "height": 5, "corner": [40, 0, 0], "operation": "new_body", "touching": "separate", "body_name": "Away"}}
]}"#;

/// The face sets of [`stacked`]: each a list of (body, the centre of its face).
const SETS: [(&str, &[(&str, [f64; 3])]); 6] = [
    ("x0", &[("Base", [0.0, 5.0, 5.0]), ("Cap", [0.0, 5.0, 15.0])]),
    ("y0", &[("Base", [10.0, 0.0, 5.0]), ("Cap", [10.0, 0.0, 15.0])]),
    ("z0", &[("Base", [10.0, 5.0, 0.0])]),
    ("top", &[("Cap", [10.0, 5.0, 20.0])]),
    ("base_top", &[("Base", [10.0, 5.0, 10.0])]),
    ("cap_bottom", &[("Cap", [10.0, 5.0, 10.0])]),
];

/// [`STACK`] with `Base` and `Cap` in steel (`Away` has no section), held as [`pulled`] holds
/// the block (by symmetry on `x0` and `y0` of both and on the base's `z0`) and pulled on the
/// cap's top with [`PULL`]: step `Pull`. Bond `Glue` with this `grip` holds the cap's bottom to
/// the base's top. The exact solution is the uniform stress σ_zz = [`PULL`] in both: the faces
/// that are bonded carry it across, and only along their normal, so a sliding bond carries it
/// as well.
fn stacked(grip: &str) -> (TempDir, Session) {
    stacked_apart(grip, 0.0)
}

/// [`stacked`] with the cap raised by `gap` (mm).
fn stacked_apart(grip: &str, gap: f64) -> (TempDir, Session) {
    let bytes = fieldcraft_geometry::script_design(&STACK.replace("[0, 0, 10]", &format!("[0, 0, {}]", 10.0 + gap))).unwrap();
    let (dir, path) = crate::tests::design_file(&bytes);
    let mut s = Session::default();
    s.execute("geometry.open", &json!({"path": path})).unwrap();
    let mut script = vec![
        json!({"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Base"}, {"body": "Cap"}]}}),
        json!({"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": YOUNG, "poisson": POISSON}, "density": DENSITY}}),
        json!({"command": "model.section.create", "params": {"name": "Solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}}),
    ];
    for (name, faces) in SETS {
        let lifted = |body: &str, [x, y, z]: [f64; 3]| [x, y, if body == "Cap" { z + gap } else { z }];
        let geometry: Vec<Value> = faces.iter().map(|(body, at)| json!({"body": body, "face": face(&s, body, lifted(body, *at))})).collect();
        script.push(json!({"command": "model.set.create", "params": {"name": name, "geometry": geometry}}));
    }
    script.extend([
        json!({"command": "interaction.bond", "params": {"name": "Glue", "first": "base_top", "second": "cap_bottom", "grip": grip}}),
        json!({"command": "model.boundary_condition.create", "params": {"name": "HoldX", "type": "symmetry", "target": {"set": "x0"}, "plane": "x"}}),
        json!({"command": "model.boundary_condition.create", "params": {"name": "HoldY", "type": "displacement", "target": {"set": "y0"}, "values": [null, 0, null, null, null, null]}}),
        json!({"command": "model.boundary_condition.create", "params": {"name": "HoldZ", "type": "frictionless", "target": {"set": "z0"}}}),
        json!({"command": "model.load.create", "params": {"name": "Pull", "type": "pressure", "set": "top", "magnitude": -PULL}}),
        json!({"command": "model.step.create", "params": {"name": "Pull", "procedure": {"type": "static"}, "boundary_conditions": ["HoldX", "HoldY", "HoldZ"], "loads": ["Pull"]}}),
    ]);
    s.run_script(&Value::Array(script)).unwrap();
    (dir, s)
}

/// The parameters of a solve of the two blocks: [`small`], with the cap on the unknowns of
/// each.
fn pair() -> Value {
    with(small(), json!({"max_dofs": 2 * MOST}))
}

/// Bonded or sliding, two blocks carry a pull with the uniform stress of the exact solution.
#[test]
fn two_bonded_blocks_carry_a_uniform_pull() {
    for grip in ["bonded", "sliding"] {
        let (_dir, mut s) = stacked(grip);
        let r = s.execute("solve.static.grid", &pair()).unwrap();
        assert_eq!(r["bodies"], json!(["Base", "Cap"]), "{grip}: {r}");
        assert_eq!(r["warnings"], json!(["no section is assigned to `Away`: not solved"]), "{grip}: {r}");
        let parts = r["parts"].as_array().unwrap();
        assert_eq!(parts.iter().map(|p| p["body"].as_str().unwrap()).collect::<Vec<_>>(), ["Base", "Cap"], "{grip}: {r}");
        assert!(r["body"].is_null() && r["cell_size"].is_null() && parts[1]["cell_size"] == json!(5.0), "{grip}: {r}");
        // The bond joins the 200 mm² the blocks share.
        assert_eq!(r["bonds"][0]["name"], "Glue", "{grip}: {r}");
        assert!(close(number(&r["bonds"][0]["area"]), 200.0, 1e-9), "{grip}: {r}");
        assert!(close(number(&r["max_von_mises"]["value"]), PULL, STRESS), "{grip}: {r}");
        // The cap's far corner, (20, 10, 20), moves most: lengthened along z and drawn in
        // along x and y by Poisson's ratio.
        let strain = PULL / YOUNG;
        let corner = strain * ((POISSON * 20.0).powi(2) + (POISSON * 10.0).powi(2) + 20.0f64.powi(2)).sqrt();
        assert!(close(number(&r["max_displacement"]["value"]), corner, STRESS), "{grip}: {r}");
        assert_eq!(r["max_displacement"]["body"], "Cap", "{grip}: {r}");
        assert!(close(number(&r["reaction_total"][2]), -PULL * 200.0, 1e-6), "{grip}: {r}");
        // The strain energy of the uniform stress: σ² V / 2E over the 4000 mm³ of the two (mJ).
        assert!(close(number(&r["strain_energy"]), PULL * PULL * 4000.0 / (2.0 * YOUNG), STRESS), "{grip}: {r}");
        let (result, current) = s.latest_result("Pull").unwrap();
        let grid = result.grid().unwrap();
        assert!(current && grid.bodies == ["Base", "Cap"] && grid.faces.len() == 12, "{grip}");
        // Kept in SI: as uniform as the peak is close to the pull.
        let stress = &grid.result.von_mises;
        let (low, high) = stress.iter().fold((f64::INFINITY, 0.0f64), |(low, high), v| (low.min(*v), high.max(*v)));
        assert!(stress.iter().all(|v| v.is_finite()) && close(low, high, STRESS), "{grip}: {low} {high}");
        // A probe names the body of each point.
        let p = s.execute("solve.probe", &json!({"step": "Pull", "at": [[20, 10, 20], [20, 10, 0]]})).unwrap();
        assert_eq!((p["nodes"][0]["body"].as_str(), p["nodes"][1]["body"].as_str()), (Some("Cap"), Some("Base")), "{grip}: {p}");
    }
}

/// What a solve of several bodies cannot take is refused by name, the model left as it was.
#[test]
fn what_several_bodies_cannot_be_solved_with_is_refused() {
    let (_dir, s) = stacked("bonded");
    let refused = |script: Value, params: Value, says: &[&str]| {
        let mut tried = s.clone();
        tried.run_script(&script).unwrap();
        let before = tried.model.clone();
        let e = tried.execute("solve.static.grid", &with(pair(), params)).unwrap_err().to_string();
        assert!(says.iter().all(|said| e.contains(said)), "{says:?} are not all in: {e}");
        assert_eq!(tried.model, before);
    };
    // Which bodies.
    refused(json!([]), json!({"body": "Base", "bodies": ["Cap"]}), &["give `body` or `bodies`, not both"]);
    refused(json!([]), json!({"bodies": ["Base", "Base"]}), &["names body `Base` twice"]);
    refused(json!([]), json!({"bodies": []}), &[&format!("must name 1 to {MAX_PARTS} bodies")]);
    refused(json!([]), json!({"bodies": ["Base", "Nope"]}), &["there is no body `Nope`"]);
    // A section on faces alone is assigned to no body.
    let unsectioned = json!({"command": "model.section.delete", "params": {"name": "Solid"}});
    let on_faces =
        json!({"command": "model.section.create", "params": {"name": "Faces", "set": "top", "material": "Steel", "kind": {"type": "solid"}}});
    refused(
        json!([unsectioned, on_faces]),
        json!({}),
        &["no section is assigned to any of the 3 bodies", "assign a solid section to each body to solve"],
    );
    // The base alone: the step's sets and the bond name the cap.
    refused(json!([]), json!({"body": "Base"}), &["set `x0` names body `Cap`, which is not solved with `Base`"]);
    // Nothing holds the cap without the bond, where none is searched for.
    let clamp = json!({"command": "model.boundary_condition.create", "params": {"name": "Clamp", "type": "fixed", "target": {"set": "z0"}}});
    let lone = json!({"command": "model.step.create", "params": {"name": "Lone", "procedure": {"type": "static"}, "boundary_conditions": ["Clamp"], "loads": ["Pull"]}});
    let unbond = json!({"command": "interaction.bond.delete", "params": {"name": "Glue"}});
    refused(json!([clamp, lone, unbond]), json!({"step": "Lone", "find_bonds": false}), &["nothing holds body 1", "(body 1 is `Cap`)"]);
    // A side of a bond on two bodies, and a bond of a body to itself.
    let tops = json!({"command": "model.set.create", "params": {"name": "tops", "geometry": [
        {"body": "Base", "face": face(&s, "Base", [10.0, 5.0, 10.0])}, {"body": "Cap", "face": face(&s, "Cap", [10.0, 5.0, 20.0])}]}});
    let across = json!({"command": "interaction.bond.edit", "params": {"name": "Glue", "first": "tops", "second": "cap_bottom"}});
    refused(json!([tops, across]), json!({}), &["bond `Glue`: set `tops` names faces of several bodies"]);
    let itself = json!({"command": "interaction.bond.edit", "params": {"name": "Glue", "first": "base_top", "second": "z0"}});
    refused(json!([itself]), json!({}), &["bond `Glue` joins body `Base` to itself"]);
    // A bond of faces that do not touch, named by the solver's number.
    let side = json!({"command": "model.set.create", "params": {"name": "base_side", "geometry": [{"body": "Base", "face": face(&s, "Base", [0.0, 5.0, 5.0])}]}});
    let apart = json!({"command": "interaction.bond.edit", "params": {"name": "Glue", "first": "base_side", "second": "cap_bottom"}});
    refused(json!([side, apart]), json!({}), &["bond 0 joins nothing", "(bond 0 is `Glue`)"]);
    // Rounds that follow the solution.
    refused(json!([]), json!({"adapt": 1}), &["set adapt to 0"]);
    // Gravity on a body solved and one that is not.
    let heavy = json!({"command": "model.set.create", "params": {"name": "heavy", "geometry": [{"body": "Base"}, {"body": "Away"}]}});
    let weight =
        json!({"command": "model.load.create", "params": {"name": "Weight", "type": "gravity", "acceleration": [0, 0, -9810], "set": "heavy"}});
    let weighed = json!({"command": "model.step.create", "params": {"name": "Weighed", "procedure": {"type": "static"}, "boundary_conditions": ["HoldX", "HoldY", "HoldZ"], "loads": ["Pull", "Weight"]}});
    refused(
        json!([heavy, weight, weighed]),
        json!({"step": "Weighed"}),
        &["load `Weight`: set `heavy` names body `Away`, which is not solved with `Base`, `Cap`"],
    );
    // A bond of `Away` to itself is no part of a solve of the blocks.
    let mut s = s.clone();
    let away = |name: &str, at: [f64; 3]| json!({"command": "model.set.create", "params": {"name": name, "geometry": [{"body": "Away", "face": face(&s, "Away", at)}]}});
    let script = json!([
        away("away_top", [42.5, 2.5, 5.0]),
        away("away_bottom", [42.5, 2.5, 0.0]),
        {"command": "interaction.bond", "params": {"name": "Far", "first": "away_top", "second": "away_bottom"}},
    ]);
    s.run_script(&script).unwrap();
    let r = s.execute("solve.static.grid", &pair()).unwrap();
    assert!(r["warnings"].as_array().unwrap().contains(&json!("bond `Far` joins bodies that are not solved here")), "{r}");
    assert_eq!(r["bonds"].as_array().map(Vec::len), Some(1), "{r}");
    // Gravity on `Away` alone loads neither block, and says so.
    let script = json!([
        {"command": "model.set.create", "params": {"name": "away", "geometry": [{"body": "Away"}]}},
        {"command": "model.load.create", "params": {"name": "Weight", "type": "gravity", "acceleration": [0, 0, -9810], "set": "away"}},
        {"command": "model.step.create", "params": {"name": "Weighed", "procedure": {"type": "static"}, "boundary_conditions": ["HoldX", "HoldY", "HoldZ"], "loads": ["Pull", "Weight"]}},
    ]);
    s.run_script(&script).unwrap();
    let r = s.execute("solve.static.grid", &with(pair(), json!({"step": "Weighed"}))).unwrap();
    let said = "load `Weight` acts on set `away`, whose bodies are not solved here, and loads none of the bodies solved";
    assert!(r["warnings"].as_array().unwrap().contains(&json!(said)), "{r}");
    assert!(close(number(&r["reaction_total"][2]), -PULL * 200.0, 1e-6), "{r}");
}

/// Blocks with no bond between them are bonded where they touch, to the bits of that bond given.
#[test]
fn blocks_with_no_bond_are_bonded_where_they_touch() {
    let (_dir, mut given) = stacked("bonded");
    let mut s = given.clone();
    s.execute("interaction.bond.delete", &json!({"name": "Glue"})).unwrap();
    let before = s.model.clone();
    let r = s.execute("solve.static.grid", &pair()).unwrap();
    // Nothing of the search is kept: the model has no bond and no set more.
    assert_eq!(s.model, before);
    // One bond, of the base's top and the cap's bottom, over the 200 mm² they share.
    let bonds = r["bonds"].as_array().unwrap();
    assert_eq!(bonds.len(), 1, "{r}");
    let bond = &bonds[0];
    assert!(bond["name"] == "Base to Cap" && bond["found"] == true && bond["grip"] == "bonded", "{r}");
    let between = [10.0, 5.0, 10.0];
    assert_eq!(bond["first"], json!({"body": "Base", "faces": [face(&s, "Base", between)]}), "{r}");
    assert_eq!(bond["second"], json!({"body": "Cap", "faces": [face(&s, "Cap", between)]}), "{r}");
    assert!(close(number(&bond["area"]), 200.0, 1e-9), "{r}");
    // Within twice the larger chordal tolerance of the two, in the reply's unit as they are.
    let chordal = r["parts"].as_array().unwrap().iter().map(|part| number(&part["tolerance"])).fold(0.0, f64::max);
    assert!(chordal > 0.0 && close(number(&bond["tolerance"]), 2.0 * chordal, 1e-12), "{r}");
    let warnings = r["warnings"].as_array().unwrap();
    let said = warnings.iter().filter_map(Value::as_str).find(|w| w.starts_with("the model has no bond between the bodies solved"));
    assert!(warnings.len() == 2 && said.is_some_and(|w| w.contains("found to touch (`Base to Cap`)")), "{r}");
    // The uniform stress of the exact solution, and to the bits of the solve with the bond given.
    assert!(close(number(&r["max_von_mises"]["value"]), PULL, STRESS), "{r}");
    let g = given.execute("solve.static.grid", &pair()).unwrap();
    assert!(g["bonds"][0]["name"] == "Glue" && g["bonds"][0]["found"] == false && g["warnings"].as_array().unwrap().len() == 1, "{g}");
    // A bond of the model says how the model has it hold.
    given.execute("interaction.bond.edit", &json!({"name": "Glue", "first": "base_top", "second": "cap_bottom", "grip": "sliding"})).unwrap();
    assert_eq!(given.execute("solve.static.grid", &pair()).unwrap()["bonds"][0]["grip"], "sliding");
    for key in ["unknowns", "strain_energy", "max_von_mises", "max_displacement", "reactions", "reaction_total"] {
        assert_eq!(r[key], g[key], "{key}");
    }
    assert_eq!((&r["bonds"][0]["area"], &r["bonds"][0]["tolerance"]), (&g["bonds"][0]["area"], &g["bonds"][0]["tolerance"]));
    // Not searched for, nothing holds the cap along z.
    let e = s.execute("solve.static.grid", &with(pair(), json!({"find_bonds": false}))).unwrap_err().to_string();
    assert!(e.contains("body 1 slides along") && e.contains("(body 1 is `Cap`)") && !e.contains("found"), "{e}");
    assert_eq!(s.model, before);
}

/// Bonds found by a solve with a tolerance of its own are made the model's with that of its reply.
#[test]
fn found_bonds_are_made_the_models_with_the_tolerance_of_the_reply() {
    // The cap 0.1 mm above the base: apart at the defaults, touching at a chordal tolerance of 0.1 mm.
    let (_dir, mut s) = stacked_apart("bonded", 0.1);
    s.execute("interaction.bond.delete", &json!({"name": "Glue"})).unwrap();
    let e = s.execute("solve.static.grid", &pair()).unwrap_err().to_string();
    assert!(e.contains("no faces of theirs were found to touch"), "{e}");
    let coarse = with(pair(), json!({"tolerance": 0.1}));
    let r = s.execute("solve.static.grid", &coarse).unwrap();
    let found = &r["bonds"][0];
    assert!(found["found"] == true && close(number(&found["tolerance"]), 0.2, 1e-12), "{r}");
    let said = r["warnings"].as_array().unwrap().iter().filter_map(Value::as_str).any(|w| w.contains("check that it finds the same faces"));
    assert!(said, "{r}");
    // Left at its defaults the finder misses the pair; given the reply's tolerance it finds the same faces.
    let missed = s.execute("interaction.bond.find", &json!({"create": true})).unwrap();
    assert!(missed["pairs"] == json!([]) && missed["created"] == json!([]), "{missed}");
    let made = s.execute("interaction.bond.find", &json!({"bodies": ["Base", "Cap"], "tolerance": found["tolerance"], "create": true})).unwrap();
    assert_eq!((&made["pairs"][0]["first"], &made["pairs"][0]["second"]), (&found["first"], &found["second"]), "{made}");
    // The next solve takes the bond made, and gives the same result.
    let g = s.execute("solve.static.grid", &coarse).unwrap();
    assert!(g["bonds"][0]["name"] == made["created"][0] && g["bonds"][0]["found"] == false, "{g}");
    assert_eq!((&g["strain_energy"], &g["bonds"][0]["area"]), (&r["strain_energy"], &found["area"]));
}

/// A point in one block is read on it, though a cut cell of the other reaches it.
#[test]
fn a_point_is_read_on_the_body_it_is_in() {
    let (_dir, mut s) = stacked("bonded");
    // Cells of 3 mm do not end where the blocks meet: cells of each reach into the other.
    let at = [[10.0, 5.0, 10.5], [10.0, 5.0, 11.0], [10.0, 5.0, 9.5], [10.0, 5.0, 9.0]];
    let r = s.execute("solve.static.grid", &with(pair(), json!({"cell_size": 3, "at": at}))).unwrap();
    let bodies: Vec<_> = r["points"].as_array().unwrap().iter().map(|p| p["body"].as_str()).collect();
    assert_eq!(bodies, [Some("Cap"), Some("Cap"), Some("Base"), Some("Base")], "{r}");
}

/// A 20 × 20 × 10 mm plate `Plate` with a hole of 10 mm through it, and a pin `Pin` that fills
/// the hole.
const PIN: &str = r#"{"commands": [
    {"command": "solid.box", "params": {"length": 20, "width": 20, "height": 10, "body_name": "Plate"}},
    {"command": "solid.cylinder", "params": {"diameter": 10, "height": 10, "base": [10, 10, 0], "axis": "Z", "operation": "cut", "targets": ["Plate"]}},
    {"command": "solid.cylinder", "params": {"diameter": 10, "height": 10, "base": [10, 10, 0], "axis": "Z", "operation": "new_body", "touching": "separate", "body_name": "Pin"}}
]}"#;

/// The faces of `body` whose exact surface is `on`, as a set names them.
fn faces_on(s: &Session, body: &str, on: impl Fn(&AnalyticSurface) -> bool) -> Vec<Value> {
    let shape = s.design.as_deref().unwrap().body(body).unwrap();
    let exact = crate::cmd::mesh::analytic_surfaces(shape);
    let found = shape.faces().iter().zip(&exact).filter(|(_, e)| e.as_ref().is_some_and(&on));
    found.map(|(f, _)| json!({"body": body, "face": f.name})).collect()
}

/// The faces of `body` that lie on a cylinder.
fn round(s: &Session, body: &str) -> Vec<Value> {
    faces_on(s, body, |e| matches!(e, AnalyticSurface::Cylinder { .. }))
}

/// The faces of `body` that lie in the plane z = `z` mm.
fn flat(s: &Session, body: &str, z: f64) -> Vec<Value> {
    faces_on(
        s,
        body,
        |e| matches!(e, AnalyticSurface::Plane { normal, point } if (normal[2].abs() - 1.0).abs() < 1e-12 && (point[2] - z).abs() < 1e-9),
    )
}

/// [`PIN`] in steel: the plate clamped at its bottom, the pin resting on a frictionless
/// support at its own and pressed with [`PULL`] at its top (step `Press`), and the pin's round
/// face sliding in the hole (bond `Fit`).
fn pinned() -> (TempDir, Session) {
    let bytes = fieldcraft_geometry::script_design(PIN).unwrap();
    let (dir, path) = crate::tests::design_file(&bytes);
    let mut s = Session::default();
    s.execute("geometry.open", &json!({"path": path})).unwrap();
    let (hole, side) = (round(&s, "Plate"), round(&s, "Pin"));
    assert!(!hole.is_empty() && !side.is_empty(), "{hole:?} {side:?}");
    let (plate_bottom, pin_bottom, pin_top) = (flat(&s, "Plate", 0.0), flat(&s, "Pin", 0.0), flat(&s, "Pin", 10.0));
    assert_eq!([&plate_bottom, &pin_bottom, &pin_top].map(Vec::len), [1, 1, 1]);
    s.run_script(&json!([
        {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Plate"}, {"body": "Pin"}]}},
        {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": YOUNG, "poisson": POISSON}, "density": DENSITY}},
        {"command": "model.section.create", "params": {"name": "Solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
        {"command": "model.set.create", "params": {"name": "hole", "geometry": hole}},
        {"command": "model.set.create", "params": {"name": "side", "geometry": side}},
        {"command": "model.set.create", "params": {"name": "plate_bottom", "geometry": plate_bottom}},
        {"command": "model.set.create", "params": {"name": "pin_bottom", "geometry": pin_bottom}},
        {"command": "model.set.create", "params": {"name": "pin_top", "geometry": pin_top}},
        {"command": "interaction.bond", "params": {"name": "Fit", "first": "hole", "second": "side", "grip": "sliding"}},
        {"command": "model.boundary_condition.create", "params": {"name": "Clamp", "type": "fixed", "target": {"set": "plate_bottom"}}},
        {"command": "model.boundary_condition.create", "params": {"name": "Rest", "type": "frictionless", "target": {"set": "pin_bottom"}}},
        {"command": "model.load.create", "params": {"name": "Press", "type": "pressure", "set": "pin_top", "magnitude": PULL}},
        {"command": "model.step.create", "params": {"name": "Press", "procedure": {"type": "static"}, "boundary_conditions": ["Clamp", "Rest"], "loads": ["Press"]}},
    ]))
    .unwrap();
    (dir, s)
}

/// A pin that slides in its hole turns in it: refused unless held, and then solved.
#[test]
fn a_pin_turns_in_its_hole_unless_held() {
    // The round faces slide across their cylinder, not across their facets, which would hold it.
    let (_dir, mut s) = pinned();
    let params = with(pair(), json!({"refine": 0, "tolerance": 0.05}));
    let e = s.execute("solve.static.grid", &params).unwrap_err().to_string();
    let turns = ["body 1 turns about (0.000, 0.000, 1.000)", "body 1 turns about (0.000, 0.000, -1.000)"];
    assert!(turns.iter().any(|t| e.contains(t)) && e.ends_with("(body 1 is `Pin`)"), "{e}");
    // Held across x at its top, it is solved, and what holds the two balances the press.
    s.run_script(&json!([
        {"command": "model.boundary_condition.create", "params": {"name": "Key", "type": "displacement", "target": {"set": "pin_top"}, "values": [0, null, null, null, null, null]}},
        {"command": "model.step.edit", "params": {"name": "Press", "boundary_conditions": ["Clamp", "Rest", "Key"]}},
    ]))
    .unwrap();
    let r = s.execute("solve.static.grid", &params).unwrap();
    let (applied, held) = (number(&r["applied_total"][2]), number(&r["reaction_total"][2]));
    assert!(applied < 0.0 && close(held, -applied, 1e-6), "{r}");
}
