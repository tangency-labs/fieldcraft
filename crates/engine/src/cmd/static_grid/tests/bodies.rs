//! `solve.static.grid` on several bodies held to each other by bonds: two blocks stacked and
//! pulled apart (a closed-form case), and what is refused.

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
    let bytes = fieldcraft_geometry::script_design(STACK).unwrap();
    let (dir, path) = crate::tests::design_file(&bytes);
    let mut s = Session::default();
    s.execute("geometry.open", &json!({"path": path})).unwrap();
    let mut script = vec![
        json!({"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Base"}, {"body": "Cap"}]}}),
        json!({"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": YOUNG, "poisson": POISSON}, "density": DENSITY}}),
        json!({"command": "model.section.create", "params": {"name": "Solid", "set": "all", "material": "Steel", "kind": {"type": "solid"}}}),
    ];
    for (name, faces) in SETS {
        let geometry: Vec<Value> = faces.iter().map(|(body, at)| json!({"body": body, "face": face(&s, body, *at)})).collect();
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
    // Nothing holds the cap without the bond.
    let clamp = json!({"command": "model.boundary_condition.create", "params": {"name": "Clamp", "type": "fixed", "target": {"set": "z0"}}});
    let lone = json!({"command": "model.step.create", "params": {"name": "Lone", "procedure": {"type": "static"}, "boundary_conditions": ["Clamp"], "loads": ["Pull"]}});
    let unbond = json!({"command": "interaction.bond.delete", "params": {"name": "Glue"}});
    refused(json!([clamp, lone, unbond]), json!({"step": "Lone"}), &["nothing holds body 1", "(body 1 is `Cap`)"]);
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
