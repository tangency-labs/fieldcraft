use super::*;

const T: f64 = 10.0;

fn number_at(v: &Value, pointer: &str) -> f64 {
    v.pointer(pointer).and_then(Value::as_f64).unwrap_or_else(|| panic!("{pointer} in {v}"))
}

fn close(v: &Value, pointer: &str, expected: f64, relative: f64) {
    let got = number_at(v, pointer);
    assert!((got - expected).abs() <= relative * expected.abs().max(1.0), "{pointer}: {got} is not {expected}");
}

/// The strip's materials, supports and load cases: `Pull` with 100 MPa and `Bend` with 60 MPa at
/// the surface, over a section 4 wide and 10 thick. No Poisson's ratio: both are exact in the
/// clamp and at the rigid end, whose grip is at the height of the section's `middle`.
fn load_cases(s: &mut Session, section: Value, middle: f64) {
    s.run_script(&json!([
        {"command": "model.set.create", "params": {"name": "all", "geometry": [{"body": "Behind"}, {"body": "Front"}]}},
        {"command": "model.material.create", "params": {"name": "Mat", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0}}},
        {"command": "model.section.create", "params": {"name": "plate", "set": "all", "material": "Mat", "kind": section}},
        {"command": "model.reference_point.create", "params": {"name": "End", "xyz": [60, 2, middle]}},
        {"command": "model.coupling.create", "params": {"name": "grip", "reference_point": "End", "set": "end", "kind": "kinematic"}},
        {"command": "model.boundary_condition.create", "params": {"name": "clamp", "type": "fixed", "target": {"set": "root"}}},
        {"command": "model.load.create", "params": {"name": "pull", "type": "force", "target": {"reference_point": "End"}, "vector": [4000, 0, 0]}},
        {"command": "model.load.create", "params": {"name": "bend", "type": "moment", "target": {"reference_point": "End"}, "vector": [0, 4000, 0]}},
        {"command": "model.step.create", "params": {"name": "Pull", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["pull"]}},
        {"command": "model.step.create", "params": {"name": "Bend", "procedure": {"type": "static"}, "boundary_conditions": ["clamp"], "loads": ["bend"]}},
        {"command": "solve.static", "params": {"step": "Pull"}},
        {"command": "solve.static", "params": {"step": "Bend"}}
    ]))
    .unwrap();
}

/// A plate strip of solids along X with a toe line across its top at x = 20.
fn solid_strip() -> Session {
    let mut s = Session::default();
    let block = |body: &str, x: [f64; 2], divisions: u32, edges: Value, faces: Value| {
        json!({"command": "mesh.block", "params": {
            "body": body, "kind": "hex20", "divisions": [divisions, 2, 3], "edges": edges, "faces": faces,
            "corners": [[x[0], 0, 0], [x[1], 0, 0], [x[1], 4, 0], [x[0], 4, 0], [x[0], 0, T], [x[1], 0, T], [x[1], 4, T], [x[0], 4, T]]
        }})
    };
    s.run_script(&json!([
        block("Behind", [0.0, 20.0], 5, json!([]), json!({"6": "root", "2": "top"})),
        block("Front", [20.0, 60.0], 10, json!([{"corners": [5, 8], "name": "toe"}]), json!({"4": "end", "2": "top"})),
        {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "Behind", "face": "root"}]}},
        {"command": "model.set.create", "params": {"name": "end", "geometry": [{"body": "Front", "face": "end"}]}},
        {"command": "model.set.create", "params": {"name": "toe", "geometry": [{"body": "Front", "edge": "toe"}]}},
        {"command": "model.set.create", "params": {"name": "front", "geometry": [{"body": "Front", "face": "top"}]}},
        {"command": "model.set.create", "params": {"name": "whole", "geometry": [{"body": "Behind", "face": "top"}, {"body": "Front", "face": "top"}]}}
    ]))
    .unwrap();
    load_cases(&mut s, json!({"type": "solid"}), T / 2.0);
    s
}

fn params(to: &str) -> Value {
    json!({
        "toe": "toe", "surface": "front", "thickness": T, "range": {"to": to}, "cycles": 500_000,
        "class": {"range_at_2e6": "100 MPa", "slope": 3, "source": "a made-up class"}
    })
}

/// Tension F/A and bending 6 M/(b t²) at the surface, by plate theory, and their lives.
#[test]
fn a_solid_strip_gives_the_plate_stress_at_the_toe() {
    let mut s = solid_strip();
    let revision = s.revision();
    let pull = s.execute(WELD_FATIGUE.id, &params("Pull")).unwrap();
    // Three corner nodes on the toe; the mid-side ones are passed over.
    assert_eq!((&pull["count"], &pull["skipped"]["count"], &pull["warnings"]), (&json!(3), &json!(0), &json!([])));
    close(&pull, "/worst/hot_spot/to", 100.0, 1e-6);
    close(&pull, "/worst/life", 2e6, 1e-5);
    close(&pull, "/worst/damage", 0.25, 1e-5);
    assert_eq!(pull["class"]["source"], "a made-up class");
    assert_eq!((&pull["units"]["pressure"], &pull["units"]["length"]), (&json!("MPa"), &json!("mm")));
    close(&pull, "/class/range_at_2e6", 100.0, 1e-12);
    for (k, y) in [0.0, 2.0, 4.0].into_iter().enumerate() {
        close(&pull, &format!("/points/{k}/x"), y, 1e-9);
        close(&pull, &format!("/points/{k}/position/0"), 20.0, 1e-9);
    }

    let bend = s.execute(WELD_FATIGUE.id, &params("Bend")).unwrap();
    close(&bend, "/worst/hot_spot/to", 60.0, 1e-6);
    close(&bend, "/worst/read/to/0", 60.0, 1e-6);
    // From one load case to the other: a range of 40 MPa, whichever way round.
    for (from, to) in [("Bend", "Pull"), ("Pull", "Bend")] {
        let mut p = params(to);
        p["range"]["from"] = json!(from);
        let both = s.execute(WELD_FATIGUE.id, &p).unwrap();
        close(&both, "/worst/stress_range", 40.0, 1e-5);
        close(&both, "/worst/life", 2e6 * 2.5_f64.powi(3), 1e-4);
    }
    assert_eq!(s.revision(), revision, "reading a result is not an edit");
}

#[test]
fn a_history_a_thickness_factor_and_a_cut_off_change_the_life() {
    let mut s = solid_strip();
    // One cycle of 100 MPa and one of 50 MPa a block.
    let mut p = params("Pull");
    p["range"]["factors"] = json!([0, 1, 0.25, 0.75]);
    let r = s.execute(WELD_FATIGUE.id, &p).unwrap();
    close(&r, "/worst/stress_range", 100.0, 1e-6);
    close(&r, "/worst/life", 2e6 / (1.0 + 0.125), 1e-5);
    p["class"]["cut_off"] = json!("50.1 MPa");
    close(&s.execute(WELD_FATIGUE.id, &p).unwrap(), "/worst/life", 2e6, 1e-5);
    // The factor lowers the whole line, its cut-off to 25.05 MPa too: both cycles count, of 2.5·10⁵ and 2·10⁶.
    p["thickness_factor"] = json!(0.5);
    close(&s.execute(WELD_FATIGUE.id, &p).unwrap(), "/worst/life", 2e6 / 9.0, 1e-5);
    p["class"]["cut_off"] = json!("201 MPa");
    let r = s.execute(WELD_FATIGUE.id, &p).unwrap();
    assert_eq!((&r["worst"]["life"], &r["worst"]["damage"]), (&json!("infinite"), &json!(0.0)));
}

/// On shells the face read is the side: bending is tension on one and compression on the other.
#[test]
fn a_shell_strip_is_read_on_the_side_of_its_faces() {
    let mut s = Session::default();
    let block = |body: &str, x: [f64; 2], divisions: u32, edges: Value| {
        json!({"command": "mesh.block", "params": {
            "body": body, "kind": "quad4", "divisions": [divisions, 1], "edges": edges,
            "corners": [[x[0], 0, 0], [x[1], 0, 0], [x[1], 4, 0], [x[0], 4, 0]]
        }})
    };
    s.run_script(&json!([
        block("Behind", [0.0, 20.0], 5, json!([{"corners": [4, 1], "name": "root"}])),
        block("Front", [20.0, 60.0], 10, json!([{"corners": [4, 1], "name": "toe"}, {"corners": [2, 3], "name": "end"}])),
        {"command": "model.set.create", "params": {"name": "root", "geometry": [{"body": "Behind", "edge": "root"}]}},
        {"command": "model.set.create", "params": {"name": "end", "geometry": [{"body": "Front", "edge": "end"}]}},
        {"command": "model.set.create", "params": {"name": "toe", "geometry": [{"body": "Front", "edge": "toe"}]}},
        {"command": "model.set.create", "params": {"name": "plate", "geometry": [{"body": "Front"}]}}
    ]))
    .unwrap();
    load_cases(&mut s, json!({"type": "shell", "thickness": T}), 0.0);
    let elements = s.model.resolve_set("plate").unwrap().elements;
    let side = |faces: &[u8]| elements.iter().flat_map(|e| faces.iter().map(move |f| json!({"element": e, "face": f}))).collect::<Vec<_>>();
    // Redefining a set the step does not use leaves its result current.
    for (name, faces) in [("top", side(&[1])), ("bottom", side(&[2])), ("both", side(&[1, 2]))] {
        s.execute("model.set.create", &json!({"name": name, "faces": faces})).unwrap();
    }
    for (surface, bending) in [("top", 60.0), ("bottom", -60.0)] {
        let mut p = params("Bend");
        p["surface"] = json!(surface);
        let r = s.execute(WELD_FATIGUE.id, &p).unwrap();
        close(&r, "/worst/hot_spot/to", bending, 1e-6);
        close(&r, "/worst/stress_range", 60.0, 1e-6);
    }
    let mut p = params("Bend");
    p["surface"] = json!("both");
    let e = s.execute(WELD_FATIGUE.id, &p).unwrap_err().to_string();
    assert!(e.contains("both sides of shell element"), "{e}");
}

/// A plate 10 thick pulled past a rib welded on one side, modelled with a sharp corner at the toe
/// (half of it, in plane strain), with elements `T / divisions` long.
fn rib(divisions: u32) -> Session {
    let mut s = Session::default();
    let block = |body: &str, x: [f64; 2], z: [f64; 2], edges: Value, faces: Value| {
        let along = |a: [f64; 2]| ((a[1] - a[0]) / T * f64::from(divisions)).round() as u32;
        json!({"command": "mesh.block", "params": {
            "body": body, "kind": "hex20", "divisions": [along(x), 1, along(z)], "edges": edges, "faces": faces,
            "corners": [[x[0], 0, z[0]], [x[1], 0, z[0]], [x[1], 2, z[0]], [x[0], 2, z[0]], [x[0], 0, z[1]], [x[1], 0, z[1]], [x[1], 2, z[1]], [x[0], 2, z[1]]]
        }})
    };
    let of = |face: &str, bodies: &[&str]| bodies.iter().map(|b| json!({"body": b, "face": face})).collect::<Vec<_>>();
    let all = ["Under", "Rib", "Front"];
    let sides = [of("y0", &all), of("y1", &all)].concat();
    s.run_script(&json!([
        block("Under", [0.0, 5.0], [0.0, T], json!([{"corners": [1, 4], "name": "low"}]), json!({"6": "mid", "3": "y0", "5": "y1"})),
        block("Rib", [0.0, 5.0], [T, 25.0], json!([]), json!({"6": "mid", "3": "y0", "5": "y1"})),
        block("Front", [5.0, 55.0], [0.0, T], json!([{"corners": [5, 8], "name": "toe"}]), json!({"4": "end", "2": "top", "3": "y0", "5": "y1"})),
        {"command": "model.set.create", "params": {"name": "all", "geometry": all.map(|b| json!({"body": b}))}},
        {"command": "model.set.create", "params": {"name": "mid", "geometry": of("mid", &["Under", "Rib"])}},
        {"command": "model.set.create", "params": {"name": "sides", "geometry": sides}},
        {"command": "model.set.create", "params": {"name": "end", "geometry": of("end", &["Front"])}},
        {"command": "model.set.create", "params": {"name": "front", "geometry": of("top", &["Front"])}},
        {"command": "model.set.create", "params": {"name": "toe", "geometry": [{"body": "Front", "edge": "toe"}]}},
        {"command": "model.set.create", "params": {"name": "low", "geometry": [{"body": "Under", "edge": "low"}]}},
        {"command": "model.material.create", "params": {"name": "Steel", "elastic": {"type": "isotropic", "young": 210000, "poisson": 0.3}}},
        {"command": "model.section.create", "params": {"name": "joint", "set": "all", "material": "Steel", "kind": {"type": "solid"}}},
        {"command": "model.boundary_condition.create", "params": {"name": "mid", "type": "symmetry", "target": {"set": "mid"}, "plane": "x"}},
        {"command": "model.boundary_condition.create", "params": {"name": "sides", "type": "symmetry", "target": {"set": "sides"}, "plane": "y"}},
        {"command": "model.boundary_condition.create", "params": {"name": "low", "type": "displacement", "target": {"set": "low"}, "values": [null, null, 0, null, null, null]}},
        {"command": "model.load.create", "params": {"name": "pull", "type": "pressure", "set": "end", "magnitude": -100}},
        {"command": "model.step.create", "params": {"name": "Pull", "procedure": {"type": "static"}, "boundary_conditions": ["mid", "sides", "low"], "loads": ["pull"]}},
        {"command": "solve.static", "params": {"step": "Pull"}}
    ]))
    .unwrap();
    s
}

/// Three meshes of a rib's toe, each twice as fine: the stress at the toe node keeps rising (the
/// corner is singular), the hot-spot stress settles, within 3 % between the two finest.
#[test]
fn the_hot_spot_stress_settles_while_the_toe_stress_rises() {
    let (mut toe, mut hot) = (Vec::new(), Vec::new());
    for divisions in [4, 8, 16] {
        let mut s = rib(divisions);
        let r = s.execute(WELD_FATIGUE.id, &params("Pull")).unwrap();
        assert_eq!(r["warnings"], json!([]));
        hot.push(number_at(&r, "/worst/hot_spot/to"));
        let node = r["worst"]["node"].as_u64().unwrap() as u32;
        let result = solved(&s, "Pull").unwrap();
        let stress = linear(&result).unwrap();
        toe.push(stress.stress[stress.nodes.binary_search(&node).unwrap()][0] / 1e6);
    }
    let rises = |v: &[f64], k: usize| v[k + 1] / v[k] - 1.0;
    assert!(rises(&toe, 0) > 0.1 && rises(&toe, 1) > 0.1, "toe {toe:?}, hot spot {hot:?}");
    assert!(rises(&hot, 1).abs() < 0.03, "toe {toe:?}, hot spot {hot:?}");
    // The rib draws stress to its toe: more than the plate's own 100 MPa.
    assert!(hot[2] > 100.0, "toe {toe:?}, hot spot {hot:?}");
}

#[test]
fn coarse_elements_and_short_plates_are_reported() {
    let mut s = solid_strip();
    // The elements are 4 long: with a 5 thick plate the points are 3 apart.
    let mut p = params("Pull");
    p["thickness"] = json!(5);
    let r = s.execute(WELD_FATIGUE.id, &p).unwrap();
    let warning = r["warnings"][0].as_str().unwrap();
    assert!(warning.contains("4 mm") && warning.contains("3 mm"), "{warning}");
    p["thickness"] = json!(50);
    let e = s.execute(WELD_FATIGUE.id, &p).unwrap_err().to_string();
    assert!(e.contains("20 mm") && e.contains("50 mm") && e.contains("ends too soon"), "{e}");
}

#[test]
fn what_cannot_be_assessed_is_refused() {
    let mut s = solid_strip();
    let mut refuse = |pointer: &str, value: Value, says: &str| {
        let mut p = params("Pull");
        let (parent, key) = pointer.rsplit_once('/').unwrap();
        let holder = p.pointer_mut(parent).and_then(Value::as_object_mut).unwrap();
        if value.is_null() {
            holder.remove(key);
        } else {
            holder.insert(key.into(), value);
        }
        let e = s.execute(WELD_FATIGUE.id, &p).unwrap_err().to_string();
        assert!(e.contains(says), "{pointer}: {e}");
    };
    refuse("/thickness", Value::Null, "thickness");
    refuse("/thickness", json!(-1), "thickness");
    refuse("/surface", json!("whole"), "one side");
    refuse("/surface", json!("nowhere"), "nowhere");
    refuse("/surface", json!("toe"), "no element faces");
    refuse("/toe", json!("end"), "is not on the surface");
    refuse("/range/to", json!("Push"), "Push");
    refuse("/range/factors", json!([1, 1]), "no cycle");
    refuse("/class/source", json!(" "), "source");
    refuse("/class/slope", json!(0), "slope");
    refuse("/class/slope", Value::Null, "slope");
    refuse("/class/knee_cycles", json!(1e7), "go together");
    refuse("/class", Value::Null, "class");
    s.execute("model.load.edit", &json!({"name": "pull", "type": "force", "target": {"reference_point": "End"}, "vector": [1, 0, 0]})).unwrap();
    let e = s.execute(WELD_FATIGUE.id, &params("Pull")).unwrap_err().to_string();
    assert!(e.contains("stale"), "{e}");
}
