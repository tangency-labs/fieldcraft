use super::*;

/// The 2D channel, x from 0 to 4 m, y from 0 to 2 m and 0.1 m deep, solved on the CPU.
fn flow() -> Session {
    let mut s = crate::fv::case::tests::channel([8, 4, 1]);
    s.execute("solve.fluid", &json!({})).unwrap();
    s
}

/// A slab under the channel's lower wall, its mesh not the channel's: `top` is the face at y = 0.
fn slab() -> Session {
    let mut s = Session::default();
    s.execute("model.units", &json!({"system": "m-kg-s-N-Pa"})).unwrap();
    s.execute(
        "mesh.block",
        &json!({
            "body": "Floor", "kind": "hex8", "divisions": [5, 2, 1],
            "corners": [[0, -0.5, 0], [4, -0.5, 0], [4, 0, 0], [0, 0, 0], [0, -0.5, 0.1], [4, -0.5, 0.1], [4, 0, 0.1], [0, 0, 0.1]],
            "faces": {"1": "front", "2": "back", "3": "bottom", "4": "right", "5": "top", "6": "left"}
        }),
    )
    .unwrap();
    s.execute("model.set.create", &json!({"name": "top", "geometry": [{"body": "Floor", "face": "top"}]})).unwrap();
    s
}

fn vector(v: &Value) -> [f64; 3] {
    [0, 1, 2].map(|k| v[k].as_f64().unwrap())
}

/// The lower wall's force, face by face from the flow, arrives whole on a slab meshed otherwise, from
/// a saved file; a run that would leave out the upper wall's is refused unless it is allowed.
#[test]
fn a_channel_loads_the_slab_under_it() {
    let dir = std::env::temp_dir().join(format!("fieldcraft-fluid-load-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("channel.fc").to_string_lossy().to_string();
    let mut source = flow();
    source.execute("file.save", &json!({"path": path})).unwrap();
    let StepResult::FluidFv(r) = source.latest_result("Flow").unwrap().0.as_ref() else { panic!("a finite-volume result") };
    let last = r.frames.len() - 1;
    let take = Take { pressure: true, shear: true, dry_pressure: 0.0 };
    let every = walls::faces(&source.model, "Flow", r, None, last..last + 1, take).unwrap();
    assert_eq!(every.len(), 16, "eight faces on each wall");
    let mut lower = [0.0; 3];
    for f in every.iter().filter(|f| f.corners.iter().all(|x| x[1].abs() < 1e-12)) {
        for (sum, c) in lower.iter_mut().zip(f.force) {
            *sum += c;
        }
    }
    let scale = every.iter().flat_map(|f| f.force).map(f64::abs).sum::<f64>();
    // Both walls together are the solver's own history, wherever it has a frame's time.
    let mut compared = 0;
    for (k, frame) in r.frames.iter().enumerate() {
        let Some(h) = r.history.times.iter().position(|t| (t - frame.time).abs() <= 1e-9 * r.stats.dt) else { continue };
        let faces = walls::faces(&source.model, "Flow", r, None, k..k + 1, take).unwrap();
        let (both, history) = ([0, 1, 2].map(|k| faces.iter().map(|f| f.force[k]).sum::<f64>()), r.history.groups[0].forces[h]);
        let size = faces.iter().flat_map(|f| f.force).map(f64::abs).sum::<f64>();
        assert!((0..3).all(|k| (both[k] - history[k]).abs() <= 1e-4 * size), "{both:?} {history:?}");
        compared += 1;
    }
    assert!(compared > 0);

    let mut s = slab();
    let mut p = json!({"name": "Wind", "step": "Flow", "file": path, "set": "top", "tolerance": 0.05, "max_lost": 0.05});
    let e = s.execute(FROM_FLUID.id, &p).unwrap_err().to_string();
    assert!(e.contains("reaches no face") && s.model.loads().is_empty(), "{e}");
    p["max_lost"] = json!(1.0);
    let reply = s.execute(FROM_FLUID.id, &p).unwrap();
    let force = vector(&reply["structure"]["force"]);
    assert!((0..3).all(|k| (force[k] - lower[k]).abs() < 1e-12 * scale), "{force:?} is not {lower:?}");
    assert!(force[0] > 0.0, "the flow drags the slab along: {force:?}");
    assert!((reply["structure"]["area"].as_f64().unwrap() - 0.4).abs() < 1e-12);
    assert_eq!(reply["faces_without_wall"], 0);
    let Some(Load::NodalForces { values, .. }) = s.model.load("Wind") else { panic!("{:?}", s.model.load("Wind")) };
    assert_eq!(values.len(), 12);

    // A node that moved since, and only then, stops the analysis until the forces are carried again.
    let (node, stale) =
        (*values.keys().next().unwrap(), |s: &Session| s.model.check().iter().any(|d| d.message.contains("run model.load.from_fluid again")));
    assert!(!stale(&s));
    let mut moved = s.clone();
    let at = moved.model.node(node).unwrap().xyz;
    moved.model.set_node(node, [at[0], at[1] + 1e-6, at[2]]).unwrap();
    assert!(stale(&moved));

    // Again under the same name, without the shear and against 10 Pa behind the wall.
    p["quantities"] = json!(["pressure"]);
    let wet = vector(&s.execute(FROM_FLUID.id, &p).unwrap()["structure"]["force"]);
    p["dry_pressure"] = json!(10.0);
    let net = vector(&s.execute(FROM_FLUID.id, &p).unwrap()["structure"]["force"]);
    assert_eq!(s.model.loads().len(), 1);
    assert!((net[1] - wet[1] - 4.0).abs() < 1e-9 && net[0].abs() < 1e-12, "{net:?} {wet:?}");
    let _ = std::fs::remove_dir_all(dir);
}

#[test]
fn what_cannot_be_carried_over_is_refused_and_changes_nothing() {
    let mut s = flow();
    s.execute("model.set.create", &json!({"name": "wet", "geometry": [{"body": "Wake", "face": "bottom"}]})).unwrap();
    let e = s
        .execute(FROM_FLUID.id, &json!({"name": "Wind", "step": "Flow", "set": "wet", "tolerance": 0.05, "max_lost": 0.05}))
        .unwrap_err()
        .to_string();
    assert!(e.contains("fluid's own mesh"), "{e}");
    let typed = json!({"name": "Wind", "type": "nodal_forces", "set": "wet", "values": [[1, [1.0, 0.0, 0.0]]]});
    assert!(s.execute("model.load.create", &typed).is_err());
    assert!(s.model.loads().is_empty());

    // Each bad value on a transfer that would otherwise succeed.
    let dir = std::env::temp_dir().join(format!("fieldcraft-fluid-load-refused-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("channel.fc").to_string_lossy().to_string();
    s.execute("file.save", &json!({"path": path})).unwrap();
    let saved = json!({"name": "Wind", "step": "Flow", "file": path, "set": "wet", "tolerance": 0.05, "max_lost": 1.0});
    let e = s.execute(FROM_FLUID.id, &saved).unwrap_err().to_string();
    assert!(e.contains("fluid's own mesh"), "its own flow read back from a file: {e}");
    let mut s = slab();
    let good = json!({"name": "Wind", "step": "Flow", "file": path, "set": "top", "tolerance": 0.05, "max_lost": 1.0});
    for (key, bad) in [
        ("step", json!("Nothing")),
        ("step", Value::Null),
        ("set", json!("dry")),
        ("quantities", json!(["temperature"])),
        ("quantities", json!([])),
        ("frame", json!(1_000_000)),
        ("frame", json!(-1)),
        ("from", json!(1e300)),
        ("walls", json!(["roof"])),
        ("tolerance", json!(-1.0)),
        ("tolerance", Value::Null),
        ("max_lost", Value::Null),
        ("max_lost", json!(2.0)),
        ("about", json!([0.0])),
        ("dry_pressure", json!("high")),
        ("file", json!("/nowhere/flow.fc")),
    ] {
        let mut p = good.clone();
        p[key] = bad.clone();
        assert!(s.execute(FROM_FLUID.id, &p).is_err(), "{key}: {bad}");
    }
    assert!(s.model.loads().is_empty());
    s.execute(FROM_FLUID.id, &good).unwrap();
    let _ = std::fs::remove_dir_all(dir);
}
