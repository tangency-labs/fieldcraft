use super::*;
use crate::cmd::replace::tests::two_boxes;

fn stale(s: &Session) -> Vec<&str> {
    s.outdated_meshes().iter().map(|d| d.body.as_str()).collect()
}

fn size(s: &mut Session, name: &str, body: &str, size: f64) {
    s.execute("mesh.size.set", &json!({"name":name,"size":size,"bodies":[body]})).unwrap();
}

fn generate(s: &mut Session, body: &str) {
    s.execute("mesh.hex.generate", &json!({"body":body,"size":5})).unwrap();
}

fn check_unknown(s: &mut Session) {
    // The journal was edited directly to simulate a file with an unreadable entry.
    s.freshness.take();
    let check = s.execute("model.check", &json!({})).unwrap();
    assert_eq!(stale(s), ["Box.1"]);
    assert!(
        check["diagnostics"]
            .as_array()
            .unwrap()
            .iter()
            .any(|d| { d["severity"] == "warning" && d["subject"] == "body `Box.1`" && d["message"].as_str().unwrap().contains("Cannot verify") })
    );
    assert!(s.remesh_for(Some("Box.1")).is_err());
    assert!(s.remesh_for(None).is_err());
}

#[test]
fn failed_mesher_conversion_blocks_replay_even_without_later_edits() {
    let (_dir, mut s) = two_boxes();
    generate(&mut s, "Box.2");
    generate(&mut s, "Box.1");
    s.journal.last_mut().unwrap().1["size"] = json!("5 Pa");
    check_unknown(&mut s);
    generate(&mut s, "Box.1");
    assert!(stale(&s).is_empty());
}

#[test]
fn failed_mirror_conversion_warns_on_the_recorded_image_not_the_source() {
    let (_dir, mut s) = two_boxes();
    generate(&mut s, "Box.2");
    s.execute("mesh.mirror", &json!({"bodies":["Box.2"],"plane":{"point":[10,0,0],"normal":[1,0,0]}})).unwrap();
    s.journal.last_mut().unwrap().1["plane"]["point"][0] = json!("10 Pa");
    check_unknown(&mut s);
}

#[test]
fn failed_plan_conversion_only_blocks_meshes_using_that_plan() {
    let (_dir, mut s) = two_boxes();
    generate(&mut s, "Box.2");
    s.execute("mesh.plan", &json!({"body":"Box.1","name":"One","size":5})).unwrap();
    s.execute("mesh.plan.apply", &json!({"plan":"One"})).unwrap();
    s.execute("mesh.plan", &json!({"body":"Box.1","name":"One","size":2})).unwrap();
    s.journal.last_mut().unwrap().1["size"] = json!("2 Pa");
    check_unknown(&mut s);
}

#[test]
fn failed_target_resolution_does_not_revive_an_earlier_generation() {
    let (_dir, mut s) = two_boxes();
    generate(&mut s, "Box.1");
    generate(&mut s, "Box.2");
    s.execute("mesh.hex.generate", &json!({"bodies":["Box.1"],"size":4})).unwrap();
    s.journal.last_mut().unwrap().1["bodies"] = json!(["Box.1", "Box.1"]);
    check_unknown(&mut s);
    assert!(s.outdated_meshes()[0].message.contains("listed twice"));
}

#[test]
fn failed_legacy_plan_resolution_warns_for_the_unattributed_mesh() {
    let (_dir, mut s) = two_boxes();
    generate(&mut s, "Box.2");
    s.execute("mesh.plan", &json!({"body":"Box.1","name":"One","size":5})).unwrap();
    s.execute("mesh.plan.apply", &json!({"plan":"One"})).unwrap();
    s.journal_header.mesh_targets.clear();
    s.execute("mesh.plan.delete", &json!({"name":"One"})).unwrap();
    check_unknown(&mut s);
}

#[test]
fn failed_local_size_conversion_only_blocks_the_affected_body() {
    let (_dir, mut s) = two_boxes();
    generate(&mut s, "Box.2");
    generate(&mut s, "Box.1");
    size(&mut s, "Fine", "Box.1", 2.);
    s.journal.last_mut().unwrap().1["size"] = json!("2 Pa");
    check_unknown(&mut s);
    generate(&mut s, "Box.1");
    assert!(stale(&s).is_empty());
}

#[test]
fn independent_changes_remesh_one_at_a_time_in_original_units() {
    let (_dir, mut s) = two_boxes();
    let hex = json!({"body":"Box.1","size":5,"order":2,"tolerance":0.01});
    s.execute("mesh.hex.generate", &hex).unwrap();
    s.execute("mesh.tet.generate", &json!({"body":"Box.2","size":4})).unwrap();
    size(&mut s, "BothA", "Box.1", 2.5);
    size(&mut s, "BothB", "Box.2", 3.);
    let check = s.execute("model.check", &json!({})).unwrap();
    let warnings: Vec<_> = check["diagnostics"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|d| d["message"].as_str().unwrap().contains("to remesh"))
        .map(|d| &d["subject"])
        .collect();
    assert_eq!(warnings, ["body `Box.1`", "body `Box.2`"]);
    assert_eq!(stale(&s), ["Box.1", "Box.2"]);
    assert!(s.mesh_outdated().unwrap().contains("2 bodies"));
    assert_eq!(s.remesh_for(Some("Box.2")).unwrap().0, "mesh.tet.generate");
    s.execute("model.units", &json!({"system":"m-kg-s-N-Pa"})).unwrap();
    let (id, p) = s.remesh_for(None).unwrap();
    assert_eq!(id, "mesh.hex.generate");
    assert_eq!(p["order"], 2);
    let converted = crate::units::geometry_params(&s, &id, &p).unwrap();
    assert_eq!(converted["size"].as_f64(), Some(5.));
    assert_eq!(converted["tolerance"].as_f64(), Some(0.01));
    let other = s.model.body_mesh("Box.2");
    s.execute(&id, &p).unwrap();
    assert_eq!(other, s.model.body_mesh("Box.2"));
    assert_eq!(stale(&s), ["Box.2"]);
    assert_eq!(s.remesh_for(None).unwrap().0, "mesh.tet.generate");
    s.execute("mesh.clear", &json!({"bodies":["Box.2"]})).unwrap();
    assert!(stale(&s).is_empty());
    s.undo().unwrap();
    assert_eq!(stale(&s), ["Box.2"]);
}

#[test]
fn effective_size_survives_moves_overrides_and_reversion() {
    let (_dir, mut s) = two_boxes();
    s.execute("mesh.size.global", &json!({"size":5})).unwrap();
    size(&mut s, "Small", "Box.1", 3.);
    size(&mut s, "Large", "Box.1", 6.);
    generate(&mut s, "Box.1");
    s.execute("mesh.hex.generate", &json!({"body":"Box.2"})).unwrap();
    size(&mut s, "Large", "Box.1", 7.);
    assert!(stale(&s).is_empty());
    s.execute("mesh.size.global", &json!({"size":4})).unwrap();
    assert_eq!(stale(&s), ["Box.2"]);
    s.execute("mesh.size.global", &json!({"size":5})).unwrap();
    assert!(stale(&s).is_empty());
    size(&mut s, "Small", "Box.2", 3.);
    assert_eq!(stale(&s), ["Box.1", "Box.2"]);
    size(&mut s, "Small", "Box.1", 3.);
    assert!(stale(&s).is_empty());
    s.execute("mesh.size.clear", &json!({"names":["Small"]})).unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
    s.execute("mesh.size.clear", &json!({})).unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
    assert!(s.execute("mesh.hex.generate", &json!({"body":"Box.1","size":-1})).is_err());
    assert_eq!(stale(&s), ["Box.1"]);
}

#[test]
fn identical_generation_is_an_undo_step_only_when_it_establishes_freshness() {
    let (dir, mut s) = two_boxes();
    // A single element has no interior nodes whose coordinates could round differently.
    let mesh = |s: &mut Session| s.execute("mesh.hex.generate", &json!({"body":"Box.1","size":10})).unwrap();
    mesh(&mut s);
    size(&mut s, "Fine", "Box.1", 11.);
    let before = s.model.clone();
    let len = s.journal.len();
    assert_eq!(stale(&s), ["Box.1"]);
    mesh(&mut s);
    assert!(s.model == before);
    assert_eq!(s.journal.len(), len + 1);
    assert!(stale(&s).is_empty());
    mesh(&mut s);
    assert_eq!(s.journal.len(), len + 1);
    s.undo().unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
    s.redo().unwrap();
    assert!(stale(&s).is_empty());
    s.undo().unwrap();
    s.undo().unwrap();
    assert!(stale(&s).is_empty());
    s.redo().unwrap();
    s.set_undo_memory(0);
    assert_eq!(stale(&s), ["Box.1"]);
    let file = dir.path().join("test.fieldcraft");
    s.execute("file.save_as", &json!({"path":file})).unwrap();
    let mut opened = Session::default();
    opened.execute("file.open", &json!({"path":file})).unwrap();
    assert_eq!(stale(&opened), ["Box.1"]);
    let mut replay = Session::default();
    let steps: Vec<_> = s.journal.iter().map(|(id, p)| json!({"command":id,"params":p})).collect();
    replay.run_script(&json!({"units":s.journal_header.units,"commands":steps})).unwrap();
    assert_eq!(stale(&replay), ["Box.1"]);
}

#[test]
fn implicit_joint_history_cannot_overwrite_a_newer_mesh() {
    let (dir, mut s) = two_boxes();
    s.execute("mesh.hex.generate", &json!({"size":5})).unwrap();
    let i = s.journal.len() - 1;
    assert_eq!(s.journal_header.mesh_targets[&i], ["Box.1", "Box.2"]);
    s.undo().unwrap();
    assert!(s.journal_header.mesh_targets.is_empty());
    s.redo().unwrap();
    size(&mut s, "Fine", "Box.1", 2.5);
    assert_eq!(stale(&s), ["Box.1", "Box.2"]);
    let (id, p) = s.remesh_for(None).unwrap();
    assert_eq!(id, "mesh.hex.generate");
    assert!(p.get("body").is_none());
    generate(&mut s, "Box.2");
    assert_eq!(stale(&s), ["Box.1"]);
    assert!(s.remesh_for(None).is_err());
    let file = dir.path().join("joint.fieldcraft");
    s.execute("file.save_as", &json!({"path":file})).unwrap();
    s.execute("file.open", &json!({"path":file})).unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
    assert!(s.remesh_for(Some("Box.1")).is_err());
}

#[test]
fn graded_regions_move_and_disappear_and_inherit_only_when_applicable() {
    let (_dir, mut s) = two_boxes();
    let region = |x: f64, h: f64, g: f64| json!({"name":"Spot","sphere":{"center":[x,5,5],"radius":1},"size":h,"growth":g});
    s.execute("mesh.size.set", &region(2., 3., 1.)).unwrap();
    generate(&mut s, "Box.1");
    generate(&mut s, "Box.2");
    s.execute("mesh.size.growth", &json!({"rate":0.4})).unwrap();
    s.execute("mesh.size.set", &json!({"name":"Far","size":1,"box":{"min":[80,0,0],"max":[90,5,5]}})).unwrap();
    assert!(stale(&s).is_empty());
    s.execute("mesh.size.set", &region(18., 3., 1.)).unwrap();
    assert_eq!(stale(&s), ["Box.1", "Box.2"]);
    s.execute("mesh.size.clear", &json!({})).unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
    s.execute("mesh.size.set", &region(2., 3., 1.)).unwrap();
    assert!(stale(&s).is_empty());
    s.execute("mesh.size.set", &region(2., 3., 0.1)).unwrap();
    assert_eq!(stale(&s), ["Box.1", "Box.2"]);
}

#[test]
fn a_face_refines_across_the_interface_but_a_dominated_control_does_not() {
    let (_dir, mut s) = two_boxes();
    let shape = s.design.as_ref().unwrap().body("Box.1").unwrap();
    let face = shape.faces().iter().find(|f| (shape.face_centre(&f.name).unwrap()[0] - 10.).abs() < 1e-6).unwrap().name.clone();
    let zone = |name: &str, h: f64, g: f64| json!({"name":name,"faces":[{"body":"Box.1","face":face}],"size":h,"growth":g});
    generate(&mut s, "Box.2");
    s.execute("mesh.size.set", &zone("Fine", 2., 0.5)).unwrap();
    assert_eq!(stale(&s), ["Box.2"]);
    assert!(s.mesh_outdated().unwrap().contains("Fine"));
    generate(&mut s, "Box.2");
    s.execute("mesh.size.set", &zone("Medium", 3., 0.6)).unwrap();
    assert!(stale(&s).is_empty());
    s.execute("mesh.size.set", &zone("Medium", 3., 0.1)).unwrap();
    assert_eq!(stale(&s), ["Box.2"]);
}

#[test]
fn only_a_live_partition_depends_on_its_datum() {
    let (_dir, mut s) = two_boxes();
    let plane = |name: &str, x: f64| json!({"name":name,"by":{"type":"offset","plane":"yz","offset":x}});
    s.execute("geometry.datum", &plane("Mid", 5.)).unwrap();
    s.execute("geometry.datum", &plane("Other", 7.)).unwrap();
    s.execute("geometry.partition", &json!({"name":"Cut","datum":"Mid","bodies":["Box.1"]})).unwrap();
    generate(&mut s, "Box.1/a");
    generate(&mut s, "Box.2");
    s.execute("geometry.datum.edit", &plane("Other", 8.)).unwrap();
    assert!(stale(&s).is_empty());
    s.execute("geometry.datum.edit", &plane("Mid", 6.)).unwrap();
    assert_eq!(stale(&s), ["Box.1/a"]);
    s.execute("geometry.datum.edit", &plane("Mid", 5.)).unwrap();
    assert!(stale(&s).is_empty());
    s.execute("geometry.partition.suppress", &json!({"name":"Cut"})).unwrap();
    assert!(stale(&s).is_empty());
}

#[test]
fn overridden_face_seed_is_inert_until_an_edge_is_cleared() {
    let (_dir, mut s) = two_boxes();
    let design = s.design.as_ref().unwrap();
    let shape = design.body("Box.1").unwrap();
    let face = shape.faces().iter().find(|f| shape.face_centre(&f.name).unwrap()[0].abs() < 1e-6).unwrap();
    let face = fieldcraft_model::GeometryRef::face("Box.1", face.name.clone()).unwrap();
    let edges: Vec<_> = seeds::seeded_edges(design, &face).unwrap().iter().map(|e| json!({"body":"Box.1","edge":e.name})).collect();
    s.execute("mesh.seed.edge", &json!({"edges":edges,"count":2})).unwrap();
    generate(&mut s, "Box.1");
    generate(&mut s, "Box.2");
    s.execute("mesh.seed.face", &json!({"faces":[face],"count":4})).unwrap();
    assert!(stale(&s).is_empty());
    s.execute("mesh.seed.clear", &json!({"edges":[edges[0]]})).unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
    s.undo().unwrap();
    assert!(stale(&s).is_empty());
}

#[test]
fn crack_replay_never_expands_to_an_unreported_body() {
    let (_dir, mut s) = two_boxes();
    s.execute("mesh.hex.generate", &json!({"size":5})).unwrap();
    let one = s.model.body_elements("Box.1")[0];
    assert!(s.crack_remesh(&[one]).is_none(), "a joint run also replaces Box.2");
    let both = [one, s.model.body_elements("Box.2")[0]];
    assert_eq!(s.crack_remesh(&both).unwrap().bodies, ["Box.1", "Box.2"]);
    generate(&mut s, "Box.2");
    assert!(s.crack_remesh(&[one]).is_none(), "the joint run would overwrite a newer mesh");
    assert!(s.crack_remesh(&[one, u32::MAX]).is_none());
    s.execute("mesh.tet.generate", &json!({"meshing":{"type":"independent"},"size":5})).unwrap();
    let one = s.model.body_elements("Box.1")[0];
    let run = s.crack_remesh(&[one]).unwrap();
    assert_eq!(run.bodies, ["Box.1"]);
    assert_eq!(run.params["body"], "Box.1");
    assert!(run.params.get("bodies").is_none());
}

#[test]
fn explicit_tet_grading_and_independent_selection() {
    let (_dir, mut s) = two_boxes();
    s.execute("mesh.tet.generate", &json!({"meshing":{"type":"independent"},"grading":0.5,"size":5})).unwrap();
    s.execute("mesh.size.growth", &json!({"rate":0.1})).unwrap();
    assert!(stale(&s).is_empty());
    size(&mut s, "Fine", "Box.2", 4.);
    assert_eq!(stale(&s), ["Box.2"]);
    let (id, p) = s.remesh_for(None).unwrap();
    assert_eq!(p["body"], "Box.2");
    assert_eq!(p["meshing"]["type"], "independent");
    s.execute(&id, &p).unwrap();
    assert!(stale(&s).is_empty());
}

#[test]
fn distant_tet_controls_matter_only_when_they_can_change_the_grid() {
    let (_dir, mut s) = two_boxes();
    let spot = |name: &str, x: f64, size: f64| json!({"name":name,"sphere":{"center":[x,5,5],"radius":1},"size":size});
    s.execute("mesh.size.set", &spot("Local", 3., 3.)).unwrap();
    s.execute("mesh.tet.generate", &json!({"body":"Box.1","size":5})).unwrap();
    s.execute("mesh.size.set", &spot("Distant", 120., 4.)).unwrap();
    assert!(stale(&s).is_empty());
    s.execute("mesh.size.set", &spot("Distant", 120., 2.)).unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
    s.execute("mesh.size.set", &spot("Distant", 120., 3.)).unwrap();
    assert!(stale(&s).is_empty());
}

#[test]
fn editing_a_preceding_control_rebuilds_history() {
    let (_dir, mut s) = two_boxes();
    size(&mut s, "Fine", "Box.1", 4.);
    s.execute("mesh.hex.generate", &json!({"size":5})).unwrap();
    size(&mut s, "Fine", "Box.1", 3.);
    assert_eq!(stale(&s), ["Box.1", "Box.2"]);
    s.execute("edit.journal.step", &json!({"index":1,"params":{"name":"Fine","bodies":["Box.1"],"size":2.5}})).unwrap();
    assert_eq!(stale(&s), ["Box.1", "Box.2"]);
    size(&mut s, "Fine", "Box.1", 2.5);
    assert!(stale(&s).is_empty());
}

#[test]
fn shell_seeds_block_replay_only_on_selected_bodies() {
    let (_dir, mut s) = two_boxes();
    let shell = json!({"body":"Box.1","size":5});
    s.execute("mesh.shell", &shell).unwrap();
    let seed = |s: &mut Session, body: &str| {
        let face = s.design.as_ref().unwrap().body(body).unwrap().faces()[0].name.clone();
        s.execute("mesh.seed.face", &json!({"faces":[{"body":body,"face":face}],"count":4})).unwrap();
    };
    seed(&mut s, "Box.2");
    assert!(stale(&s).is_empty());
    assert!(s.remesh_for(None).is_ok());
    seed(&mut s, "Box.1");
    assert!(s.execute("mesh.shell", &shell).unwrap_err().to_string().contains("seed"));
    assert_eq!(stale(&s), ["Box.1"]);
    assert!(s.remesh_for(None).is_err());
    s.execute("mesh.seed.clear", &json!({})).unwrap();
    assert!(stale(&s).is_empty());
    assert_eq!(s.remesh_for(None).unwrap().0, "mesh.shell");
}

#[test]
fn remesh_rejects_plan_cuts_on_another_body() {
    let (_dir, mut s) = two_boxes();
    s.execute("mesh.plan", &json!({"body":"Box.1","size":5,"name":"One"})).unwrap();
    s.execute("mesh.plan.apply", &json!({"plan":"One"})).unwrap();
    s.execute("geometry.datum", &json!({"name":"Mid","by":{"type":"offset","plane":"yz","offset":15}})).unwrap();
    s.execute("geometry.partition", &json!({"name":"One-cut99","datum":"Mid","bodies":["Box.2"]})).unwrap();
    assert!(stale(&s).is_empty());
    assert!(s.remesh_for(None).is_err());
    generate(&mut s, "Box.2/a");
    s.execute("mesh.plan", &json!({"body":"Box.1","size":2,"name":"One"})).unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
    assert!(s.outdated_meshes()[0].message.contains("name conflict"));
    assert!(s.remesh_for(Some("Box.1")).is_err());
    assert!(s.remesh_for(None).is_err());
}

#[test]
fn saved_plan_changes_stay_with_the_original_selection() {
    let (_dir, mut s) = two_boxes();
    let plan = |h: f64| json!({"body":"Box.1","size":h,"name":"One"});
    s.execute("mesh.plan", &plan(5.)).unwrap();
    s.execute("mesh.plan.apply", &json!({"plan":"One"})).unwrap();
    generate(&mut s, "Box.2");
    s.execute("mesh.size.global", &json!({"size":4})).unwrap();
    assert!(stale(&s).is_empty());
    s.execute("mesh.plan", &plan(2.)).unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
    assert_eq!(s.outdated_meshes()[0].updated_plan.as_deref(), Some("One"));
    assert_eq!(s.remesh_for(None).unwrap().0, "mesh.plan.apply");
    s.execute("mesh.plan.delete", &json!({"name":"One"})).unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
    assert!(s.remesh_for(None).is_err());
    s.execute("mesh.plan", &plan(5.)).unwrap();
    assert!(stale(&s).is_empty());
}

#[test]
fn projection_freshness_uses_the_size_applied_by_the_plan() {
    let design = json!({"commands":[{"command":"solid.cylinder","params":{"body_name":"Cyl","diameter":20,"height":30}}]});
    let bytes = fieldcraft_geometry::script_design(&design.to_string()).unwrap();
    let (_dir, path) = crate::tests::design_file(&bytes);
    let mut s = Session::default();
    s.execute("geometry.open", &json!({"path":path})).unwrap();
    let mut plan = s.execute("mesh.plan", &json!({"body":"Cyl","name":"Generated","size":5})).unwrap();
    assert_eq!(plan["mesher"], "project");
    let generated = plan["size"].as_f64().unwrap();
    assert!(generated < 5., "the planner refined the request for curvature");
    let object = plan.as_object_mut().unwrap();
    object.remove("name");
    object.remove("decomposition");
    object.remove("units");
    object.insert("size".into(), json!(5));
    for (apply, base, body_size, box_size) in [
        (json!({"plan":plan,"name":"Edited","symmetry":false}), 5., 2., 3.),
        (json!({"plan":"Edited","symmetry":false}), 5., 2., 3.),
        (json!({"plan":"Generated","symmetry":false}), generated, generated / 2., generated * 0.75),
    ] {
        size(&mut s, "Fine", "Cyl", body_size);
        let reply = s.execute("mesh.plan.apply", &apply).unwrap();
        assert_eq!(reply["size"], base);
        assert!(stale(&s).is_empty());
        let zone = |h| json!({"name":"Box","size":h,"box":{"min":[-11,-11,-1],"max":[11,11,31]}});
        s.execute("mesh.size.set", &zone(box_size)).unwrap();
        assert_eq!(stale(&s), ["Cyl"]);
        assert!(s.mesh_outdated().unwrap().contains("Box"));
        let check = s.execute("model.check", &json!({})).unwrap();
        assert!(check["diagnostics"].as_array().unwrap().iter().any(|d| d["severity"] == "warning" && d["subject"] == "body `Cyl`"));
        s.undo().unwrap();
        s.execute("mesh.size.set", &zone(body_size / 2.)).unwrap();
        assert_eq!(stale(&s), ["Cyl"]);
        s.undo().unwrap();
        s.execute("mesh.size.clear", &json!({"names":["Fine"]})).unwrap();
        assert!(stale(&s).is_empty());
        s.execute("mesh.size.set", &zone((5. + base) / 2.)).unwrap();
        assert!(stale(&s).is_empty(), "a box at or above the applied size cannot refine it");
        s.undo().unwrap();
        s.execute("mesh.size.set", &zone(box_size)).unwrap();
        assert_eq!(stale(&s), ["Cyl"]);
        let (id, params) = s.remesh_for(Some("Cyl")).unwrap();
        s.execute(&id, &params).unwrap();
        assert!(stale(&s).is_empty());
        // Restore the original mesh and controls for the next plan definition.
        s.undo().unwrap();
        s.undo().unwrap();
        assert!(stale(&s).is_empty());
    }
    s.execute("mesh.plan", &json!({"body":"Cyl","name":"Generated","size":1})).unwrap();
    assert_eq!(s.outdated_meshes()[0].updated_plan.as_deref(), Some("Generated"));
    s.execute("mesh.plan", &json!({"body":"Cyl","name":"Generated","size":5})).unwrap();
    assert!(stale(&s).is_empty(), "{:?}", s.outdated_meshes());
}

#[test]
fn direct_projection_keeps_the_body_size_override() {
    let (_dir, mut s) = two_boxes();
    size(&mut s, "Fine", "Box.1", 2.);
    s.execute("mesh.hex.project", &json!({"body":"Box.1","size":5})).unwrap();
    s.execute("mesh.size.set", &json!({"name":"Box","size":3,"box":{"min":[0,0,0],"max":[10,10,10]}})).unwrap();
    assert!(stale(&s).is_empty());
    s.execute("mesh.size.clear", &json!({"names":["Fine"]})).unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
}

#[test]
fn cancelled_generation_and_projection_preview_leave_the_warning_alone() {
    let (_dir, mut s) = two_boxes();
    generate(&mut s, "Box.1");
    size(&mut s, "Fine", "Box.1", 3.);
    let journal = s.journal.len();
    s.execute("mesh.hex.project", &json!({"body":"Box.1","size":4,"preview":true})).unwrap();
    let progress = fieldcraft_model::progress::Progress::new();
    progress.cancel();
    let e = fieldcraft_model::progress::scoped(Some(progress), || s.execute("mesh.tet.generate", &json!({"body":"Box.1","size":4}))).unwrap_err();
    assert!(e.is_cancelled(), "{e}");
    assert_eq!(s.journal.len(), journal);
    assert_eq!(stale(&s), ["Box.1"]);
    assert_eq!(s.remesh_for(None).unwrap().0, "mesh.hex.generate");
}

#[test]
fn mirror_replay_resolves_the_plane_in_geometry_units() {
    let (_dir, mut s) = two_boxes();
    generate(&mut s, "Box.1");
    let plane = json!({"point":[0.01,0,0],"normal":[1,0,0]});
    s.execute("model.units", &json!({"system":"m-kg-s-N-Pa"})).unwrap();
    let result = s.execute("mesh.mirror", &json!({"bodies":["Box.1"],"plane":plane})).unwrap();
    assert_eq!(result["images"][0]["image"], "Box.2");
    assert_eq!(s.remesh_for(None).unwrap().0, "mesh.mirror");
}

#[test]
fn a_recreated_mesh_vertex_cannot_verify_an_earlier_mirror_plane() {
    let (_dir, mut s) = two_boxes();
    generate(&mut s, "Box.1");
    let bar = |x| {
        json!({"body":"Bar","kind":"hex8","divisions":[2,1,1],"vertices":{"7":"tip"},
        "corners":[[6,30,0],[x,30,0],[x,31,0],[6,31,0],[6,30,1],[x,30,1],[x,31,1],[6,31,1]]})
    };
    let tip = json!({"name":"Tip","by":{"type":"vertex","body":"Bar","vertex":"tip"}});
    let plane = json!({"name":"P","by":{"type":"datum_points","a":"A","b":"B","c":"Tip"}});
    s.execute("mesh.block", &bar(10)).unwrap();
    for (name, y) in [("A", 0), ("B", 1)] {
        s.execute("geometry.datum.point", &json!({"name":name,"by":{"type":"coordinates","point":[10,y,0]}})).unwrap();
    }
    s.execute("geometry.datum.point", &tip).unwrap();
    s.execute("geometry.datum", &plane).unwrap();
    s.execute("mesh.mirror", &json!({"bodies":["Box.1"],"plane":"P"})).unwrap();
    let original = s.model.datum("P").copied();
    s.execute("mesh.clear", &json!({"bodies":["Bar"]})).unwrap();
    s.execute("mesh.block", &bar(11)).unwrap();
    s.execute("geometry.datum.point.edit", &tip).unwrap();
    s.execute("geometry.datum.edit", &plane).unwrap();
    assert_ne!(original, s.model.datum("P").copied());
    assert_eq!(stale(&s), ["Box.2"]);
    assert!(s.outdated_meshes()[0].message.contains("Cannot verify"));
    assert!(s.remesh_for(Some("Box.2")).is_err());

    // Explicit coordinates recover the point for later generations only.
    s.execute("geometry.datum.point.edit", &json!({"name":"Tip","by":{"type":"coordinates","point":[10,31,1]}})).unwrap();
    s.execute("geometry.datum.edit", &plane).unwrap();
    assert!(s.outdated_meshes()[0].message.contains("Cannot verify"));
    s.execute("mesh.mirror", &json!({"bodies":["Box.1"],"plane":"P"})).unwrap();
    s.execute("geometry.datum.point", &json!({"name":"Other","by":{"type":"coordinates","point":[0,0,0]}})).unwrap();
    assert!(stale(&s).is_empty());
}

#[test]
fn an_unrelated_mesh_vertex_does_not_invalidate_a_generation() {
    let (_dir, mut s) = two_boxes();
    generate(&mut s, "Box.1");
    s.execute(
        "mesh.block",
        &json!({"body":"Bar","kind":"hex8","divisions":[2,1,1],"vertices":{"7":"tip"},
        "corners":[[30,0,0],[34,0,0],[34,1,0],[30,1,0],[30,0,1],[34,0,1],[34,1,1],[30,1,1]]}),
    )
    .unwrap();
    s.execute("geometry.datum.point", &json!({"name":"Tip","by":{"type":"vertex","body":"Bar","vertex":"tip"}})).unwrap();
    assert!(stale(&s).is_empty());
    s.execute("mesh.clear", &json!({"bodies":["Bar"]})).unwrap();
    assert!(stale(&s).is_empty());
    s.execute("geometry.datum.delete", &json!({"name":"Tip"})).unwrap();
    assert!(stale(&s).is_empty());
}

#[test]
fn a_partition_and_a_direct_datum_can_have_the_same_name() {
    let (_dir, mut s) = two_boxes();
    let plane = |name: &str, x: f64| json!({"name":name,"by":{"type":"offset","plane":"yz","offset":x}});
    s.execute("geometry.datum", &plane("Mid", 5.)).unwrap();
    s.execute("geometry.datum", &plane("Cut", 10.)).unwrap();
    s.execute("geometry.partition", &json!({"name":"Cut","datum":"Mid","bodies":["Box.1"]})).unwrap();
    generate(&mut s, "Box.2");
    s.execute("mesh.mirror", &json!({"bodies":["Box.2"],"plane":"Cut","as":{"Box.2":"Box.1/a"}})).unwrap();
    s.execute("geometry.datum.edit", &plane("Mid", 6.)).unwrap();
    assert_eq!(stale(&s), ["Box.1/a"]);
}

#[test]
fn applying_a_plan_object_replaces_the_named_plan_for_earlier_meshes() {
    let (_dir, mut s) = two_boxes();
    s.execute("mesh.plan", &json!({"body":"Box.1","name":"One","size":5})).unwrap();
    s.execute("mesh.plan.apply", &json!({"plan":"One"})).unwrap();
    let mut plan = s.execute("mesh.plan", &json!({"body":"Box.2","size":2})).unwrap();
    plan.as_object_mut().unwrap().remove("name");
    plan.as_object_mut().unwrap().remove("decomposition");
    plan.as_object_mut().unwrap().remove("units");
    s.execute("mesh.plan.apply", &json!({"plan":plan,"name":"One"})).unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
    assert!(s.remesh_for(Some("Box.1")).is_err());
    s.execute("mesh.plan", &json!({"body":"Box.1","name":"One","size":5})).unwrap();
    assert!(stale(&s).is_empty());
}

#[test]
fn legacy_all_body_mesh_warns_after_a_cut_without_replaying_the_group() {
    let (dir, mut s) = two_boxes();
    s.execute("mesh.hex.generate", &json!({"size":5})).unwrap();
    s.execute("geometry.datum", &json!({"name":"Mid","by":{"type":"offset","plane":"yz","offset":15}})).unwrap();
    s.execute("geometry.partition", &json!({"name":"Cut","datum":"Mid","bodies":["Box.2"]})).unwrap();
    size(&mut s, "Fine", "Box.1", 2.);
    // Older journals saved the commands but neither the generation nor the removal targets.
    s.journal_header.mesh_targets.clear();
    let file = dir.path().join("legacy.fc");
    s.execute("file.save_as", &json!({"path":file})).unwrap();
    let mut opened = Session::default();
    opened.execute("file.open", &json!({"path":file})).unwrap();
    assert_eq!(stale(&opened), ["Box.1"]);
    assert!(opened.outdated_meshes()[0].message.contains("Cannot verify"));
    let check = opened.execute("model.check", &json!({})).unwrap();
    assert!(check["diagnostics"].as_array().unwrap().iter().any(|d| d["severity"] == "warning" && d["subject"] == "body `Box.1`"));
    assert!(check["progress"]["stages"].as_array().unwrap().iter().any(|s| s["stage"] == "mesh" && s["status"] == "outdated"));
    assert!(opened.outdated_meshes()[0].remesh.is_none());
    assert!(opened.remesh_for(None).is_err());
    assert!(opened.remesh_for(Some("Box.1")).is_err());
    generate(&mut opened, "Box.1");
    assert!(stale(&opened).is_empty());
    opened.undo().unwrap();
    assert_eq!(stale(&opened), ["Box.1"]);
    opened.execute("mesh.clear", &json!({"bodies":["Box.1"]})).unwrap();
    assert!(stale(&opened).is_empty());
}

#[test]
fn an_unrecorded_independent_run_supersedes_an_earlier_explicit_mesh() {
    let (_dir, mut s) = two_boxes();
    generate(&mut s, "Box.1");
    s.execute("mesh.tet.generate", &json!({"meshing":{"type":"independent"},"size":5})).unwrap();
    s.journal_header.mesh_targets.clear();
    size(&mut s, "Fine", "Box.1", 3.);
    // Before the cut the original selection is still recoverable.
    assert_eq!(s.remesh_for(None).unwrap().0, "mesh.tet.generate");
    s.execute("geometry.datum", &json!({"name":"Mid","by":{"type":"offset","plane":"yz","offset":15}})).unwrap();
    s.execute("geometry.partition", &json!({"name":"Cut","datum":"Mid","bodies":["Box.2"]})).unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
    assert!(s.remesh_for(None).is_err());
    generate(&mut s, "Box.2/a");
    size(&mut s, "New", "Box.2/a", 2.);
    assert_eq!(stale(&s), ["Box.1", "Box.2/a"]);
    assert_eq!(s.remesh_for(None).unwrap().1["body"], "Box.2/a");
}

#[test]
fn an_implicit_selection_does_not_acquire_the_cells_of_a_later_cut() {
    let (_dir, mut s) = two_boxes();
    s.execute("mesh.hex.generate", &json!({"size":5})).unwrap();
    s.execute("geometry.datum", &json!({"name":"Mid","by":{"type":"offset","plane":"yz","offset":15}})).unwrap();
    s.execute("geometry.partition", &json!({"name":"Cut","datum":"Mid","bodies":["Box.2"]})).unwrap();
    // A hand-built block on a newly created cell has no replayable generation.
    s.execute(
        "mesh.block",
        &json!({"body":"Box.2/a","kind":"hex8","divisions":[1,1,1],
        "corners":[[11,0,0],[12,0,0],[12,1,0],[11,1,0],[11,0,1],[12,0,1],[12,1,1],[11,1,1]]}),
    )
    .unwrap();
    size(&mut s, "Fine", "Box.2/a", 2.);
    assert!(stale(&s).is_empty());
    size(&mut s, "Fine", "Box.1", 2.);
    assert_eq!(stale(&s), ["Box.1"]);
    assert!(s.remesh_for(None).is_err());
    s.journal_header.mesh_targets.clear();
    size(&mut s, "Fine", "Box.2/a", 3.);
    assert_eq!(stale(&s), ["Box.1"]);
    assert!(s.remesh_for(None).is_err());
    // Adding a block does not replace a surviving mesh. Clearing the body first does.
    let block = json!({"body":"Box.1","kind":"hex8","divisions":[1,1,1],
        "corners":[[2,2,2],[3,2,2],[3,3,2],[2,3,2],[2,2,3],[3,2,3],[3,3,3],[2,3,3]]});
    s.execute("mesh.block", &block).unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
    s.execute("mesh.clear", &json!({"bodies":["Box.1"]})).unwrap();
    s.execute("mesh.block", &block).unwrap();
    assert!(stale(&s).is_empty());
}

#[test]
fn a_seed_on_a_shared_edge_reaches_both_independent_cells() {
    let (_dir, mut s) = two_boxes();
    generate(&mut s, "Box.1");
    generate(&mut s, "Box.2");
    let edge = s
        .design
        .as_ref()
        .unwrap()
        .body("Box.1")
        .unwrap()
        .edges()
        .unwrap()
        .into_iter()
        .find(|e| e.points.iter().all(|p| (p[0] - 10.).abs() < 1e-6))
        .unwrap();
    s.execute("mesh.seed.edge", &json!({"edges":[{"body":"Box.1","edge":edge.name}],"count":4})).unwrap();
    assert_eq!(stale(&s), ["Box.1", "Box.2"]);
    s.execute("mesh.seed.clear", &json!({})).unwrap();
    assert!(stale(&s).is_empty());
}

enum LegacySubset {
    Plan,
    Mirror,
    MirrorReplacingHex,
}

fn legacy_subset(operation: LegacySubset) {
    let commands = json!({"commands":[
        {"command":"solid.box","params":{"length":20,"width":10,"height":10,"body_name":"Box"}},
        {"command":"solid.split_body","params":{"body":"Box","plane":{"origin":[10,0,0],"normal":[1,0,0]}}},
        {"command":"solid.box","params":{"length":10,"width":10,"height":10,"corner":[100,0,0],"operation":"new","body_name":"Bar"}}
    ]});
    let bytes = fieldcraft_geometry::script_design(&commands.to_string()).unwrap();
    let (dir, path) = crate::tests::design_file(&bytes);
    let mut s = Session::default();
    s.execute("geometry.open", &json!({"path":path})).unwrap();
    generate(&mut s, "Bar");
    if matches!(operation, LegacySubset::MirrorReplacingHex) {
        // Distinguish the superseded command from the 5 mm mesh copied onto Box.1.
        s.execute("mesh.hex.generate", &json!({"body":"Box.1","size":4})).unwrap();
    }
    let mirror = !matches!(operation, LegacySubset::Plan);
    if mirror {
        generate(&mut s, "Box.2");
        s.execute("mesh.mirror", &json!({"bodies":["Box.2"],"plane":{"point":[10,0,0],"normal":[1,0,0]}})).unwrap();
    } else {
        s.execute("mesh.plan", &json!({"body":"Box.1","name":"One","size":5})).unwrap();
        s.execute("mesh.plan.apply", &json!({"plan":"One"})).unwrap();
    }
    s.journal_header.mesh_targets.clear();
    let file = dir.path().join("legacy.fc");
    s.execute("file.save_as", &json!({"path":file})).unwrap();
    let mut s = Session::default();
    s.execute("file.open", &json!({"path":file})).unwrap();
    s.execute("geometry.datum", &json!({"name":"Mid","by":{"type":"offset","plane":"yz","offset":15}})).unwrap();
    s.execute("geometry.partition", &json!({"name":"Cut","datum":"Mid","bodies":["Box.2"]})).unwrap();
    if !mirror {
        assert!(stale(&s).is_empty());
    }
    size(&mut s, "Fine", "Box.1", 2.);
    let check = s.execute("model.check", &json!({})).unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
    assert!(check["diagnostics"].as_array().unwrap().iter().any(|d| d["severity"] == "warning" && d["subject"] == "body `Box.1`"));
    assert!(check["progress"]["stages"].as_array().unwrap().iter().any(|s| s["stage"] == "mesh" && s["status"] == "outdated"));
    if mirror {
        let replay = s.remesh_for(Some("Box.1"));
        assert!(replay.is_err(), "the mirror lost its source, but Remesh offered {replay:?}");
        assert!(s.outdated_meshes()[0].message.contains("Cannot verify"));
        assert!(s.remesh_for(None).is_err());
    } else {
        assert_eq!(s.remesh_for(Some("Box.1")).unwrap().0, "mesh.plan.apply");
    }
    generate(&mut s, "Box.1");
    assert!(stale(&s).is_empty());
    s.undo().unwrap();
    assert_eq!(stale(&s), ["Box.1"]);
    s.execute("mesh.clear", &json!({"bodies":["Box.1"]})).unwrap();
    assert!(stale(&s).is_empty());
    size(&mut s, "Other", "Bar", 3.);
    assert_eq!(stale(&s), ["Bar"]);
    let (id, p) = s.remesh_for(Some("Bar")).unwrap();
    assert_eq!(id, "mesh.hex.generate");
    assert_eq!(p["body"], "Bar");
}

#[test]
fn legacy_subset_plan_survives_an_unrelated_partition() {
    legacy_subset(LegacySubset::Plan);
}

#[test]
fn legacy_subset_mirror_survives_partition_of_its_source() {
    legacy_subset(LegacySubset::Mirror);
}

#[test]
fn legacy_subset_mirror_does_not_revive_the_replaced_hex_command() {
    legacy_subset(LegacySubset::MirrorReplacingHex);
}

#[test]
fn legacy_subset_mirror_from_a_live_cell_retires_the_replaced_mesh() {
    let commands = json!({"commands":[
        {"command":"solid.box","params":{"length":10,"width":10,"height":10,"body_name":"A"}},
        {"command":"solid.box","params":{"length":20,"width":10,"height":10,"corner":[10,0,0],"operation":"new","body_name":"B"}},
        {"command":"solid.box","params":{"length":10,"width":10,"height":10,"corner":[100,0,0],"operation":"new","body_name":"Bar"}}
    ]});
    let bytes = fieldcraft_geometry::script_design(&commands.to_string()).unwrap();
    let (dir, path) = crate::tests::design_file(&bytes);
    let mut s = Session::default();
    s.execute("geometry.open", &json!({"path":path})).unwrap();
    s.execute("geometry.datum", &json!({"name":"Mid","by":{"type":"offset","plane":"yz","offset":20}})).unwrap();
    s.execute("geometry.partition", &json!({"name":"Cut","datum":"Mid","bodies":["B"]})).unwrap();
    let design = s.design.as_ref().unwrap();
    let cell = design.bodies.iter().find(|b| (10.0..20.0).contains(&b.measure().unwrap().centroid[0])).unwrap().name.clone();
    assert!(design.source_body(&cell).is_none());
    generate(&mut s, "Bar");
    s.execute("mesh.hex.generate", &json!({"body":"A","size":4})).unwrap();
    generate(&mut s, &cell);
    let reply = s.execute("mesh.mirror", &json!({"bodies":[cell],"plane":{"point":[10,0,0],"normal":[1,0,0]}})).unwrap();
    assert_eq!(reply["images"][0]["image"], "A");
    assert_eq!(reply["replaced"][0]["body"], "A");
    let image = s.model.body_mesh("A");
    let source = s.model.body_mesh(&cell);

    for recorded in [true, false] {
        let mut saved = s.clone();
        if !recorded {
            saved.journal_header.mesh_targets.clear();
        }
        let file = dir.path().join(if recorded { "recorded.fc" } else { "legacy.fc" });
        saved.execute("file.save_as", &json!({"path":file})).unwrap();
        let mut reopened = Session::default();
        reopened.execute("file.open", &json!({"path":file})).unwrap();
        reopened.execute("geometry.datum", &json!({"name":"Other","by":{"type":"offset","plane":"yz","offset":105}})).unwrap();
        reopened.execute("geometry.partition", &json!({"name":"BarCut","datum":"Other","bodies":["Bar"]})).unwrap();
        let check = reopened.execute("model.check", &json!({})).unwrap();
        assert_eq!(reopened.model.body_mesh("A"), image);
        assert_eq!(reopened.model.body_mesh(&cell), source);
        if recorded {
            assert!(stale(&reopened).is_empty());
            assert_eq!(reopened.remesh_for(None).unwrap().0, "mesh.mirror");
            continue;
        }
        assert_eq!(stale(&reopened), ["A"], "unexpected replay: {:?}", reopened.remesh_for(None));
        let warning = &reopened.outdated_meshes()[0];
        assert!(warning.message.contains("Cannot verify") && warning.remesh.is_none());
        let warnings = check["diagnostics"].as_array().unwrap().iter().filter(|d| d["severity"] == "warning" && d["subject"] == "body `A`");
        assert_eq!(warnings.count(), 1);
        assert!(reopened.remesh_for(Some("A")).is_err());
        assert!(reopened.remesh_for(None).is_err());
        generate(&mut reopened, "A");
        assert!(stale(&reopened).is_empty());
        size(&mut reopened, "Fine", &cell, 3.);
        assert_eq!(reopened.remesh_for(Some(&cell)).unwrap().1["body"], cell);
    }
}
