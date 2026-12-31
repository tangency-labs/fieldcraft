use std::collections::{BTreeMap, BTreeSet};

use crate::cmd::{seeds, tet_join};
use crate::{EngineError, Session, tests::TempDir};
#[path = "cad_tests.rs"]
mod cad_tests;
use fieldcraft_model::{ElementFace, GeometryRef};
use serde_json::{Value, json};

#[path = "figure.rs"]
mod figure;

fn blocks(offset: f64) -> (TempDir, Session, [GeometryRef; 2]) {
    let dir = TempDir::new();
    let path = dir.path().join("two_blocks.step");
    std::fs::write(&path, fieldcraft_geometry::sample::step_assembly(offset).unwrap()).unwrap();
    let mut s = Session::default();
    s.execute("geometry.open", &json!({"path":path})).unwrap();
    let mut ordered: Vec<_> = s
        .design
        .as_ref()
        .unwrap()
        .bodies
        .iter()
        .map(|shape| {
            let mesh = shape.tessellate(0.01).unwrap();
            let min_x = mesh.positions.iter().map(|p| p[0]).fold(f64::INFINITY, f64::min);
            (min_x, shape, mesh)
        })
        .collect();
    ordered.sort_by(|a, b| a.0.total_cmp(&b.0));
    let faces = std::array::from_fn(|i| {
        let (min_x, shape, mesh) = &ordered[i];
        let x = if i == 0 { min_x + 2.0 } else { *min_x };
        let face =
            mesh.triangles.iter().zip(&mesh.tri_face).find(|(t, _)| t.iter().all(|&v| (mesh.positions[v as usize][0] - x).abs() < 1e-10)).unwrap().1;
        GeometryRef::face(&shape.name, &shape.faces()[*face as usize].name).unwrap()
    });
    (dir, s, faces)
}

fn together(faces: &[GeometryRef; 2]) -> Value {
    json!({"size":1.0, "meshing":{"type":"together","interfaces":[{"name":"Bond","a":faces[0],"b":faces[1]}]}})
}

#[test]
fn raw_interface_sizing_invalidates_and_replays_the_pair() {
    let (_dir, mut s, faces) = blocks(2.0);
    let mut p = together(&faces);
    p["quality"] = json!(false);
    s.execute("mesh.tet.generate", &p).unwrap();
    s.execute("mesh.size.set", &json!({"name":"Fine","size":0.5,"bodies":[faces[0].body]})).unwrap();
    assert_eq!(s.outdated_meshes().len(), 2);
    let (cmd, params) = s.remesh_for(Some(&faces[1].body)).unwrap();
    assert_eq!(params["meshing"], p["meshing"]);
    assert_eq!(params["quality"], false);
    let reply = s.execute(&cmd, &params).unwrap();
    assert_eq!(reply["interfaces"][0]["joined"], "merged");
    assert!(s.outdated_meshes().is_empty());
}

fn assign_materials(s: &mut Session, faces: &[GeometryRef; 2]) {
    for (face, material) in faces.iter().zip(["Matrix", "Insert"]) {
        s.execute("model.set.create", &json!({"name":material,"geometry":[{"body":face.body}]})).unwrap();
        s.execute("model.material.create", &json!({"name":material,"elastic":{"type":"isotropic","young":1000.0,"poisson":0.3}})).unwrap();
        s.execute("model.section.create", &json!({"name":material,"set":material,"material":material,"kind":{"type":"solid"}})).unwrap();
    }
}

// Check the published model's connectivity independently of the mesher's own checks.
fn verify(s: &Session, faces: &[GeometryRef; 2], expected: usize) {
    let selected = s.model.resolve_set("Bond").unwrap();
    let members: BTreeSet<_> = selected.faces.into_iter().collect();
    assert_eq!(members.len(), 2 * expected);
    let skin: BTreeSet<_> = s.model.skin_faces().into_iter().collect();
    let mut incidence: BTreeMap<[u32; 3], Vec<(usize, ElementFace, [u32; 3])>> = BTreeMap::new();
    for (r, face) in faces.iter().enumerate() {
        let elements = s.model.body_elements(&face.body);
        let material = ["Matrix", "Insert"][r];
        let section = s.model.section(material).unwrap();
        assert_eq!(section.material, material);
        assert_eq!(s.model.resolve_set(&section.set).unwrap().elements, elements);
        assert!(!elements.is_empty());
        for e in elements {
            for number in 1..=4 {
                let f = ElementFace { element: e, face: number };
                let mut oriented: [u32; 3] = s.model.face_nodes(f).unwrap().try_into().unwrap();
                let mut key = oriented;
                key.sort_unstable();
                let first = oriented.iter().position(|v| *v == key[0]).unwrap();
                oriented.rotate_left(first);
                incidence.entry(key).or_default().push((r, f, oriented));
            }
        }
    }
    let mut count = 0;
    for v in incidence.values() {
        match v.as_slice() {
            [(_, f, _)] => {
                assert!(skin.contains(f) && !members.contains(f));
            }
            [(a, f, t), (b, g, u)] => {
                assert_eq!(*t, [u[0], u[2], u[1]]);
                assert!(!skin.contains(f) && !skin.contains(g));
                assert_eq!(members.contains(f), a != b);
                assert_eq!(members.contains(g), a != b);
                count += usize::from(a != b);
            }
            _ => panic!("{} incident tetrahedra", v.len()),
        }
    }
    assert_eq!(count, expected);
    assert!(count > 2);
}

fn used(s: &Session, face: &GeometryRef) -> BTreeSet<u32> {
    s.model.body_elements(&face.body).iter().flat_map(|e| s.model.element(*e).unwrap().nodes.iter().copied()).collect()
}

#[test]
fn default_remeshing_after_node_merge_keeps_the_other_body_intact() {
    let (_dir, mut s, [a, b]) = blocks(2.0);
    s.execute("mesh.tet.generate", &json!({"meshing":{"type":"independent"},"quality":false})).unwrap();
    s.execute("mesh.node.merge", &json!({})).unwrap();
    let kept = used(&s, &b);
    assert!(!used(&s, &a).is_disjoint(&kept));
    let before = s.model.clone();
    let reply = s.execute("mesh.tet.generate", &json!({"body":a.body,"quality":false})).unwrap();
    assert_eq!(reply["replaced"].as_array().unwrap().len(), 1);
    assert_eq!(reply["replaced"][0]["body"], a.body);
    assert!(!used(&s, &a).is_empty() && used(&s, &a).is_disjoint(&kept));
    assert_eq!(s.model.body_elements(&b.body), before.body_elements(&b.body));
    for e in before.body_elements(&b.body) {
        assert_eq!(s.model.element(e), before.element(e));
    }
    for n in kept {
        assert_eq!(s.model.node(n), before.node(n));
    }
}

#[test]
fn independent_and_joint_tet4_round_trip() {
    let (dir, mut s, faces) = blocks(2.0);
    s.execute("mesh.tet.generate", &json!({"meshing":{"type":"independent"},"quality":false})).unwrap();
    assert!(used(&s, &faces[0]).is_disjoint(&used(&s, &faces[1])));
    s.execute("mesh.size.set", &json!({"name":"InsertSize","size":0.7,"bodies":[faces[1].body]})).unwrap();
    assign_materials(&mut s, &faces);
    let params = together(&faces);
    let r = s.execute("mesh.tet.generate", &params).unwrap();
    assert_eq!(r["replaced"].as_array().unwrap().len(), 2);
    assert!((r["volume"].as_f64().unwrap() - 48.0).abs() < 1e-8, "{r}");
    assert_eq!(r["nodes"], s.model.nodes().len());
    let nf = r["interfaces"][0]["triangles"].as_u64().unwrap() as usize;
    verify(&s, &faces, nf);
    let model_path = dir.path().join("joint.fieldcraft");
    s.execute("file.save_as", &json!({"path":model_path,"geometry":"embed"})).unwrap();
    let mut reopened = Session::default();
    reopened.execute("file.open", &json!({"path":model_path})).unwrap();
    verify(&reopened, &faces, nf);
    // Reuse the same named CAD set on remeshing, regardless of pair order.
    let r = reopened.execute("mesh.tet.generate", &together(&[faces[1].clone(), faces[0].clone()])).unwrap();
    assert_eq!(r["interfaces"][0]["triangles"], nf);
    assert_eq!(s.model.nodes(), reopened.model.nodes());
    assert_eq!(s.model.elements(), reopened.model.elements());

    reopened.execute("mesh.tet.generate", &json!({"body":faces[0].body,"meshing":{"type":"independent"},"quality":false})).unwrap();
    assert!(used(&reopened, &faces[0]).is_disjoint(&used(&reopened, &faces[1])));
}

#[test]
fn invalid_modes_and_pairs_cannot_replace_an_existing_joint_mesh() {
    let (_dir, mut s, faces) = blocks(2.0);
    let params = together(&faces);
    s.execute("mesh.tet.generate", &params).unwrap();
    s.execute("model.set.create", &json!({"name":"Occupied","geometry":[faces[0]]})).unwrap();
    let pair = params["meshing"]["interfaces"][0].clone();
    let joint = |pairs: Value| json!({"meshing":{"type":"together","interfaces":pairs}});
    let mut quadratic = params.clone();
    quadratic["order"] = json!("quadratic");
    let mut wrong_body = params;
    wrong_body["body"] = json!("Unselected");
    let old = s.model.clone();
    let entries = s.journal.len();
    for (input, message) in [
        (joint(json!([{"name":"Self","a":faces[0],"b":faces[0]}])), "distinct bodies"),
        (joint(json!([pair, pair])), "already belongs to a pair"),
        (joint(json!(vec![&pair; tet_join::MAX_PAIRS + 1])), "CAD face pairs"),
        (joint(json!([])), "CAD face pairs"),
        (json!({"meshing":{"type":"independent","interfaces":[pair]}}), "Independent meshing"),
        (json!({"meshing":{"type":"independent","interface":[pair]}}), "unknown body meshing parameter"),
        (quadratic, "linear Tet4"),
        (joint(json!([{"name":"Occupied","a":faces[0],"b":faces[1]}])), "already selects different entities"),
        (wrong_body, "must match"),
    ] {
        let error = s.execute("mesh.tet.generate", &input).unwrap_err().to_string();
        assert!(error.contains(message), "expected {message}, got {error}");
        assert_eq!(s.journal.len(), entries);
        assert_eq!(s.model, old);
    }

    let nodes: Vec<_> = s.model.nodes().keys().take(2).copied().collect();
    let label = s.model.elements().last_key_value().unwrap().0 + 1;
    s.execute("mesh.element.add", &json!({"kind":"rod2","label":label,"nodes":nodes})).unwrap();
    let before = s.model.clone();
    let entries = s.journal.len();
    let error = s.execute("mesh.tet.generate", &together(&faces)).unwrap_err().to_string();
    assert!(error.contains(&format!("retained element {label}")) && error.contains("remove the retained element or disconnect it"), "{error}");
    assert_eq!(s.journal.len(), entries);
    assert_eq!(s.model, before);
}

#[test]
fn failed_joint_pair_keeps_both_old_meshes_and_the_journal() {
    let (_dir, mut s, faces) = blocks(2.1);
    s.execute("mesh.tet.generate", &json!({"meshing":{"type":"independent"},"quality":false})).unwrap();
    let before = s.model.clone();
    let entries = s.journal.len();
    let error = s.execute("mesh.tet.generate", &together(&faces)).unwrap_err().to_string();
    for text in ["Bond", &faces[0].body, &faces[1].body] {
        assert!(error.contains(text), "{error}");
    }
    assert_eq!(s.model, before);
    assert_eq!(s.journal.len(), entries);
}

#[test]
fn joint_rim_face_seed_change_invalidates_both_raw_meshes() {
    check_rim_seed(false);
}

#[test]
fn joint_rim_face_seed_change_invalidates_both_refined_meshes() {
    check_rim_seed(true);
}

fn seed_rim_edges(s: &mut Session, face: &GeometryRef, count: usize, constraint: &str) {
    let edges: Vec<_> =
        seeds::seeded_edges(s.design.as_ref().unwrap(), face).unwrap().iter().map(|e| json!({"body":face.body,"edge":e.name})).collect();
    assert_eq!(edges.len(), 4);
    s.execute("mesh.seed.edge", &json!({"edges":edges,"count":count,"constraint":constraint})).unwrap();
}

fn seed_rim_face(s: &mut Session, face: &GeometryRef, count: usize, constraint: &str) {
    s.execute("mesh.seed.face", &json!({"faces":[face],"count":count,"constraint":constraint})).unwrap();
}

#[test]
fn joint_rim_coarser_face_still_sets_a_minimum() {
    let (_dir, mut s, faces) = blocks(2.0);
    // The finer free seed wins for volume sizing but imposes no minimum on the rim.
    seed_rim_face(&mut s, &faces[1], 5, "free");
    seed_rim_face(&mut s, &faces[0], 2, "min");
    let volume = seeds::edge_seeds(&s).unwrap();
    s.execute("mesh.tet.generate", &together(&faces)).unwrap();
    assert!(s.outdated_meshes().is_empty());
    seed_rim_face(&mut s, &faces[0], 4, "min");
    assert_eq!(seeds::edge_seeds(&s).unwrap(), volume);
    assert_eq!(s.outdated_meshes().len(), 2);
}

#[test]
fn joint_rim_conflicting_exact_counts_leave_both_meshes_stale() {
    let (_dir, mut s) = three_boxes(4);
    let faces = ["A", "B"].map(|body| face_at_x(&s, body, 1.0));
    seed_rim_edges(&mut s, &faces[1], 3, "exact");
    seed_rim_face(&mut s, &faces[0], 3, "exact");
    let volume = seeds::edge_seeds(&s).unwrap();
    let mut params = together(&faces);
    params["bodies"] = json!(["A", "B"]);
    // At this tolerance the unit cube has trim vertices at thirds.
    params["tolerance"] = json!(0.1);
    params["quality"] = json!(false);
    s.execute("mesh.tet.generate", &params).unwrap();
    assert!(s.outdated_meshes().is_empty());
    seed_rim_face(&mut s, &faces[0], 6, "exact");
    assert_eq!(seeds::edge_seeds(&s).unwrap(), volume);
    let stale = s.outdated_meshes().len();
    let before = s.model.clone();
    let error = s.execute("mesh.tet.generate", &params).unwrap_err().to_string();
    assert!(error.contains("conflicting exact edge divisions"), "{error}");
    assert_eq!(s.model, before);
    assert_eq!(stale, 2);
    assert_eq!(s.outdated_meshes().len(), 2);
}

#[test]
fn joint_rim_overridden_free_face_is_inert() {
    let (_dir, mut s, faces) = blocks(2.0);
    seed_rim_edges(&mut s, &faces[1], 2, "min");
    seed_rim_face(&mut s, &faces[0], 2, "free");
    s.execute("mesh.tet.generate", &together(&faces)).unwrap();
    seed_rim_face(&mut s, &faces[0], 8, "free");
    assert!(s.outdated_meshes().is_empty());
}

#[test]
fn joint_rim_same_body_edges_override_the_face() {
    let (_dir, mut s, faces) = blocks(2.0);
    seed_rim_edges(&mut s, &faces[0], 2, "min");
    seed_rim_face(&mut s, &faces[0], 2, "min");
    s.execute("mesh.tet.generate", &together(&faces)).unwrap();
    seed_rim_face(&mut s, &faces[0], 8, "min");
    assert!(s.outdated_meshes().is_empty());
}

#[test]
fn joint_rim_reverting_or_remeshing_clears_staleness() {
    let (_dir, mut s, faces) = blocks(2.0);
    seed_rim_edges(&mut s, &faces[1], 2, "min");
    seed_rim_face(&mut s, &faces[0], 2, "min");
    s.execute("mesh.tet.generate", &together(&faces)).unwrap();
    seed_rim_face(&mut s, &faces[0], 8, "min");
    assert_eq!(s.outdated_meshes().len(), 2);
    seed_rim_face(&mut s, &faces[0], 2, "min");
    assert!(s.outdated_meshes().is_empty());
    seed_rim_face(&mut s, &faces[0], 8, "min");
    assert_eq!(s.outdated_meshes().len(), 2);
    let (cmd, params) = s.remesh_for(Some(&faces[1].body)).unwrap();
    s.execute(&cmd, &params).unwrap();
    assert!(s.outdated_meshes().is_empty());
}

fn check_rim_seed(quality: bool) {
    let (_dir, mut s, faces) = blocks(2.0);
    // Cover the whole rim from the other body. These edge seeds win in the
    // volume list, but joint recovery also consumes the first body's face seed.
    seed_rim_edges(&mut s, &faces[1], 2, "min");
    seed_rim_face(&mut s, &faces[0], 2, "min");
    let volume_seeds = seeds::edge_seeds(&s).unwrap();
    assert_eq!(volume_seeds.len(), 4);
    let mut params = together(&faces);
    params["quality"] = json!(quality);
    let shared_nodes = |s: &Session| used(s, &faces[0]).intersection(&used(s, &faces[1])).count();
    s.execute("mesh.tet.generate", &params).unwrap();
    let before = shared_nodes(&s);
    assert!(before > 0 && s.outdated_meshes().is_empty());

    seed_rim_face(&mut s, &faces[0], 8, "min");
    assert_eq!(seeds::edge_seeds(&s).unwrap(), volume_seeds);
    let stale: BTreeSet<_> = s.outdated_meshes().iter().map(|d| d.body.clone()).collect();
    let check = s.execute("model.check", &json!({})).unwrap();
    // Regenerate explicitly to prove the edited input changes the shared mesh.
    s.execute("mesh.tet.generate", &params).unwrap();
    let after = shared_nodes(&s);
    assert!(after > before, "shared nodes: {before} -> {after}");
    assert!(s.outdated_meshes().is_empty());
    assert_eq!(stale, faces.each_ref().map(|f| f.body.clone()).into_iter().collect(), "shared nodes: {before} -> {after}");
    for face in faces {
        let subject = format!("body `{}`", face.body);
        assert!(check["diagnostics"].as_array().unwrap().iter().any(|d| d["severity"] == "warning" && d["subject"] == subject));
    }
}

#[test]
fn quality_reports_each_face_seeded_rim_edge_once_with_its_source() {
    let (_dir, mut s, faces) = blocks(2.0);
    s.execute("mesh.seed.face", &json!({"faces":[faces[0]],"count":3,"constraint":"min"})).unwrap();
    let report = s.execute("mesh.tet.generate", &together(&faces)).unwrap();
    let body = report["bodies"].as_array().unwrap().iter().find(|r| r["body"] == faces[0].body).unwrap();
    let seeds = body["seeds"].as_array().unwrap();
    assert_eq!(seeds.len(), 4, "{body}");
    let names = seeds.iter().map(|s| s["edge"].as_str().unwrap()).collect::<BTreeSet<_>>();
    assert_eq!(names.len(), 4);
    let source = format!(" from the seed on face {}", faces[0].entity.name().unwrap());
    assert!(names.iter().all(|name| name.ends_with(&source)));
    assert!(seeds.iter().all(|seed| seed["count"] == 3 && seed["mesh_edges"].as_u64().unwrap() >= 3));
}

#[test]
fn tiny_rims_use_the_same_resolved_seeds_as_the_volume_mesher() {
    let (_dir, mut s) = crate::cmd::datum::tests::scripted(json!([
        {"command":"solid.box","params":{"length":0.02,"width":0.02,"height":0.02,"body_name":"A"}},
        {"command":"solid.box","params":{"corner":[0.02,0,0],"length":0.02,"width":0.02,"height":0.02,"operation":"new","body_name":"B"}}
    ]));
    let faces = ["A", "B"].map(|body| face_at_x(&s, body, 0.02));
    let mut p = together(&faces);
    p["size"] = json!(0.01);
    p["quality"] = json!(false);
    let tet_join::Mode::Together(pairs) = tet_join::selection::mode(&p).unwrap() else { panic!("expected pairs") };
    s.execute("mesh.seed.face", &json!({"faces":[faces[0]],"count":2,"constraint":"min"})).unwrap();
    let (all, refs) = tet_join::resolved_seeds(&s, &pairs).unwrap();
    assert_eq!(refs.rim.len(), 4);
    for (_, _, _, seed) in &refs.rim {
        let volume = all.iter().find(|s| s.name == seed.name).unwrap();
        assert_eq!(seed.tolerance, volume.tolerance);
        assert!(seed.tolerance > s.design.as_ref().unwrap().body("A").unwrap().size().unwrap() * fieldcraft_geometry::EDGE_TOLERANCE);
    }
    let report = s.execute("mesh.tet.generate", &p).unwrap();
    assert_eq!(report["interfaces"][0]["joined"], "merged");
}

#[test]
fn raw_joint_mesh_honors_minimum_divisions_on_each_selected_rim() {
    let (_dir, mut s, faces) = blocks(2.0);
    let params = together(&faces);
    let tet_join::Mode::Together(pairs) = tet_join::selection::mode(&params).unwrap() else { panic!("expected paired faces") };
    let shape = s.design.as_ref().unwrap().body(&faces[0].body).unwrap();
    let outside = shape.edges().unwrap().into_iter().find(|e| !seeds::edge_faces(shape, e).contains(&faces[0])).unwrap();
    let outside = seeds::edge_ref(shape, &outside).unwrap();
    s.execute("mesh.seed.edge", &json!({"edges":[outside],"count":3,"constraint":"min"})).unwrap();
    s.execute("mesh.seed.face", &json!({"faces":[faces[0]],"count":3,"constraint":"free"})).unwrap();
    assert!(tet_join::resolved_seeds(&s, &pairs).unwrap().1.rim.is_empty());

    let divisions = 8;
    s.execute("mesh.seed.face", &json!({"faces":[faces[0]],"count":divisions,"constraint":"min"})).unwrap();
    let mut raw = params;
    raw["quality"] = json!(false);
    let report = s.execute("mesh.tet.generate", &raw).unwrap();
    let reports = report["bodies"].as_array().unwrap();
    let seeded = reports.iter().find(|r| r["body"] == faces[0].body).unwrap();
    let seeds = seeded["seeds"].as_array().unwrap();
    assert_eq!(seeds.len(), 4, "{seeded}");
    assert!(seeds.iter().all(|seed| seed["mesh_edges"].as_u64().unwrap() >= divisions as u64));
    assert!(seeded["quality"]["unsnapped"].is_number() && seeded["quality"]["snap_gap"].is_number());
    let mut labels = BTreeSet::new();
    for face in s.model.resolve_set("Bond").unwrap().faces {
        labels.extend(s.model.face_nodes(face).unwrap());
    }
    let coords: Vec<_> = labels.iter().map(|&n| s.model.node(n).unwrap().xyz).collect();
    for axis in [1, 2] {
        let lo = coords.iter().map(|p| p[axis]).fold(f64::INFINITY, f64::min);
        let hi = coords.iter().map(|p| p[axis]).fold(f64::NEG_INFINITY, f64::max);
        for side in [lo, hi] {
            let count = coords.iter().filter(|p| p[axis] == side).count();
            assert!(count > divisions, "rim at axis {axis} = {side} has {count} nodes");
        }
    }
}

#[test]
fn reapplying_a_field_protects_the_certified_joint_skin() {
    let (_dir, mut s, faces) = blocks(2.0);
    let joint = s.execute("mesh.tet.generate", &together(&faces)).unwrap();
    let locked = crate::cmd::relax::tet_remesh_locks(&s, &joint);
    for face in s.model.resolve_set("Bond").unwrap().faces.into_iter().chain(s.model.skin_faces()) {
        assert!(s.model.face_nodes(face).unwrap().iter().all(|n| locked.contains(n)));
    }
}

#[test]
fn a_small_point_budget_refuses_fine_shared_rims_atomically() {
    let (_dir, mut s, faces) = blocks(2.0);
    s.execute("mesh.tet.generate", &json!({"meshing":{"type":"independent"},"quality":false})).unwrap();
    let mut input = together(&faces);
    input["max_points"] = json!(1_000);
    input["size"] = json!(0.0001);
    let old = s.model.clone();
    let entries = s.journal.len();
    let error = s.execute("mesh.tet.generate", &input).unwrap_err().to_string();
    assert!(error.contains("joint surface exceeds max_points"), "{error}");
    assert_eq!(s.journal.len(), entries);
    assert_eq!(s.model, old);
}

#[test]
fn only_strict_pairs_restrict_saved_fields_to_the_participants() {
    let (_dir, mut s) = three_boxes(4);
    let refs = ["A", "B"].map(|body| face_at_x(&s, body, 1.0));
    s.execute("mesh.tet.generate", &together(&refs)).unwrap();
    s.model.set_relaxation("Saved", fieldcraft_model::Relaxation { bodies: vec!["A".into()], cells: Vec::new(), reapply: true }).unwrap();
    for mode in ["automatic", "independent"] {
        let report = s.execute("mesh.tet.generate", &json!({"body":"C","size":1.0,"quality":false,"meshing":{"type":mode}})).unwrap();
        assert_eq!(report["relaxations_applied"][0]["field"], "Saved");
    }
    s.model.set_relaxation("Other", fieldcraft_model::Relaxation { bodies: vec!["C".into()], cells: Vec::new(), reapply: true }).unwrap();
    let report = s.execute("mesh.tet.generate", &together(&refs)).unwrap();
    assert_eq!(report["relaxations_applied"].as_array().unwrap().len(), 1);
    assert_eq!(report["relaxations_applied"][0]["field"], "Saved");
}

#[test]
fn joint_recovery_counts_temporary_cells_against_both_caps() {
    let (_dir, mut s, faces) = blocks(2.0);
    let mut params = together(&faces);
    params["quality"] = json!(false);
    let result = s.execute("mesh.tet.generate", &params).unwrap();
    // Exactly enough for the final material, but not the enclosing CDT.
    let count = result["elements"].as_u64().unwrap() as usize;
    let old = s.model.clone();
    let entries = s.journal.len();
    let large = s.limits.max_tets;
    for (session, command) in [(large, count), (count, large), (large, 1)] {
        s.limits.max_tets = session;
        params["max_tets"] = json!(command);
        let err = s.execute("mesh.tet.generate", &params).unwrap_err();
        assert!(matches!(err, EngineError::Mesh(fieldcraft_mesh::Error::Limit(_))), "{err:?}");
        assert_eq!(s.journal.len(), entries);
        assert_eq!(s.model, old);
    }
}

#[test]
fn named_interfaces_use_the_same_sets_and_report_in_both_join_modes() {
    let (_dir, mut s) = three_boxes(4);
    let faces = ["A", "B"].map(|body| face_at_x(&s, body, 1.0));
    let mut params = together(&faces);
    params["bodies"] = json!(["B", "A"]);
    params["size"] = json!(0.5);
    for mode in ["automatic", "together"] {
        params["meshing"]["type"] = json!(mode);
        let r = s.execute("mesh.tet.generate", &params).unwrap();
        assert_eq!(r["nodes"], s.model.nodes().len());
        assert_eq!(r["warnings"], json!([]));
        assert_eq!(r["shared"]["faces"], 1);
        assert_eq!(r["shared"]["refused"], json!([]));
        let pair = &r["interfaces"][0];
        assert_eq!(pair["name"], "Bond", "{r}");
        assert_eq!(pair["joined"], "merged");
        assert_eq!(pair["nodes"], used(&s, &faces[0]).intersection(&used(&s, &faces[1])).count());
        assert_eq!(pair["triangles"].as_u64().unwrap() as usize * 2, s.model.resolve_set("Bond").unwrap().faces.len());
        assert_eq!(pair["bodies"].as_array().unwrap().len(), 2);
        assert_eq!(pair["faces"].as_array().unwrap().len(), 2);
        assert!(s.model.body_elements("C").is_empty());
        for body in r["bodies"].as_array().unwrap() {
            for key in ["first_node", "first_element", "boundary_faces", "surface_volume", "steiner", "cavities"] {
                assert!(body[key].is_number(), "{key}: {body}");
            }
        }
    }
}

#[test]
fn a_named_automatic_pair_can_stay_separate_without_creating_a_set() {
    let (_dir, mut s, faces) = blocks(2.1);
    let mut params = together(&faces);
    params["meshing"]["type"] = json!("automatic");
    let r = s.execute("mesh.tet.generate", &params).unwrap();
    assert!(r["warnings"][0].as_str().unwrap().contains("Bond"));
    assert!(s.model.set("Bond").is_none());
    assert!(used(&s, &faces[0]).is_disjoint(&used(&s, &faces[1])));
}

#[test]
fn shared_patch_uses_face_box_and_sphere_sizes_before_volume_refinement() {
    let (_dir, mut s, faces) = blocks(2.0);
    let mut params = together(&faces);
    params["quality"] = json!(false);
    let count = |s: &mut Session| s.execute("mesh.tet.generate", &params).unwrap()["interfaces"][0]["triangles"].as_u64().unwrap();
    let baseline = count(&mut s);
    for (control, reaches_interface) in [
        (json!({"sphere":{"center":[100,100,100],"radius":1}}), false),
        (json!({"faces":[faces[1]]}), true),
        (json!({"box":{"min":[1,-1,-1],"max":[3,4,5]}}), true),
        (json!({"sphere":{"center":[2,1.5,2],"radius":3}}), true),
    ] {
        let mut settings = control;
        settings["name"] = json!("Local");
        settings["size"] = json!(0.5);
        s.execute("mesh.size.set", &settings).unwrap();
        let triangles = count(&mut s);
        if reaches_interface {
            assert!(triangles > baseline, "{settings}: {triangles} vs {baseline}");
        } else {
            assert_eq!(triangles, baseline, "{settings}");
        }
    }
}

/// A body control with a growth rate of its own grades the body beside it in a joint mesh from
/// its surface at that rate; at the model's rate it stays its body's size only (#1595). The size
/// away from the shared face is followed by the refinement, so this runs the quality stage.
#[test]
fn a_body_controls_own_growth_grades_the_body_beside_it() {
    let (_dir, mut s, faces) = blocks(2.0);
    let params = together(&faces);
    let beside = |s: &mut Session| {
        s.execute("mesh.tet.generate", &params).unwrap();
        s.model.body_elements(&faces[0].body).len()
    };
    s.execute("mesh.size.set", &json!({"name":"InsertSize","size":0.5,"bodies":[faces[1].body]})).unwrap();
    let alone = beside(&mut s);
    s.execute("mesh.size.set", &json!({"name":"InsertSize","size":0.5,"growth":0.05,"bodies":[faces[1].body]})).unwrap();
    let graded = beside(&mut s);
    assert!(graded > alone, "{graded} elements beside the graded control, {alone} beside the plain one");
}

#[test]
fn filled_cavity_has_six_two_sided_patches_and_separate_materials() {
    let script = json!([
        {"command":"solid.box","params":{"corner":[-1,-1,-1],"length":3,"width":3,"height":3,"body_name":"Matrix"}},
        {"command":"solid.box","params":{"corner":[0,0,0],"length":1,"width":1,"height":1,"operation":"cut","targets":["Matrix"]}},
        {"command":"solid.box","params":{"corner":[0,0,0],"length":1,"width":1,"height":1,"operation":"new","body_name":"Insert"}}
    ]);
    let bytes = fieldcraft_geometry::script_design(&script.to_string()).unwrap();
    let (_dir, path) = crate::tests::design_file(&bytes);
    let mut s = Session::default();
    s.execute("geometry.open", &json!({"path":path})).unwrap();
    let bodies = ["Matrix", "Insert"].map(|name| GeometryRef::body(name).unwrap());
    assign_materials(&mut s, &bodies);
    let mut patches = BTreeMap::<(usize, i32), Vec<GeometryRef>>::new();
    for body in &bodies {
        let shape = s.design.as_ref().unwrap().body(&body.body).unwrap();
        let mesh = shape.tessellate(0.01).unwrap();
        for (f, face) in shape.faces().iter().enumerate() {
            let corners: Vec<_> = mesh
                .triangles
                .iter()
                .zip(&mesh.tri_face)
                .filter(|(_, tag)| **tag as usize == f)
                .flat_map(|(t, _)| t.iter().map(|&v| mesh.positions[v as usize]))
                .collect();
            for axis in 0..3 {
                for plane in [0, 1] {
                    if !corners.is_empty() && corners.iter().all(|p| (p[axis] - f64::from(plane)).abs() < 1e-10) {
                        patches.entry((axis, plane)).or_default().push(GeometryRef::face(&body.body, &face.name).unwrap());
                    }
                }
            }
        }
    }
    assert_eq!(patches.len(), 6);
    let pairs: Vec<_> = patches
        .values()
        .map(|faces| {
            assert_eq!(faces.len(), 2);
            json!({"name":"Bond","a":faces[0],"b":faces[1]})
        })
        .collect();
    let r = s.execute("mesh.tet.generate", &json!({"quality":false,"size":0.5,"meshing":{"type":"together","interfaces":pairs}})).unwrap();
    assert_eq!(r["nodes"], s.model.nodes().len());
    let n: usize = r["interfaces"].as_array().unwrap().iter().map(|f| f["triangles"].as_u64().unwrap() as usize).sum();
    let volumes: BTreeMap<_, _> =
        r["bodies"].as_array().unwrap().iter().map(|b| (b["body"].as_str().unwrap(), b["volume"].as_f64().unwrap())).collect();
    assert!((volumes["Matrix"] - 26.0).abs() < 1e-9 && (volumes["Insert"] - 1.0).abs() < 1e-9, "{r}");
    verify(&s, &bodies, n);
}

fn three_boxes(third_x: i32) -> (TempDir, Session) {
    let script: Vec<_> = ["A", "B", "C"]
        .into_iter()
        .zip([0, 1, third_x])
        .map(|(name, x)| {
            json!({
                "command":"solid.box","params":{"corner":[x,0,0],"length":1,"width":1,"height":1,"operation":"new","body_name":name}
            })
        })
        .collect();
    let bytes = fieldcraft_geometry::script_design(&json!(script).to_string()).unwrap();
    let (dir, path) = crate::tests::design_file(&bytes);
    let mut s = Session::default();
    s.execute("geometry.open", &json!({"path":path})).unwrap();
    (dir, s)
}

fn face_at_x(s: &Session, body: &str, x: f64) -> GeometryRef {
    let shape = s.design.as_ref().unwrap().body(body).unwrap();
    let mesh = shape.tessellate(0.01).unwrap();
    let tag =
        mesh.triangles.iter().zip(&mesh.tri_face).find(|(t, _)| t.iter().all(|&v| (mesh.positions[v as usize][0] - x).abs() < 1e-10)).unwrap().1;
    GeometryRef::face(body, &shape.faces()[*tag as usize].name).unwrap()
}

#[test]
fn automatic_and_independent_meshing_respect_the_same_body_list() {
    let (_dir, mut s) = three_boxes(4);
    let [a, b] = ["A", "B"].map(|body| face_at_x(&s, body, 1.0));
    let generate = "mesh.tet.generate";
    let mut params = json!({"bodies":["A","B"], "size":0.5});
    let default = s.execute(generate, &params).unwrap();
    assert_eq!(default["shared"]["faces"], 1, "{default}");
    assert!(!used(&s, &a).is_disjoint(&used(&s, &b)));
    let automatic = s.model.clone();
    params["meshing"] = json!({"type":"automatic"});
    s.execute(generate, &params).unwrap();
    assert_eq!(s.model.nodes(), automatic.nodes());
    assert_eq!(s.model.elements(), automatic.elements());
    params["meshing"] = json!({"type":"independent"});
    let separate = s.execute(generate, &params).unwrap();
    assert!(separate.get("shared").is_none() && separate.get("interfaces").is_none());
    assert!(used(&s, &a).is_disjoint(&used(&s, &b)));
    assert_eq!(separate["nodes"], s.model.nodes().len());
    assert!(s.model.body_elements("C").is_empty());
}

#[test]
fn paired_selection_checks_picks_and_previews_only_the_participants() {
    let (_dir, mut s) = three_boxes(4);
    let refs = ["A", "B"].map(|body| face_at_x(&s, body, 1.0));
    let mut params = together(&refs);
    params.as_object_mut().unwrap().remove("size");
    let preview = |p: &Value| crate::cmd::automatic_size(&s, "mesh.tet.generate", p).unwrap();
    let single = preview(&json!({"body":"A"}));
    assert_eq!(preview(&params), single);
    assert_eq!(preview(&json!({"meshing":{"type":"independent"}})), single);
    assert!(preview(&json!({})).0 > single.0);
    params["bodies"] = json!(["B", "A"]);
    params["size"] = json!(0.5);
    assert_eq!(tet_join::targets(&s, &params).unwrap(), ["A", "B"]);
    s.execute("mesh.tet.generate", &params).unwrap();
    assert!(s.model.body_elements("C").is_empty());
    let before = s.model.clone();
    let entries = s.journal.len();
    for bodies in [json!(["A"]), json!(["A", "C"]), json!(["A", "B", "C"]), json!(["A", "A"])] {
        params["bodies"] = bodies;
        assert!(tet_join::targets(&s, &params).is_err());
        assert!(s.execute("mesh.tet.generate", &params).is_err());
        assert_eq!(s.model, before);
        assert_eq!(s.journal.len(), entries);
    }
    params["bodies"] = json!(["A", "B"]);
    params["body"] = json!("A");
    assert!(tet_join::targets(&s, &params).unwrap_err().to_string().contains("not both"));
}

#[test]
fn remeshing_two_regions_cannot_disconnect_a_third_retained_mesh() {
    let (_dir, mut s) = three_boxes(2);
    let face = |body, x| face_at_x(&s, body, x);
    let ab = json!({"name":"AB","a":face("A",1.),"b":face("B",1.)});
    let bc = json!({"name":"BC","a":face("B",2.),"b":face("C",2.)});
    let options = |pairs: Value| json!({"size":1.0,"quality":false,"meshing":{"type":"together","interfaces":pairs}});
    s.execute("mesh.tet.generate", &options(json!([ab, bc]))).unwrap();
    let old = s.model.clone();
    let entries = s.journal.len();
    let err = s.execute("mesh.tet.generate", &options(json!([ab]))).unwrap_err().to_string();
    assert!(err.contains("retained body `C`") && err.contains("body `B`"), "{err}");
    assert_eq!(s.journal.len(), entries);
    assert_eq!(s.model, old);
}
