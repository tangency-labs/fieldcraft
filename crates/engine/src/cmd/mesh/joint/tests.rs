use std::collections::{BTreeMap, BTreeSet};

use crate::{Session, tests::TempDir};
use fieldcraft_model::{ElementFace, GeometryRef};
use serde_json::{Value, json};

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

#[test]
fn separate_by_default_and_joint_tet4_round_trip() {
    let (dir, mut s, faces) = blocks(2.0);
    s.execute("mesh.tet.generate", &json!({"quality":false})).unwrap();
    let used = |s: &Session, face: &GeometryRef| -> BTreeSet<u32> {
        s.model.body_elements(&face.body).iter().flat_map(|e| s.model.element(*e).unwrap().nodes.iter().copied()).collect()
    };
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

    let before = reopened.model.clone();
    let entries = reopened.journal.len();
    let error = reopened.execute("mesh.tet.generate", &json!({"body":faces[0].body,"quality":false})).unwrap_err().to_string();
    assert!(error.contains(&format!("retained body `{}`", faces[1].body)), "{error}");
    assert_eq!(reopened.model, before);
    assert_eq!(reopened.journal.len(), entries);

    reopened.execute("mesh.tet.generate", &json!({"meshing":{"type":"independent"},"quality":false})).unwrap();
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
        (joint(json!(vec![&pair; super::MAX_PAIRS + 1])), "CAD face pairs"),
        (joint(json!([])), "CAD face pairs"),
        (json!({"meshing":{"type":"independent","interfaces":[pair]}}), "only together"),
        (json!({"meshing":{"type":"independent","interface":[pair]}}), "unknown body meshing parameter"),
        (quadratic, "linear Tet4"),
        (joint(json!([{"name":"Occupied","a":faces[0],"b":faces[1]}])), "already selects different entities"),
        (wrong_body, "must participate"),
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
    let error = s.execute("mesh.tet.generate", &json!({})).unwrap_err().to_string();
    assert!(error.contains(&format!("retained element {label}")) && error.contains("remove the retained element or disconnect it"), "{error}");
    assert_eq!(s.journal.len(), entries);
    assert_eq!(s.model, before);
}

#[test]
fn failed_joint_pair_keeps_both_old_meshes_and_the_journal() {
    let (_dir, mut s, faces) = blocks(2.1);
    s.execute("mesh.tet.generate", &json!({"quality":false})).unwrap();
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
fn raw_joint_mesh_honors_minimum_divisions_on_each_selected_rim() {
    let (_dir, mut s, faces) = blocks(2.0);
    let params = together(&faces);
    let pairs = super::interfaces(&params).unwrap().unwrap();
    let shape = s.design.as_ref().unwrap().body(&faces[0].body).unwrap();
    let outside = shape.edges().unwrap().into_iter().find(|e| !super::seeds::edge_faces(shape, e).contains(&faces[0])).unwrap();
    let outside = super::seeds::edge_ref(shape, &outside).unwrap();
    s.execute("mesh.seed.edge", &json!({"edges":[outside],"count":3,"constraint":"min"})).unwrap();
    s.execute("mesh.seed.face", &json!({"faces":[faces[0]],"count":3,"constraint":"free"})).unwrap();
    assert!(super::rim_seeds(&s, &pairs).unwrap().is_empty());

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
fn automatic_relaxation_protects_exact_edge_nodes_and_the_certified_joint_skin() {
    let (_dir, mut s, faces) = blocks(2.0);
    let independent = s.execute("mesh.tet.generate", &json!({"quality":false})).unwrap();
    let shape = s.design.as_ref().unwrap().body(&faces[0].body).unwrap();
    let edge = shape.edges().unwrap().into_iter().next().unwrap();
    let endpoints = [*edge.points.first().unwrap(), *edge.points.last().unwrap()];
    let edge = super::seeds::edge_ref(shape, &edge).unwrap();
    s.execute("mesh.seed.edge", &json!({"edges":[edge],"count":1,"constraint":"exact"})).unwrap();
    s.in_frame(crate::units::geometry(), |s| {
        let locked = crate::cmd::relax::tet_remesh_locks(s, &independent)?;
        for p in endpoints {
            let n = s
                .model
                .nodes()
                .iter()
                .min_by(|a, b| {
                    let square = |q: [f64; 3]| q.into_iter().zip(p).map(|(a, b)| (a - b).powi(2)).sum::<f64>();
                    square(a.1.xyz).total_cmp(&square(b.1.xyz))
                })
                .unwrap()
                .0;
            assert!(locked.contains(n), "exact endpoint {p:?}");
        }
        assert!(locked.len() < s.model.nodes().len());
        Ok(Value::Null)
    })
    .unwrap();

    let (_dir, mut s, faces) = blocks(2.0);
    let joint = s.execute("mesh.tet.generate", &together(&faces)).unwrap();
    let locked = crate::cmd::relax::tet_remesh_locks(&s, &joint).unwrap();
    for face in s.model.resolve_set("Bond").unwrap().faces.into_iter().chain(s.model.skin_faces()) {
        assert!(s.model.face_nodes(face).unwrap().iter().all(|n| locked.contains(n)));
    }
}

#[test]
fn a_small_point_budget_refuses_fine_shared_rims_atomically() {
    let (_dir, mut s, faces) = blocks(2.0);
    s.execute("mesh.tet.generate", &json!({"quality":false})).unwrap();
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
fn remeshing_an_unrelated_body_skips_a_saved_field_on_the_retained_joint() {
    let (_dir, mut s) = three_boxes(4);
    let refs = ["A", "B"].map(|body| face_at_x(&s, body, 1.0));
    s.execute("mesh.tet.generate", &together(&refs)).unwrap();
    s.model.set_relaxation("Saved", fieldcraft_model::Relaxation { bodies: vec!["A".into()], cells: Vec::new(), reapply: true }).unwrap();
    let report = s.execute("mesh.tet.generate", &json!({"body":"C","size":1.0,"quality":false})).unwrap();
    assert!(report.get("relaxations_applied").is_none(), "{report}");
    let report = s.execute("mesh.tet.generate", &together(&refs)).unwrap();
    assert_eq!(report["relaxations_applied"][0]["field"], "Saved");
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
