//! A whole model definition on a tagged mesh: sets by geometry name survive a remesh, the check
//! names what is missing, and the model round-trips through JSON.

use fieldcraft_model::*;

/// A bar of `n` unit hexahedra along X, labels starting after `offset`, tagged as body `Bar` with
/// faces `left` (x = 0) and `right` (x = n), and the vertex `tip` at (n, 0, 0).
fn bar(m: &mut Model, n: u32, offset: u32) {
    m.clear_geometry_tags();
    for e in m.elements().keys().copied().collect::<Vec<_>>() {
        m.remove_element(e).unwrap();
    }
    for v in m.nodes().keys().copied().collect::<Vec<_>>() {
        m.remove_node(v).unwrap();
    }
    let node = |i: u32, j: u32, k: u32| offset + 1 + i * 4 + j * 2 + k;
    for i in 0..=n {
        for j in 0..2 {
            for k in 0..2 {
                m.set_node(node(i, j, k), [f64::from(i), f64::from(j), f64::from(k)]).unwrap();
            }
        }
    }
    let body = m.geometry_tag(&GeometryRef::body("Bar").unwrap()).unwrap();
    let left = m.geometry_tag(&GeometryRef::face("Bar", "left").unwrap()).unwrap();
    let right = m.geometry_tag(&GeometryRef::face("Bar", "right").unwrap()).unwrap();
    let tip = m.geometry_tag(&GeometryRef::new("Bar", Entity::Vertex("tip".into())).unwrap()).unwrap();
    for i in 0..n {
        let label = offset + 1 + i;
        let nodes = vec![
            node(i, 0, 0),
            node(i + 1, 0, 0),
            node(i + 1, 1, 0),
            node(i, 1, 0),
            node(i, 0, 1),
            node(i + 1, 0, 1),
            node(i + 1, 1, 1),
            node(i, 1, 1),
        ];
        m.set_element(label, ElementKind::Hex8, nodes).unwrap();
        m.tag_element(label, body).unwrap();
        if i == 0 {
            m.tag_element_face(label, 6, left).unwrap();
        }
        if i + 1 == n {
            m.tag_element_face(label, 4, right).unwrap();
        }
    }
    m.tag_node(node(n, 0, 0), tip).unwrap();
}

fn defined() -> Model {
    let mut m = Model::default();
    bar(&mut m, 2, 0);
    m.add_set("all", Set::of_geometry(vec![GeometryRef::body("Bar").unwrap()])).unwrap();
    m.add_set("root", Set::of_geometry(vec![GeometryRef::face("Bar", "left").unwrap()])).unwrap();
    m.add_set("end", Set::of_geometry(vec![GeometryRef::face("Bar", "right").unwrap()])).unwrap();
    m.add_material(
        "Steel",
        Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
    )
    .unwrap();
    m.add_section(
        "bar",
        Section {
            set: "all".into(),
            material: "Steel".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_reference_point("RP", ReferencePoint { xyz: [3.0, 0.5, 0.5], label: 0 }).unwrap();
    m.add_coupling("load-pad", Coupling { reference_point: "RP".into(), set: "end".into(), kind: CouplingKind::Distributing, dofs: Dofs::all() })
        .unwrap();
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.add_load("push", Load::Force { target: Target::ReferencePoint("RP".into()), vector: [0.0, 0.0, -100.0], distribution: Distribution::Total })
        .unwrap();
    m.add_load("press", Load::Pressure { set: "end".into(), magnitude: 1.0 }).unwrap();
    let mut s = Step::new("Bend", Procedure::Static {});
    s.boundary_conditions.insert("clamp".into());
    s.loads.extend(["push".to_string(), "press".to_string()]);
    m.add_step(s, None).unwrap();
    let mut f = Step::new("Modes", Procedure::Frequency { modes: 6, min_hz: None, max_hz: None });
    f.boundary_conditions.insert("clamp".into());
    m.add_step(f, None).unwrap();
    m
}

#[test]
fn a_complete_model_resolves_and_survives_a_remesh() {
    let mut m = defined();
    assert_eq!(m.check(), vec![]);
    let r = m.resolve().unwrap();
    assert_eq!(r.sets["all"].elements, vec![1, 2]);
    assert_eq!(r.sets["all"].nodes.len(), 12);
    assert_eq!(r.sets["all"].faces, vec![ElementFace { element: 1, face: 6 }, ElementFace { element: 2, face: 4 }], "a body's skin");
    assert_eq!(r.sets["root"].faces, vec![ElementFace { element: 1, face: 6 }]);
    assert_eq!(r.sets["root"].nodes, vec![1, 2, 3, 4]);
    assert!(r.sets["root"].elements.is_empty(), "a face holds no solid elements");
    assert_eq!(r.sets["end"].nodes, vec![9, 10, 11, 12]);
    assert_eq!(r.reference_point_nodes["RP"], MAX_LABEL, "from the top of the label range");
    assert_eq!(r.nodal_loads["push"], vec![(MAX_LABEL, [0.0, 0.0, -100.0])]);
    assert_eq!(r.target_nodes(&Target::ReferencePoint("RP".into())), [MAX_LABEL]);

    // The pressure acts on the end face's outward-oriented nodes (x = 2).
    let face = m.face_nodes(ElementFace { element: 2, face: 4 }).unwrap();
    assert!(face.iter().all(|n| m.node(*n).unwrap().xyz[0] == 2.0));

    // Remesh with four elements and other labels: the same definitions resolve on the new mesh.
    bar(&mut m, 4, 100);
    assert_eq!(m.check(), vec![]);
    let r = m.resolve().unwrap();
    assert_eq!(r.sets["all"].elements, vec![101, 102, 103, 104]);
    assert_eq!(r.sets["end"].faces, vec![ElementFace { element: 104, face: 4 }]);
    assert_eq!(r.sets["end"].nodes, vec![117, 118, 119, 120]);
    assert_eq!(r.reference_point_nodes["RP"], MAX_LABEL, "a remesh does not renumber reference points");

    // Vertex members resolve to their node.
    m.add_set("tip", Set::of_geometry(vec![GeometryRef::new("Bar", Entity::Vertex("tip".into())).unwrap()])).unwrap();
    assert_eq!(m.resolve_set("tip").unwrap().nodes, vec![117]);
}

#[test]
fn the_check_names_what_is_missing() {
    let mut m = defined();
    // A set naming a face the mesh does not carry, and explicit labels not in the mesh.
    m.add_set("ghost", Set { geometry: vec![GeometryRef::face("Bar", "top").unwrap()], nodes: vec![999], ..Set::default() }).unwrap();
    let e = m.resolve_set("ghost").unwrap_err().to_string();
    assert!(e.contains("face top of body Bar is not on the mesh") && e.contains("node 999"), "{e}");
    m.add_set("side", Set { faces: vec![ElementFace { element: 1, face: 3 }], ..Set::default() }).unwrap();
    m.add_load("ghost-load", Load::Pressure { set: "ghost".into(), magnitude: 1.0 }).unwrap();
    m.add_load("twist", Load::Moment { target: Target::Set("end".into()), vector: [1.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    m.add_material("Soft", Material { elastic: Some(Elastic::Isotropic { young: 2.1e17, poisson: 0.3 }), density: None, ..Material::default() })
        .unwrap();
    m.add_section(
        "again",
        Section {
            set: "side".into(),
            material: "Soft".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_section(
        "shell",
        Section {
            set: "root".into(),
            material: "Steel".into(),
            kind: SectionKind::Shell { thickness: 1.0, offset: 0.0, points: 5 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();

    let diagnostics = m.check();
    let text: Vec<String> = diagnostics.iter().map(ToString::to_string).collect();
    let has = |needle: &str| text.iter().any(|t| t.contains(needle));
    assert!(has("error: set `ghost`: face top of body Bar is not on the mesh"), "{text:#?}");
    assert!(has("error: set `ghost`: node 999 is not in the mesh"), "{text:#?}");
    assert!(has("error: load `ghost-load`: set `ghost` has no element faces"), "{text:#?}");
    assert!(has("error: load `twist`: set `end` has no nodes with rotations"), "{text:#?}");
    assert!(has("error: section `shell`: set `root` has no elements"), "{text:#?}");
    assert!(has("error: section `again`: set `side` has no elements"), "{text:#?}");
    assert!(has("error: material `Soft`: has no density, and step `Modes` extracts frequencies"), "{text:#?}");
    assert!(has("warning: material `Soft`: Young's modulus 2.1e11 MPa"), "{text:#?}");
    assert!(has("warning: load `twist`: is not active in any step"), "{text:#?}");
    assert_eq!(diagnostics.first().map(|d| d.severity), Some(Severity::Error), "errors first");
    assert!(m.resolve().is_err());

    // Two sections over the same elements, and an element with none.
    let mut m = defined();
    m.add_section(
        "twice",
        Section {
            set: "all".into(),
            material: "Steel".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.set_node(50, [9.0, 9.0, 9.0]).unwrap();
    m.set_node(51, [10.0, 9.0, 9.0]).unwrap();
    m.set_element(9, ElementKind::Rod2, vec![50, 51]).unwrap();
    let text: Vec<String> = m.check().iter().map(ToString::to_string).collect();
    assert!(text.iter().any(|t| t.contains("section `twice`: elements 1, 2 are also in section `bar`")), "{text:#?}");
    assert!(text.iter().any(|t| t.contains("model: elements 9 have no section")), "{text:#?}");

    // Incompatible modes on tetrahedra, a beam oriented along its axis.
    let mut m = defined();
    m.replace_section(
        "bar",
        Section {
            set: "all".into(),
            material: "Steel".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation { incompatible_modes: true, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    assert_eq!(m.check().iter().filter(|d| d.severity == Severity::Error).count(), 0, "hex8 takes incompatible modes");
    m.set_element(2, ElementKind::Tet4, vec![5, 6, 7, 9]).unwrap();
    let body = m.geometry_tag(&GeometryRef::body("Bar").unwrap()).unwrap();
    m.tag_element(2, body).unwrap();
    assert!(m.check().iter().any(|d| d.message.contains("incompatible modes apply to hex8 elements only, not elements 2")));
    m.set_element(30, ElementKind::Beam2, vec![1, 5]).unwrap();
    m.add_set("beam", Set { elements: vec![30], ..Set::default() }).unwrap();
    let profile = BeamProfile::Rectangle { width: 1.0, height: 2.0 };
    m.add_section(
        "beam",
        Section {
            set: "beam".into(),
            material: "Steel".into(),
            kind: SectionKind::Beam { profile, orientation: [-3.0, 0.0, 0.0] },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    assert!(m.check().iter().any(|d| d.subject == "section `beam`" && d.message.contains("parallel to elements 30")));
}

#[test]
fn a_pipe_pressure_needs_pipes_with_a_bore() {
    let mut m = Model::default();
    m.set_node(1, [0.0; 3]).unwrap();
    m.set_node(2, [1.0, 0.0, 0.0]).unwrap();
    m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
    m.add_set("run", Set { elements: vec![1], ..Set::default() }).unwrap();
    m.add_set("none", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210e9, poisson: 0.3 }), ..Material::default() }).unwrap();
    let section = |profile| Section {
        set: "run".into(),
        material: "Steel".into(),
        kind: SectionKind::Beam { profile, orientation: [0.0, 0.0, 1.0] },
        formulation: Formulation::default(),
        reference_point: None,
    };
    m.add_section("run", section(BeamProfile::Circle { radius: 0.02 })).unwrap();
    m.add_load("steam", Load::PipePressure { set: "run".into(), internal: 1e6, external: 0.0 }).unwrap();
    let refused = |m: &Model| {
        let wanted = "elements 1 are not beams with a pipe profile that has a bore";
        m.check().iter().any(|d| d.subject == "load `steam`" && d.message.contains(wanted))
    };
    assert!(refused(&m), "a solid circle");
    m.replace_section("run", section(BeamProfile::Pipe { radius: 0.02, thickness: 0.02 })).unwrap();
    assert!(refused(&m), "a pipe without a bore");
    m.replace_section("run", section(BeamProfile::Pipe { radius: 0.02, thickness: 0.002 })).unwrap();
    assert!(!refused(&m), "{:?}", m.check());
    m.replace_load("steam", Load::PipePressure { set: "none".into(), internal: 1e6, external: 0.0 }).unwrap();
    assert!(m.check().iter().any(|d| d.subject == "load `steam`" && d.message.contains("set `none` has no elements")));
    assert!(m.add_load("air", Load::PipePressure { set: "nowhere".into(), internal: 1.0, external: 0.0 }).is_err(), "a missing set");
    // Renaming the set follows into the load.
    m.rename(rename::Kind::Set, "none", "anchor").unwrap();
    assert_eq!(m.load("steam").and_then(Load::set), Some("anchor"));
}

/// A beam section takes three-node beams; the check refuses an orientation along the tangent at
/// either end, the Euler–Bernoulli theory and a pipe pressure on them.
#[test]
fn three_node_beams_are_checked() {
    let mut m = Model::default();
    for (label, xyz) in [(1, [1.0, 0.0, 0.0]), (2, [0.0, 1.0, 0.0]), (3, [0.8, 0.6, 0.0])] {
        m.set_node(label, xyz).unwrap();
    }
    m.set_element(1, ElementKind::Beam3, vec![1, 2, 3]).unwrap();
    m.add_set("arc", Set { elements: vec![1], ..Set::default() }).unwrap();
    m.add_step(Step::new("Load", Procedure::Static {}), None).unwrap();
    m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210e9, poisson: 0.3 }), ..Material::default() }).unwrap();
    let section = |orientation, theory| Section {
        set: "arc".into(),
        material: "Steel".into(),
        kind: SectionKind::Beam { profile: BeamProfile::Pipe { radius: 0.02, thickness: 0.002 }, orientation },
        formulation: Formulation { beam_theory: theory, ..Formulation::default() },
        reference_point: None,
    };
    let errors = |m: &Model| m.check().into_iter().filter(|d| d.severity == Severity::Error).map(|d| d.message).collect::<Vec<_>>();
    m.add_section("arc", section([0.0, 0.0, 1.0], BeamTheory::Timoshenko)).unwrap();
    assert!(errors(&m).is_empty(), "{:?}", errors(&m));
    // The tangent at node 1 is x′(−1) ∝ −3x₁ − x₂ + 4x₃ = (0.2, 1.4, 0) (the chord is (−1, 1, 0)).
    m.replace_section("arc", section([0.2, 1.4, 0.0], BeamTheory::Timoshenko)).unwrap();
    assert!(errors(&m).iter().any(|e| e.contains("parallel to elements 1")), "{:?}", errors(&m));
    m.replace_section("arc", section([0.0, 0.0, 1.0], BeamTheory::EulerBernoulli)).unwrap();
    assert!(errors(&m).iter().any(|e| e.contains("beam3 elements 1 are Timoshenko beams")), "{:?}", errors(&m));
    m.replace_section("arc", section([0.0, 0.0, 1.0], BeamTheory::Timoshenko)).unwrap();
    m.add_load("steam", Load::PipePressure { set: "arc".into(), internal: 1e6, external: 0.0 }).unwrap();
    assert!(errors(&m).iter().any(|e| e.contains("a pipe pressure on beam3 elements (1) is not supported yet")), "{:?}", errors(&m));
}

#[test]
fn the_check_names_output_a_step_will_not_write() {
    let text = |m: &Model| -> Vec<String> { m.check().iter().map(ToString::to_string).collect() };
    assert!(!text(&defined()).iter().any(|t| t.contains("output") || t.contains("does not compute")), "{:#?}", text(&defined()));

    let mut m = defined();
    let mut bend = m.step("Bend").cloned().unwrap();
    bend.output.insert(OutputVariable::Temperature);
    m.replace_step(bend).unwrap();
    let mut modes = m.step("Modes").cloned().unwrap();
    modes.output.clear();
    m.replace_step(modes).unwrap();
    let t = text(&m);
    let has = |needle: &str| t.iter().any(|t| t.contains(needle));
    assert!(has("warning: step `Bend`: requests temperature, which a static step does not compute"), "{t:#?}");
    assert!(has("warning: step `Modes`: requests no output, so it writes no results"), "{t:#?}");

    // A pure heat transfer step computes no stress; a coupled one computes both.
    let mut m = defined();
    let mut heat = Step::new("Heat", Procedure::HeatTransfer { transient: None });
    heat.output.insert(OutputVariable::Stress);
    m.add_step(heat, None).unwrap();
    m.add_step(Step::new("Coupled", Procedure::CoupledTemperatureDisplacement {}), None).unwrap();
    let t = text(&m);
    assert!(t.iter().any(|t| t.contains("step `Heat`: requests stress, which a heat_transfer step does not compute")), "{t:#?}");
    assert!(!t.iter().any(|t| t.contains("step `Coupled`: requests")), "{t:#?}");
}

#[test]
fn definitions_refer_only_to_existing_items_and_cannot_be_deleted_while_used() {
    let mut m = defined();
    let section = |set: &str, material: &str| Section {
        set: set.into(),
        material: material.into(),
        kind: SectionKind::Solid {},
        formulation: Formulation::default(),
        reference_point: None,
    };
    assert!(matches!(m.add_section("x", section("nope", "Steel")), Err(Error::NotFound(_))));
    assert!(matches!(m.add_section("x", section("all", "Nope")), Err(Error::NotFound(_))));
    assert!(
        m.add_load("x", Load::Force { target: Target::ReferencePoint("nope".into()), vector: [1.0, 0.0, 0.0], distribution: Distribution::Total })
            .is_err()
    );
    assert!(
        m.add_coupling("x", Coupling { reference_point: "RP".into(), set: "end".into(), kind: CouplingKind::Kinematic, dofs: Dofs::none() }).is_err()
    );

    let e = m.remove_set("end").unwrap_err().to_string();
    assert!(e.contains("coupling `load-pad`") && e.contains("load `press`"), "{e}");
    assert!(m.remove_material("Steel").unwrap_err().to_string().contains("section `bar`"));
    assert!(m.remove_reference_point("RP").unwrap_err().to_string().contains("load `push`"));
    assert!(m.remove_load("push").unwrap_err().to_string().contains("step `Bend`"));
    m.set_load_active("Bend", "push", false).unwrap();
    m.remove_load("push").unwrap();
    m.remove_coupling("load-pad").unwrap();
    m.remove_reference_point("RP").unwrap();

    // Removing a tagged element drops its tags; a new element under the label starts untagged.
    m.remove_element(1).unwrap();
    assert!(!m.classification().elements().contains_key(&1));
}

#[test]
fn the_model_round_trips_through_json() {
    let m = defined();
    let json = serde_json::to_string(&m).unwrap();
    let back: Model = serde_json::from_str(&json).unwrap();
    assert_eq!(back, m);
    assert_eq!(serde_json::to_string(&back).unwrap(), json, "deterministic");
    // Reading checks what commands check: a dangling reference, a bad tag, a typo.
    let mut v = serde_json::to_value(&m).unwrap();
    v["sections"]["bar"]["material"] = serde_json::json!("Nope");
    assert!(serde_json::from_value::<Model>(v).unwrap_err().to_string().contains("material `Nope`"));
    let mut v = serde_json::to_value(&m).unwrap();
    v["classification"]["elements"]["1"]["faces"]["6"] = serde_json::json!(0);
    assert!(serde_json::from_value::<Model>(v).is_err(), "tag 0 is the body, not a face");
    let mut v = serde_json::to_value(&m).unwrap();
    v["materials"]["Steel"]["elastic"]["young"] = serde_json::json!(-1.0);
    assert!(serde_json::from_value::<Model>(v).is_err());
    let mut v = serde_json::to_value(&m).unwrap();
    v["stepz"] = serde_json::json!([]);
    assert!(serde_json::from_value::<Model>(v).is_err());

    // A model file from before the definitions existed still reads.
    let old: Model = serde_json::from_value(serde_json::json!({"nodes": {}, "elements": {}})).unwrap();
    assert_eq!(old, Model::default());
}

#[test]
fn tags_are_checked() {
    let mut m = defined();
    let face = m.geometry_tag(&GeometryRef::face("Bar", "left").unwrap()).unwrap();
    let body = m.geometry_tag(&GeometryRef::body("Bar").unwrap()).unwrap();
    assert!(m.tag_element(1, face).is_err(), "a solid fills a body, not a face");
    assert!(m.tag_element_face(1, 7, face).is_err());
    assert!(m.tag_element_face(1, 0, face).is_err());
    assert!(m.tag_element_face(1, 1, body).is_err());
    assert!(m.tag_element_edge(1, 13, 0).is_err());
    assert!(m.tag_node(999, 0).is_err());
    assert!(m.tag_element(1, 9999).is_err());
    assert!(m.tag_element(77, body).is_err());
    assert_eq!(m.geometry_tag(&GeometryRef::face("Bar", "left").unwrap()).unwrap(), face, "interned once");
}

/// A block `[0, 1] × [0, 1] × [0, 1]` of `n × n × n` hex8 with graded spacing (so area weighting
/// matters), tagged as body `Block` with its face `end` at x = 1.
fn block(m: &mut Model, n: u32) {
    m.clear_geometry_tags();
    for e in m.elements().keys().copied().collect::<Vec<_>>() {
        m.remove_element(e).unwrap();
    }
    for v in m.nodes().keys().copied().collect::<Vec<_>>() {
        m.remove_node(v).unwrap();
    }
    let at = |i: u32| (f64::from(i) / f64::from(n)).powi(2);
    let node = |i: u32, j: u32, k: u32| 1 + i + j * (n + 1) + k * (n + 1) * (n + 1);
    for k in 0..=n {
        for j in 0..=n {
            for i in 0..=n {
                m.set_node(node(i, j, k), [at(i), at(j), at(k)]).unwrap();
            }
        }
    }
    let body = m.geometry_tag(&GeometryRef::body("Block").unwrap()).unwrap();
    let end = m.geometry_tag(&GeometryRef::face("Block", "end").unwrap()).unwrap();
    let mut label = 0;
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                label += 1;
                let nodes = vec![
                    node(i, j, k),
                    node(i + 1, j, k),
                    node(i + 1, j + 1, k),
                    node(i, j + 1, k),
                    node(i, j, k + 1),
                    node(i + 1, j, k + 1),
                    node(i + 1, j + 1, k + 1),
                    node(i, j + 1, k + 1),
                ];
                m.set_element(label, ElementKind::Hex8, nodes).unwrap();
                m.tag_element(label, body).unwrap();
                if i + 1 == n {
                    m.tag_element_face(label, 4, end).unwrap();
                }
            }
        }
    }
}

fn sum(values: &[(u32, [f64; 3])]) -> [f64; 3] {
    values.iter().fold([0.0; 3], |s, (_, v)| [s[0] + v[0], s[1] + v[1], s[2] + v[2]])
}

#[test]
fn a_total_force_on_a_face_is_the_same_on_every_mesh() {
    let mut m = Model::default();
    block(&mut m, 2);
    m.add_set("all", Set::of_geometry(vec![GeometryRef::body("Block").unwrap()])).unwrap();
    m.add_set("end", Set::of_geometry(vec![GeometryRef::face("Block", "end").unwrap()])).unwrap();
    m.add_material(
        "Steel",
        Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
    )
    .unwrap();
    m.add_section(
        "block",
        Section {
            set: "all".into(),
            material: "Steel".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    let force = |distribution| Load::Force { target: Target::Set("end".into()), vector: [100.0, 0.0, -50.0], distribution };
    m.add_load("total", force(Distribution::Total)).unwrap();
    m.add_load("each", force(Distribution::PerNode)).unwrap();
    m.add_load("drag", Load::Traction { set: "end".into(), vector: [0.0, 2.0, 0.0] }).unwrap();
    let mut s = Step::new("Pull", Procedure::Static {});
    s.loads.extend(["total".to_string(), "each".to_string(), "drag".to_string()]);
    m.add_step(s, None).unwrap();

    let close = |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-9);
    let coarse = m.resolve().unwrap();
    block(&mut m, 5);
    let fine = m.resolve().unwrap();
    for r in [&coarse, &fine] {
        assert!(close(sum(&r.nodal_loads["total"]), [100.0, 0.0, -50.0]), "{:?}", sum(&r.nodal_loads["total"]));
        // Traction × area (the end face is 1 × 1).
        assert!(close(sum(&r.nodal_loads["drag"]), [0.0, 2.0, 0.0]));
        assert_eq!(r.nodal_loads["total"].len(), r.sets["end"].nodes.len());
    }
    // A per-node force multiplies with the node count, by request.
    assert!(close(sum(&coarse.nodal_loads["each"]), [900.0, 0.0, -450.0]));
    assert!(close(sum(&fine.nodal_loads["each"]), [3600.0, 0.0, -1800.0]));
    let weights: Vec<f64> = fine.nodal_loads["total"].iter().map(|(_, v)| v[0]).collect();
    assert!(weights.iter().any(|w| (w - weights[0]).abs() > 1e-6), "graded faces give unequal shares");

    // A node set without faces splits a total force equally.
    m.add_set("pins", Set { nodes: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
    m.add_load("pinned", Load::Force { target: Target::Set("pins".into()), vector: [4.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    assert_eq!(
        m.resolve().unwrap().nodal_loads["pinned"],
        vec![(1, [1.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]), (3, [1.0, 0.0, 0.0]), (4, [1.0, 0.0, 0.0])]
    );

    // A traction needs faces.
    m.add_load("nowhere", Load::Traction { set: "pins".into(), vector: [1.0, 0.0, 0.0] }).unwrap();
    assert!(m.check().iter().any(|d| d.subject == "load `nowhere`" && d.message.contains("no element faces")));
}

#[test]
fn reference_point_labels_are_stable() {
    let mut m = defined();
    m.add_reference_point("A", ReferencePoint { xyz: [0.0; 3], label: 0 }).unwrap();
    m.add_reference_point("Z", ReferencePoint { xyz: [0.0; 3], label: 0 }).unwrap();
    let before = m.reference_point_nodes();
    assert_eq!((before["RP"], before["A"], before["Z"]), (MAX_LABEL, MAX_LABEL - 1, MAX_LABEL - 2), "in creation order");
    // Another point, more nodes, a remesh and an edit renumber nothing.
    m.add_reference_point("B", ReferencePoint { xyz: [1.0; 3], label: 0 }).unwrap();
    m.set_node(5000, [9.0; 3]).unwrap();
    bar(&mut m, 3, 40);
    m.replace_reference_point("A", ReferencePoint { xyz: [2.0; 3], label: 0 }).unwrap();
    let after = m.reference_point_nodes();
    for name in ["RP", "A", "Z"] {
        assert_eq!(after[name], before[name], "{name}");
    }
    // Removing one frees its label for the next; explicit labels are checked.
    m.remove_reference_point("Z").unwrap();
    m.add_reference_point("C", ReferencePoint { xyz: [0.0; 3], label: 0 }).unwrap();
    assert_eq!(m.reference_point_nodes()["C"], MAX_LABEL - 2);
    assert!(m.add_reference_point("D", ReferencePoint { xyz: [0.0; 3], label: MAX_LABEL }).is_err(), "taken");
    assert!(m.add_reference_point("D", ReferencePoint { xyz: [0.0; 3], label: MAX_LABEL + 1 }).is_err());
    m.add_reference_point("D", ReferencePoint { xyz: [0.0; 3], label: 41 }).unwrap();
    assert!(
        m.check().iter().any(|d| d.subject == "reference point `D`" && d.message.contains("also a mesh node")),
        "41 is a node of the remeshed bar"
    );
}

/// Two quad4 in the XY plane (x from `x0`, 2 × 1), tagged as face `area` of body `Plate` with the
/// edges `left` (x = x0) and `right`, and a static step.
fn plate(kind: SectionKind, x0: f64) -> Model {
    let mut m = Model::default();
    for (i, x) in [x0, x0 + 1.0, x0 + 2.0].iter().enumerate() {
        m.set_node(i as u32 + 1, [*x, 0.0, 0.0]).unwrap();
        m.set_node(i as u32 + 4, [*x, 1.0, 0.0]).unwrap();
    }
    m.set_element(1, ElementKind::Quad4, vec![1, 2, 5, 4]).unwrap();
    m.set_element(2, ElementKind::Quad4, vec![2, 3, 6, 5]).unwrap();
    let area = m.geometry_tag(&GeometryRef::face("Plate", "area").unwrap()).unwrap();
    let left = m.geometry_tag(&GeometryRef::new("Plate", Entity::Edge("left".into())).unwrap()).unwrap();
    let right = m.geometry_tag(&GeometryRef::new("Plate", Entity::Edge("right".into())).unwrap()).unwrap();
    m.tag_element(1, area).unwrap();
    m.tag_element(2, area).unwrap();
    m.tag_element_edge(1, 4, left).unwrap();
    m.tag_element_edge(2, 2, right).unwrap();
    m.add_set("all", Set::of_geometry(vec![GeometryRef::face("Plate", "area").unwrap()])).unwrap();
    m.add_set("left", Set::of_geometry(vec![GeometryRef::new("Plate", Entity::Edge("left".into())).unwrap()])).unwrap();
    m.add_set("right", Set::of_geometry(vec![GeometryRef::new("Plate", Entity::Edge("right".into())).unwrap()])).unwrap();
    m.add_material(
        "Steel",
        Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
    )
    .unwrap();
    m.add_section("plate", Section { set: "all".into(), material: "Steel".into(), kind, formulation: Formulation::default(), reference_point: None })
        .unwrap();
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("left".into()) }).unwrap();
    m.add_load("pull", Load::Traction { set: "right".into(), vector: [10.0, 0.0, 0.0] }).unwrap();
    m.add_load("total", Load::Force { target: Target::Set("right".into()), vector: [0.0, 6.0, 0.0], distribution: Distribution::Total }).unwrap();
    let mut s = Step::new("Pull", Procedure::Static {});
    s.boundary_conditions.insert("clamp".into());
    s.loads.extend(["pull".to_string(), "total".to_string()]);
    m.add_step(s, None).unwrap();
    m
}

#[test]
fn two_dimensional_models_resolve_edges_and_check_their_rules() {
    // Edge sets resolve to element edges; tractions spread over length × thickness.
    let m = plate(SectionKind::PlaneStress { thickness: 2.0 }, 0.0);
    let r = m.resolve().unwrap();
    assert!(r.is_planar());
    assert_eq!(r.planar_edges("right"), vec![ElementEdge { element: 2, edge: 2 }]);
    assert_eq!(r.sets["left"].nodes, vec![1, 4]);
    let pull: f64 = r.nodal_loads["pull"].iter().map(|(_, v)| v[0]).sum();
    assert!((pull - 10.0 * 1.0 * 2.0).abs() < 1e-12, "{pull}");
    assert_eq!(r.nodal_loads["total"], vec![(3, [0.0, 3.0, 0.0]), (6, [0.0, 3.0, 0.0])]);
    // Axisymmetric: the right edge at r = 2 is a cylinder of area 2π·2·1.
    let r = plate(SectionKind::Axisymmetric { twist: false }, 0.0).resolve().unwrap();
    let pull: f64 = r.nodal_loads["pull"].iter().map(|(_, v)| v[0]).sum();
    assert!((pull - 10.0 * 4.0 * std::f64::consts::PI).abs() < 1e-9, "{pull}");

    let errors = |m: &Model| -> Vec<String> { m.check().into_iter().filter(|d| d.severity == Severity::Error).map(|d| d.to_string()).collect() };
    assert!(errors(&plate(SectionKind::Axisymmetric { twist: false }, -1.0)).iter().any(|e| e.contains("negative x")));
    let mut m = plate(SectionKind::PlaneStrain { thickness: 1.0 }, 0.0);
    m.set_node(6, [2.0, 1.0, 0.5]).unwrap();
    m.set_element(1, ElementKind::Quad4, vec![1, 4, 5, 2]).unwrap();
    let area = m.geometry_tag(&GeometryRef::face("Plate", "area").unwrap()).unwrap();
    m.tag_element(1, area).unwrap();
    m.add_load("lift", Load::Force { target: Target::Set("right".into()), vector: [0.0, 0.0, 1.0], distribution: Distribution::Total }).unwrap();
    m.add_load("spin", Load::Centrifugal { angular_velocity: 10.0, point: [0.0; 3], axis: [0.0, 1.0, 0.0], set: None }).unwrap();
    let e = errors(&m);
    assert!(e.iter().any(|e| e.contains("off the XY plane")), "{e:#?}");
    assert!(e.iter().any(|e| e.contains("clockwise")), "{e:#?}");
    assert!(e.iter().any(|e| e.contains("load `lift`") && e.contains("Z component")), "{e:#?}");
    assert!(e.iter().any(|e| e.contains("load `spin`") && e.contains("about an axis along Z")), "{e:#?}");
    // A 2D section with a solid one; quad4 takes incompatible modes in a 2D section.
    let mut m = plate(SectionKind::PlaneStress { thickness: 1.0 }, 0.0);
    m.replace_section(
        "plate",
        Section {
            set: "all".into(),
            material: "Steel".into(),
            kind: SectionKind::PlaneStress { thickness: 1.0 },
            formulation: Formulation { incompatible_modes: true, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    assert!(errors(&m).is_empty(), "{:#?}", errors(&m));
    for v in 1..=4 {
        m.set_node(10 + v, [f64::from(v & 1), f64::from(v >> 1 & 1), 5.0]).unwrap();
    }
    m.set_element(9, ElementKind::Tet4, vec![11, 12, 13, 14]).unwrap();
    m.add_set("tet", Set { elements: vec![9], ..Set::default() }).unwrap();
    m.add_section(
        "tet",
        Section {
            set: "tet".into(),
            material: "Steel".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    assert!(errors(&m).iter().any(|e| e.contains("cannot be mixed")), "{:#?}", errors(&m));
    // Pressure on an edge set of a 2D model is fine; on nothing it is an error.
    let mut m = plate(SectionKind::PlaneStress { thickness: 1.0 }, 0.0);
    m.add_load("press", Load::Pressure { set: "right".into(), magnitude: 1.0 }).unwrap();
    m.add_load("bad", Load::Pressure { set: "all".into(), magnitude: 1.0 }).unwrap();
    let e = errors(&m);
    assert!(!e.iter().any(|e| e.contains("load `press`")) && e.iter().any(|e| e.contains("load `bad`")), "{e:#?}");
    // Explicit element edges round-trip through JSON; edge 0 is an error.
    let set = Set { edges: vec![ElementEdge { element: 2, edge: 2 }], ..Set::default() };
    let json = serde_json::to_value(&set).unwrap();
    assert_eq!(json, serde_json::json!({"edges": [{"element": 2, "edge": 2}]}));
    assert!(m.add_set("zero", Set { edges: vec![ElementEdge { element: 2, edge: 0 }], ..Set::default() }).is_err());
    assert!(m.add_set("five", Set { edges: vec![ElementEdge { element: 2, edge: 5 }], ..Set::default() }).is_ok());
    assert!(m.resolve_set("five").is_err());
    let json = serde_json::to_string(&m).unwrap();
    assert_eq!(serde_json::from_str::<Model>(&json).unwrap(), m);
    // Hostile centrifugal loads.
    for bad in [
        Load::Centrifugal { angular_velocity: 0.0, point: [0.0; 3], axis: [0.0, 1.0, 0.0], set: None },
        Load::Centrifugal { angular_velocity: 1e200, point: [0.0; 3], axis: [0.0, 1.0, 0.0], set: None },
        Load::Centrifugal { angular_velocity: 1.0, point: [f64::NAN, 0.0, 0.0], axis: [0.0, 1.0, 0.0], set: None },
        Load::Centrifugal { angular_velocity: 1.0, point: [0.0; 3], axis: [0.0; 3], set: None },
    ] {
        assert!(m.add_load("hostile", bad.clone()).is_err(), "{bad:?}");
    }
}

#[test]
fn display_resolves_what_is_on_the_mesh() {
    let mut m = defined();
    // A set with a node the mesh does not have: the check refuses it, the display shows the rest.
    m.add_set("half", Set { nodes: vec![1, 999], ..Set::default() }).unwrap();
    assert!(m.resolve_set("half").is_err());
    assert_eq!(m.resolve_set_partial("half").map(|r| r.nodes), Some(vec![1]));
    assert_eq!(m.resolve_set_partial("nope"), None);
}

#[test]
fn axisymmetric_sections_with_twist_take_hoop_loads_and_torques() {
    let twist = SectionKind::Axisymmetric { twist: true };
    let plain = SectionKind::Axisymmetric { twist: false };
    // Saved models without the flag read and write as before.
    assert_eq!(serde_json::to_value(plain).unwrap(), serde_json::json!({"type": "axisymmetric"}));
    assert_eq!(serde_json::from_value::<SectionKind>(serde_json::json!({"type": "axisymmetric"})).unwrap(), plain);
    assert_eq!(serde_json::from_value::<SectionKind>(serde_json::json!({"type": "axisymmetric", "twist": true})).unwrap(), twist);
    assert!(twist.twist() && !plain.twist() && twist.is_continuum_2d() && twist.name() == "axisymmetric");

    let errors = |m: &Model| -> Vec<String> { m.check().into_iter().filter(|d| d.severity == Severity::Error).map(|d| d.to_string()).collect() };
    let pi = std::f64::consts::PI;
    let mut m = plate(twist, 0.0);
    // The end y = 1: element edges from the axis (node 4) to r = 2 (node 6).
    m.add_set("top", Set { edges: vec![ElementEdge { element: 1, edge: 3 }, ElementEdge { element: 2, edge: 3 }], ..Set::default() }).unwrap();
    m.add_load("hoop", Load::Traction { set: "right".into(), vector: [0.0, 0.0, 5.0] }).unwrap();
    m.add_load("ring", Load::Force { target: Target::Set("right".into()), vector: [0.0, 0.0, 8.0], distribution: Distribution::Total }).unwrap();
    m.add_load("rim", Load::Moment { target: Target::Set("right".into()), vector: [0.0, 12.0, 0.0], distribution: Distribution::Total }).unwrap();
    m.add_load("end", Load::Moment { target: Target::Set("top".into()), vector: [0.0, 24.0, 0.0], distribution: Distribution::Total }).unwrap();
    assert!(errors(&m).is_empty(), "{:#?}", errors(&m));
    let r = m.resolve().unwrap();
    assert!(r.twist);
    // A hoop traction on the cylinder r = 2 of height 1: 5 · 2π · 2 · 1.
    let hoop: f64 = r.nodal_loads["hoop"].iter().map(|(_, v)| v[2]).sum();
    assert!((hoop - 20.0 * pi).abs() < 1e-9, "{hoop}");
    // A ring force shared by the edge's weights: half on each node of an edge at one radius.
    let ring = &r.nodal_loads["ring"];
    assert_eq!(ring.iter().map(|(n, _)| *n).collect::<Vec<_>>(), vec![3, 6]);
    assert!(ring.iter().all(|(_, v)| v[0] == 0.0 && v[1] == 0.0 && (v[2] - 4.0).abs() < 1e-12), "{ring:?}");
    // A torque on a surface at one radius: equal ring torques.
    let rim = &r.nodal_loads["rim"];
    assert_eq!(rim.iter().map(|(n, _)| *n).collect::<Vec<_>>(), vec![3, 6]);
    assert!(rim.iter().all(|(_, v)| v[0] == 0.0 && (v[1] - 6.0).abs() < 1e-12 && v[2] == 0.0), "{rim:?}");
    // On the end, shear ∝ r (Saint-Venant): ring torques 24 · rᵢ qᵢ / Σ rⱼ qⱼ with qᵢ = ∫ Nᵢ r 2πr dr, that is 0, 7, 17.
    let end = &r.nodal_loads["end"];
    assert_eq!(end.iter().map(|(n, _)| *n).collect::<Vec<_>>(), vec![4, 5, 6]);
    for ((_, v), want) in end.iter().zip([0.0, 7.0, 17.0]) {
        assert!(v[0] == 0.0 && (v[1] - want).abs() < 1e-12 && v[2] == 0.0, "{end:?}");
    }

    // What a twist model refuses.
    let mut m = plate(twist, 0.0);
    m.add_set("axis", Set { nodes: vec![4, 5], ..Set::default() }).unwrap();
    m.add_load("bent", Load::Moment { target: Target::Set("right".into()), vector: [1.0, 2.0, 0.0], distribution: Distribution::Total }).unwrap();
    m.add_load("centre", Load::Moment { target: Target::Set("axis".into()), vector: [0.0, 2.0, 0.0], distribution: Distribution::Total }).unwrap();
    m.add_load("each", Load::Moment { target: Target::Set("axis".into()), vector: [0.0, 2.0, 0.0], distribution: Distribution::PerNode }).unwrap();
    m.add_load("body", Load::BodyForce { set: "all".into(), vector: [0.0, 0.0, 1.0] }).unwrap();
    let e = errors(&m);
    assert!(e.iter().any(|e| e.contains("load `bent`") && e.contains("torque about the Y axis")), "{e:#?}");
    assert!(e.iter().any(|e| e.contains("load `centre`") && e.contains("on the axis")), "{e:#?}");
    assert!(e.iter().any(|e| e.contains("load `each`") && e.contains("on the axis")), "{e:#?}");
    assert!(e.iter().any(|e| e.contains("load `body`") && e.contains("Z component")), "{e:#?}");
    assert!(!e.iter().any(|e| e.contains("no nodes with rotations")), "{e:#?}");

    // Without twist nothing changes: no hoop loads, no torque on a set.
    let mut m = plate(plain, 0.0);
    m.add_load("ring", Load::Force { target: Target::Set("right".into()), vector: [0.0, 0.0, 8.0], distribution: Distribution::Total }).unwrap();
    m.add_load("rim", Load::Moment { target: Target::Set("right".into()), vector: [0.0, 12.0, 0.0], distribution: Distribution::Total }).unwrap();
    let e = errors(&m);
    assert!(!m.resolve().is_ok_and(|r| r.twist));
    assert!(e.iter().any(|e| e.contains("load `ring`") && e.contains("Z component")), "{e:#?}");
    assert!(e.iter().any(|e| e.contains("load `rim`") && e.contains("no nodes with rotations")), "{e:#?}");

    // Twist and no twist in one model.
    let mut m = plate(twist, 0.0);
    m.add_set("one", Set { elements: vec![1], ..Set::default() }).unwrap();
    m.add_section(
        "other",
        Section { set: "one".into(), material: "Steel".into(), kind: plain, formulation: Formulation::default(), reference_point: None },
    )
    .unwrap();
    assert!(errors(&m).iter().any(|e| e.contains("with and without twist")), "{:#?}", errors(&m));
}

/// A shell meridian of `beam2` elements through `points` (x = r, y = axial), one section, the
/// sets `all` (the elements), `skin` (their edges) and `ends` (the first and last node), and a
/// static step with an internal pressure.
fn meridian(points: &[[f64; 2]], kind: SectionKind) -> Model {
    let mut m = Model::default();
    for (i, p) in points.iter().enumerate() {
        m.set_node(i as u32 + 1, [p[0], p[1], 0.0]).unwrap();
    }
    let n = points.len() as u32 - 1;
    for e in 1..=n {
        m.set_element(e, ElementKind::Beam2, vec![e, e + 1]).unwrap();
    }
    m.add_set("all", Set { elements: (1..=n).collect(), ..Set::default() }).unwrap();
    m.add_set("skin", Set { edges: (1..=n).map(|e| ElementEdge { element: e, edge: 1 }).collect(), ..Set::default() }).unwrap();
    m.add_set("ends", Set { nodes: vec![1, n + 1], ..Set::default() }).unwrap();
    m.add_material(
        "Steel",
        Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
    )
    .unwrap();
    m.add_section("wall", Section { set: "all".into(), material: "Steel".into(), kind, formulation: Formulation::default(), reference_point: None })
        .unwrap();
    m.add_boundary_condition("hold", BoundaryCondition::Fixed { target: Target::Set("ends".into()) }).unwrap();
    m.add_load("press", Load::Pressure { set: "skin".into(), magnitude: 5.0 }).unwrap();
    let mut s = Step::new("Load", Procedure::Static {});
    s.boundary_conditions.insert("hold".into());
    s.loads.insert("press".into());
    m.add_step(s, None).unwrap();
    m
}

#[test]
fn axisymmetric_shell_sections_sit_on_beam2_meridians() {
    let shell = SectionKind::AxisymmetricShell { thickness: 0.01 };
    assert_eq!(serde_json::to_value(shell).unwrap(), serde_json::json!({"type": "axisymmetric_shell", "thickness": 0.01}));
    assert_eq!(serde_json::from_value::<SectionKind>(serde_json::json!({"type": "axisymmetric_shell", "thickness": 0.01})).unwrap(), shell);
    assert!(serde_json::from_value::<SectionKind>(serde_json::json!({"type": "axisymmetric_shell"})).is_err(), "needs a thickness");
    assert_eq!((shell.name(), shell.dimension(), shell.extent()), ("axisymmetric_shell", 1, Some(Extent::Revolved)));
    assert!(!shell.is_continuum_2d() && !shell.is_continuum() && !shell.twist());
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(SectionKind::AxisymmetricShell { thickness: bad }.validate().is_err(), "{bad}");
    }
    for f in [
        Formulation { incompatible_modes: true, ..Formulation::default() },
        Formulation { hybrid: true, ..Formulation::default() },
        Formulation { beam_theory: BeamTheory::EulerBernoulli, ..Formulation::default() },
    ] {
        assert!(f.validate_for(&shell).is_err(), "{f:?}");
    }

    let errors = |m: &Model| -> Vec<String> { m.check().into_iter().filter(|d| d.severity == Severity::Error).map(|d| d.to_string()).collect() };
    let pi = std::f64::consts::PI;
    // A cylinder of radius 2 and height 1 in two elements, going up: the model is axisymmetric.
    let m = meridian(&[[2.0, 0.0], [2.0, 0.5], [2.0, 1.0]], shell);
    assert!(errors(&m).is_empty(), "{:#?}", errors(&m));
    let r = m.resolve().unwrap();
    assert!(r.is_planar() && r.extent() == Some(Extent::Revolved) && !r.twist);
    assert_eq!(r.planar_edges("skin"), vec![ElementEdge { element: 1, edge: 1 }, ElementEdge { element: 2, edge: 1 }]);
    assert_eq!(m.rotating_nodes().into_iter().collect::<Vec<_>>(), vec![1, 2, 3]);
    // A traction spreads over the surface 2π·2·1; a total force by the same weights; a ring moment about Z.
    let mut m = meridian(&[[2.0, 0.0], [2.0, 0.5], [2.0, 1.0]], shell);
    m.add_load("pull", Load::Traction { set: "skin".into(), vector: [0.0, 3.0, 0.0] }).unwrap();
    m.add_load("push", Load::Force { target: Target::Set("skin".into()), vector: [8.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    m.add_load("turn", Load::Moment { target: Target::Set("ends".into()), vector: [0.0, 0.0, 6.0], distribution: Distribution::Total }).unwrap();
    assert!(errors(&m).is_empty(), "{:#?}", errors(&m));
    let r = m.resolve().unwrap();
    let pull: f64 = r.nodal_loads["pull"].iter().map(|(_, v)| v[1]).sum();
    assert!((pull - 3.0 * 4.0 * pi).abs() < 1e-9, "{pull}");
    // The surface's weights are π, 2π, π: a quarter, a half and a quarter of the total.
    for ((n, v), (node, want)) in r.nodal_loads["push"].iter().zip([(1, 2.0), (2, 4.0), (3, 2.0)]) {
        assert!(*n == node && (v[0] - want).abs() < 1e-12 && v[1] == 0.0 && v[2] == 0.0, "{:?}", r.nodal_loads["push"]);
    }
    assert_eq!(r.nodal_loads["turn"], vec![(1, [0.0, 0.0, 3.0]), (3, [0.0, 0.0, 3.0])]);

    // What the check refuses, each by name.
    let has = |m: &Model, what: &str| errors(m).iter().any(|e| e.contains(what));
    assert!(has(&meridian(&[[-1.0, 0.0], [2.0, 1.0]], shell), "negative x"));
    assert!(has(&meridian(&[[0.0, 0.0], [0.0, 1.0]], shell), "on the axis"));
    assert!(!has(&meridian(&[[0.0, 1.0], [1.0, 0.8]], shell), "on the axis"), "a pole element is fine");
    assert!(!has(&meridian(&[[2.0, 0.0], [2.0, 1.0]], shell), "clockwise"), "a line has no area to check");
    let mut m = meridian(&[[2.0, 0.0], [2.0, 1.0]], shell);
    m.set_node(2, [2.0, 1.0, 0.5]).unwrap();
    assert!(has(&m, "off the XY plane"));
    let mut m = meridian(&[[2.0, 0.0], [2.0, 1.0]], shell);
    m.add_load("bent", Load::Moment { target: Target::Set("ends".into()), vector: [1.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    m.add_load("side", Load::Force { target: Target::Set("ends".into()), vector: [0.0, 0.0, 1.0], distribution: Distribution::Total }).unwrap();
    assert!(has(&m, "about the Z axis") && has(&m, "Z component"));
    // The section holds beam2 only.
    let mut m = meridian(&[[2.0, 0.0], [2.0, 1.0]], shell);
    m.set_element(1, ElementKind::Rod2, vec![1, 2]).unwrap();
    assert!(has(&m, "axisymmetric_shell section cannot hold elements 1"));

    // Beside axisymmetric continua (shared nodes), not beside twist or plane sections.
    for (solid, refused) in [
        (SectionKind::Axisymmetric { twist: false }, None),
        (SectionKind::Axisymmetric { twist: true }, Some("with twist")),
        (SectionKind::PlaneStress { thickness: 1.0 }, Some("cannot be mixed")),
    ] {
        let mut m = meridian(&[[2.0, 0.0], [2.0, 1.0]], shell);
        m.set_node(3, [1.0, 0.0, 0.0]).unwrap();
        m.set_node(4, [1.0, 1.0, 0.0]).unwrap();
        m.set_element(2, ElementKind::Quad4, vec![3, 1, 2, 4]).unwrap();
        m.add_set("core", Set { elements: vec![2], ..Set::default() }).unwrap();
        m.add_section(
            "core",
            Section { set: "core".into(), material: "Steel".into(), kind: solid, formulation: Formulation::default(), reference_point: None },
        )
        .unwrap();
        match refused {
            None => assert!(errors(&m).is_empty(), "{:#?}", errors(&m)),
            Some(what) => assert!(has(&m, what), "{what}: {:#?}", errors(&m)),
        }
    }
}

#[test]
fn whole_body_sets_resolve_beam3_and_axisymmetric_shell_meridians() {
    let errors = |m: &Model| -> Vec<String> { m.check().into_iter().filter(|d| d.severity == Severity::Error).map(|d| d.to_string()).collect() };

    // #1245: three-node Timoshenko beams tagged on a body's edge resolve through a whole-body set.
    let mut m = Model::default();
    for (label, xyz) in
        [(1, [1.0, 0.0, 0.0]), (2, [0.0, 1.0, 0.0]), (3, [0.8, 0.6, 0.0]), (4, [0.0, 1.0, 0.0]), (5, [-1.0, 0.0, 0.0]), (6, [-0.8, 0.6, 0.0])]
    {
        m.set_node(label, xyz).unwrap();
    }
    m.set_element(1, ElementKind::Beam3, vec![1, 2, 3]).unwrap();
    m.set_element(2, ElementKind::Beam3, vec![4, 5, 6]).unwrap();
    let rib = m.geometry_tag(&GeometryRef::new("Arch", Entity::Edge("rib".into())).unwrap()).unwrap();
    m.tag_element(1, rib).unwrap();
    m.tag_element(2, rib).unwrap();
    m.add_set("arch", Set::of_geometry(vec![GeometryRef::body("Arch").unwrap()])).unwrap();
    m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210e9, poisson: 0.3 }), ..Material::default() }).unwrap();
    m.add_section(
        "arch",
        Section {
            set: "arch".into(),
            material: "Steel".into(),
            kind: SectionKind::Beam { profile: BeamProfile::Pipe { radius: 0.02, thickness: 0.002 }, orientation: [0.0, 0.0, 1.0] },
            formulation: Formulation { beam_theory: BeamTheory::Timoshenko, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    m.add_step(Step::new("Load", Procedure::Static {}), None).unwrap();
    assert!(errors(&m).is_empty(), "{:#?}", errors(&m));
    let resolved = m.resolve_set("arch").unwrap();
    assert_eq!(resolved.elements, vec![1, 2]);
    assert_eq!(resolved.nodes, vec![1, 2, 3, 4, 5, 6]);
    assert!(resolved.edges.is_empty());

    // #1244: axisymmetric shell sections on beam2 meridians resolve through a whole-body set while
    // edge loads still resolve on the tagged element edges.
    let shell = SectionKind::AxisymmetricShell { thickness: 0.01 };
    let mut m = meridian(&[[2.0, 0.0], [2.0, 0.5], [2.0, 1.0]], shell);
    let wall = m.geometry_tag(&GeometryRef::new("Vessel", Entity::Edge("wall".into())).unwrap()).unwrap();
    for e in 1..=2 {
        m.tag_element(e, wall).unwrap();
        m.tag_element_edge(e, 1, wall).unwrap();
    }
    m.replace_set("all", Set::of_geometry(vec![GeometryRef::body("Vessel").unwrap()])).unwrap();
    m.replace_set("skin", Set::of_geometry(vec![GeometryRef::new("Vessel", Entity::Edge("wall".into())).unwrap()])).unwrap();
    assert!(errors(&m).is_empty(), "{:#?}", errors(&m));
    let body = m.resolve_set("all").unwrap();
    assert_eq!(body.elements, vec![1, 2]);
    assert_eq!(body.nodes, vec![1, 2, 3]);
    assert!(body.edges.is_empty());
    let r = m.resolve().unwrap();
    assert!(r.is_planar() && r.extent() == Some(Extent::Revolved));
    assert_eq!(r.planar_edges("skin"), vec![ElementEdge { element: 1, edge: 1 }, ElementEdge { element: 2, edge: 1 }]);
}

#[test]
fn body_sets_resolve_2d_and_1d_meshes_and_refuse_missing_bodies() {
    let errors = |m: &Model| -> Vec<String> { m.check().into_iter().filter(|d| d.severity == Severity::Error).map(|d| d.to_string()).collect() };

    // A 2D model whose section set names the body directly rather than its face.
    let mut m = plate(SectionKind::PlaneStress { thickness: 2.0 }, 0.0);
    m.replace_set("all", Set::of_geometry(vec![GeometryRef::body("Plate").unwrap()])).unwrap();
    assert!(errors(&m).is_empty(), "{:#?}", errors(&m));
    let all = m.resolve_set("all").unwrap();
    assert_eq!(all.elements, vec![1, 2]);
    assert_eq!(all.nodes, vec![1, 2, 3, 4, 5, 6]);
    assert!(all.faces.is_empty());
    assert!(all.edges.is_empty());
    let r = m.resolve().unwrap();
    assert!(r.is_planar());
    assert_eq!(r.sets["all"].elements, vec![1, 2]);

    // A body set still does not supply boundary edges to a pressure load.
    m.add_load("bad", Load::Pressure { set: "all".into(), magnitude: 1.0 }).unwrap();
    assert!(errors(&m).iter().any(|e| e.contains("load `bad`") && e.contains("no element faces")), "{:#?}", errors(&m));

    // Multi-face 2D body, a second 2D body, a 1D beam body, and tags that do not form a body.
    let mut m = Model::default();
    for (l, xyz) in [
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [0.0, 1.0, 0.0]),
        (4, [1.0, 1.0, 0.0]),
        (5, [2.0, 0.0, 0.0]),
        (6, [2.0, 1.0, 0.0]),
        (7, [5.0, 0.0, 0.0]),
        (8, [6.0, 0.0, 0.0]),
        (9, [5.0, 1.0, 0.0]),
        (10, [0.0, 0.0, 2.0]),
        (11, [1.0, 0.0, 2.0]),
    ] {
        m.set_node(l, xyz).unwrap();
    }
    m.set_element(1, ElementKind::Tri3, vec![1, 2, 3]).unwrap();
    m.set_element(2, ElementKind::Quad4, vec![2, 5, 6, 4]).unwrap();
    m.set_element(3, ElementKind::Tri3, vec![7, 8, 9]).unwrap();
    m.set_element(4, ElementKind::Beam2, vec![10, 11]).unwrap();
    let f1 = m.geometry_tag(&GeometryRef::face("ShellBody", "f1").unwrap()).unwrap();
    let f2 = m.geometry_tag(&GeometryRef::face("ShellBody", "f2").unwrap()).unwrap();
    let other = m.geometry_tag(&GeometryRef::face("OtherBody", "area").unwrap()).unwrap();
    let span = m.geometry_tag(&GeometryRef::new("Truss", Entity::Edge("span".into())).unwrap()).unwrap();
    let edge_only = m.geometry_tag(&GeometryRef::new("EdgeOnly", Entity::Edge("e".into())).unwrap()).unwrap();
    let vertex_only = m.geometry_tag(&GeometryRef::new("VertexOnly", Entity::Vertex("v".into())).unwrap()).unwrap();
    m.tag_element(1, f1).unwrap();
    m.tag_element(2, f2).unwrap();
    m.tag_element(3, other).unwrap();
    m.tag_element(4, span).unwrap();
    m.tag_element_edge(1, 1, edge_only).unwrap();
    m.tag_node(7, vertex_only).unwrap();

    m.add_set("shell", Set::of_geometry(vec![GeometryRef::body("ShellBody").unwrap()])).unwrap();
    m.add_set("other", Set::of_geometry(vec![GeometryRef::body("OtherBody").unwrap()])).unwrap();
    m.add_set("truss", Set::of_geometry(vec![GeometryRef::body("Truss").unwrap()])).unwrap();
    m.add_set("missing", Set::of_geometry(vec![GeometryRef::body("Missing").unwrap()])).unwrap();
    m.add_set("edge_only", Set::of_geometry(vec![GeometryRef::body("EdgeOnly").unwrap()])).unwrap();
    m.add_set("vertex_only", Set::of_geometry(vec![GeometryRef::body("VertexOnly").unwrap()])).unwrap();

    let shell = m.resolve_set("shell").unwrap();
    assert_eq!(shell.elements, vec![1, 2]);
    assert_eq!(shell.nodes, vec![1, 2, 3, 4, 5, 6]);
    assert_eq!(m.resolve_set("other").unwrap().elements, vec![3]);
    assert_eq!(m.resolve_set("truss").unwrap().elements, vec![4]);

    // A Shell section over a 2D body set passes model.check.
    m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
    m.add_section(
        "shell",
        Section {
            set: "shell".into(),
            material: "Steel".into(),
            kind: SectionKind::Shell { thickness: 0.01, offset: 0.0, points: 3 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    assert!(!errors(&m).iter().any(|e| e.contains("section `shell`") || e.contains("set `shell`")), "{:#?}", errors(&m));

    for (set, body) in [("missing", "Missing"), ("edge_only", "EdgeOnly"), ("vertex_only", "VertexOnly")] {
        let e = m.resolve_set(set).unwrap_err().to_string();
        assert!(e.contains(&format!("body {body} is not on the mesh")), "{set}: {e}");
        assert!(!e.contains("carries no geometry tags"), "{set}: {e}");
    }
    let diag: Vec<String> = m.check().into_iter().map(|d| d.to_string()).collect();
    assert!(diag.iter().any(|t| t.contains("set `missing`: body Missing is not on the mesh")), "{diag:#?}");
    assert!(diag.iter().any(|t| t.contains("set `missing`: resolves to nothing on the current mesh: the mesh has no body Missing")), "{diag:#?}");

    // Removing a face-backed 2D body leaves its Face tag interned while another body stays meshed;
    // the removed body must be reported as not on the mesh rather than falsely present.
    m.remove_body_mesh("OtherBody");
    assert!(!m.classification().has_set_tags(&GeometryRef::body("OtherBody").unwrap()));
    let e = m.resolve_set("other").unwrap_err().to_string();
    assert!(e.contains("body OtherBody is not on the mesh"), "{e}");
    let diag: Vec<String> = m.check().into_iter().map(|d| d.to_string()).collect();
    assert!(diag.iter().any(|t| t.contains("set `other`: body OtherBody is not on the mesh")), "{diag:#?}");
    assert!(diag.iter().any(|t| t.contains("set `other`: resolves to nothing on the current mesh: the mesh has no body OtherBody")), "{diag:#?}");

    // Clearing all geometry tags reports that the mesh carries no tags.
    m.clear_geometry_tags();
    let e = m.resolve_set("shell").unwrap_err().to_string();
    assert!(e.contains("body ShellBody is not on the mesh (the mesh carries no geometry tags)"), "{e}");
}

#[test]
fn body_sets_resolve_only_the_bodys_own_dimension_on_mixed_meshes() {
    let mut m = Model::default();
    for (l, xyz) in [
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [0.0, 1.0, 0.0]),
        (4, [0.0, 0.0, 1.0]),
        (5, [0.0, 0.0, 2.0]),
        (6, [1.0, 0.0, 2.0]),
        (7, [1.0, 1.0, 2.0]),
        (8, [0.0, 1.0, 2.0]),
        (9, [2.0, 0.0, 2.0]),
    ] {
        m.set_node(l, xyz).unwrap();
    }
    // Solid body with a Tet4 solid, plus a Tri3 shell on a face and a Beam2 on an edge.
    m.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
    m.set_element(2, ElementKind::Tri3, vec![1, 2, 3]).unwrap();
    m.set_element(3, ElementKind::Beam2, vec![1, 2]).unwrap();
    let solid_body = m.geometry_tag(&GeometryRef::body("MixedSolid").unwrap()).unwrap();
    let solid_face = m.geometry_tag(&GeometryRef::face("MixedSolid", "top").unwrap()).unwrap();
    let solid_edge = m.geometry_tag(&GeometryRef::new("MixedSolid", Entity::Edge("ridge".into())).unwrap()).unwrap();
    m.tag_element(1, solid_body).unwrap();
    m.tag_element_face(1, 1, solid_face).unwrap();
    m.tag_element(2, solid_face).unwrap();
    m.tag_element(3, solid_edge).unwrap();

    // 2D sheet body with a Quad4 on its face plus a Beam2 stiffener on an edge.
    m.set_element(4, ElementKind::Quad4, vec![5, 6, 7, 8]).unwrap();
    m.set_element(5, ElementKind::Beam2, vec![6, 9]).unwrap();
    let sheet_face = m.geometry_tag(&GeometryRef::face("MixedSheet", "area").unwrap()).unwrap();
    let sheet_edge = m.geometry_tag(&GeometryRef::new("MixedSheet", Entity::Edge("rim".into())).unwrap()).unwrap();
    m.tag_element(4, sheet_face).unwrap();
    m.tag_element(5, sheet_edge).unwrap();

    m.add_set("solid_body", Set::of_geometry(vec![GeometryRef::body("MixedSolid").unwrap()])).unwrap();
    m.add_set("solid_face", Set::of_geometry(vec![GeometryRef::face("MixedSolid", "top").unwrap()])).unwrap();
    m.add_set("solid_edge", Set::of_geometry(vec![GeometryRef::new("MixedSolid", Entity::Edge("ridge".into())).unwrap()])).unwrap();
    m.add_set("sheet_body", Set::of_geometry(vec![GeometryRef::body("MixedSheet").unwrap()])).unwrap();
    m.add_set("sheet_edge", Set::of_geometry(vec![GeometryRef::new("MixedSheet", Entity::Edge("rim".into())).unwrap()])).unwrap();

    let solid = m.resolve_set("solid_body").unwrap();
    assert_eq!(solid.elements, vec![1]);
    assert_eq!(solid.faces, vec![ElementFace { element: 1, face: 1 }]);
    assert_eq!(m.resolve_set("solid_face").unwrap().elements, vec![2]);
    assert_eq!(m.resolve_set("solid_edge").unwrap().elements, vec![3]);

    let sheet = m.resolve_set("sheet_body").unwrap();
    assert_eq!(sheet.elements, vec![4]);
    assert_eq!(sheet.nodes, vec![5, 6, 7, 8]);
    assert_eq!(m.resolve_set("sheet_edge").unwrap().elements, vec![5]);
}

fn expanding(reference_temperature: f64, expansion: Option<f64>) -> Option<Thermal> {
    let conductivity = Some(Directional::Isotropic(50.0));
    Some(Thermal { conductivity, expansion: expansion.map(Directional::Isotropic), reference_temperature, ..Thermal::default() })
}

/// The bar with a material of its own on each half, `Steel` on element 1 and `Own` on element 2.
fn of_two_materials(steel: Option<Thermal>, own: Option<Thermal>) -> Model {
    let mut m = defined();
    let mat = m.material("Steel").unwrap().clone();
    m.replace_material("Steel", Material { thermal: steel, ..mat.clone() }).unwrap();
    m.add_material("Own", Material { thermal: own, ..mat }).unwrap();
    m.remove_section("bar").unwrap();
    for (label, material) in [(1, "Steel"), (2, "Own")] {
        let name = format!("half{label}");
        m.add_set(&name, Set { elements: vec![label], ..Set::default() }).unwrap();
        let (kind, formulation) = (SectionKind::Solid {}, Formulation::default());
        m.add_section(&name, Section { set: name.clone(), material: material.into(), kind, formulation, reference_point: None }).unwrap();
    }
    m
}

/// A step that warms `set` to `value`.
fn warmed(m: &mut Model, set: &str, value: f64, procedure: Procedure) {
    m.add_load("warm", Load::Temperature { target: Target::Set(set.into()), value }).unwrap();
    let mut s = Step::new("Warm", procedure);
    s.boundary_conditions.insert("clamp".into());
    s.loads.insert("warm".into());
    m.add_step(s, None).unwrap();
}

/// A beam that hangs on nothing of the bar, of a material warmed from another temperature: beams take no thermal strain.
fn with_a_beam(m: &mut Model, thermal: Option<Thermal>) {
    for (label, x) in [(901, 0.0), (902, 1.0)] {
        m.set_node(label, [x, 50.0, 0.0]).unwrap();
    }
    m.set_element(900, ElementKind::Beam2, vec![901, 902]).unwrap();
    m.add_set("beam", Set { elements: vec![900], ..Set::default() }).unwrap();
    let mat = m.material("Steel").unwrap().clone();
    m.add_material("Beam", Material { thermal, ..mat }).unwrap();
    let kind = SectionKind::Beam { profile: BeamProfile::Circle { radius: 0.01 }, orientation: [0.0, 0.0, 1.0] };
    let section = Section { set: "beam".into(), material: "Beam".into(), kind, formulation: Formulation::default(), reference_point: None };
    m.add_section("beam", section).unwrap();
}

/// A model warmed from the 0 °C that a reference temperature left out means is told so, with every such material; not
/// one with a temperature of its own, 0 °C included, without expansion, or in a step that heeds no temperatures.
#[test]
fn a_reference_temperature_left_out_is_named() {
    let alpha = Some(1.2e-5);
    let zero = Thermal::default().reference_temperature;
    let left = |t: Option<Thermal>| t.map(|t| Thermal { reference_left_out: true, ..t });
    let said = |m: &Model| m.check().iter().map(ToString::to_string).filter(|t| t.contains("no reference temperature was given")).collect::<Vec<_>>();
    let of = |thermal: Option<Thermal>, procedure: Procedure| {
        let mut m = of_two_materials(thermal, thermal);
        warmed(&mut m, "all", 373.15, procedure);
        m
    };
    let one = said(&of(left(expanding(zero, alpha)), Procedure::Static {}));
    assert!(one.len() == 1 && one[0].starts_with("warning: materials: `Own`, `Steel`: no reference") && one[0].contains("built at 20 °C"), "{one:?}");
    let mut fahrenheit = of(left(expanding(zero, alpha)), Procedure::Static {});
    fahrenheit.set_display_units(Some(DisplaySystem::from_label("in-lbf-s-psi").unwrap()));
    let shown = said(&fahrenheit);
    assert!(shown[0].contains("32 °F") && shown[0].contains("68 °F") && !shown[0].contains("°C"), "{shown:?}");
    let frequency = Procedure::Frequency { modes: 2, min_hz: None, max_hz: None };
    for (thermal, procedure) in [
        (expanding(zero, alpha), Procedure::Static {}),
        (expanding(293.15, alpha), Procedure::Static {}),
        (left(expanding(zero, None)), Procedure::Static {}),
        (left(expanding(zero, alpha)), frequency),
    ] {
        assert_eq!(said(&of(thermal, procedure)), Vec::<String>::new());
    }
    // A beam takes no thermal strain, so what it leaves out is nothing to ask about.
    let mut m = of(expanding(293.15, alpha), Procedure::Static {});
    with_a_beam(&mut m, left(expanding(zero, alpha)));
    assert_eq!(said(&m), Vec::<String>::new());
}

/// NAFEMS T3: the end of a bar is held at 100 sin(πt / 40) °C. Typed as 100 °C times a sine it is
/// −53.8 °C after 32 s, not 58.8 °C, because the factor acts on 373.15 K: said with both numbers.
/// Silent when temperatures are typed in kelvin, when the factor stays 1, and in steady steps.
#[test]
fn a_temperature_that_follows_an_amplitude_is_said_to_scale_in_kelvin() {
    let said = |amplitude: Amplitude, end: f64, units: Option<&str>| {
        let mut m = defined();
        m.add_amplitude("curve", amplitude).unwrap();
        m.add_boundary_condition("hot", BoundaryCondition::Temperature { target: Target::Set("all".into()), value: 373.15 }).unwrap();
        m.set_boundary_condition_amplitude("hot", Some("curve")).unwrap();
        let transient = Transient { end_time: end, increment: 0.5, theta: 1.0, initial_temperature: 273.15, initial_left_out: false };
        let mut s = Step::new("Heat", Procedure::HeatTransfer { transient: Some(transient) });
        s.boundary_conditions.insert("hot".into());
        m.add_step(s, None).unwrap();
        if let Some(unit) = units {
            let shown = DisplaySystem::default().with_override(units::Quantity::Temperature, unit).unwrap();
            m.set_display_units(Some(shown));
        }
        m.check().iter().map(ToString::to_string).filter(|t| t.contains("in kelvin, not in the unit")).collect::<Vec<_>>()
    };
    let sine =
        || Amplitude::Periodic { frequency: std::f64::consts::PI / 40.0, start_time: 0.0, a0: 0.0, terms: vec![PeriodicTerm { a: 0.0, b: 1.0 }] };
    let one = said(sine(), 32.0, Some("°C"));
    assert!(one.len() == 1 && one[0].contains("boundary condition `hot`") && one[0].contains("amplitude `curve`"), "{one:?}");
    assert!(one[0].contains("100 °C times 0.039") && one[0].contains("is -258."), "{one:?}");
    assert_eq!(said(sine(), 32.0, Some("K")), Vec::<String>::new());
    let held = Amplitude::SmoothStep { start_time: 0.0, start_value: 1.0, end_time: 1.0, end_value: 1.0 };
    assert_eq!(said(held, 32.0, Some("°C")), Vec::<String>::new());
}

/// Two materials with different stress-free temperatures strain against each other at any one
/// temperature: named, in the display unit, once temperatures strain the model; not when they
/// agree, when only one of them expands, when the step heeds no temperatures, or when every node
/// starts at a given temperature in a step that takes it.
#[test]
fn different_reference_temperatures_are_named() {
    #[derive(Clone, Copy, PartialEq)]
    enum Start {
        No,
        Part,
        All,
    }
    // The second material's reference temperature and expansion, the step the warm load acts in, and
    // the nodes that start at 20 °C.
    let named = |reference: f64, expansion: Option<f64>, step: Option<Procedure>, start: Start| {
        let mut m = of_two_materials(expanding(293.15, Some(1.2e-5)), expanding(reference, expansion));
        // A beam that no field reaches and no temperature strains stands beside it all.
        with_a_beam(&mut m, expanding(400.0, Some(1.2e-5)));
        if let Some(procedure) = step {
            warmed(&mut m, "all", 293.15, procedure);
        }
        if start != Start::No {
            let bar = m.nodes().keys().copied().filter(|n| *n < 900);
            let values = bar.take(if start == Start::All { usize::MAX } else { 4 }).map(|n| (n, 293.15)).collect();
            m.set_initial_field("start", InitialField::Temperature { values, source: String::new() }).unwrap();
        }
        m.check().iter().map(ToString::to_string).filter(|t| t.contains("reference temperatures")).collect::<Vec<_>>()
    };
    let (alpha, still) = (Some(1.2e-5), Procedure::Static {});
    let nonlinear = Procedure::NonlinearStatic(NonlinearStatic::default());
    let one = named(273.15, alpha, Some(still.clone()), Start::No);
    assert_eq!(one.len(), 1, "{one:?}");
    assert!(one[0].starts_with("warning: materials: `Own` (0 °C) and `Steel` (20 °C) have different"), "{one:?}");
    // A field on some of the nodes, or in a step that leaves it out, takes nobody's place.
    assert_eq!(named(273.15, alpha, Some(still.clone()), Start::Part), one);
    assert_eq!(named(273.15, alpha, Some(nonlinear), Start::All), one);
    // What the step warms counts: the far end alone is one material, and a nonlinear step that
    // conducts heat warms the whole without a temperature load.
    let differing = |edit: &dyn Fn(&mut Model)| {
        let mut m = of_two_materials(expanding(293.15, alpha), expanding(273.15, alpha));
        edit(&mut m);
        m.check().iter().filter(|d| d.message.contains("reference temperatures")).count()
    };
    let warm = |set: &'static str| {
        move |m: &mut Model| {
            m.add_load("warm", Load::Temperature { target: Target::Set(set.into()), value: 293.15 }).unwrap();
            m.set_load_active("Bend", "warm", true).unwrap();
        }
    };
    assert_eq!((differing(&warm("all")), differing(&warm("end"))), (1, 0));
    let conducting = |m: &mut Model| {
        m.add_boundary_condition("hot", BoundaryCondition::Temperature { target: Target::Set("end".into()), value: 293.15 }).unwrap();
        let mut s = Step::new("Heat", Procedure::NonlinearStatic(NonlinearStatic::default()));
        s.boundary_conditions.extend(["clamp".to_string(), "hot".to_string()]);
        m.add_step(s, None).unwrap();
    };
    assert_eq!(differing(&conducting), 1);
    // A solid that does not expand strains nothing: it needs no starting temperature for the
    // start of the two that do to stand in for their references.
    let beside_an_inert_solid = |start: bool| {
        let mut m = of_two_materials(expanding(293.15, alpha), expanding(273.15, alpha));
        let first = m.element(1).unwrap().clone();
        let mut nodes = Vec::new();
        for (k, n) in first.nodes.iter().enumerate() {
            let x = m.node(*n).unwrap().xyz;
            let label = 800 + k as u32;
            m.set_node(label, [x[0], x[1] + 100.0, x[2]]).unwrap();
            nodes.push(label);
        }
        m.set_element(700, first.kind, nodes).unwrap();
        m.add_set("inert", Set { elements: vec![700], ..Set::default() }).unwrap();
        let mat = m.material("Steel").unwrap().clone();
        m.add_material("Inert", Material { thermal: expanding(400.0, None), ..mat }).unwrap();
        let (kind, formulation) = (SectionKind::Solid {}, Formulation::default());
        m.add_section("inert", Section { set: "inert".into(), material: "Inert".into(), kind, formulation, reference_point: None }).unwrap();
        warmed(&mut m, "all", 293.15, Procedure::Static {});
        if start {
            let bar = m.nodes().keys().copied().filter(|n| *n < 700);
            let values = bar.map(|n| (n, 293.15)).collect();
            m.set_initial_field("start", InitialField::Temperature { values, source: String::new() }).unwrap();
        }
        m.check().iter().filter(|d| d.message.contains("reference temperatures")).count()
    };
    assert_eq!((beside_an_inert_solid(false), beside_an_inert_solid(true)), (1, 0));
    let frequency = Procedure::Frequency { modes: 2, min_hz: None, max_hz: None };
    for (reference, expansion, step, start) in [
        (293.15, alpha, Some(still.clone()), Start::No),
        (273.15, None, Some(still.clone()), Start::No),
        (273.15, Some(0.0), Some(still.clone()), Start::No),
        (273.15, alpha, None, Start::No),
        (273.15, alpha, Some(frequency), Start::No),
        (273.15, alpha, Some(still), Start::All),
    ] {
        assert_eq!(named(reference, expansion, step.clone(), start), Vec::<String>::new(), "{reference} {expansion:?} {step:?}");
    }
}

/// An implicit dynamic step: it needs mass, warns when nothing loads or moves the model, refuses
/// a prescribed motion (its boundary conditions hold at zero), keeps the sets it names from being
/// deleted and follows them when they are renamed.
#[test]
fn an_implicit_dynamic_step_is_checked() {
    use fieldcraft_model::steps::{Damping, ImplicitDynamic};
    let text = |m: &Model| -> Vec<String> { m.check().iter().map(ToString::to_string).collect() };
    let mut m = defined();
    m.remove_step("Modes").unwrap();
    m.add_set("watch", Set::of_geometry(vec![GeometryRef::face("Bar", "right").unwrap()])).unwrap();
    let mut d = ImplicitDynamic::new(1e-3, 1e-5);
    d.history_nodes = Some("watch".into());
    d.damping = Damping::rayleigh(2.0, 1e-6);
    let mut s = Step::new("Shake", Procedure::ImplicitDynamic(d));
    s.boundary_conditions.insert("clamp".into());
    m.add_step(s, None).unwrap();
    let t = text(&m);
    assert!(t.iter().any(|t| t == "warning: step `Shake`: nothing loads or moves the model in this step"), "{t:#?}");
    assert!(!t.iter().any(|t| t.starts_with("error")), "{t:#?}");
    m.set_load_active("Shake", "push", true).unwrap();
    assert!(!text(&m).iter().any(|t| t.contains("step `Shake`")), "{:#?}", text(&m));

    // Mass: a material without density is named with the step that needs it.
    let mut steel = m.material("Steel").cloned().unwrap();
    steel.density = None;
    m.replace_material("Steel", steel).unwrap();
    assert!(text(&m).iter().any(|t| t == "error: material `Steel`: has no density, and step `Shake` is implicit dynamic"), "{:#?}", text(&m));
    m.replace_material("Steel", defined().material("Steel").cloned().unwrap()).unwrap();

    // A prescribed motion is refused; a held degree of freedom is not.
    m.add_boundary_condition(
        "lift",
        BoundaryCondition::Displacement { target: Target::Set("root".into()), values: [None, None, Some(1e-3), None, None, None] },
    )
    .unwrap();
    m.set_boundary_condition_active("Shake", "lift", true).unwrap();
    assert!(
        text(&m).iter().any(|t| t.starts_with("error: step `Shake`: an implicit dynamic step holds its boundary conditions at zero")),
        "{:#?}",
        text(&m)
    );
    assert!(m.resolve().is_err());
    m.set_boundary_condition_active("Shake", "lift", false).unwrap();
    assert!(m.resolve().is_ok());

    // Its history set is in use, and renaming it follows into the step.
    assert!(m.remove_set("watch").is_err());
    m.rename(rename::Kind::Set, "watch", "face").unwrap();
    let Some(Procedure::ImplicitDynamic(d)) = m.step("Shake").map(|s| &s.procedure) else { panic!("step") };
    assert_eq!(d.history_nodes.as_deref(), Some("face"));
}

#[test]
fn a_current_density_needs_elements_and_a_magnetic_potential_drives_the_field() {
    // A current density on a node-only set has nothing to carry it; a magnetic potential alone is a drive, so no
    // "field is zero" warning.
    let mut m = Model::default();
    for (label, xyz) in [(1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]), (3, [0.0, 1.0, 0.0])] {
        m.set_node(label, xyz).unwrap();
    }
    m.set_element(1, ElementKind::Tri3, vec![1, 2, 3]).unwrap();
    m.add_set("nodes", Set { nodes: vec![1, 2], ..Set::default() }).unwrap();
    m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    m.add_material(
        "Air",
        Material {
            electromagnetic: Some(Electromagnetic { permittivity: 1.0, permeability: 1.0, magnetization: [0.0, 0.0] }),
            ..Material::default()
        },
    )
    .unwrap();
    m.add_section(
        "air",
        Section {
            set: "all".into(),
            material: "Air".into(),
            kind: SectionKind::PlaneStrain { thickness: 1.0 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_load("j", Load::CurrentDensity { set: "nodes".into(), density: 1.0 }).unwrap();
    m.add_set("fixed", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_boundary_condition("a", BoundaryCondition::MagneticPotential { target: Target::Set("fixed".into()), value: 1.0 }).unwrap();
    let mut step = Step::new("Magnetic", Procedure::Magnetostatic {});
    step.loads.insert("j".into());
    step.boundary_conditions.insert("a".into());
    m.add_step(step, None).unwrap();
    let text: Vec<String> = m.check().iter().map(ToString::to_string).collect();
    assert!(text.iter().any(|t| t.contains("has no elements to carry the current")), "{text:?}");
    assert!(text.iter().all(|t| !t.contains("field is zero")), "{text:?}");
}

/// A set of mesh labels whose mesh a remesh replaced is stale: the check refuses it while a
/// definition uses it (its labels may name other elements now), warns otherwise, and defining it
/// again clears it (#1599).
#[test]
fn a_set_of_labels_from_a_replaced_mesh_is_refused_while_used() {
    let mut m = defined();
    m.add_set("by-label", Set { faces: vec![ElementFace { element: 2, face: 4 }], ..Set::default() }).unwrap();
    m.add_set("spare", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_load("labelled", Load::Pressure { set: "by-label".into(), magnitude: 1.0 }).unwrap();
    assert!(m.check().iter().all(|d| d.severity != Severity::Error), "{:?}", m.check());
    m.mark_sets_stale(&["by-label".to_string(), "spare".to_string(), "nope".to_string()], "a remesh replaced the mesh they were on");
    let found = m.check();
    let of = |name: &str| found.iter().find(|d| d.subject == format!("set `{name}`") && d.message.contains("remesh")).cloned();
    let used = of("by-label").unwrap();
    assert_eq!(used.severity, Severity::Error);
    assert!(used.message.contains("1 element faces by label"), "{}", used.message);
    assert_eq!(of("spare").map(|d| d.severity), Some(Severity::Warning));
    // It stays stale through a save; defining it again clears it.
    let back: Model = serde_json::from_str(&serde_json::to_string(&m).unwrap()).unwrap();
    assert!(back.set("by-label").is_some_and(|s| s.stale.is_some()));
    m.replace_set("by-label", Set::of_geometry(vec![GeometryRef::face("Bar", "right").unwrap()])).unwrap();
    assert!(of_set_is_clean(&m, "by-label"));
}

fn of_set_is_clean(m: &Model, name: &str) -> bool {
    m.check().iter().all(|d| d.subject != format!("set `{name}`"))
}
