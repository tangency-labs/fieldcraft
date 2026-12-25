//! Trusses (rod3), point masses, rotary inertia, springs and dashpots in every deck format:
//! what each writes, and what each reports as unsupported.

mod common;

use common::{abaqus, lsdyna, nastran};
use fieldcraft_decks::Error;
use fieldcraft_model::{
    BoundaryCondition, Direction, Elastic, ElementKind, Formulation, Mass, Material, Model, PointMass, Procedure, ReferencePoint, Section,
    SectionKind, Set, Spring, Step, Target,
};

/// A rod2 (or rod3) bar from node 1 to node 2 and a rod2 on to node 4, a reference point beyond
/// it; a motor mass at the tip, a hub with inertia on the point, a spring to the ground across
/// the tip, a spring along the line from the tip to the hub, a dashpot to the ground.
fn model(rod3: bool) -> Model {
    let mut m = Model::default();
    for (l, x) in [(1, 0.0), (2, 1000.0), (3, 500.0), (4, 2000.0)] {
        m.set_node(l, [x, 0.0, 0.0]).unwrap();
    }
    if rod3 {
        m.set_element(1, ElementKind::Rod3, vec![1, 2, 3]).unwrap();
    } else {
        m.set_element(1, ElementKind::Rod2, vec![1, 2]).unwrap();
    }
    m.set_element(2, ElementKind::Rod2, vec![2, 4]).unwrap();
    m.add_set("bars", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
    m.add_set("base", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_set("tip", Set { nodes: vec![4], ..Set::default() }).unwrap();
    m.add_material(
        "Steel",
        Material { elastic: Some(Elastic::Isotropic { young: 210_000.0, poisson: 0.3 }), density: Some(7.85e-9), ..Material::default() },
    )
    .unwrap();
    m.add_section(
        "bars",
        Section {
            set: "bars".into(),
            material: "Steel".into(),
            kind: SectionKind::Rod { area: 20.0 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_reference_point("Hub", ReferencePoint { xyz: [2500.0, 0.0, 0.0], label: 0 }).unwrap();
    let tip = Target::Set("tip".into());
    let hub = Target::ReferencePoint("Hub".into());
    m.add_mass("motor", PointMass { target: tip.clone(), mass: Some(Mass::Isotropic(0.002)), inertia: None }).unwrap();
    m.add_mass("hub", PointMass { target: hub.clone(), mass: Some(Mass::Isotropic(0.01)), inertia: Some([1.0, 2.0, 3.0, 0.1, 0.0, 0.0]) }).unwrap();
    m.add_spring("mount", Spring::Spring { first: tip.clone(), second: None, direction: Direction::Dof(2), stiffness: 50.0 }).unwrap();
    m.add_spring("link", Spring::Spring { first: tip.clone(), second: Some(hub), direction: Direction::Line, stiffness: 1000.0 }).unwrap();
    m.add_spring("damper", Spring::Dashpot { first: tip, second: None, direction: Direction::Vector([0.0, 0.0, -2.0]), coefficient: 0.5 }).unwrap();
    m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    let mut step = Step::new("Modes", Procedure::Frequency { modes: 3, min_hz: None, max_hz: None });
    step.boundary_conditions.insert("fix".into());
    m.add_step(step, None).unwrap();
    m
}

fn unsupported(e: std::result::Result<impl std::fmt::Debug, Error>) -> String {
    match e {
        Err(Error::Unsupported { what, .. }) => what,
        other => panic!("expected unsupported, got {other:?}"),
    }
}

#[test]
fn abaqus_writes_every_discrete_element_and_rod3() {
    let deck = abaqus::write(&model(true)).unwrap();
    for expected in [
        "*ELEMENT, TYPE=T3D3\n1, 1, 3, 2\n",
        "*ELEMENT, TYPE=MASS, ELSET=hub-mass\n3, 99999999\n",
        "*ELEMENT, TYPE=MASS, ELSET=motor-mass\n4, 4\n",
        "*ELEMENT, TYPE=ROTARYI, ELSET=hub-inertia\n5, 99999999\n",
        "*ELEMENT, TYPE=DASHPOT1, ELSET=damper-dashpot\n6, 4\n",
        "*ELEMENT, TYPE=SPRINGA, ELSET=link-spring\n7, 4, 99999999\n",
        "*ELEMENT, TYPE=SPRING1, ELSET=mount-spring\n8, 4\n",
        "*MASS, ELSET=hub-mass\n0.01\n",
        "*ROTARY INERTIA, ELSET=hub-inertia\n1.0, 2.0, 3.0, 0.1, 0.0, 0.0\n",
        "*DASHPOT, ELSET=damper-dashpot\n3\n0.5\n",
        "*SPRING, ELSET=link-spring\n,\n1000.0\n",
        "*SPRING, ELSET=mount-spring\n2\n50.0\n",
    ] {
        assert!(deck.contains(expected), "{expected}\n{deck}");
    }
    // An element set name that a model set already has is made unique.
    let mut m = model(false);
    m.add_set("motor-mass", Set { nodes: vec![4], ..Set::default() }).unwrap();
    assert!(abaqus::write(&m).unwrap().contains("ELSET=motor-mass-2\n"));
    // Skew directions and masses per direction need orientations.
    let mut m = model(false);
    m.replace_spring(
        "mount",
        Spring::Spring { first: Target::Set("tip".into()), second: None, direction: Direction::Vector([0.0, 1.0, 1.0]), stiffness: 1.0 },
    )
    .unwrap();
    m.replace_mass("motor", PointMass { target: Target::Set("tip".into()), mass: Some(Mass::Directional([1.0, 2.0, 3.0])), inertia: None }).unwrap();
    let what = unsupported(abaqus::write(&m));
    assert!(what.contains("spring `mount`") && what.contains("point mass `motor`"), "{what}");
}

/// Abaqus lists a three-node truss end, middle, end; the model end, end, middle. Written and read
/// back, rod3 keeps its nodes in the model's order.
#[test]
fn abaqus_three_node_trusses_round_trip_in_abaqus_order() {
    // The model's bar alone (the reader takes no point masses, springs or dashpots).
    let mut m = Model::default();
    for (l, x) in [(1, 0.0), (2, 1000.0), (3, 500.0)] {
        m.set_node(l, [x, 0.0, 0.0]).unwrap();
    }
    m.set_element(1, ElementKind::Rod3, vec![1, 2, 3]).unwrap();
    m.add_set("bar", Set { elements: vec![1], ..Set::default() }).unwrap();
    m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210_000.0, poisson: 0.3 }), ..Material::default() }).unwrap();
    let kind = SectionKind::Rod { area: 20.0 };
    m.add_section("bar", Section { set: "bar".into(), material: "Steel".into(), kind, formulation: Formulation::default(), reference_point: None })
        .unwrap();
    m.add_step(Step::new("Load", Procedure::Static {}), None).unwrap();
    let deck = abaqus::write(&m).unwrap();
    assert!(deck.contains("*ELEMENT, TYPE=T3D3\n1, 1, 3, 2\n"), "{deck}");
    let read = abaqus::read_in(&deck, fieldcraft_model::units::Preset::MmTonneS).unwrap();
    let rod = read.model.element(1).unwrap();
    assert_eq!((rod.kind, rod.nodes.clone()), (ElementKind::Rod3, vec![1, 2, 3]));
    // Node 3 is the one midway between the ends.
    let x = |n: u32| read.model.node(n).unwrap().xyz[0];
    assert!((x(3) - 0.5 * (x(1) + x(2))).abs() < 1e-12 * x(2).abs(), "{} {} {}", x(1), x(2), x(3));
}

#[test]
fn nastran_writes_conm1_celas2_cdamp2() {
    let deck = nastran::write(&model(false)).unwrap();
    eprintln!("{deck}");
    for expected in ["CONM1*", "CELAS2*", "CDAMP2*", "$ point mass hub", "$ spring link", "$ dashpot damper"] {
        assert!(deck.contains(expected), "{expected}\n{deck}");
    }
    // The hub's 6 × 6 mass matrix: mass on the translations, the inertia tensor on the rotations.
    let conm1: Vec<&str> = deck.lines().skip_while(|l| !l.starts_with("CONM1*")).take(6).collect();
    let fields: Vec<f64> = conm1
        .iter()
        .flat_map(|l| l.get(8..).unwrap_or("").as_bytes().chunks(16).map(|c| std::str::from_utf8(c).unwrap().trim().to_string()))
        .filter(|t| !t.is_empty())
        .filter_map(|t| t.parse().ok())
        .collect();
    assert_eq!(fields.first().copied(), Some(3.0), "element id after the mesh's: {conm1:?}");
    assert!(
        fields.ends_with(&[0.01, 0.0, 0.01, 0.0, 0.0, 0.01, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.1, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.0]),
        "{fields:?}"
    );
    // The line spring runs along X: component 1 at both grids; the dashpot along −Z: component 3.
    let link = deck.lines().skip_while(|l| !l.contains("spring link")).nth(1).unwrap().to_string();
    assert!(link.starts_with("CELAS2*") && link.contains("1000.") && link.ends_with("4               1"), "{link}");
    let rest = deck.lines().skip_while(|l| !l.contains("spring link")).nth(2).unwrap().to_string();
    assert!(rest.contains("99999999") && rest.trim_end().ends_with('1'), "{rest}");
    let what = unsupported(nastran::write(&model(true)));
    assert!(what.contains("rod3"), "{what}");
    let mut m = model(false);
    m.replace_spring(
        "link",
        Spring::Spring { first: Target::Set("tip".into()), second: None, direction: Direction::Vector([1.0, 1.0, 0.0]), stiffness: 1.0 },
    )
    .unwrap();
    assert!(unsupported(nastran::write(&m)).contains("spring `link`"));
}

#[test]
fn lsdyna_writes_masses_inertia_and_discrete_springs() {
    let deck = lsdyna::write(&model(false)).unwrap().text;
    eprintln!("{deck}");
    for expected in [
        "*ELEMENT_MASS",
        "*ELEMENT_INERTIA",
        "*MAT_SPRING_ELASTIC_TITLE\nlink\n",
        "*MAT_DAMPER_VISCOUS_TITLE\ndamper\n",
        "*SECTION_DISCRETE",
        "*DEFINE_SD_ORIENTATION",
        "*ELEMENT_DISCRETE",
        "*BOUNDARY_SPC_NODE",
    ] {
        assert!(deck.contains(expected), "{expected}\n{deck}");
    }
    // Two grounded links (damper, mount) get two ground nodes after the mesh's (5, 6); the
    // line spring has no orientation vector (vid 0, along its nodes).
    let discrete: Vec<Vec<i64>> = deck
        .lines()
        .skip_while(|l| *l != "*ELEMENT_DISCRETE")
        .skip(1)
        .take_while(|l| !l.starts_with('*'))
        .filter(|l| !l.starts_with('$'))
        .map(|l| l.split_whitespace().map(|f| f.parse().unwrap()).collect())
        .collect();
    assert_eq!(discrete.len(), 3);
    assert_eq!(discrete[0][2..4], [4, 5], "damper to its ground node");
    assert_eq!(discrete[1][2..4], [4, 99_999_999], "link to the hub");
    assert_eq!(discrete[1].get(4).copied().unwrap_or(0), 0, "along the line");
    assert_eq!(discrete[2][2..4], [4, 6], "mount to its ground node");
    assert!(unsupported(lsdyna::write(&model(true))).contains("rod3"));
    let mut m = model(false);
    m.replace_mass("motor", PointMass { target: Target::Set("tip".into()), mass: Some(Mass::Directional([1.0, 2.0, 3.0])), inertia: None }).unwrap();
    assert!(unsupported(lsdyna::write(&m)).contains("point mass `motor`"));
}

#[test]
fn decks_handle_connectors_honestly() {
    use fieldcraft_model::{Connector, ConnectorKind};

    let mut m = Model::default();
    m.add_reference_point("A", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    m.add_reference_point("B", ReferencePoint { xyz: [100.0, 0.0, 0.0], label: 2 }).unwrap();
    m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::ReferencePoint("A".into()) }).unwrap();
    m.add_connector(
        "bush",
        Connector {
            kind: ConnectorKind::Bushing,
            first: Target::ReferencePoint("A".into()),
            second: Some(Target::ReferencePoint("B".into())),
            axis: Some([0.0, 1.0, 0.0]),
            axis2: None,
            stiffness: Some([100.0, 200.0, 300.0, 10.0, 20.0, 30.0]),
            stiffness_matrix: None,
            damping: Some([1.0, 2.0, 3.0, 0.1, 0.2, 0.3]),
            stops: Vec::new(),
        },
    )
    .unwrap();
    let mut step = Step::new("Modes", Procedure::Static {});
    step.boundary_conditions.insert("fix".into());
    m.add_step(step, None).unwrap();

    // Separated endpoints: the model check refuses the bushing before any deck is written.
    fn refused(e: std::result::Result<impl std::fmt::Debug, Error>) -> bool {
        match e {
            Err(Error::Model(e)) => e.to_string().contains("coincident endpoints"),
            other => panic!("expected the model check to refuse, got {other:?}"),
        }
    }
    assert!(refused(abaqus::write(&m)));
    assert!(refused(nastran::write(&m)));
    assert!(refused(lsdyna::write(&m)));

    // Coincident endpoints + identity frame: Abaqus exports BUSHING with mandatory *ORIENTATION;
    // Nastran emits CORD2R/PBUSH/CBUSH with blank field 2 before `"B"` on the damping continuation.
    let mut mc = Model::default();
    mc.add_reference_point("A", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    mc.add_reference_point("B", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 2 }).unwrap();
    mc.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::ReferencePoint("A".into()) }).unwrap();
    mc.add_connector(
        "bush_id",
        Connector {
            kind: ConnectorKind::Bushing,
            first: Target::ReferencePoint("A".into()),
            second: Some(Target::ReferencePoint("B".into())),
            axis: None,
            axis2: None,
            stiffness: Some([100.0, 200.0, 300.0, 10.0, 20.0, 30.0]),
            stiffness_matrix: None,
            damping: Some([1.0, 2.0, 3.0, 0.1, 0.2, 0.3]),
            stops: Vec::new(),
        },
    )
    .unwrap();
    let mut step = Step::new("Modes", Procedure::Static {});
    step.boundary_conditions.insert("fix".into());
    mc.add_step(step, None).unwrap();
    let abq_id = abaqus::write(&mc).unwrap();
    for expected in [
        "*ELEMENT, TYPE=CONN3D2, ELSET=bush_id-conn",
        "*ORIENTATION, NAME=bush_id-ori, SYSTEM=RECTANGULAR\n1.0, 0.0, 0.0, 0.0, 1.0, 0.0",
        "*CONNECTOR SECTION, ELSET=bush_id-conn, BEHAVIOR=bush_id-beh",
        "BUSHING",
        "bush_id-ori,",
        "*CONNECTOR BEHAVIOR, NAME=bush_id-beh",
        "*CONNECTOR ELASTICITY, COMPONENT=1",
        "*CONNECTOR DAMPING, COMPONENT=6",
    ] {
        assert!(abq_id.contains(expected), "{expected}\n{abq_id}");
    }
    let nas_c = nastran::write(&mc).unwrap();
    assert!(nas_c.contains("CBUSH"), "{nas_c}");
    let pbush: Vec<&str> = nas_c.lines().skip_while(|l| !l.starts_with("PBUSH*")).take(4).collect();
    assert_eq!(pbush.len(), 4, "{pbush:?}");
    assert!(pbush[2].get(8..24).is_some_and(|s| s.trim().is_empty()), "expected blank before B: {:?}", pbush[2]);
    assert_eq!(pbush[2].get(24..40).map(str::trim), Some("B"), "{:?}", pbush[2]);

    // Grounded translational-only bushing on a standalone reference point leaves 3 unconstrained
    // rotational modes in Abaqus `BUSHING`, so Abaqus rejects it cleanly while Nastran emits CBUSH.
    // With full rotational stiffness, both Abaqus (`BUSHING`) and Nastran (`CBUSH`) accept it.
    mc.replace_connector(
        "bush_id",
        Connector {
            kind: ConnectorKind::Bushing,
            first: Target::ReferencePoint("B".into()),
            second: None,
            axis: None,
            axis2: None,
            stiffness: Some([100.0, 100.0, 100.0, 0.0, 0.0, 0.0]),
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    assert!(unsupported(abaqus::write(&mc)).contains("BUSHING"));
    assert!(nastran::write(&mc).unwrap().contains("CBUSH"));
    mc.replace_connector(
        "bush_id",
        Connector {
            kind: ConnectorKind::Bushing,
            first: Target::ReferencePoint("B".into()),
            second: None,
            axis: None,
            axis2: None,
            stiffness: Some([100.0, 200.0, 300.0, 10.0, 20.0, 30.0]),
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    assert!(abaqus::write(&mc).unwrap().contains("BUSHING"));
    assert!(nastran::write(&mc).unwrap().contains("CBUSH"));

    // Translational-only bushing on a solid-only node without rotations is rejected cleanly by Abaqus.
    let mut ms = Model::default();
    ms.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    ms.set_node(2, [1.0, 0.0, 0.0]).unwrap();
    ms.set_node(3, [0.0, 1.0, 0.0]).unwrap();
    ms.set_node(4, [0.0, 0.0, 1.0]).unwrap();
    ms.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
    ms.add_set("sol", Set { elements: vec![1], ..Set::default() }).unwrap();
    ms.add_set("n1", Set { nodes: vec![1], ..Set::default() }).unwrap();
    ms.add_set("fix_n", Set { nodes: vec![2, 3, 4], ..Set::default() }).unwrap();
    ms.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210_000.0, poisson: 0.3 }), ..Material::default() }).unwrap();
    ms.add_section(
        "solid",
        Section {
            set: "sol".into(),
            material: "Steel".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    ms.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("fix_n".into()) }).unwrap();
    ms.add_connector("solid_bush", Connector::bushing(Target::Set("n1".into()), None, [100.0, 0.0, 0.0, 0.0, 0.0, 0.0], None)).unwrap();
    let mut ss = Step::new("Static", Procedure::Static {});
    ss.boundary_conditions.insert("fix".into());
    ms.add_step(ss, None).unwrap();
    assert!(unsupported(abaqus::write(&ms)).contains("BUSHING"));

    // Hinge works in Abaqus and returns explicit Unsupported in Nastran.
    m.replace_connector(
        "bush",
        Connector {
            kind: ConnectorKind::Hinge,
            first: Target::ReferencePoint("A".into()),
            second: Some(Target::ReferencePoint("B".into())),
            axis: Some([0.0, 0.0, 1.0]),
            axis2: None,
            stiffness: None,
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    let abq_hinge = abaqus::write(&m).unwrap();
    assert!(abq_hinge.contains("HINGE"), "{abq_hinge}");
    assert!(unsupported(nastran::write(&m)).contains("hinge"));

    // Slider maps to TRANSLATOR (not SLIDER) with orientation.
    m.replace_connector(
        "bush",
        Connector {
            kind: ConnectorKind::Slider,
            first: Target::ReferencePoint("A".into()),
            second: Some(Target::ReferencePoint("B".into())),
            axis: Some([1.0, 0.0, 0.0]),
            axis2: None,
            stiffness: Some([50.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    let abq_slider = abaqus::write(&m).unwrap();
    assert!(abq_slider.contains("\nTRANSLATOR\n") && !abq_slider.contains("SLIDER"), "{abq_slider}");

    // Spherical with rotational behavior emits JOIN, CARDAN + orientation; plain emits JOIN.
    m.replace_connector(
        "bush",
        Connector {
            kind: ConnectorKind::Spherical,
            first: Target::ReferencePoint("A".into()),
            second: Some(Target::ReferencePoint("B".into())),
            axis: None,
            axis2: None,
            stiffness: Some([0.0, 0.0, 0.0, 25.0, 0.0, 0.0]),
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    let abq_sph_rot = abaqus::write(&m).unwrap();
    assert!(abq_sph_rot.contains("\nJOIN, CARDAN\n") && abq_sph_rot.contains("*ORIENTATION, NAME=bush-ori"), "{abq_sph_rot}");
    m.replace_connector(
        "bush",
        Connector {
            kind: ConnectorKind::Spherical,
            first: Target::ReferencePoint("A".into()),
            second: Some(Target::ReferencePoint("B".into())),
            axis: None,
            axis2: None,
            stiffness: None,
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    let abq_sph_plain = abaqus::write(&m).unwrap();
    assert!(abq_sph_plain.contains("\nJOIN\n") && !abq_sph_plain.contains("CARDAN") && !abq_sph_plain.contains("*ORIENTATION"), "{abq_sph_plain}");

    // 2D planar model: Rigid (CM=126 in Nastran RBE2; BEAM on CONN2D2) and Slider (TRANSLATOR on CONN2D2)
    // succeed, while 2D Hinge and Bushing return explicit Unsupported in Abaqus.
    let mut mp = Model::default();
    for (l, x, y) in [(1, 0.0, 0.0), (2, 100.0, 0.0), (3, 100.0, 100.0), (4, 0.0, 100.0), (5, 200.0, 0.0)] {
        mp.set_node(l, [x, y, 0.0]).unwrap();
    }
    mp.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
    mp.set_element(2, ElementKind::Beam2, vec![2, 5]).unwrap();
    mp.add_set("quad", Set { elements: vec![1], ..Set::default() }).unwrap();
    mp.add_set("beam", Set { elements: vec![2], ..Set::default() }).unwrap();
    mp.add_set("n2", Set { nodes: vec![2], ..Set::default() }).unwrap();
    mp.add_set("root", Set { nodes: vec![1, 4], ..Set::default() }).unwrap();
    mp.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210_000.0, poisson: 0.3 }), ..Material::default() }).unwrap();
    mp.add_section(
        "plate",
        Section {
            set: "quad".into(),
            material: "Steel".into(),
            kind: SectionKind::PlaneStress { thickness: 1.0 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    mp.add_section(
        "beam",
        Section {
            set: "beam".into(),
            material: "Steel".into(),
            kind: SectionKind::Beam { profile: fieldcraft_model::BeamProfile::Circle { radius: 5.0 }, orientation: [0.0, 0.0, 1.0] },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    mp.add_reference_point("RP", ReferencePoint { xyz: [100.0, 0.0, 0.0], label: 10 }).unwrap();
    mp.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    mp.add_connector("c2d", Connector::rigid(Target::ReferencePoint("RP".into()), Some(Target::Set("n2".into())))).unwrap();
    let mut sp = Step::new("Static", Procedure::Static {});
    sp.boundary_conditions.insert("fix".into());
    mp.add_step(sp, None).unwrap();
    let nas_2d = nastran::write(&mp).unwrap();
    assert!(nas_2d.contains("RBE2") && nas_2d.contains("     126"), "{nas_2d}");
    let abq_2d_rig = abaqus::write(&mp).unwrap();
    assert!(abq_2d_rig.contains("*ELEMENT, TYPE=CONN2D2") && abq_2d_rig.contains("\nBEAM\n"), "{abq_2d_rig}");
    mp.replace_connector(
        "c2d",
        Connector {
            kind: ConnectorKind::Slider,
            first: Target::ReferencePoint("RP".into()),
            second: Some(Target::Set("n2".into())),
            axis: Some([1.0, 0.0, 0.0]),
            axis2: None,
            stiffness: None,
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    let abq_2d_slide = abaqus::write(&mp).unwrap();
    assert!(abq_2d_slide.contains("*ELEMENT, TYPE=CONN2D2") && abq_2d_slide.contains("\nTRANSLATOR\n"), "{abq_2d_slide}");
    mp.replace_connector(
        "c2d",
        Connector {
            kind: ConnectorKind::Hinge,
            first: Target::ReferencePoint("RP".into()),
            second: Some(Target::Set("n2".into())),
            axis: Some([0.0, 0.0, 1.0]),
            axis2: None,
            stiffness: None,
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    assert!(unsupported(abaqus::write(&mp)).contains("CONN2D2"));
    mp.replace_connector(
        "c2d",
        Connector {
            kind: ConnectorKind::Bushing,
            first: Target::ReferencePoint("RP".into()),
            second: Some(Target::Set("n2".into())),
            axis: None,
            axis2: None,
            stiffness: Some([10.0, 10.0, 0.0, 0.0, 0.0, 1.0]),
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    assert!(unsupported(abaqus::write(&mp)).contains("CONN2D2"));

    // Nastran RBE2 rigid-link cycle detection (multi-hop A -> B -> C -> A).
    let mut cyc = Model::default();
    cyc.add_reference_point("A", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    cyc.add_reference_point("B", ReferencePoint { xyz: [10.0, 0.0, 0.0], label: 2 }).unwrap();
    cyc.add_reference_point("C", ReferencePoint { xyz: [20.0, 0.0, 0.0], label: 3 }).unwrap();
    cyc.add_connector("r1", Connector::rigid(Target::ReferencePoint("A".into()), Some(Target::ReferencePoint("B".into())))).unwrap();
    cyc.add_connector("r2", Connector::rigid(Target::ReferencePoint("B".into()), Some(Target::ReferencePoint("C".into())))).unwrap();
    cyc.add_connector("r3", Connector::rigid(Target::ReferencePoint("C".into()), Some(Target::ReferencePoint("A".into())))).unwrap();
    cyc.add_step(Step::new("Static", Procedure::Static {}), None).unwrap();
    let cyc_msg = unsupported(nastran::write(&cyc));
    assert!(cyc_msg.contains("rigid-link cycle") && cyc_msg.contains("`r3`") && cyc_msg.contains("`r1`"), "{cyc_msg}");

    // Nastran distributing coupling (RBE3) + rigid connector (RBE2) closed loop detection:
    // RP depends on {1, 2, 3} via RBE3 `dist`, and beam node 1 depends on RP via RBE2 `rig`.
    let mut rbe3_cyc = Model::default();
    rbe3_cyc.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    rbe3_cyc.set_node(2, [10.0, 0.0, 0.0]).unwrap();
    rbe3_cyc.set_node(3, [10.0, 10.0, 0.0]).unwrap();
    rbe3_cyc.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
    rbe3_cyc.set_element(2, ElementKind::Beam2, vec![2, 3]).unwrap();
    rbe3_cyc.add_set("all", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
    rbe3_cyc.add_set("couple_nodes", Set { nodes: vec![1, 2, 3], ..Set::default() }).unwrap();
    rbe3_cyc.add_set("n1", Set { nodes: vec![1], ..Set::default() }).unwrap();
    rbe3_cyc.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210_000.0, poisson: 0.3 }), ..Material::default() }).unwrap();
    rbe3_cyc
        .add_section(
            "beam",
            Section {
                set: "all".into(),
                material: "Steel".into(),
                kind: SectionKind::Beam { profile: fieldcraft_model::BeamProfile::Circle { radius: 1.0 }, orientation: [0.0, 0.0, 1.0] },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    rbe3_cyc.add_reference_point("RP", ReferencePoint { xyz: [5.0, 5.0, 0.0], label: 10 }).unwrap();
    rbe3_cyc
        .add_coupling(
            "dist",
            fieldcraft_model::Coupling {
                kind: fieldcraft_model::CouplingKind::Distributing,
                reference_point: "RP".into(),
                set: "couple_nodes".into(),
                dofs: fieldcraft_model::Dofs::from_bits(0b111),
            },
        )
        .unwrap();
    rbe3_cyc.add_connector("rig", Connector::rigid(Target::ReferencePoint("RP".into()), Some(Target::Set("n1".into())))).unwrap();
    rbe3_cyc.add_step(Step::new("Static", Procedure::Static {}), None).unwrap();
    let rbe3_msg = unsupported(nastran::write(&rbe3_cyc));
    assert!(rbe3_msg.contains("rigid-link cycle") && rbe3_msg.contains("`dist`") && rbe3_msg.contains("`rig`"), "{rbe3_msg}");
}

#[test]
fn abaqus_bushing_rotational_support_couplings_chains_split_bcs_and_units() {
    use fieldcraft_model::units::Preset;
    use fieldcraft_model::{Connector, ConnectorKind, Coupling, CouplingKind, Dofs};

    // 1. Translation-only Distributing coupling (DOFs 1..=3) on >= 3 solid nodes must NOT mark
    // the RP as rotationally supported for Abaqus *BUSHING; Dofs::all() or Kinematic 1..=3 does.
    let mut mc = Model::default();
    mc.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    mc.set_node(2, [1.0, 0.0, 0.0]).unwrap();
    mc.set_node(3, [0.0, 1.0, 0.0]).unwrap();
    mc.set_node(4, [0.0, 0.0, 1.0]).unwrap();
    mc.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
    mc.add_set("sol", Set { elements: vec![1], ..Set::default() }).unwrap();
    mc.add_set("face", Set { nodes: vec![1, 2, 3], ..Set::default() }).unwrap();
    mc.add_set("fix_n", Set { nodes: vec![4], ..Set::default() }).unwrap();
    mc.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210_000.0, poisson: 0.3 }), ..Material::default() }).unwrap();
    mc.add_section(
        "solid",
        Section {
            set: "sol".into(),
            material: "Steel".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    mc.add_reference_point("RP", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 10 }).unwrap();
    mc.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("fix_n".into()) }).unwrap();
    mc.add_coupling(
        "dist_tr",
        Coupling { kind: CouplingKind::Distributing, reference_point: "RP".into(), set: "face".into(), dofs: Dofs::try_from(vec![1, 2, 3]).unwrap() },
    )
    .unwrap();
    mc.add_connector("bush", Connector::bushing(Target::ReferencePoint("RP".into()), None, [100.0, 100.0, 100.0, 0.0, 0.0, 0.0], None)).unwrap();
    let mut step = Step::new("Static", Procedure::Static {});
    step.boundary_conditions.insert("fix".into());
    mc.add_step(step, None).unwrap();
    assert!(unsupported(abaqus::write(&mc)).contains("BUSHING"), "translation-only distributing coupling must not satisfy BUSHING rotations");

    mc.replace_coupling(
        "dist_tr",
        Coupling { kind: CouplingKind::Distributing, reference_point: "RP".into(), set: "face".into(), dofs: Dofs::all() },
    )
    .unwrap();
    assert!(abaqus::write(&mc).unwrap().contains("BUSHING"));

    mc.replace_coupling(
        "dist_tr",
        Coupling { kind: CouplingKind::Kinematic, reference_point: "RP".into(), set: "face".into(), dofs: Dofs::try_from(vec![1, 2, 3]).unwrap() },
    )
    .unwrap();
    assert!(abaqus::write(&mc).unwrap().contains("BUSHING"));

    // 2. Chain propagation across eligible full-rotational-stiffness bushings:
    // A (fixed) -> A-B (full rot k) -> B-C (full rot k), even when B-C is added before A-B.
    let mut chain = Model::default();
    for (name, label) in [("A", 1), ("B", 2), ("C", 3)] {
        chain.add_reference_point(name, ReferencePoint { xyz: [0.0, 0.0, 0.0], label }).unwrap();
    }
    chain.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::ReferencePoint("A".into()) }).unwrap();
    chain
        .add_connector(
            "b2_bc",
            Connector {
                kind: ConnectorKind::Bushing,
                first: Target::ReferencePoint("B".into()),
                second: Some(Target::ReferencePoint("C".into())),
                axis: None,
                axis2: None,
                stiffness: Some([100.0, 100.0, 100.0, 10.0, 20.0, 30.0]),
                stiffness_matrix: None,
                damping: None,
                stops: Vec::new(),
            },
        )
        .unwrap();
    chain
        .add_connector(
            "b1_ab",
            Connector {
                kind: ConnectorKind::Bushing,
                first: Target::ReferencePoint("A".into()),
                second: Some(Target::ReferencePoint("B".into())),
                axis: None,
                axis2: None,
                stiffness: Some([100.0, 100.0, 100.0, 10.0, 20.0, 30.0]),
                stiffness_matrix: None,
                damping: None,
                stops: Vec::new(),
            },
        )
        .unwrap();
    let mut s_chain = Step::new("Static", Procedure::Static {});
    s_chain.boundary_conditions.insert("fix".into());
    chain.add_step(s_chain, None).unwrap();
    assert!(abaqus::write(&chain).unwrap().contains("BUSHING"));

    // Non-coincident A-B is ineligible and must not propagate rotational support to B-C.
    chain.replace_reference_point("A", ReferencePoint { xyz: [5.0, 0.0, 0.0], label: 1 }).unwrap();
    assert!(matches!(abaqus::write(&chain), Err(Error::Model(e)) if e.to_string().contains("coincident endpoints")));

    // 4. Coincidence is relative to the coordinates, so it holds in every deck length unit.
    let mut tol = Model::default();
    tol.add_reference_point("A", ReferencePoint { xyz: [1.0, 0.0, 0.0], label: 1 }).unwrap();
    tol.add_reference_point("B", ReferencePoint { xyz: [1.0 + 2.0 * f64::EPSILON, 0.0, 0.0], label: 2 }).unwrap();
    tol.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::ReferencePoint("A".into()) }).unwrap();
    tol.add_connector(
        "bush",
        Connector {
            kind: ConnectorKind::Bushing,
            first: Target::ReferencePoint("A".into()),
            second: Some(Target::ReferencePoint("B".into())),
            axis: None,
            axis2: None,
            stiffness: Some([100.0, 100.0, 100.0, 10.0, 20.0, 30.0]),
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    let mut s_tol = Step::new("Static", Procedure::Static {});
    s_tol.boundary_conditions.insert("fix".into());
    tol.add_step(s_tol, None).unwrap();
    assert!(fieldcraft_decks::abaqus::write(&tol, Preset::MKgS).unwrap().contains("BUSHING"));
    assert!(fieldcraft_decks::abaqus::write(&tol, Preset::MmTonneS).unwrap().contains("BUSHING"));
    assert!(fieldcraft_decks::nastran::write(&tol, Preset::MKgS).unwrap().contains("CBUSH"));
    assert!(fieldcraft_decks::nastran::write(&tol, Preset::MmTonneS).unwrap().contains("CBUSH"));

    // 5. Split rotational restraints on grounded bushing: active BC DOFs 4,5 across all steps +
    // positive bushing rotational stiffness on DOF 6 covers all 3 rotations.
    let mut split = Model::default();
    split.add_reference_point("P", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    split
        .add_boundary_condition(
            "hold_r12",
            BoundaryCondition::Displacement { target: Target::ReferencePoint("P".into()), values: [None, None, None, Some(0.0), Some(0.0), None] },
        )
        .unwrap();
    split.add_connector("bush", Connector::bushing(Target::ReferencePoint("P".into()), None, [100.0, 100.0, 100.0, 0.0, 0.0, 25.0], None)).unwrap();
    split
        .add_load(
            "f",
            fieldcraft_model::Load::Force {
                target: Target::ReferencePoint("P".into()),
                vector: [10.0, 0.0, 0.0],
                distribution: fieldcraft_model::Distribution::Total,
            },
        )
        .unwrap();
    let mut s1 = Step::new("S1", Procedure::Static {});
    s1.boundary_conditions.insert("hold_r12".into());
    s1.loads.insert("f".into());
    let mut s2 = Step::new("S2", Procedure::Static {});
    s2.boundary_conditions.insert("hold_r12".into());
    s2.loads.insert("f".into());
    split.add_step(s1, None).unwrap();
    split.add_step(s2, None).unwrap();
    assert!(abaqus::write(&split).unwrap().contains("BUSHING"));

    // Bushing stiffness on DOF 4 only leaves DOF 6 unconstrained even with DOFs 4,5 held -> rejected.
    split
        .replace_connector("bush", Connector::bushing(Target::ReferencePoint("P".into()), None, [100.0, 100.0, 100.0, 25.0, 0.0, 0.0], None))
        .unwrap();
    assert!(unsupported(abaqus::write(&split)).contains("BUSHING"));
    split
        .replace_connector("bush", Connector::bushing(Target::ReferencePoint("P".into()), None, [100.0, 100.0, 100.0, 0.0, 0.0, 25.0], None))
        .unwrap();

    // Missing DOF 4,5 in S2 leaves rotations 4,5 unconstrained in S2 -> rejected.
    split.set_boundary_condition_active("S2", "hold_r12", false).unwrap();
    assert!(unsupported(abaqus::write(&split)).contains("BUSHING"));
}

/// A bushing end at the origin by rounding (5.55e-17) is coincident in a model that spans a metre; the same offset is a separation in a nanometre model.
#[test]
fn bushing_coincidence_is_relative_to_the_model_size() {
    use fieldcraft_model::{Connector, ConnectorKind};

    let build = |reach: f64| {
        let mut m = Model::default();
        m.add_reference_point("A", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        m.add_reference_point("B", ReferencePoint { xyz: [5.55e-17, 0.0, 0.0], label: 2 }).unwrap();
        m.add_reference_point("far", ReferencePoint { xyz: [reach, 0.0, 0.0], label: 3 }).unwrap();
        m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::ReferencePoint("A".into()) }).unwrap();
        m.add_connector(
            "bush",
            Connector {
                kind: ConnectorKind::Bushing,
                first: Target::ReferencePoint("A".into()),
                second: Some(Target::ReferencePoint("B".into())),
                axis: None,
                axis2: None,
                stiffness: Some([100.0, 200.0, 300.0, 10.0, 20.0, 30.0]),
                stiffness_matrix: None,
                damping: None,
                stops: Vec::new(),
            },
        )
        .unwrap();
        let mut step = Step::new("Hold", Procedure::Static {});
        step.boundary_conditions.insert("fix".into());
        m.add_step(step, None).unwrap();
        m
    };
    assert!(abaqus::write(&build(1.0)).is_ok());
    assert!(nastran::write(&build(1.0)).is_ok());
    assert!(matches!(abaqus::write(&build(1e-16)), Err(Error::Model(e)) if e.to_string().contains("coincident endpoints")));
}

#[test]
fn coupled_6x6_stiffness_matrix_is_refused_by_decks_naming_connector() {
    use fieldcraft_model::{Connector, ConnectorKind};

    let mut m = Model::default();
    m.add_reference_point("A", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    let mut mat = [[0.0; 6]; 6];
    for (i, row) in mat.iter_mut().enumerate() {
        row[i] = 1000.0;
    }
    mat[0][5] = 100.0;
    mat[5][0] = 100.0;
    m.add_connector(
        "coupled_mount",
        Connector {
            kind: ConnectorKind::Bushing,
            first: Target::ReferencePoint("A".into()),
            second: None,
            axis: None,
            axis2: None,
            stiffness: None,
            stiffness_matrix: Some(mat),
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    m.add_step(Step::new("Static", Procedure::Static {}), None).unwrap();

    for err in [unsupported(abaqus::write(&m)), unsupported(nastran::write(&m)), unsupported(lsdyna::write(&m))] {
        assert!(err.contains("coupled_mount"), "{err}");
    }

    // Diagonal-only stiffness_matrix exports through effective_stiffness() in Abaqus and Nastran.
    let mut diag = [[0.0; 6]; 6];
    for (i, row) in diag.iter_mut().enumerate() {
        row[i] = 1000.0;
    }
    m.replace_connector(
        "coupled_mount",
        Connector {
            kind: ConnectorKind::Bushing,
            first: Target::ReferencePoint("A".into()),
            second: None,
            axis: None,
            axis2: None,
            stiffness: None,
            stiffness_matrix: Some(diag),
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    assert!(abaqus::write(&m).unwrap().contains("*CONNECTOR ELASTICITY"));
    assert!(nastran::write(&m).unwrap().contains("PBUSH"));

    // Chained bushing carrying rotational support from a grounded diagonal stiffness_matrix bushing
    // exports cleanly to Abaqus (rot_supported propagation uses effective_stiffness()).
    m.add_reference_point("B", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 2 }).unwrap();
    let mut link = Connector::bushing(Target::ReferencePoint("A".into()), Some(Target::ReferencePoint("B".into())), [0.0; 6], None);
    link.stiffness = None;
    link.stiffness_matrix = Some(diag);
    m.add_connector("chained_mount", link).unwrap();
    assert!(abaqus::write(&m).unwrap().contains("chained_mount"));
}

#[test]
fn connector_stops_are_refused_by_decks_naming_connector() {
    use fieldcraft_model::{Connector, ConnectorKind, ConnectorStop, NonlinearStatic};

    let mut m = Model::default();
    m.add_reference_point("A", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    m.add_connector(
        "bump_stop",
        Connector {
            kind: ConnectorKind::Bushing,
            first: Target::ReferencePoint("A".into()),
            second: None,
            axis: None,
            axis2: None,
            stiffness: Some([100.0; 6]),
            stiffness_matrix: None,
            damping: None,
            stops: vec![ConnectorStop { component: 1, min: Some(-0.01), max: Some(0.01), stiffness: 1e6 }],
        },
    )
    .unwrap();
    m.add_step(Step::new("NL", Procedure::NonlinearStatic(NonlinearStatic::default())), None).unwrap();

    for err in [unsupported(abaqus::write(&m)), unsupported(nastran::write(&m)), unsupported(lsdyna::write(&m))] {
        assert!(err.contains("bump_stop"), "{err}");
    }
}
