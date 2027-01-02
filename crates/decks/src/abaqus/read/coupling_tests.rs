//! `*COUPLING` (`*KINEMATIC`, `*DISTRIBUTING`) and `*SURFACE, TYPE=NODE` import tests:
//! round-trips through the writer (including quadratic negative and omitted corner weights),
//! handwritten decks, partial DOFs, negative-weight and unsupported/malformed refusals,
//! and bounded expansion.

use super::*;
use fieldcraft_model::{BoundaryCondition, Coupling, CouplingKind, Distribution, Dofs, ElementKind, Formulation, Load, Procedure, Step, Target};

fn hex8_model(kind: CouplingKind, dofs: Dofs, face_set: bool) -> Model {
    let mut m = Model::default();
    let coords = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.0, 0.0, 20.0],
        [10.0, 0.0, 20.0],
        [10.0, 10.0, 20.0],
        [0.0, 10.0, 20.0],
    ];
    for (i, xyz) in coords.into_iter().enumerate() {
        m.set_node((i + 1) as u32, xyz).unwrap();
    }
    m.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();
    m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    m.add_set("root", Set { nodes: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
    let tip = if face_set {
        Set { faces: vec![ElementFace { element: 1, face: 2 }], ..Set::default() }
    } else {
        Set { nodes: vec![5, 6, 7, 8], ..Set::default() }
    };
    m.add_set("tip", tip).unwrap();
    m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210_000.0, poisson: 0.3 }), ..Material::default() }).unwrap();
    m.add_section(
        "solid",
        Section {
            set: "all".into(),
            material: "Steel".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_reference_point("RP900", ReferencePoint { xyz: [5.0, 5.0, 30.0], label: 900 }).unwrap();
    m.add_coupling("tie", Coupling { reference_point: "RP900".into(), set: "tip".into(), kind, dofs }).unwrap();
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.add_load("pull", Load::Force { target: Target::ReferencePoint("RP900".into()), vector: [0.0, 0.0, 100.0], distribution: Distribution::Total })
        .unwrap();
    let mut step = Step::new("Load", Procedure::Static {});
    step.boundary_conditions.insert("clamp".into());
    step.loads.insert("pull".into());
    m.add_step(step, None).unwrap();
    m
}

fn hex20_distributing_model() -> Model {
    let mut m = Model::default();
    let corners = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
        [0.0, 0.0, 20.0],
        [10.0, 0.0, 20.0],
        [10.0, 10.0, 20.0],
        [0.0, 10.0, 20.0],
    ];
    let edges = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)];
    for (i, xyz) in corners.into_iter().enumerate() {
        m.set_node((i + 1) as u32, xyz).unwrap();
    }
    for (i, (a, b)) in edges.into_iter().enumerate() {
        let mid = [0, 1, 2].map(|k| 0.5 * (corners[a][k] + corners[b][k]));
        m.set_node((i + 9) as u32, mid).unwrap();
    }
    m.set_element(1, ElementKind::Hex20, (1..=20).collect()).unwrap();
    m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    m.add_set("root", Set { nodes: vec![1, 2, 3, 4, 9, 10, 11, 12], ..Set::default() }).unwrap();
    m.add_set("tip", Set { faces: vec![ElementFace { element: 1, face: 2 }], ..Set::default() }).unwrap();
    m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210_000.0, poisson: 0.3 }), ..Material::default() }).unwrap();
    m.add_section(
        "solid",
        Section {
            set: "all".into(),
            material: "Steel".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_reference_point("RP900", ReferencePoint { xyz: [5.0, 5.0, 30.0], label: 900 }).unwrap();
    m.add_coupling("quad_dist", Coupling { reference_point: "RP900".into(), set: "tip".into(), kind: CouplingKind::Distributing, dofs: Dofs::all() })
        .unwrap();
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.add_load("pull", Load::Force { target: Target::ReferencePoint("RP900".into()), vector: [0.0, 0.0, 100.0], distribution: Distribution::Total })
        .unwrap();
    let mut step = Step::new("Load", Procedure::Static {});
    step.boundary_conditions.insert("clamp".into());
    step.loads.insert("pull".into());
    m.add_step(step, None).unwrap();
    m
}

fn tet10_distributing_model() -> Model {
    let mut m = Model::default();
    let corners = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]];
    let edges = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)];
    for (i, xyz) in corners.into_iter().enumerate() {
        m.set_node((i + 1) as u32, xyz).unwrap();
    }
    for (i, (a, b)) in edges.into_iter().enumerate() {
        let mid = [0, 1, 2].map(|k| 0.5 * (corners[a][k] + corners[b][k]));
        m.set_node((i + 5) as u32, mid).unwrap();
    }
    m.set_element(1, ElementKind::Tet10, (1..=10).collect()).unwrap();
    m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    m.add_set("root", Set { nodes: vec![1, 3, 4, 7, 8, 10], ..Set::default() }).unwrap();
    m.add_set("tip", Set { faces: vec![ElementFace { element: 1, face: 2 }], ..Set::default() }).unwrap();
    m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210_000.0, poisson: 0.3 }), ..Material::default() }).unwrap();
    m.add_section(
        "solid",
        Section {
            set: "all".into(),
            material: "Steel".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_reference_point("RP900", ReferencePoint { xyz: [3.0, 0.0, 3.0], label: 900 }).unwrap();
    m.add_coupling("tet_dist", Coupling { reference_point: "RP900".into(), set: "tip".into(), kind: CouplingKind::Distributing, dofs: Dofs::all() })
        .unwrap();
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.add_load("pull", Load::Force { target: Target::ReferencePoint("RP900".into()), vector: [0.0, 100.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    let mut step = Step::new("Load", Procedure::Static {});
    step.boundary_conditions.insert("clamp".into());
    step.loads.insert("pull".into());
    m.add_step(step, None).unwrap();
    m
}

fn non_comment_lines(text: &str) -> Vec<&str> {
    text.lines().filter(|l| !l.starts_with("**")).collect()
}

#[test]
fn own_writer_couplings_read_back_and_write_again_unchanged() {
    let cases = [
        (CouplingKind::Kinematic, Dofs::all(), true),
        (CouplingKind::Kinematic, Dofs::try_from(vec![1, 3, 6]).unwrap(), true),
        (CouplingKind::Kinematic, Dofs::try_from(vec![1, 2, 3]).unwrap(), false),
        (CouplingKind::Distributing, Dofs::all(), true),
        (CouplingKind::Distributing, Dofs::try_from(vec![1, 2, 3]).unwrap(), true),
        (CouplingKind::Distributing, Dofs::try_from(vec![1, 2, 3, 4, 6]).unwrap(), true),
        (CouplingKind::Distributing, Dofs::all(), false),
    ];
    for (kind, dofs, face_set) in cases {
        for preset in [Preset::MKgS, Preset::MmTonneS] {
            let source = hex8_model(kind, dofs, face_set);
            let written = super::super::write(&source, preset).unwrap();
            let got = read_analysis_limited(&written, preset, Limits::default()).unwrap();
            let unread: Vec<_> =
                got.unknown_all.iter().filter(|u| !matches!(u.keyword.as_str(), "OUTPUT" | "NODEOUTPUT" | "ELEMENTOUTPUT")).collect();
            assert!(unread.is_empty(), "{kind:?} {dofs:?} {face_set}: {unread:?}");
            assert!(got.warnings.is_empty(), "{kind:?} {dofs:?} {face_set}: {:?}", got.warnings);
            assert_eq!(got.model.couplings(), source.couplings(), "{kind:?} {dofs:?} {face_set}");
            assert_eq!(got.model.reference_point("RP900").map(|p| p.label), Some(900));
            assert!(got.model.node(900).is_none());
            let rewritten = super::super::write(&got.model, preset).unwrap();
            assert_eq!(non_comment_lines(&rewritten), non_comment_lines(&written), "{kind:?} {dofs:?} {face_set}");
            let again = read_analysis_limited(&rewritten, preset, Limits::default()).unwrap();
            assert_eq!(super::super::write(&again.model, preset).unwrap(), rewritten, "{kind:?} {dofs:?} {face_set}");
        }
    }
}

#[test]
fn quadratic_distributing_couplings_recover_face_sets_and_roundtrip_identically() {
    for source in [hex20_distributing_model(), tet10_distributing_model()] {
        for preset in [Preset::MKgS, Preset::MmTonneS] {
            let written = super::super::write(&source, preset).unwrap();
            let got = read_analysis_limited(&written, preset, Limits::default()).unwrap();
            let unread: Vec<_> =
                got.unknown_all.iter().filter(|u| !matches!(u.keyword.as_str(), "OUTPUT" | "NODEOUTPUT" | "ELEMENTOUTPUT")).collect();
            assert!(unread.is_empty(), "{unread:?}:\n{written}");
            assert!(got.warnings.is_empty(), "{:?}:\n{written}", got.warnings);
            assert_eq!(got.model.couplings(), source.couplings());
            let rewritten = super::super::write(&got.model, preset).unwrap();
            assert_eq!(non_comment_lines(&rewritten), non_comment_lines(&written));
            let again = read_analysis_limited(&rewritten, preset, Limits::default()).unwrap();
            assert_eq!(super::super::write(&again.model, preset).unwrap(), rewritten);
        }
    }
}

#[test]
fn handwritten_couplings_map_element_and_node_surfaces_and_partial_dofs() {
    let base = "*NODE\n1,0,0,0\n2,1,0,0\n3,0,1,0\n4,0,0,1\n1000,2,0,0\n2000,3,0,0\n*ELEMENT,TYPE=C3D4,ELSET=All\n10,1,2,3,4\n*NSET,NSET=RPSet\n2000\n*SURFACE,TYPE=ELEMENT,NAME=FaceSet\n10,S1\n*SURFACE,TYPE=NODE,NAME=NodeSurf\n1,1.0\n2,1.0\n3,1.0\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*SOLID SECTION,ELSET=All,MATERIAL=Steel\n,\n";
    let deck = format!(
        "{base}*COUPLING,CONSTRAINT NAME=RP_COUPLING,REF NODE=1000,SURFACE=FaceSet\n*KINEMATIC\n1, 3\n6\n*COUPLING,CONSTRAINT NAME=LOAD_COUPLING,REF NODE=RPSet,SURFACE=NodeSurf\n*DISTRIBUTING\n1, 4\n"
    );
    let got = read(&deck).unwrap();
    assert!(got.unknown.is_empty(), "{:?}", got.unknown);
    assert!(got.warnings.is_empty(), "{:?}", got.warnings);
    assert!(got.model.node(1000).is_none() && got.model.node(2000).is_none());
    assert!(got.model.set("RPSet").is_none());
    assert_eq!(got.reference_sets.get("RPSET").map(Vec::as_slice), Some(&[2000][..]));

    let c1 = got.model.coupling("RP_COUPLING").unwrap();
    assert_eq!(c1.reference_point, "RP1000");
    assert_eq!(c1.set, "FaceSet");
    assert_eq!(c1.kind, CouplingKind::Kinematic);
    assert_eq!(c1.dofs.list(), vec![1, 2, 3, 6]);

    let c2 = got.model.coupling("LOAD_COUPLING").unwrap();
    assert_eq!(c2.reference_point, "RP2000");
    assert_eq!(c2.set, "NodeSurf");
    assert_eq!(c2.kind, CouplingKind::Distributing);
    assert_eq!(c2.dofs.list(), vec![1, 2, 3, 4]);
    assert_eq!(got.model.set("NodeSurf").unwrap().nodes, vec![1, 2, 3]);

    // Omitting data lines under *KINEMATIC or *DISTRIBUTING defaults to DOFs 1..=6.
    let omitted = format!("{base}*COUPLING,CONSTRAINT NAME=DefaultDofs,REF NODE=1000,SURFACE=FaceSet\n*DISTRIBUTING\n");
    let got_omitted = read(&omitted).unwrap();
    assert_eq!(got_omitted.model.coupling("DefaultDofs").unwrap().dofs, Dofs::all());
}

#[test]
fn shared_reference_node_between_cpeg_and_coupling_or_two_couplings_works() {
    let deck = "*NODE\n1,0,0,0\n2,2,0,0\n3,2,1,0\n4,0,1,0\n900,1,0.5,0\n*ELEMENT,TYPE=CPEG4,ELSET=All\n1,1,2,3,4\n*NSET,NSET=Left\n1,4\n*NSET,NSET=Right\n2,3\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*SOLID SECTION,ELSET=All,MATERIAL=Steel,REF NODE=900\n1.\n*SURFACE,TYPE=NODE,NAME=LeftNodes\nLeft\n*SURFACE,TYPE=NODE,NAME=RightNodes\nRight\n*COUPLING,CONSTRAINT NAME=CLeft,REF NODE=900,SURFACE=LeftNodes\n*KINEMATIC\n1,2\n*COUPLING,CONSTRAINT NAME=CRight,REF NODE=900,SURFACE=RightNodes\n*KINEMATIC\n1,2\n";
    let got = read(deck).unwrap();
    assert!(got.unknown.is_empty(), "{:?}", got.unknown);
    assert_eq!(got.model.reference_points().len(), 1);
    assert_eq!(got.model.coupling("CLeft").unwrap().reference_point, "RP900");
    assert_eq!(got.model.coupling("CRight").unwrap().reference_point, "RP900");
}

#[test]
fn negative_unequal_and_omitted_weights_and_partial_distributing_dofs_stay_unread() {
    let mesh = "*NODE\n1,0,0,0\n2,1,0,0\n3,0,1,0\n4,0,0,1\n900,2,0,0\n*ELEMENT,TYPE=C3D4,ELSET=All\n10,1,2,3,4\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*SOLID SECTION,ELSET=All,MATERIAL=Steel\n,\n";
    let cases = [
        (
            "*SURFACE,TYPE=NODE,NAME=NegDist\n1,-1.0\n2,2.0\n*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=NegDist\n*DISTRIBUTING\n1,6\n",
            "negative weight",
            3usize,
        ),
        (
            "*SURFACE,TYPE=NODE,NAME=NegKin\n1,-1.0\n2,1.0\n*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=NegKin\n*KINEMATIC\n1,6\n",
            "negative weight",
            3,
        ),
        (
            "*SURFACE,TYPE=NODE,NAME=ZeroW\n1,0.0\n2,1.0\n*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=ZeroW\n*DISTRIBUTING\n1,6\n",
            "zero weight",
            3,
        ),
        (
            "*SURFACE,TYPE=NODE,NAME=OmittedW\n1\n2\n*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=OmittedW\n*DISTRIBUTING\n1,6\n",
            "omitting weight",
            3,
        ),
        (
            "*SURFACE,TYPE=NODE,NAME=UnequalW\n1,1.0\n2,2.0\n*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=UnequalW\n*DISTRIBUTING\n1,6\n",
            "non-uniform weights",
            3,
        ),
        (
            "*SURFACE,TYPE=NODE,NAME=OkNodes\n1,1.0\n2,1.0\n*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=OkNodes\n*DISTRIBUTING\n1,2\n",
            "translations 1-3 are required",
            3,
        ),
        (
            "*SURFACE,TYPE=NODE,NAME=OkNodes\n1,1.0\n2,1.0\n*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=OkNodes\n*DISTRIBUTING\n4,6\n",
            "translations 1-3 are required",
            3,
        ),
    ];
    for (tail, reason, expected_unknown) in cases {
        let deck = format!("{mesh}{tail}");
        let got = read(&deck).unwrap();
        assert!(got.model.couplings().is_empty(), "{tail}");
        assert!(got.model.node(900).is_some(), "REF NODE stays a mesh node when coupling is unread: {tail}");
        assert!(got.model.reference_points().is_empty(), "{tail}");
        assert_eq!(got.unknown_count, expected_unknown, "{tail}: {:?}", got.unknown);
        assert!(got.warnings.iter().any(|w| w.contains(reason)), "{tail}: {:?}", got.warnings);
    }
}

#[test]
fn unsupported_and_malformed_couplings_leave_flat_mesh_intact_with_line_warnings() {
    let base = "*NODE\n1,0,0,0\n2,1,0,0\n3,0,1,0\n4,0,0,1\n900,2,0,0\n901,3,0,0\n*ELEMENT,TYPE=C3D4,ELSET=All\n10,1,2,3,4\n*SURFACE,TYPE=ELEMENT,NAME=Face\n10,S1\n*NSET,NSET=Two\n900,901\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*SOLID SECTION,ELSET=All,MATERIAL=Steel\n,\n";
    let cases = [
        ("*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=Face,ORIENTATION=Local\n*KINEMATIC\n1,6\n", "ORIENTATION", 2usize),
        ("*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=Face,INFLUENCE RADIUS=1.0\n*KINEMATIC\n1,6\n", "INFLUENCE RADIUS", 2),
        ("*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=Face\n*DISTRIBUTING,WEIGHTING METHOD=LINEAR\n1,6\n", "WEIGHTING METHOD=LINEAR", 2),
        ("*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=Face\n*KINEMATIC,FOO=BAR\n1,6\n", "parameter FOO", 2),
        ("*COUPLING,CONSTRAINT NAME=C,REF NODE=999,SURFACE=Face\n*KINEMATIC\n1,6\n", "not a node of the model", 2),
        ("*COUPLING,CONSTRAINT NAME=C,REF NODE=1,SURFACE=Face\n*KINEMATIC\n1,6\n", "used by an element", 2),
        ("*COUPLING,CONSTRAINT NAME=C,REF NODE=Two,SURFACE=Face\n*KINEMATIC\n1,6\n", "exactly one node", 2),
        ("*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=Missing\n*KINEMATIC\n1,6\n", "missing surface", 2),
        ("*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=Face\n*KINEMATIC\n0,3\n", "must be in 1..=6", 2),
        ("*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=Face\n*KINEMATIC\n1,7\n", "must be in 1..=6", 2),
        ("*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=Face\n*KINEMATIC\n4,2\n", "descending", 2),
        ("*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=Face\n", "not followed by *KINEMATIC or *DISTRIBUTING", 1),
        ("*KINEMATIC\n1,6\n", "outside a *COUPLING block", 1),
        ("*DISTRIBUTING\n1,6\n", "outside a *COUPLING block", 1),
    ];
    for (tail, reason, count) in cases {
        let got = read(&format!("{base}{tail}")).unwrap();
        assert_eq!(got.model.elements().len(), 1, "{tail}");
        assert!(got.model.couplings().is_empty(), "{tail}");
        assert_eq!(got.unknown_count, count, "{tail}: {:?}", got.unknown);
        assert!(got.warnings.iter().any(|w| w.contains("line ") && w.contains(reason)), "{tail}: {:?}", got.warnings);
    }

    // Duplicate constraint name (including case-only difference) keeps the first and leaves the second unread.
    let dup = format!(
        "{base}*COUPLING,CONSTRAINT NAME=Tie,REF NODE=900,SURFACE=Face\n*KINEMATIC\n1,6\n*COUPLING,CONSTRAINT NAME=tie,REF NODE=901,SURFACE=Face\n*KINEMATIC\n1,3\n"
    );
    let got_dup = read(&dup).unwrap();
    assert_eq!(got_dup.model.couplings().len(), 1);
    assert_eq!(got_dup.unknown_count, 2);
    assert!(got_dup.warnings.iter().any(|w| w.contains("differ only in case")), "{:?}", got_dup.warnings);
}

#[test]
fn large_node_surface_respects_limits_and_prefixes_never_panic() {
    let deck = super::super::write(&hex8_model(CouplingKind::Distributing, Dofs::all(), true), Preset::MmTonneS).unwrap();
    let err = read_limited(&deck, Preset::MmTonneS, Limits { nodes: 100, elements: 100, members: 8 }).unwrap_err().to_string();
    assert!(err.contains("limit"), "{err}");

    // Exceeding Limits::members specifically during *SURFACE, TYPE=NODE expansion fails cleanly.
    let node_surf_limit =
        "*NODE\n1,0,0,0\n2,1,0,0\n3,0,1,0\n4,0,0,1\n900,2,0,0\n*NSET,NSET=Four\n1,2,3,4\n*SURFACE,TYPE=NODE,NAME=Big\nFour\nFour\nFour\n";
    let err = read_limited(node_surf_limit, Preset::MKgS, Limits { nodes: 10, elements: 10, members: 10 }).unwrap_err().to_string();
    assert!(err.contains("surface expansion limit"), "{err}");

    for at in 0..=deck.len() {
        assert!(std::panic::catch_unwind(|| read(&deck[..at])).is_ok(), "prefix {at}");
    }
}

#[test]
fn quadratic_distributing_matches_across_inch_units_off_origin_and_omitted_tet10_corners() {
    // Off-origin Hex20 and Tet10 models in inch units test the coordinate-offset rounding bound.
    for mut source in [hex20_distributing_model(), tet10_distributing_model()] {
        let shift = [1200.0, -850.0, 2400.0];
        let labels: Vec<u32> = source.nodes().keys().copied().collect();
        for l in labels {
            let xyz = source.node(l).unwrap().xyz;
            source.set_node(l, [xyz[0] + shift[0], xyz[1] + shift[1], xyz[2] + shift[2]]).unwrap();
        }
        let rp = *source.reference_point("RP900").unwrap();
        source
            .replace_reference_point("RP900", ReferencePoint { xyz: [rp.xyz[0] + shift[0], rp.xyz[1] + shift[1], rp.xyz[2] + shift[2]], ..rp })
            .unwrap();
        let written = super::super::write(&source, Preset::InLbfS).unwrap();
        let got = read_analysis_limited(&written, Preset::InLbfS, Limits::default()).unwrap();
        assert!(got.warnings.is_empty(), "{:?}", got.warnings);
        assert_eq!(got.model.couplings(), source.couplings());
    }

    // Handwritten Tet10 deck omitting the three zero-weight corner nodes (or listing them without
    // weights, defaulting to 0.0 in Abaqus/Standard) recovers the original element-face surface.
    let base = "*NODE\n1,0,0,0\n2,10,0,0\n3,0,10,0\n4,0,0,10\n5,5,0,0\n6,5,5,0\n7,0,5,0\n8,0,0,5\n9,5,0,5\n10,0,5,5\n900,3,0,3\n*ELEMENT,TYPE=C3D10,ELSET=All\n1,1,2,3,4,5,6,7,8,9,10\n*SURFACE,TYPE=ELEMENT,NAME=Tip\n1,S2\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*SOLID SECTION,ELSET=All,MATERIAL=Steel\n,\n";
    let third = 50.0_f64 / 3.0;
    for surface in [
        format!("*SURFACE,TYPE=NODE,NAME=MidOnly\n5,{third:?}\n8,{third:?}\n9,{third:?}\n"),
        format!("*SURFACE,TYPE=NODE,NAME=OmittedCorners\n1\n2\n4\n5,{third:?}\n8,{third:?}\n9,{third:?}\n"),
    ] {
        let surf_name = if surface.contains("MidOnly") { "MidOnly" } else { "OmittedCorners" };
        let deck = format!("{base}{surface}*COUPLING,CONSTRAINT NAME=TetC,REF NODE=900,SURFACE={surf_name}\n*DISTRIBUTING\n1,6\n");
        let got = read(&deck).unwrap();
        assert!(got.unknown.is_empty(), "{surf_name}: {:?}", got.unknown);
        assert!(got.warnings.is_empty(), "{surf_name}: {:?}", got.warnings);
        assert_eq!(got.model.coupling("TetC").unwrap().set, "Tip", "{surf_name}");
    }
}

#[test]
fn max_length_coupling_name_roundtrips_through_writer_and_reader() {
    let long = format!("C{}", "x".repeat(fieldcraft_model::MAX_NAME_LEN - 1));
    for kind in [CouplingKind::Kinematic, CouplingKind::Distributing] {
        let mut source = hex8_model(kind, Dofs::all(), true);
        let c = source.coupling("tie").unwrap().clone();
        source.remove_coupling("tie").unwrap();
        source.add_coupling(&long, c).unwrap();
        let written = super::super::write(&source, Preset::MmTonneS).unwrap();
        let got = read_analysis_limited(&written, Preset::MmTonneS, Limits::default()).unwrap();
        let unread: Vec<_> = got.unknown_all.iter().filter(|u| !matches!(u.keyword.as_str(), "OUTPUT" | "NODEOUTPUT" | "ELEMENTOUTPUT")).collect();
        assert!(unread.is_empty(), "{kind:?}: {unread:?}");
        assert!(got.warnings.is_empty(), "{kind:?}: {:?}", got.warnings);
        assert_eq!(got.model.couplings(), source.couplings(), "{kind:?}");
    }
}

#[test]
fn off_face_elset_and_masked_negative_weights_stay_unread() {
    let base = "*NODE\n1,0,0,0\n2,1,0,0\n3,0,1,0\n4,0,0,1\n900,2,0,0\n*ELEMENT,TYPE=C3D4,ELSET=Shared\n10,1,2,3,4\n*NSET,NSET=Shared\n1,2,3\n*SURFACE,TYPE=ELEMENT,NAME=Shared\n10,S1\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*SOLID SECTION,ELSET=Shared,MATERIAL=Steel\n,\n";
    // Element-based surface `Shared` shares its name with `*ELSET, ELSET=Shared` containing node 4
    // which is not on face S1: both *KINEMATIC and *DISTRIBUTING stay unread instead of over-coupling.
    for sub in ["*KINEMATIC\n1,6\n", "*DISTRIBUTING\n1,6\n"] {
        let deck = format!("{base}*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=Shared\n{sub}");
        let got = read(&deck).unwrap();
        assert!(got.model.couplings().is_empty(), "{sub}");
        assert!(got.model.node(900).is_some(), "{sub}");
        assert_eq!(got.unknown_count, 2, "{sub}");
        assert!(got.warnings.iter().any(|w| w.contains("not on that surface")), "{sub}: {:?}", got.warnings);
    }

    // `*SURFACE, TYPE=NODE` referencing `*NSET, NSET=Shared` (which also has `*ELSET` elements)
    // under `*DISTRIBUTING` must NOT silently reuse `Shared` and couple node 4; it creates a
    // node-only set with only `[1, 2, 3]` instead.
    let node_surf = "*NODE\n1,0,0,0\n2,1,0,0\n3,0,1,0\n4,0,0,1\n900,2,0,0\n*ELEMENT,TYPE=C3D4,ELSET=Shared\n10,1,2,3,4\n*NSET,NSET=Shared\n1,2,3\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*SOLID SECTION,ELSET=Shared,MATERIAL=Steel\n,\n*SURFACE,TYPE=NODE,NAME=OnlyThree\nShared, 1.0\n*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=OnlyThree\n*DISTRIBUTING\n1,6\n";
    let got = read(node_surf).unwrap();
    assert!(got.warnings.is_empty(), "{:?}", got.warnings);
    let c = got.model.coupling("C").unwrap();
    assert_eq!(c.set, "OnlyThree");
    assert_eq!(got.model.resolve_set(&c.set).unwrap().nodes, vec![1, 2, 3]);

    // A later duplicate node row with a positive weight must not hide an earlier negative weight
    // under *KINEMATIC.
    let masked = "*NODE\n1,0,0,0\n2,1,0,0\n3,0,1,0\n4,0,0,1\n900,2,0,0\n*ELEMENT,TYPE=C3D4,ELSET=All\n10,1,2,3,4\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*SOLID SECTION,ELSET=All,MATERIAL=Steel\n,\n*SURFACE,TYPE=NODE,NAME=Masked\n1,-1.0\n1,1.0\n2,1.0\n*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=Masked\n*KINEMATIC\n1,6\n";
    let got_masked = read(masked).unwrap();
    assert!(got_masked.model.couplings().is_empty());
    assert!(got_masked.model.node(900).is_some());
    assert_eq!(got_masked.unknown_count, 3);
    assert!(got_masked.warnings.iter().any(|w| w.contains("negative weight")), "{:?}", got_masked.warnings);
}

#[test]
fn mixed_node_set_with_3d_coupling_ref_node_applies_all_dofs_to_both() {
    let deck = "*NODE\n1,0,0,0\n2,1,0,0\n3,0,1,0\n4,0,0,1\n900,2,0,0\n*ELEMENT,TYPE=C3D4,ELSET=All\n10,1,2,3,4\n*NSET,NSET=Mixed\n1,2,900\n*SURFACE,TYPE=ELEMENT,NAME=Face\n10,S1\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*SOLID SECTION,ELSET=All,MATERIAL=Steel\n,\n*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=Face\n*KINEMATIC\n1,6\n*STEP,NAME=Load\n*STATIC\n*BOUNDARY\nMixed,1,3,0.0\n*CLOAD\nMixed,1,5.0\nMixed,3,7.0\n*END STEP\n";
    let got = read_analysis_limited(deck, Preset::MKgS, Limits::default()).unwrap();
    assert!(got.warnings.is_empty(), "{:?}", got.warnings);
    assert_eq!(got.model.set("Mixed").map(|s| s.nodes.clone()), Some(vec![1, 2]));
    let step = &got.model.steps()[0];
    let bcs: Vec<&BoundaryCondition> = step.boundary_conditions.iter().filter_map(|n| got.model.boundary_condition(n)).collect();
    let held_123 = [Some(0.0), Some(0.0), Some(0.0), None, None, None];
    assert!(bcs.contains(&&BoundaryCondition::Displacement { target: Target::Set("Mixed".into()), values: held_123 }), "{bcs:?}");
    assert!(bcs.contains(&&BoundaryCondition::Displacement { target: Target::ReferencePoint("RP900".into()), values: held_123 }), "{bcs:?}");
    let loads: Vec<&Load> = step.loads.iter().filter_map(|n| got.model.load(n)).collect();
    assert!(
        loads.contains(&&Load::Force { target: Target::Set("Mixed".into()), vector: [5.0, 0.0, 7.0], distribution: Distribution::PerNode }),
        "{loads:?}"
    );
    assert!(
        loads.contains(&&Load::Force { target: Target::ReferencePoint("RP900".into()), vector: [5.0, 0.0, 7.0], distribution: Distribution::Total }),
        "{loads:?}"
    );
}

#[test]
fn generated_surface_name_overlapping_unrelated_nset_case_roundtrips() {
    for kind in [CouplingKind::Distributing, CouplingKind::Kinematic] {
        let mut source = hex8_model(kind, Dofs::all(), true);
        source.add_set("tie-NODES", Set { nodes: vec![1, 2], ..Set::default() }).unwrap();
        let written = super::super::write(&source, Preset::MKgS).unwrap();
        assert!(written.contains("*NSET, NSET=tie-NODES"), "{written}");
        assert!(written.contains("*SURFACE, TYPE=NODE, NAME=tie-nodes"), "{written}");
        let got = read_analysis_limited(&written, Preset::MKgS, Limits::default()).unwrap();
        let unread: Vec<_> = got.unknown_all.iter().filter(|u| !matches!(u.keyword.as_str(), "OUTPUT" | "NODEOUTPUT" | "ELEMENTOUTPUT")).collect();
        assert!(unread.is_empty(), "{kind:?}: {unread:?}");
        assert!(got.warnings.is_empty(), "{kind:?}: {:?}", got.warnings);
        assert_eq!(got.model.couplings(), source.couplings(), "{kind:?}");
        assert_eq!(got.model.set("tie-NODES").map(|s| s.nodes.clone()), Some(vec![1, 2]), "{kind:?}");
    }

    // When a node surface must actually be stored as a model set (no matching face set and no
    // matching single-NSET), a case-only collision with an unrelated NSET still stays unread.
    let collide = "*NODE\n1,0,0,0\n2,1,0,0\n3,0,1,0\n4,0,0,1\n900,2,0,0\n*ELEMENT,TYPE=C3D4,ELSET=All\n10,1,2,3,4\n*NSET,NSET=tie-NODES\n1,2\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*SOLID SECTION,ELSET=All,MATERIAL=Steel\n,\n*SURFACE,TYPE=NODE,NAME=tie-nodes\n2,1.0\n3,1.0\n*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=tie-nodes\n*DISTRIBUTING\n1,6\n";
    let got = read(collide).unwrap();
    assert!(got.model.couplings().is_empty());
    assert!(got.model.node(900).is_some());
    assert!(got.warnings.iter().any(|w| w.contains("differ only in case")), "{:?}", got.warnings);
}

#[test]
fn mixed_node_set_with_cpeg_reference_node_stays_unread_for_both_coupling_kinds() {
    let base = "*NODE\n1,0,0,0\n2,2,0,0\n3,2,1,0\n4,0,1,0\n900,1,0.5,0\n901,3,0.5,0\n*ELEMENT,TYPE=CPEG4,ELSET=All\n1,1,2,3,4\n*NSET,NSET=Mixed\n1,2,900\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*SOLID SECTION,ELSET=All,MATERIAL=Steel,REF NODE=900\n1.\n*SURFACE,TYPE=NODE,NAME=MixedSurf\nMixed,1.0\n";
    for sub in ["*KINEMATIC\n1,2\n", "*DISTRIBUTING\n1,6\n"] {
        let deck = format!("{base}*COUPLING,CONSTRAINT NAME=C,REF NODE=901,SURFACE=MixedSurf\n{sub}");
        let got = read(&deck).unwrap();
        assert!(got.model.couplings().is_empty(), "{sub}");
        assert!(got.model.node(901).is_some(), "{sub}");
        assert_eq!(got.unknown_count, 3, "{sub}: {:?}", got.unknown);
        assert!(got.warnings.iter().any(|w| w.contains("reference point set")), "{sub}: {:?}", got.warnings);
    }
}

#[test]
fn small_face_far_from_origin_does_not_match_missing_node() {
    // 1) tol > area: linear triangle with vertices (1e8,0,0), (1e8+1e-6,0,0), (1e8,1e-6,0).
    // 2) tol < area but tol > w_node: side 1e-5 at (1e8,0,0), where area ≈ 5e-11, tol ≈ 2.84e-11,
    //    and each corner weight ≈ 1.67e-11.
    for (side, w) in [(1e-6_f64, 1e-13_f64), (1e-5_f64, 1e-11_f64)] {
        let deck = format!(
            "*NODE\n1,1.0E8,0.0,0.0\n2,{:.17E},0.0,0.0\n3,1.0E8,{side:.17E},0.0\n4,1.0E8,0.0,{side:.17E}\n900,1.0E8,1.0,0.0\n*ELEMENT,TYPE=C3D4,ELSET=All\n1,1,2,3,4\n*SURFACE,TYPE=ELEMENT,NAME=Tip\n1,S1\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*SOLID SECTION,ELSET=All,MATERIAL=Steel\n,\n*SURFACE,TYPE=NODE,NAME=TwoNodes\n1,{w:.17E}\n2,{w:.17E}\n*COUPLING,CONSTRAINT NAME=C,REF NODE=900,SURFACE=TwoNodes\n*DISTRIBUTING\n1,6\n",
            1.0e8_f64 + side
        );
        let got = read(&deck).unwrap();
        assert!(got.warnings.is_empty(), "side={side}: {:?}", got.warnings);
        let c = got.model.coupling("C").unwrap();
        assert_eq!(c.set, "TwoNodes", "side={side}: must keep node-only fallback instead of matching 3-node face `Tip`");
        assert_eq!(got.model.resolve_set(&c.set).unwrap().nodes, vec![1, 2], "side={side}");
    }
}

#[test]
fn two_couplings_on_same_occupied_node_surface_reuse_one_materialized_set() {
    let deck = "*NODE\n1,0,0,0\n2,1,0,0\n3,0,1,0\n4,0,0,1\n900,2,0,0\n901,3,0,0\n*ELEMENT,TYPE=C3D4,ELSET=Shared\n10,1,2,3,4\n*NSET,NSET=Shared\n1,2,3\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*SOLID SECTION,ELSET=Shared,MATERIAL=Steel\n,\n*SURFACE,TYPE=NODE,NAME=Shared\n1,1.0\n2,1.0\n3,1.0\n*COUPLING,CONSTRAINT NAME=C1,REF NODE=900,SURFACE=Shared\n*KINEMATIC\n1,6\n*COUPLING,CONSTRAINT NAME=C2,REF NODE=901,SURFACE=Shared\n*DISTRIBUTING\n1,6\n";
    let got = read(deck).unwrap();
    assert!(got.warnings.is_empty(), "{:?}", got.warnings);
    assert_eq!(got.model.couplings().len(), 2);
    let s1 = &got.model.coupling("C1").unwrap().set;
    let s2 = &got.model.coupling("C2").unwrap().set;
    assert_eq!(s1, s2);
    assert_ne!(s1, "Shared");
    assert_eq!(got.model.sets().len(), 2, "sets={:?}", got.model.sets().keys().collect::<Vec<_>>());
    assert_eq!(got.model.resolve_set(s1).unwrap().nodes, vec![1, 2, 3]);
}
