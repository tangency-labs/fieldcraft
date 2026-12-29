//! 2D models (plane stress, plane strain, axisymmetric) in every deck format: element names,
//! section data, edge surfaces and pressures, centrifugal loads, and what a format cannot write.

mod common;

use common::{abaqus, lsdyna, nastran};
use fieldcraft_decks::{Error, edge_pressure_loads};
use fieldcraft_model::{
    BeamProfile, BeamTheory, BoundaryCondition, Distribution, Elastic, ElementEdge, ElementKind, Formulation, Integration, Load, Material, Model,
    Procedure, Section, SectionKind, Set, Step, Symmetry, Target,
};

/// Two quad4 over [1, 3] × [0, 1] (or the given kind on the same corners), the left edge held,
/// a pressure on the right edge and a centrifugal load.
fn plate(kind: SectionKind, element: ElementKind, formulation: Formulation) -> Model {
    let mut m = Model::default();
    for (i, x) in [1.0, 2.0, 3.0].iter().enumerate() {
        m.set_node(i as u32 + 1, [*x, 0.0, 0.0]).unwrap();
        m.set_node(i as u32 + 4, [*x, 1.0, 0.0]).unwrap();
    }
    match element {
        ElementKind::Tri3 => {
            for (l, n) in [(1, [1, 2, 5]), (2, [1, 5, 4]), (3, [2, 3, 6]), (4, [2, 6, 5])] {
                m.set_element(l, ElementKind::Tri3, n.to_vec()).unwrap();
            }
        }
        _ => {
            m.set_element(1, ElementKind::Quad4, vec![1, 2, 5, 4]).unwrap();
            m.set_element(2, ElementKind::Quad4, vec![2, 3, 6, 5]).unwrap();
        }
    }
    let right = if element == ElementKind::Tri3 { ElementEdge { element: 3, edge: 2 } } else { ElementEdge { element: 2, edge: 2 } };
    let all: Vec<u32> = m.elements().keys().copied().collect();
    m.add_set("all", Set { elements: all, ..Set::default() }).unwrap();
    m.add_set("left", Set { nodes: vec![1, 4], ..Set::default() }).unwrap();
    m.add_set("right", Set { edges: vec![right], ..Set::default() }).unwrap();
    m.add_material(
        "Steel",
        Material { elastic: Some(Elastic::Isotropic { young: 210_000.0, poisson: 0.3 }), density: Some(7.85e-9), ..Material::default() },
    )
    .unwrap();
    m.add_section("plate", Section { set: "all".into(), material: "Steel".into(), kind, formulation, reference_point: None }).unwrap();
    m.add_boundary_condition("hold", BoundaryCondition::Fixed { target: Target::Set("left".into()) }).unwrap();
    m.add_load("press", Load::Pressure { set: "right".into(), magnitude: 5.0 }).unwrap();
    let axis = if matches!(kind, SectionKind::Axisymmetric { .. }) { [0.0, 1.0, 0.0] } else { [0.0, 0.0, 1.0] };
    m.add_load("spin", Load::Centrifugal { angular_velocity: 100.0, point: [0.0; 3], axis, set: None }).unwrap();
    let mut s = Step::new("Load", Procedure::Static {});
    s.boundary_conditions.insert("hold".into());
    s.loads.extend(["press".to_string(), "spin".to_string()]);
    m.add_step(s, None).unwrap();
    m
}

fn unsupported(r: Result<String, Error>) -> String {
    match r {
        Err(Error::Unsupported { what, .. }) => what,
        other => panic!("expected unsupported, got {other:?}"),
    }
}

#[test]
fn production_reader_retains_planar_sections_and_edge_surfaces() {
    use fieldcraft_model::units::Preset;
    for kind in [SectionKind::PlaneStress { thickness: 2.0 }, SectionKind::PlaneStrain { thickness: 2.0 }, SectionKind::Axisymmetric { twist: false }]
    {
        for integration in [Integration::Full, Integration::Reduced] {
            let m = plate(kind, ElementKind::Quad4, Formulation { integration, ..Formulation::default() });
            let written = abaqus::write(&m).unwrap();
            let read = fieldcraft_decks::abaqus::read_in(&written, Preset::MmTonneS).unwrap();
            assert_eq!(read.model.nodes(), common::si(&m).nodes());
            assert_eq!(read.model.set("right").unwrap().edges, m.set("right").unwrap().edges);
            assert!(read.model.sections().values().any(|s| common::si(&m).sections().values().any(|other| other == s)));
        }
    }
}

#[test]
fn abaqus_writes_plane_and_axisymmetric_elements() {
    let full = Formulation::default();
    let im = Formulation { incompatible_modes: true, ..Formulation::default() };
    let red = Formulation { integration: Integration::Reduced, ..Formulation::default() };
    for (kind, f, want) in [
        (SectionKind::PlaneStress { thickness: 2.0 }, full, "CPS4"),
        (SectionKind::PlaneStress { thickness: 2.0 }, im, "CPS4I"),
        (SectionKind::PlaneStrain { thickness: 1.0 }, red, "CPE4R"),
        (SectionKind::Axisymmetric { twist: false }, im, "CAX4I"),
    ] {
        let deck = abaqus::write(&plate(kind, ElementKind::Quad4, f)).unwrap();
        assert!(deck.contains(&format!("*ELEMENT, TYPE={want}\n")), "{want}\n{deck}");
        // The right edge is surface S2 of element 2; the pressure is a surface load on it.
        assert!(deck.contains("*SURFACE, TYPE=ELEMENT, NAME=right\n2, S2\n"), "{deck}");
        assert!(deck.contains("right, P, 5.0\n"), "{deck}");
        assert!(deck.contains("all, CENTRIF, 10000.0, 0.0, 0.0, 0.0, "), "{deck}");
        let section = match kind {
            SectionKind::Axisymmetric { .. } => "*SOLID SECTION, ELSET=all, MATERIAL=Steel\n,\n",
            SectionKind::PlaneStress { .. } => "*SOLID SECTION, ELSET=all, MATERIAL=Steel\n2.0\n",
            _ => "*SOLID SECTION, ELSET=all, MATERIAL=Steel\n1.0\n",
        };
        assert!(deck.contains(section), "{deck}");
    }
    let deck = abaqus::write(&plate(SectionKind::PlaneStrain { thickness: 1.0 }, ElementKind::Tri3, full)).unwrap();
    assert!(deck.contains("*ELEMENT, TYPE=CPE3\n") && deck.contains("3, S2\n"), "{deck}");
    // Axisymmetric body forces are radial and axial.
    let mut m = plate(SectionKind::Axisymmetric { twist: false }, ElementKind::Quad4, full);
    m.add_load("swell", Load::BodyForce { set: "all".into(), vector: [1.0, 2.0, 0.0] }).unwrap();
    m.set_load_active("Load", "swell", true).unwrap();
    let deck = abaqus::write(&m).unwrap();
    assert!(deck.contains("all, BR, 1.0\nall, BZ, 2.0\n"), "{deck}");
    // Abaqus has no reduced six-node triangle.
    let mut m = plate(SectionKind::PlaneStress { thickness: 1.0 }, ElementKind::Quad4, red);
    for (l, n) in [(10, 10), (11, 11), (12, 12), (13, 13), (14, 14), (15, 15)] {
        m.set_node(l, [1.0 + f64::from(n - 10) * 0.1, 2.0 + f64::from(n % 2), 0.0]).unwrap();
    }
    m.set_element(9, ElementKind::Tri6, vec![10, 12, 14, 11, 13, 15]).unwrap();
    m.replace_set("all", Set { elements: vec![1, 2, 9], ..Set::default() }).unwrap();
    assert!(abaqus::write(&m).is_err());
}

#[test]
fn nastran_writes_plane_stress_membranes_and_refuses_the_rest() {
    let m = plate(SectionKind::PlaneStress { thickness: 2.0 }, ElementKind::Quad4, Formulation::default());
    let deck = nastran::write(&m).unwrap();
    // A membrane: the material on MID1 only.
    assert!(deck.contains("PSHELL*                1               1              2.\n$"), "{deck}");
    assert!(deck.contains("CQUAD4         1       1       1       2       5       4"), "{deck}");
    // Every grid holds its out-of-plane degrees of freedom (PS on the continuation).
    let grids = deck.lines().filter(|l| l.starts_with("GRID")).count();
    assert_eq!(grids, 6);
    assert_eq!(deck.lines().filter(|l| l.starts_with('*') && l.trim_end().ends_with("3456")).count(), grids, "{deck}");
    // The edge pressure as consistent forces, pushing in (−X on the right edge).
    let forces: Vec<&str> = deck.lines().filter(|l| l.starts_with("FORCE")).collect();
    assert_eq!(forces.len(), 2, "{deck}");
    assert!(deck.contains("RFORCE"), "{deck}");
    for kind in [SectionKind::PlaneStrain { thickness: 1.0 }, SectionKind::Axisymmetric { twist: false }] {
        let why = unsupported(nastran::write(&plate(kind, ElementKind::Quad4, Formulation::default())));
        assert!(why.contains("differ between dialects"), "{why}");
    }
    let mut m = plate(SectionKind::PlaneStress { thickness: 2.0 }, ElementKind::Quad4, Formulation::default());
    m.replace_load("spin", Load::Centrifugal { angular_velocity: 1.0, point: [5.0, 0.0, 0.0], axis: [0.0, 0.0, 1.0], set: None }).unwrap();
    assert!(unsupported(nastran::write(&m)).contains("misses the origin"));
}

#[test]
fn lsdyna_writes_one_point_plane_forms_and_refuses_the_rest() {
    let red = Formulation { integration: Integration::Reduced, ..Formulation::default() };
    let mut m = plate(SectionKind::PlaneStress { thickness: 2.0 }, ElementKind::Quad4, red);
    m.remove_step("Load").unwrap();
    let mut s = Step::new("Load", Procedure::Static {});
    s.boundary_conditions.insert("hold".into());
    s.loads.insert("press".into());
    m.add_step(s, None).unwrap();
    let deck = lsdyna::write(&m).unwrap().text;
    assert!(deck.contains("*SECTION_SHELL") && deck.contains("*HOURGLASS"), "{deck}");
    assert!(deck.contains("*LOAD_NODE_POINT") && !deck.contains("*LOAD_SEGMENT"), "{deck}");
    let why = |m: &Model| match lsdyna::write(m) {
        Err(Error::Unsupported { what, .. }) => what,
        other => panic!("{other:?}"),
    };
    assert!(why(&plate(SectionKind::PlaneStress { thickness: 2.0 }, ElementKind::Quad4, Formulation::default())).contains("one point"));
    assert!(why(&plate(SectionKind::Axisymmetric { twist: false }, ElementKind::Tri3, red)).contains("centrifugal"));
    assert!(why(&plate(SectionKind::PlaneStrain { thickness: 2.0 }, ElementKind::Tri3, red)).contains("per unit thickness"));
    assert!(why(&plate(SectionKind::PlaneStrain { thickness: 1.0 }, ElementKind::Tri3, red)).contains("centrifugal"));
}

/// Plane strain quad4 in LS-DYNA is form 13 with NIP 4 and no *HOURGLASS; reduced, hybrid and incompatible-mode plane elements are refused by name.
#[test]
fn lsdyna_plane_strain_quad4_is_form_13_with_nip_4() {
    let full = Formulation::default();
    let red = Formulation { integration: Integration::Reduced, ..Formulation::default() };
    let mut m = plate(SectionKind::PlaneStrain { thickness: 1.0 }, ElementKind::Quad4, full);
    restep(&mut m, &["press"]);
    let deck = lsdyna::write(&m).unwrap().text;
    let sections = cards(&deck, "*SECTION_SHELL");
    assert_eq!(sections[0][1..], ["13", "", "4"], "{deck}");
    assert!(!deck.contains("*HOURGLASS"), "{deck}");
    let mut m = plate(SectionKind::PlaneStrain { thickness: 1.0 }, ElementKind::Quad4, red);
    restep(&mut m, &["press"]);
    assert!(unsupported(lsdyna::write(&m).map(|w| w.text)).contains("ELFORM 13) is written fully integrated only"));
    let hybrid = Formulation { hybrid: true, ..Formulation::default() };
    let incompatible = Formulation { incompatible_modes: true, ..Formulation::default() };
    for (kind, element, f) in [
        (SectionKind::PlaneStrain { thickness: 1.0 }, ElementKind::Quad4, hybrid),
        (SectionKind::PlaneStrain { thickness: 1.0 }, ElementKind::Quad4, incompatible),
        (SectionKind::PlaneStrain { thickness: 1.0 }, ElementKind::Tri3, hybrid),
        (SectionKind::PlaneStress { thickness: 1.0 }, ElementKind::Quad4, incompatible),
    ] {
        let mut m = plate(kind, element, f);
        restep(&mut m, &["press"]);
        let why = unsupported(lsdyna::write(&m).map(|w| w.text));
        assert!(why.contains("no incompatible-mode or hybrid variant"), "{kind:?} {element:?}: {why}");
    }
}

/// The fields of a deck line, 20 columns each, trimmed (as the LS-DYNA reader in tests/lsdyna.rs splits them).
fn fields(line: &str) -> Vec<&str> {
    (0..line.len()).step_by(20).map(|i| line[i..(i + 20).min(line.len())].trim()).collect()
}

/// The fields of each card under `keyword`: the lines after it, up to the next `*` line, without `$` comments.
fn cards<'a>(deck: &'a str, keyword: &str) -> Vec<Vec<&'a str>> {
    let mut out = Vec::new();
    let mut inside = false;
    for line in deck.lines() {
        if line == keyword {
            inside = true;
        } else if line.starts_with('*') {
            inside = false;
        } else if inside && !line.starts_with('$') {
            out.push(fields(line));
        }
    }
    out
}

/// Replaces the plate's step with one that holds `hold` and carries the given loads.
fn restep(m: &mut Model, loads: &[&str]) {
    m.remove_step("Load").unwrap();
    let mut s = Step::new("Load", Procedure::Static {});
    s.boundary_conditions.insert("hold".into());
    s.loads.extend(loads.iter().map(|l| l.to_string()));
    m.add_step(s, None).unwrap();
}

/// Axisymmetric tri3 and quad4 are ELFORM 15 parts whose nodal loads are the model's ring totals over 2π (a bore pressure p on radius a and height h sums to p a h per radian).
#[test]
fn lsdyna_writes_axisymmetric_solids_as_form_15_with_loads_per_radian() {
    let ring = SectionKind::Axisymmetric { twist: false };
    let full = Formulation::default();
    let red = Formulation { integration: Integration::Reduced, ..Formulation::default() };
    // A ring force 12 along Y on node 3 (r = 3) and the pressure 5 on the right edge (r = 3, height 1).
    let mut m = plate(ring, ElementKind::Quad4, full);
    m.add_set("rim", Set { nodes: vec![3], ..Set::default() }).unwrap();
    m.add_load("ring", Load::Force { target: Target::Set("rim".into()), vector: [0.0, 12.0, 0.0], distribution: Distribution::Total }).unwrap();
    restep(&mut m, &["press", "ring"]);
    let deck = lsdyna::write(&m).unwrap().text;
    let sections = cards(&deck, "*SECTION_SHELL");
    assert_eq!(sections.len(), 2, "{deck}");
    assert_eq!(sections[0].len(), 4, "{deck}");
    assert_eq!(sections[0][1..], ["15", "", "4"], "{deck}");
    assert_eq!(sections[1], ["0.0"], "{deck}");
    assert!(!deck.contains("*HOURGLASS") && !deck.contains("*LOAD_SEGMENT"), "{deck}");
    assert!(deck.contains("*BOUNDARY_SPC_SET_ID"), "{deck}");
    let elements = cards(&deck, "*ELEMENT_SHELL");
    assert_eq!(elements.len(), 2, "{deck}");
    assert_eq!(elements[0][2..], ["1", "2", "5", "4"], "{deck}");
    assert_eq!(elements[1][2..], ["2", "3", "6", "5"], "{deck}");
    let sets = cards(&deck, "*LOAD_NODE_SET");
    assert_eq!(sets.len(), 1, "{deck}");
    assert_eq!(sets[0][1], "2", "{deck}");
    let v: f64 = sets[0][3].parse().unwrap();
    assert!((v * std::f64::consts::TAU - 12.0).abs() < 1e-12, "{v}");
    let points = cards(&deck, "*LOAD_NODE_POINT");
    assert_eq!(points.len(), 2, "{deck}");
    let mut total = 0.0;
    for p in &points {
        assert_eq!(p[1], "1", "{deck}");
        let f: f64 = p[3].parse().unwrap();
        assert!((f + 7.5).abs() < 1e-12, "{f}");
        total += f;
    }
    assert_eq!(points.iter().map(|p| p[0]).collect::<Vec<_>>(), ["3", "6"], "{deck}");
    assert!((total + 5.0 * 3.0 * 1.0).abs() < 1e-12, "{total}");

    // The bore: pressure 5 on the edge at r = 1 (nodes 4 and 1, height 1) pushes +X, a total of 5 per radian.
    let mut m = plate(ring, ElementKind::Quad4, full);
    m.add_set("bore", Set { edges: vec![ElementEdge { element: 1, edge: 4 }], ..Set::default() }).unwrap();
    m.add_load("inner", Load::Pressure { set: "bore".into(), magnitude: 5.0 }).unwrap();
    m.add_boundary_condition(
        "floor",
        BoundaryCondition::Displacement { target: Target::Set("left".into()), values: [None, Some(0.0), None, None, None, None] },
    )
    .unwrap();
    m.remove_step("Load").unwrap();
    let mut s = Step::new("Load", Procedure::Static {});
    s.boundary_conditions.insert("floor".into());
    s.loads.insert("inner".into());
    m.add_step(s, None).unwrap();
    let deck = lsdyna::write(&m).unwrap().text;
    let points = cards(&deck, "*LOAD_NODE_POINT");
    assert_eq!(points.iter().map(|p| p[0]).collect::<Vec<_>>(), ["1", "4"], "{deck}");
    assert!(points.iter().all(|p| p[1] == "1"), "{deck}");
    let total: f64 = points.iter().map(|p| p[3].parse::<f64>().unwrap()).sum();
    assert!((total - 5.0).abs() < 1e-12, "{total}");
    assert!(!cards(&deck, "*LOAD_NODE_SET").iter().any(|c| c[1] == "2"), "{deck}");

    // Reduced quad4 is refused: no public text names the hourglass control of a 2D solid form in an implicit step.
    let mut m = plate(ring, ElementKind::Quad4, red);
    restep(&mut m, &["press"]);
    assert!(unsupported(lsdyna::write(&m).map(|w| w.text)).contains("which hourglass control acts"));

    // Tri3: form 15 at one point, no hourglass, and each element ends n1 n2 n3 n3.
    let mut m = plate(ring, ElementKind::Tri3, full);
    restep(&mut m, &["press"]);
    let deck = lsdyna::write(&m).unwrap().text;
    assert_eq!(cards(&deck, "*SECTION_SHELL")[0][1..], ["15"], "{deck}");
    assert!(!deck.contains("*HOURGLASS"), "{deck}");
    for e in cards(&deck, "*ELEMENT_SHELL") {
        assert_eq!(e[4], e[5], "{deck}");
    }

    let why = |m: &Model| unsupported(lsdyna::write(m).map(|w| w.text));
    let mut m = plate(SectionKind::Axisymmetric { twist: true }, ElementKind::Tri3, full);
    restep(&mut m, &["press"]);
    assert!(why(&m).contains("has no hoop displacement"));
    let mut m = plate(ring, ElementKind::Quad4, Formulation { incompatible_modes: true, ..full });
    restep(&mut m, &["press"]);
    assert!(why(&m).contains("has no incompatible-mode or hybrid variant"));
    let mut m = plate(ring, ElementKind::Quad4, full);
    restep(&mut m, &["press"]);
    let mass = fieldcraft_model::PointMass { target: Target::Set("left".into()), mass: Some(fieldcraft_model::Mass::Isotropic(1.0)), inertia: None };
    m.add_mass("ballast", mass).unwrap();
    assert!(why(&m).contains("point masses, springs and dashpots in an axisymmetric model"));
    for (name, spring) in [
        (
            "mount",
            fieldcraft_model::Spring::Spring {
                first: Target::Set("left".into()),
                second: None,
                direction: fieldcraft_model::Direction::Dof(2),
                stiffness: 50.0,
            },
        ),
        (
            "damper",
            fieldcraft_model::Spring::Dashpot {
                first: Target::Set("left".into()),
                second: None,
                direction: fieldcraft_model::Direction::Dof(2),
                coefficient: 5.0,
            },
        ),
    ] {
        let mut m = plate(ring, ElementKind::Quad4, full);
        restep(&mut m, &["press"]);
        m.add_spring(name, spring).unwrap();
        assert!(why(&m).contains("point masses, springs and dashpots in an axisymmetric model"), "{name}");
    }
    // A quadratic quad on [1, 3] × [0, 1] with its mid-side nodes 7 (3, 0.5) and 8 (1, 0.5) and the midside nodes 2 and 5.
    let mut m = plate(ring, ElementKind::Quad4, full);
    m.set_node(7, [3.0, 0.5, 0.0]).unwrap();
    m.set_node(8, [1.0, 0.5, 0.0]).unwrap();
    m.set_element(9, ElementKind::Quad8, vec![1, 3, 6, 4, 2, 7, 5, 8]).unwrap();
    m.add_set("q8", Set { elements: vec![9], ..Set::default() }).unwrap();
    m.add_section("q8", Section { set: "q8".into(), material: "Steel".into(), kind: ring, formulation: full, reference_point: None }).unwrap();
    restep(&mut m, &["press"]);
    assert!(why(&m).contains("LS-DYNA's 2D forms are linear"));
    // With the centrifugal load still in the step, the model is refused for it.
    assert!(why(&plate(ring, ElementKind::Quad4, full)).contains("centrifugal"));
}

/// The plane stress plate with a beam along its bottom edge (nodes 1, 2, 3), the left edge held
/// and the right edge pressed.
fn stiffened(formulation: Formulation) -> Model {
    let mut m = plate(SectionKind::PlaneStress { thickness: 2.0 }, ElementKind::Quad4, formulation);
    m.set_element(10, ElementKind::Beam2, vec![1, 2]).unwrap();
    m.set_element(11, ElementKind::Beam2, vec![2, 3]).unwrap();
    m.add_set("rib", Set { elements: vec![10, 11], ..Set::default() }).unwrap();
    let kind = SectionKind::Beam { profile: BeamProfile::Rectangle { width: 2.0, height: 4.0 }, orientation: [0.0, 0.0, 1.0] };
    m.add_section("rib", Section { set: "rib".into(), material: "Steel".into(), kind, formulation: Formulation::default(), reference_point: None })
        .unwrap();
    m.remove_step("Load").unwrap();
    let mut s = Step::new("Load", Procedure::Static {});
    s.boundary_conditions.insert("hold".into());
    s.loads.insert("press".into());
    m.add_step(s, None).unwrap();
    m
}

/// A three-node beam along the plate's bottom edge is the planar B22, and reads back as beam3.
#[test]
fn three_node_beams_of_a_2d_model_are_b22() {
    use fieldcraft_model::units::Preset;
    let mut m = stiffened(Formulation::default());
    m.replace_set("rib", Set { elements: vec![10], ..Set::default() }).unwrap();
    m.remove_element(11).unwrap();
    m.set_element(10, ElementKind::Beam3, vec![1, 3, 2]).unwrap();
    let deck = abaqus::write(&m).unwrap();
    assert!(deck.contains("*ELEMENT, TYPE=B22\n10, 1, 2, 3\n"), "{deck}");
    let read = fieldcraft_decks::abaqus::read_in(&deck, Preset::MmTonneS).unwrap();
    assert_eq!(read.model.element(10).map(|e| (e.kind, e.nodes.clone())), Some((ElementKind::Beam3, vec![1, 3, 2])));
}

/// A three-node truss along the plate's bottom edge is the planar T2D3 (end, middle, end), and
/// reads back as rod3 in model order (end, end, middle).
#[test]
fn three_node_trusses_of_a_2d_model_are_t2d3_in_abaqus_order() {
    use fieldcraft_model::units::Preset;
    let mut m = plate(SectionKind::PlaneStress { thickness: 2.0 }, ElementKind::Quad4, Formulation::default());
    m.set_element(10, ElementKind::Rod3, vec![1, 3, 2]).unwrap();
    m.add_set("tie", Set { elements: vec![10], ..Set::default() }).unwrap();
    m.add_section(
        "tie",
        Section {
            set: "tie".into(),
            material: "Steel".into(),
            kind: SectionKind::Rod { area: 5.0 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    let deck = abaqus::write(&m).unwrap();
    assert!(deck.contains("*ELEMENT, TYPE=T2D3\n10, 1, 2, 3\n"), "{deck}");
    let read = fieldcraft_decks::abaqus::read_in(&deck, Preset::MmTonneS).unwrap();
    assert_eq!(read.model.element(10).map(|e| (e.kind, e.nodes.clone())), Some((ElementKind::Rod3, vec![1, 3, 2])));
}

#[test]
fn beams_of_a_2d_model_are_planar_beams_held_in_plane_or_refused_by_name() {
    use fieldcraft_model::units::Preset;
    let m = stiffened(Formulation::default());
    // Abaqus: the planar beam, its first section axis out of the plane.
    let deck = abaqus::write(&m).unwrap();
    assert!(deck.contains("*ELEMENT, TYPE=B21\n10, 1, 2\n11, 2, 3\n"), "{deck}");
    assert!(deck.contains("*BEAM SECTION, SECTION=RECT, ELSET=rib, MATERIAL=Steel\n2.0, 4.0\n0.0, 0.0, -1.0\n"), "{deck}");
    assert!(!deck.contains("B31"), "{deck}");
    // And back: a beam section along Z on the same elements, in a model that is still 2D.
    let read = fieldcraft_decks::abaqus::read_in(&deck, Preset::MmTonneS).unwrap();
    let beams: Vec<_> = read.model.sections().values().filter(|s| matches!(s.kind, SectionKind::Beam { .. })).collect();
    assert_eq!(beams.len(), 1);
    assert!(matches!(beams[0].kind, SectionKind::Beam { orientation, .. } if orientation == [0.0, 0.0, -1.0]), "{:?}", beams[0]);
    assert_eq!(read.model.element(10).map(|e| e.kind), Some(ElementKind::Beam2));
    // A planar beam without a 2D continuum, and a spatial beam with one, are refused on import.
    let frame = "*NODE\n1,0,0,0\n2,1,0,0\n*ELEMENT,TYPE=B21,ELSET=Bar\n1,1,2\n*MATERIAL,NAME=Steel\n*ELASTIC\n210000,0.3\n*BEAM SECTION,ELSET=Bar,MATERIAL=Steel,SECTION=CIRC\n0.1\n0,0,-1\n";
    let e = fieldcraft_decks::abaqus::read_in(frame, Preset::MmTonneS).unwrap_err().to_string();
    assert!(e.contains("B21 beams without a planar continuum"), "{e}");
    let e = fieldcraft_decks::abaqus::read_in(&deck.replace("TYPE=B21", "TYPE=B31"), Preset::MmTonneS).unwrap_err().to_string();
    assert!(e.contains("B31 and B33 beams with a planar continuum"), "{e}");

    // Nastran: CBEAM, its three grids holding 3, 4, 5 and the plate's other three 3–6.
    let deck = nastran::write(&m).unwrap();
    assert_eq!(deck.lines().filter(|l| l.starts_with("CBEAM")).count(), 2, "{deck}");
    let held = |ps: &str| deck.lines().filter(|l| l.starts_with('*') && l.trim_end().ends_with(ps)).count();
    assert_eq!((held(" 345"), held("3456")), (3, 3), "{deck}");
    // The beam is along X with its orientation along Z: the orientation vector v = axis × orientation
    // = (0, -1, 0), and PBEAML's BAR has the profile's width and height (2 and 4).
    let card = |name: &str| -> Vec<String> {
        let mut fields = Vec::new();
        let mut lines = deck.lines().skip_while(|l| !l.starts_with(name));
        if let Some(first) = lines.next() {
            for line in std::iter::once(first).chain(lines.take_while(|l| l.starts_with('*'))) {
                fields.extend(line.as_bytes().get(8..).unwrap_or_default().chunks(16).map(|c| String::from_utf8_lossy(c).trim().to_string()));
            }
        }
        fields
    };
    let real = |s: &str| -> f64 { s.parse().unwrap_or_else(|_| panic!("`{s}` is not a real\n{deck}")) };
    let cbeam = card("CBEAM");
    assert_eq!(cbeam.get(4..7).map(|v| v.iter().map(|s| real(s)).collect::<Vec<_>>()), Some(vec![0.0, -1.0, 0.0]), "{cbeam:?}\n{deck}");
    let pbeaml = card("PBEAML");
    assert_eq!(pbeaml.get(3).map(String::as_str), Some("BAR"), "{pbeaml:?}");
    assert_eq!(pbeaml.get(4..6).map(|v| v.iter().map(|s| real(s)).collect::<Vec<_>>()), Some(vec![2.0, 4.0]), "{pbeaml:?}\n{deck}");

    // An Euler–Bernoulli beam and a pipe pressure in a 2D model are refused before any deck is
    // written: the planar beam is a Timoshenko beam with no pipe wall.
    let shear_rigid = Formulation { beam_theory: BeamTheory::EulerBernoulli, ..Formulation::default() };
    let mut eb = stiffened(Formulation::default());
    let mut rib = eb.section("rib").unwrap().clone();
    rib.formulation = shear_rigid;
    eb.replace_section("rib", rib).unwrap();
    let mut piped = stiffened(Formulation::default());
    piped.add_load("steam", Load::PipePressure { set: "rib".into(), internal: 1.0, external: 0.0 }).unwrap();
    for (model, want) in
        [(&eb, "section `rib`: an Euler-Bernoulli beam is not supported in a 2D model"), (&piped, "a pipe pressure is not supported in a 2D model")]
    {
        for e in [abaqus::write(model).unwrap_err().to_string(), nastran::write(model).unwrap_err().to_string()] {
            assert!(e.contains(want), "{want}: {e}");
        }
    }

    // LS-DYNA: its 2D analyses take no beam; the refusal names the section.
    let red = Formulation { integration: Integration::Reduced, ..Formulation::default() };
    match lsdyna::write(&stiffened(red)) {
        Err(Error::Unsupported { what, .. }) => assert!(what.contains("section `rib`: beams in a 2D model"), "{what}"),
        other => panic!("{other:?}"),
    }
}

/// The stiffened plate with its rib given as a general profile of the rectangle's properties.
fn general_rib() -> Model {
    let mut m = stiffened(Formulation::default());
    let mut rib = m.section("rib").unwrap().clone();
    let p = BeamProfile::Rectangle { width: 2.0, height: 4.0 }.properties(0.3);
    let profile = BeamProfile::General { area: p.area, iy: p.iy, iz: p.iz, torsion: p.torsion, shear_y: p.shear_y, shear_z: p.shear_z };
    rib.kind = SectionKind::Beam { profile, orientation: [0.0, 0.0, 1.0] };
    m.replace_section("rib", rib).unwrap();
    m
}

#[test]
fn general_beams_of_a_2d_model_are_planar_beams_or_refused_by_name() {
    // Abaqus: the planar beam B21 with a general section, its first section axis (0, 0, −1) out
    // of the plane like the rectangle's, and the rectangle's I11 = ∫ x₂² dA in the plane.
    let p = BeamProfile::Rectangle { width: 2.0, height: 4.0 }.properties(0.3);
    let deck = abaqus::write(&general_rib()).unwrap();
    assert!(deck.contains("*ELEMENT, TYPE=B21\n10, 1, 2\n11, 2, 3\n") && !deck.contains("B31"), "{deck}");
    let lines: Vec<&str> = deck.lines().skip_while(|l| !l.starts_with("*BEAM GENERAL SECTION, SECTION=GENERAL, ELSET=rib")).take(5).collect();
    let numbers = |line: &str| line.split(", ").map(|v| v.parse::<f64>().unwrap()).collect::<Vec<f64>>();
    let want = [p.area, p.iy, 0.0, p.iz, p.torsion];
    let got = numbers(lines[1]);
    assert!(got.len() == 5 && got.iter().zip(want).all(|(g, w)| (g - w).abs() <= 1e-12 * w.abs()), "{deck}");
    assert_eq!(lines[2], "0.0, 0.0, -1.0", "{deck}");
    assert_eq!(lines[4], "*TRANSVERSE SHEAR STIFFNESS", "{deck}");
    // Nastran: CBEAM with the general profile's PBEAM, the beam grids holding 3, 4, 5 as for the
    // shapes' PBEAML.
    let deck = nastran::write(&general_rib()).unwrap();
    assert_eq!(deck.lines().filter(|l| l.starts_with("CBEAM")).count(), 2, "{deck}");
    assert!(deck.lines().any(|l| l.starts_with("PBEAM") && !l.starts_with("PBEAML")) && !deck.contains("PBEAML"), "{deck}");
    let held = |ps: &str| deck.lines().filter(|l| l.starts_with('*') && l.trim_end().ends_with(ps)).count();
    assert_eq!((held(" 345"), held("3456")), (3, 3), "{deck}");
    // An Euler–Bernoulli general beam in a 2D model is refused before any deck is written, as
    // the shapes are.
    let mut eb = general_rib();
    let mut rib = eb.section("rib").unwrap().clone();
    rib.formulation = Formulation { beam_theory: BeamTheory::EulerBernoulli, ..Formulation::default() };
    eb.replace_section("rib", rib).unwrap();
    for e in [abaqus::write(&eb).unwrap_err().to_string(), nastran::write(&eb).unwrap_err().to_string()] {
        assert!(e.contains("section `rib`: an Euler-Bernoulli beam is not supported in a 2D model"), "{e}");
    }

    // LS-DYNA: its 2D analyses take no beam, whatever the profile.
    let mut m = general_rib();
    let red = Formulation { integration: Integration::Reduced, ..Formulation::default() };
    let mut plate = m.section("plate").unwrap().clone();
    plate.formulation = red;
    m.replace_section("plate", plate).unwrap();
    match lsdyna::write(&m) {
        Err(Error::Unsupported { what, .. }) => assert!(what.contains("section `rib`: beams in a 2D model"), "{what}"),
        other => panic!("{other:?}"),
    }
}

#[test]
fn edge_pressures_are_the_consistent_nodal_forces() {
    // Pressure 5 on the right edge (x = 3, length 1): plane stress t = 2 gives −5 per node in X;
    // axisymmetric, the ring 2π · 3 · 1 shares 5 · 6π equally on a straight edge at fixed r.
    let m = plate(SectionKind::PlaneStress { thickness: 2.0 }, ElementKind::Quad4, Formulation::default());
    let r = m.resolve().unwrap();
    let f = edge_pressure_loads(&m, &r, ["press"]).unwrap();
    assert_eq!(f.len(), 2);
    assert!(f.values().all(|v| (v + 5.0).abs() < 1e-12), "{f:?}");
    let m = plate(SectionKind::Axisymmetric { twist: false }, ElementKind::Quad4, Formulation::default());
    let r = m.resolve().unwrap();
    let total: f64 = edge_pressure_loads(&m, &r, ["press"]).unwrap().values().sum();
    assert!((total + 5.0 * 6.0 * std::f64::consts::PI).abs() < 1e-10, "{total}");
}

/// An inclined symmetry plane through a planar beam's node: the equations hold the translation
/// along the normal and the rotation about Z (an in-plane axis of the plane), and have no term on
/// the rotations about X and Y, which a 2D model's node lacks (Abaqus B21 has no dofs 4 and 5;
/// Nastran holds them in PS = 345).
#[test]
fn inclined_symmetry_at_a_planar_beam_node_has_no_terms_on_rotations_about_x_and_y() {
    let mut m = stiffened(Formulation::default());
    m.add_set("mid", Set { nodes: vec![2], ..Set::default() }).unwrap();
    let plane = Symmetry::from_normal([1.0, -1.0, 0.0]).unwrap();
    m.add_boundary_condition("sym", BoundaryCondition::Symmetry { target: Target::Set("mid".into()), plane }).unwrap();
    m.set_boundary_condition_active("Load", "sym", true).unwrap();

    let deck = abaqus::write(&m).unwrap();
    let lines: Vec<&str> = deck.lines().collect();
    let mut dofs = Vec::new();
    for (i, _) in lines.iter().enumerate().filter(|(_, l)| **l == "*EQUATION") {
        let f: Vec<&str> = lines[i + 2].split(',').map(str::trim).collect();
        dofs.push(f.chunks(3).map(|t| t[1].parse::<u8>().unwrap()).collect::<Vec<_>>());
    }
    assert!(!dofs.is_empty() && dofs.iter().flatten().all(|d| !matches!(d, 4 | 5)), "{dofs:?}\n{deck}");
    assert!(dofs.iter().flatten().any(|d| *d == 6), "{dofs:?}");

    // Nastran: the MPC entries' components, the second field of each (grid, component, value)
    // triple of the large-field lines (16 columns per field after the 8-column name).
    let deck = nastran::write(&m).unwrap();
    let mut components = Vec::new();
    let mut in_mpc = false;
    for line in deck.lines() {
        let (head, rest) = line.split_at(8.min(line.len()));
        match head.trim() {
            "MPC*" => in_mpc = true,
            "*" if in_mpc => {}
            _ => in_mpc = false,
        }
        if in_mpc {
            let fields: Vec<String> = rest.as_bytes().chunks(16).map(|c| String::from_utf8_lossy(c).trim().to_string()).collect();
            // Fields: [SID or blank, grid, component, value] then [blank-or-grid, ...]; take the
            // small integers that follow a grid label.
            components.extend(fields.iter().filter(|f| matches!(f.as_str(), "4" | "5" | "6")).cloned());
        }
    }
    assert!(!components.is_empty(), "{deck}");
    assert!(components.iter().all(|c| c == "6"), "{components:?}\n{deck}");
}

/// A plane that leans out of a 2D model holds its nodes in the plane only: they have no motion along Z to relate.
#[test]
fn a_plane_leaning_out_of_a_2d_model_relates_no_motion_along_z() {
    let plane = Symmetry::from_normal([1.0, 0.0, 1.0]).unwrap();
    let target = || Target::Set("mid".into());
    for (condition, held) in [
        (BoundaryCondition::Antisymmetry { target: target(), plane }, vec!["1", "2"]),
        (BoundaryCondition::Symmetry { target: target(), plane }, vec!["1"]),
    ] {
        let mut m = plate(SectionKind::PlaneStress { thickness: 2.0 }, ElementKind::Quad4, Formulation::default());
        m.add_set("mid", Set { nodes: vec![2], ..Set::default() }).unwrap();
        m.add_boundary_condition("lean", condition).unwrap();
        m.set_boundary_condition_active("Load", "lean", true).unwrap();
        let deck = abaqus::write(&m).unwrap();
        let lines: Vec<&str> = deck.lines().collect();
        let mut dofs: Vec<&str> = Vec::new();
        for i in (0..lines.len()).filter(|i| lines[*i] == "*EQUATION") {
            dofs.extend(lines[i + 2].split(',').map(str::trim).skip(1).step_by(3));
        }
        dofs.sort_unstable();
        assert_eq!(dofs, held, "{deck}");
    }
}

#[test]
fn axisymmetric_elements_with_twist_in_every_format() {
    let twist = SectionKind::Axisymmetric { twist: true };
    let full = Formulation::default();
    let red = Formulation { integration: Integration::Reduced, ..Formulation::default() };
    let im = Formulation { incompatible_modes: true, ..Formulation::default() };
    for (element, f, want) in [(ElementKind::Quad4, full, "CGAX4"), (ElementKind::Quad4, red, "CGAX4R"), (ElementKind::Tri3, full, "CGAX3")] {
        let deck = abaqus::write(&plate(twist, element, f)).unwrap();
        assert!(deck.contains(&format!("*ELEMENT, TYPE={want}\n")), "{want}\n{deck}");
        assert!(deck.contains("*SOLID SECTION, ELSET=all, MATERIAL=Steel\n,\n"), "{deck}");
        assert!(deck.contains("left, ENCASTRE\n"), "{deck}");
    }
    assert!(unsupported(abaqus::write(&plate(twist, ElementKind::Quad4, im))).contains("CGAX4I"));

    // A hoop force −2 along Z at node 3 (r = 3: the moment about Y is −x F_z = 6) and a torque 12 on the right edge
    // (nodes 3 and 6, r = 3, 6 each): moments on 5.
    let mut m = plate(twist, ElementKind::Quad4, full);
    m.add_set("rim", Set { nodes: vec![3], ..Set::default() }).unwrap();
    m.add_set("top", Set { nodes: vec![5, 6], ..Set::default() }).unwrap();
    m.add_set("mid", Set { nodes: vec![2], ..Set::default() }).unwrap();
    m.add_load("ring", Load::Force { target: Target::Set("rim".into()), vector: [0.0, 0.0, -2.0], distribution: Distribution::Total }).unwrap();
    m.add_load("torque", Load::Moment { target: Target::Set("right".into()), vector: [0.0, 12.0, 0.0], distribution: Distribution::Total }).unwrap();
    m.add_boundary_condition(
        "still",
        BoundaryCondition::Displacement { target: Target::Set("top".into()), values: [None, Some(0.5), Some(0.0), None, Some(0.0), None] },
    )
    .unwrap();
    m.add_boundary_condition("mirror", BoundaryCondition::Symmetry { target: Target::Set("mid".into()), plane: Symmetry::X }).unwrap();
    for load in ["ring", "torque"] {
        m.set_load_active("Load", load, true).unwrap();
    }
    for bc in ["still", "mirror"] {
        m.set_boundary_condition_active("Load", bc, true).unwrap();
    }
    // An inclined antisymmetry plane holds the hoop motion too, which no equation of the node's
    // displacements says.
    let mut leaning = m.clone();
    let plane = Symmetry::from_normal([1.0, 1.0, 0.0]).unwrap();
    leaning.replace_boundary_condition("mirror", BoundaryCondition::Antisymmetry { target: Target::Set("mid".into()), plane }).unwrap();
    assert!(unsupported(abaqus::write(&leaning)).contains("inclined antisymmetry plane in an axisymmetric model with twist"));
    let deck = abaqus::write(&m).unwrap();
    let cload: Vec<(&str, f64)> = deck
        .lines()
        .skip_while(|l| !l.starts_with("*CLOAD"))
        .skip(1)
        .take_while(|l| !l.starts_with('*'))
        .map(|l| l.rsplit_once(", ").map(|(head, v)| (head, v.parse().unwrap())).unwrap())
        .collect();
    assert_eq!(cload.iter().map(|c| c.0).collect::<Vec<_>>(), ["3, 5", "6, 5"], "{deck}");
    assert!((cload[0].1 - 12.0).abs() < 1e-9 && (cload[1].1 - 6.0).abs() < 1e-9, "{cload:?}");
    let held = |start: &str| deck.lines().filter(|l| l.starts_with(start)).count();
    // u_z and u_θ = 0 (as φ = 0 on 5) are written, once per *BOUNDARY block each; the model's rotation 5 adds nothing.
    assert!(held("top, 2, 2, ") >= 1 && held("top, 5, 5, ") == held("top, 2, 2, "), "{deck}");
    assert_eq!((held("top, 3, 3"), held("top, 1, 1"), held("top, 4, 4"), held("top, 6, 6")), (0, 0, 0, 0), "{deck}");
    assert!(held("mid, 1, 1, ") >= 1 && held("mid, 5, 5") == 0 && held("mid, XSYMM") == 0, "{deck}");

    // A prescribed hoop displacement has no counterpart: Abaqus prescribes the twist angle.
    let mut m = plate(twist, ElementKind::Quad4, full);
    m.add_set("top", Set { nodes: vec![5, 6], ..Set::default() }).unwrap();
    m.add_boundary_condition(
        "turn",
        BoundaryCondition::Displacement { target: Target::Set("top".into()), values: [None, None, Some(0.1), None, None, None] },
    )
    .unwrap();
    m.set_boundary_condition_active("Load", "turn", true).unwrap();
    assert!(unsupported(abaqus::write(&m)).contains("hoop displacement"));

    // Nastran writes no axisymmetric elements; LS-DYNA none with twist.
    assert!(unsupported(nastran::write(&plate(twist, ElementKind::Quad4, full))).contains("differ between dialects"));
    match lsdyna::write(&plate(twist, ElementKind::Tri3, red)) {
        Err(Error::Unsupported { what, .. }) => assert!(what.contains("has no hoop displacement"), "{what}"),
        other => panic!("{other:?}"),
    }
}

/// Abaqus writes an axisymmetric shell as SAX1 with element pressures; Nastran and LS-DYNA refuse it, each naming why.
#[test]
fn axisymmetric_shells_are_sax1_with_element_pressures() {
    let mut m = Model::default();
    for (l, xyz) in [(1, [2.0, 0.0, 0.0]), (2, [2.0, 0.5, 0.0]), (3, [2.0, 1.0, 0.0])] {
        m.set_node(l, xyz).unwrap();
    }
    m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
    m.set_element(2, ElementKind::Beam2, vec![2, 3]).unwrap();
    m.add_set("shell", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
    m.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_set("press", Set { edges: vec![ElementEdge { element: 1, edge: 1 }, ElementEdge { element: 2, edge: 1 }], ..Set::default() }).unwrap();
    m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young: 210_000.0, poisson: 0.3 }), ..Material::default() }).unwrap();
    m.add_section(
        "shell",
        Section {
            set: "shell".into(),
            material: "Steel".into(),
            kind: SectionKind::AxisymmetricShell { thickness: 0.01 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_boundary_condition("hold", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.add_load("press", Load::Pressure { set: "press".into(), magnitude: 5.0 }).unwrap();
    let mut s = Step::new("Load", Procedure::Static {});
    s.boundary_conditions.insert("hold".into());
    s.loads.insert("press".into());
    m.add_step(s, None).unwrap();

    let deck = abaqus::write(&m).unwrap();
    assert!(deck.contains("*ELEMENT, TYPE=SAX1\n"), "{deck}");
    assert!(deck.contains("*SHELL SECTION, ELSET=shell, MATERIAL=Steel\n0.01\n"), "{deck}");
    assert!(deck.contains("*DLOAD, OP=NEW\n1, P, 5.0\n2, P, 5.0\n"), "{deck}");
    assert!(!deck.contains("NAME=press"), "{deck}");
    assert!(!deck.contains("*DSLOAD"), "{deck}");
    let why = unsupported(nastran::write(&m));
    assert!(
        why.contains(
            "section `shell`: axisymmetric shell beam2 elements (Nastran's conical shell CCONEAX belongs to its AXIC model of rings and harmonics, which takes no GRID and no other element; not written)"
        ),
        "{why}"
    );
    let why = unsupported(lsdyna::write(&m).map(|d| d.text));
    assert!(
        why.contains(
            "section `shell`: LS-DYNA's public manuals give the cards of its 2D axisymmetric shell (*SECTION_BEAM ELFORM 8) and not its formulation, so a deck cannot be shown to match this element; not written for beam2"
        ),
        "{why}"
    );
}

/// The plate in generalized plane strain about reference point `RP` (node 900), pulled along Z
/// on it.
fn generalized(f: Formulation) -> Model {
    let mut m = plate(SectionKind::PlaneStrain { thickness: 1.0 }, ElementKind::Quad4, f);
    m.add_reference_point("RP", fieldcraft_model::ReferencePoint { xyz: [2.0, 0.5, 0.0], label: 900 }).unwrap();
    let section = Section {
        set: "all".into(),
        material: "Steel".into(),
        kind: SectionKind::GeneralizedPlaneStrain { thickness: 1.0 },
        formulation: f,
        reference_point: Some("RP".into()),
    };
    m.replace_section("plate", section).unwrap();
    m.add_load("pull", Load::Force { target: Target::ReferencePoint("RP".into()), vector: [0.0, 0.0, 7.0], distribution: Distribution::Total })
        .unwrap();
    m.set_load_active("Load", "pull", true).unwrap();
    m
}

/// Abaqus writes generalized plane strain as CPEG elements whose section names the reference
/// node (REF NODE) and gives the initial length between the bounding planes; the reference
/// node's degree of freedom 3 takes the axial force. Nastran and LS-DYNA name what they cannot
/// write.
#[test]
fn generalized_plane_strain_in_every_deck() {
    let im = Formulation { incompatible_modes: true, ..Formulation::default() };
    let red = Formulation { integration: Integration::Reduced, ..Formulation::default() };
    for (f, want) in [(Formulation::default(), "CPEG4"), (im, "CPEG4I"), (red, "CPEG4R")] {
        let deck = abaqus::write(&generalized(f)).unwrap();
        assert!(deck.contains(&format!("*ELEMENT, TYPE={want}\n")), "{want}\n{deck}");
        assert!(deck.contains("*SOLID SECTION, ELSET=all, MATERIAL=Steel, REF NODE=900\n1.0\n"), "{deck}");
        assert!(deck.contains("\n900, "), "the reference node is written: {deck}");
        assert!(deck.contains("900, 3, 7.0"), "{deck}");
    }
    // Abaqus's fibre length t₀ + Δu_z + Δφ_x (y − Y₀) − Δφ_y (x − X₀) (Theory Guide 2016,
    // §3.2.7) has FieldCraft's signs, so a moment on the point is CLOAD on 4 and 5 as it is.
    let mut m = generalized(Formulation::default());
    m.add_load("bend", Load::Moment { target: Target::ReferencePoint("RP".into()), vector: [3.0, -2.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    m.set_load_active("Load", "bend", true).unwrap();
    let deck = abaqus::write(&m).unwrap();
    assert!(deck.contains("900, 4, 3.0") && deck.contains("900, 5, -2.0"), "{deck}");
    // An inclined plane there would hold the stretch and the rotations too.
    let plane = Symmetry::from_normal([1.0, 1.0, 0.0]).unwrap();
    let target = || Target::ReferencePoint("RP".into());
    for bc in [BoundaryCondition::Antisymmetry { target: target(), plane }, BoundaryCondition::Symmetry { target: target(), plane }] {
        let mut m = generalized(Formulation::default());
        m.add_boundary_condition("mirror", bc).unwrap();
        m.set_boundary_condition_active("Load", "mirror", true).unwrap();
        let why = unsupported(abaqus::write(&m));
        assert!(why.contains("`mirror`") && why.contains("`RP`, the reference point of a generalized plane strain section"), "{why}");
    }
    let why = unsupported(nastran::write(&generalized(Formulation::default())));
    assert!(
        why.contains(
            "section `plate`: generalized plane strain quad4 elements (MSC Nastran has no 2D solid with a reference grid; Simcenter Nastran's PGPLSN is read only by its SOL 401, which is not written; not written)"
        ),
        "{why}"
    );
    let why = unsupported(lsdyna::write(&generalized(red)).map(|d| d.text));
    assert!(
        why.contains(
            "section `plate`: LS-DYNA's 2D element forms are plane stress, plane strain and axisymmetric (ELFORM 12 to 15), none with a reference node for the out-of-plane stretch and rotations of generalized plane strain; there is no form for quad4"
        ),
        "{why}"
    );
}

/// A nonlinear static step on a generalized plane strain model: Abaqus takes CPEG elements under NLGEOM (its fibre
/// length is measured at the current position, as the model's), Nastran and LS-DYNA still refuse the section.
#[test]
fn generalized_plane_strain_in_a_nonlinear_step() {
    for nonlinear_geometry in [true, false] {
        let mut m = generalized(Formulation::default());
        let mut step = m.step("Load").unwrap().clone();
        step.procedure = fieldcraft_model::Procedure::NonlinearStatic(fieldcraft_model::NonlinearStatic { nonlinear_geometry, ..Default::default() });
        m.replace_step(step).unwrap();
        let deck = abaqus::write(&m).unwrap();
        let nlgeom = if nonlinear_geometry { "YES" } else { "NO" };
        assert!(deck.contains(&format!("*STEP, NAME=Load, NLGEOM={nlgeom}, INC=")), "{nlgeom}");
        assert!(deck.contains("*ELEMENT, TYPE=CPEG4\n"));
        assert!(deck.contains("*SOLID SECTION, ELSET=all, MATERIAL=Steel, REF NODE=900\n1.0\n"));
        assert!(deck.contains("900, 3, 7.0"));
    }
    let m = generalized(Formulation::default());
    let why = unsupported(nastran::write(&m));
    assert!(why.contains("generalized plane strain"), "{why}");
    let why = unsupported(lsdyna::write(&m).map(|d| d.text));
    assert!(why.contains("generalized plane strain"), "{why}");
}
