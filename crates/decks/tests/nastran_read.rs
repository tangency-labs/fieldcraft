//! Reading Nastran bulk data: our own decks written by hand in the three field formats, and the
//! writer's golden decks.

use fieldcraft_decks::nastran::read::{Limits, Read, read_limited};
use fieldcraft_decks::{Error, nastran};
use fieldcraft_model::units::Preset;
use fieldcraft_model::{BoundaryCondition, CouplingKind, ElementKind, Load, Procedure, SectionKind, Target};

fn si(deck: &str) -> Result<Read, Error> {
    read_limited(deck, Preset::MKgS, Limits::default())
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * a.abs().max(b.abs()).max(1.0) // unit-factors: a relative tolerance
}

fn near(a: [f64; 3], b: [f64; 3]) {
    assert!(a.iter().zip(b).all(|(a, b)| close(*a, b)), "{a:?} is not {b:?}");
}

const HEAD: &str = "SOL 101\nCEND\nSUBCASE 1\n  SUBTITLE = Push\n  SPC = 1\n  LOAD = 2\nBEGIN BULK\n";

/// One tetrahedron held at its base and pushed at its tip.
const TETRA: &str = "\
GRID,1,,0.,0.,0.
GRID,2,,1.,0.,0.
GRID,3,,0.,1.,0.
GRID,4,,0.,0.,1.
CTETRA,1,5,1,2,3,4
PSOLID,5,7
MAT1,7,2.1+11,,.3,7850.
SPC1,1,123,1,THRU,3
FORCE,2,4,,2.,0.,0.,-3.
";

fn tetra(more: &str) -> String {
    format!("{HEAD}{TETRA}{more}ENDDATA\n")
}

#[test]
fn a_deck_becomes_a_model_with_its_step() {
    let r = si(&tetra("")).unwrap();
    assert!(!r.incomplete && r.unread_count == 0, "{:?}", r.unread);
    let m = &r.model;
    assert_eq!((m.nodes().len(), m.elements().len()), (4, 1));
    assert_eq!(m.element(1).unwrap().kind, ElementKind::Tet4);
    assert_eq!(m.materials()["MAT1-7"].density, Some(7850.0));
    assert_eq!(m.sections().len(), 1);
    let step = m.step("Push").unwrap();
    assert!(matches!(step.procedure, Procedure::Static {}));
    assert_eq!((step.boundary_conditions.len(), step.loads.len()), (1, 1));
    let Some(Load::Force { vector, .. }) = m.loads().values().next() else { panic!("no force") };
    near(*vector, [0.0, 0.0, -6.0]);
    let Some(BoundaryCondition::Displacement { target: Target::Set(set), values }) = m.boundary_conditions().values().next() else {
        panic!("no support")
    };
    assert_eq!(m.sets()[set].nodes, [1, 2, 3]);
    assert_eq!(*values, [Some(0.0), Some(0.0), Some(0.0), None, None, None]);
}

#[test]
fn the_three_field_formats_and_tabs_say_the_same() {
    let free = si(&tetra("")).unwrap().model;
    let small = format!(
        "{HEAD}{}",
        "\
GRID    1               0.      0.      0.
GRID    2               1.      0.      0.
GRID    3               0.      1.      0.
GRID    4               0.      0.      1.
CTETRA  1       5       1       2       3       4
PSOLID  5       7
MAT1    7       2.1+11          .3      7850.
SPC1    1       123     1       THRU    3
FORCE   2       4               2.      0.      0.      -3.
"
    );
    assert_eq!(si(&small).unwrap().model, free);
    let tabs = small.replace("GRID    2               1.", "GRID\t2\t\t1.");
    assert_ne!(tabs, small);
    assert_eq!(si(&tabs).unwrap().model, free);
    let large = small.replace(
        "GRID    2               1.      0.      0.\n",
        "GRID*   2                               1.0D0           0.              *G2\n*G2     0.\n",
    );
    assert_ne!(large, small);
    assert_eq!(si(&large).unwrap().model, free);
}

#[test]
fn numbers_are_converted_from_the_decks_units() {
    let m = read_limited(&tetra(""), Preset::MmTonneS, Limits::default()).unwrap().model;
    assert!((m.node(2).unwrap().xyz[0] - 0.001).abs() < 1e-15, "{:?}", m.node(2));
}

#[test]
fn points_in_nested_cylindrical_and_spherical_systems() {
    // System 1: cylindrical about the global x axis, its origin at (1, 0, 0), θ from y. System 2
    // stands on it: its origin at r 2, θ 90°, which is (1, 0, 2).
    let r = si("\
BEGIN BULK
CORD2C,1,,1.,0.,0.,2.,0.,0.
,1.,1.,0.
CORD2R,2,1,2.,90.,0.,2.,90.,1.
,3.,90.,0.
CORD2S,3,,0.,0.,0.,0.,0.,1.
,1.,0.,0.
GRID,1,1,2.,0.,3.
GRID,2,2,1.,0.,1.
GRID,3,3,2.,90.,90.
")
    .unwrap();
    let at = |n: u32| r.model.node(n).unwrap().xyz;
    near(at(1), [4.0, 2.0, 0.0]);
    near(at(2), [2.0, 0.0, 3.0]);
    near(at(3), [0.0, 2.0, 0.0]);
}

#[test]
fn load_combinations_scale_their_sets() {
    let deck = tetra("GRAV,3,,9.,0.,0.,-1.\nRFORCE,4,,,2.,0.,0.,3.\nLOAD,9,2.,1.,2,.5,3,2.,4\n").replace("LOAD = 2", "LOAD = 9");
    let r = si(&deck).unwrap();
    assert!(!r.incomplete, "{:?}", r.unread);
    let step = r.model.step("Push").unwrap();
    assert_eq!(step.loads.len(), 3);
    for name in &step.loads {
        match &r.model.loads()[name] {
            Load::Force { vector, .. } => near(*vector, [0.0, 0.0, -12.0]),
            Load::Gravity { acceleration, .. } => near(*acceleration, [0.0, 0.0, -9.0]),
            // Six revolutions per second, and four times the force.
            Load::Centrifugal { angular_velocity, axis, .. } => {
                assert!(close(*angular_velocity, 24.0 * std::f64::consts::PI), "{angular_velocity}");
                near(*axis, [0.0, 0.0, 1.0]);
            }
            other => panic!("{other:?}"),
        }
    }
}

#[test]
fn a_rigid_element_becomes_a_coupling_with_a_reference_point() {
    let r = si(&tetra("GRID,50,,0.,0.,2.\nRBE2,8,50,123456,4\nCONM2,9,50,,3.\n")).unwrap();
    assert!(!r.incomplete, "{:?}", r.unread);
    let m = &r.model;
    assert_eq!((m.nodes().len(), m.reference_points().len(), m.masses().len()), (4, 1, 1));
    let coupling = &m.couplings()["RBE2-8"];
    assert_eq!(coupling.kind, CouplingKind::Kinematic);
    assert_eq!(m.sets()[&coupling.set].nodes, [4]);
}

#[test]
fn what_is_not_read_is_listed_with_its_line() {
    let deck = tetra("MPC,3,1,1,1.,2,1,-1.\nPARAM,GRDPNT,0\nPLOTEL,90,1,2\n");
    let r = si(&deck).unwrap();
    assert!(r.incomplete);
    let line = deck.lines().position(|l| l.starts_with("MPC")).unwrap() + 1;
    let first = &r.unread[0];
    assert_eq!((first.entry.as_str(), first.line, first.affects), ("MPC", line, true));
    assert_eq!(r.unread_count, 2);
    assert!(!r.unread[1].affects);
}

#[test]
fn broken_decks_are_errors_with_their_line() {
    for (more, says) in [
        ("GRID,1,,0.,0.,0.\n", "grid 1 is defined twice"),
        ("CTETRA,2,5,1,2,3,99\n", "99"),
        ("CTETRA,2,6,1,2,3,4\n", "property 6"),
        ("PSOLID,8,9\n", "material 9"),
        ("GRID,9,4,0.,0.,0.\n", "coordinate system 4"),
        ("CORD2R,4,4,0.,0.,0.,0.,0.,1.\n,1.,0.,0.\n", "defined in itself"),
        ("GRID,9,,x,0.,0.\n", "not a number"),
        ("GRID,9,,1.+999,0.,0.\n", "not a number"),
        ("SPC1,1,127,1\n", "components"),
        ("SPC1,1,1,3,THRU,1\n", "backwards"),
        ("SPC1,1,1,1,THRU,99999999\n", "labels"),
    ] {
        let e = si(&tetra(more)).unwrap_err().to_string();
        assert!(e.starts_with("Nastran input line ") && e.contains(says), "{more}: {e}");
    }
}

#[test]
fn hostile_text_never_panics() {
    let deck = tetra("RBE3,8,,50,123456,1.,123,1\nPBEAM,3,7,1.,1.,1.,,1.\nCBAR,4,3,1,2,0.,0.,1.\n");
    for end in (0..deck.len()).step_by(3) {
        let _ = si(&deck[..end]);
    }
    for k in 0..deck.len() {
        let mut bytes = deck.clone().into_bytes();
        bytes[k] = b",*+-9 \n"[k % 7];
        let _ = si(&String::from_utf8(bytes).unwrap());
    }
}

#[test]
fn the_writers_decks_read_back() {
    let grids = |deck: &str| {
        deck.lines().filter(|l| l.starts_with("GRID") || l.starts_with("CHEXA") || l.starts_with("CQUAD") || l.starts_with("CBEAM")).count()
    };
    for (name, deck) in [
        ("cantilever", include_str!("golden/nastran/cantilever.bdf")),
        ("general_frame", include_str!("golden/nastran/general_frame.bdf")),
        ("modes", include_str!("golden/nastran/modes.bdf")),
        ("plate", include_str!("golden/nastran/plate.bdf")),
    ] {
        let r = read_limited(deck, Preset::MmTonneS, Limits::default()).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(!r.incomplete, "{name}: {:?}", r.unread);
        let material = if name == "plate" { "Aluminium" } else { "Steel" };
        assert!(r.model.materials().contains_key(material), "{name}");
        assert_eq!(r.model.steps().len(), 1, "{name}");
        let again = nastran::write(&r.model, Preset::MmTonneS).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(grids(&again), grids(deck), "{name}");
        let back = read_limited(&again, Preset::MmTonneS, Limits::default()).unwrap_or_else(|e| panic!("{name}: {e}")).model;
        let places = |m: &fieldcraft_model::Model| m.nodes().iter().map(|(l, n)| (*l, n.xyz.map(|x| (x * 1e6).round()))).collect::<Vec<_>>();
        let topology = |m: &fieldcraft_model::Model| m.elements().iter().map(|(l, e)| (*l, e.nodes.clone())).collect::<Vec<_>>();
        assert_eq!(places(&back), places(&r.model), "{name}");
        assert_eq!(topology(&back), topology(&r.model), "{name}");
        assert_eq!(back.sections().len(), r.model.sections().len(), "{name}");
    }
    let frame = read_limited(include_str!("golden/nastran/general_frame.bdf"), Preset::MmTonneS, Limits::default()).unwrap().model;
    let Some(SectionKind::Beam { orientation, .. }) = frame.sections().get("column").map(|s| &s.kind) else { panic!("no column") };
    near(*orientation, [0.0, 1.0, 0.0]);
}
