//! `*PLASTIC` import: the writer's forms read back and write again unchanged; every other form
//! stays unread with a line-numbered reason and never fails the read.
use super::*;
use fieldcraft_model::materials::MAX_TABLE_POINTS;
use fieldcraft_model::{Hardening, HardeningPoint, Plastic};

/// A one-tet model whose material `Steel` (SI) takes the `*PLASTIC` block `plastic` (none when
/// empty).
fn deck(plastic: &str) -> String {
    let plastic = if plastic.is_empty() { String::new() } else { format!("{plastic}\n") };
    format!(
        "*NODE\n1,0,0,0\n2,1,0,0\n3,0,1,0\n4,0,0,1\n*ELEMENT,TYPE=C3D4,ELSET=All\n10,1,2,3,4\n*MATERIAL,NAME=Steel\n*ELASTIC\n2.1E11,0.3\n{plastic}*SOLID SECTION,ELSET=All,MATERIAL=Steel\n,\n"
    )
}

/// The line of the `*PLASTIC` keyword in [`deck`].
const PLASTIC_LINE: usize = 11;

fn points(list: &[(f64, f64)]) -> Vec<HardeningPoint> {
    list.iter().map(|&(strain, stress)| HardeningPoint { strain, stress }).collect()
}

#[test]
fn own_writer_plasticity_reads_back_and_writes_again_unchanged() {
    let table = points(&[(0.0, 250e6), (0.05, 300e6), (0.2, 350e6)]);
    for (written, expected) in [
        // A bilinear law comes back as the two-point table the deck holds (the same law up to
        // the writer's reach, and the deck cannot tell them apart).
        (
            Plastic::Bilinear { yield_stress: 250e6, hardening_modulus: 1e9, hardening: Hardening::Isotropic },
            Plastic::Table { points: points(&[(0.0, 250e6), (crate::abaqus::BILINEAR_REACH, 1.025e10)]) },
        ),
        (
            Plastic::Bilinear { yield_stress: 250e6, hardening_modulus: 0.0, hardening: Hardening::Isotropic },
            Plastic::Bilinear { yield_stress: 250e6, hardening_modulus: 0.0, hardening: Hardening::Isotropic },
        ),
        (
            Plastic::Bilinear { yield_stress: 250e6, hardening_modulus: 1e9, hardening: Hardening::Kinematic },
            Plastic::Bilinear { yield_stress: 250e6, hardening_modulus: 1e9, hardening: Hardening::Kinematic },
        ),
        (Plastic::Table { points: table.clone() }, Plastic::Table { points: table }),
    ] {
        for preset in [Preset::MKgS, Preset::MmTonneS] {
            let load = || fieldcraft_model::Step::new("Load", fieldcraft_model::Procedure::Static { inertia_relief: false });
            let mut source = read(&deck("")).unwrap().model;
            let steel = source.material("Steel").unwrap().clone();
            source.replace_material("Steel", Material { plastic: Some(written.clone()), ..steel }).unwrap();
            source.add_step(load(), None).unwrap();
            let text = super::super::write(&source, preset).unwrap();
            // The model data alone: the step stays in the unread report, the plasticity does not.
            let mut got = read_in(&text, preset).unwrap();
            assert_eq!(got.model.material("Steel").unwrap().plastic.as_ref(), Some(&expected), "{written:?} in {preset:?}:\n{text}");
            assert!(got.unknown.iter().all(|u| u.keyword != "PLASTIC"), "{:?}", got.unknown);
            assert!(got.warnings.iter().all(|w| !w.contains("PLASTIC")), "{:?}", got.warnings);
            got.model.add_step(load(), None).unwrap();
            assert_eq!(super::super::write(&got.model, preset).unwrap(), text, "{written:?} in {preset:?}");
        }
    }
}

#[test]
fn handwritten_plasticity_maps_each_supported_form() {
    let cases = [
        ("*PLASTIC\n250E6,0\n300E6,0.1", Plastic::Table { points: points(&[(0.0, 250e6), (0.1, 300e6)]) }),
        ("*plastic, hardening=isotropic\n250E6,0.\n300E6,1D-1,", Plastic::Table { points: points(&[(0.0, 250e6), (0.1, 300e6)]) }),
        // An omitted plastic strain is zero.
        ("*PLASTIC\n250E6", Plastic::Bilinear { yield_stress: 250e6, hardening_modulus: 0.0, hardening: Hardening::Isotropic }),
        (
            "*PLASTIC,HARDENING=KINEMATIC\n250E6,0\n350E6,0.5",
            Plastic::Bilinear { yield_stress: 250e6, hardening_modulus: 2e8, hardening: Hardening::Kinematic },
        ),
        ("*PLASTIC,HARDENING=KINEMATIC\n250E6,", Plastic::Bilinear { yield_stress: 250e6, hardening_modulus: 0.0, hardening: Hardening::Kinematic }),
    ];
    for (block, expected) in cases {
        let got = read(&deck(block)).unwrap();
        assert_eq!(got.model.material("Steel").unwrap().plastic, Some(expected), "{block}");
        assert_eq!(got.unknown_count, 0, "{block}: {:?}", got.unknown);
    }
    // Stresses are in the deck's preset; strains have no unit.
    let got = read_in(&deck("*PLASTIC\n250,0\n300,0.1"), Preset::MmTonneS).unwrap();
    assert_eq!(got.model.material("Steel").unwrap().plastic, Some(Plastic::Table { points: points(&[(0.0, 250e6), (0.1, 300e6)]) }));
}

#[test]
fn other_plasticity_stays_unread_at_its_line_with_its_reason() {
    let long = format!("*PLASTIC\n250E6,0\n{}", (1..=MAX_TABLE_POINTS).map(|i| format!("{}E6,{i}", 250 + i)).collect::<Vec<_>>().join("\n"));
    let cases: Vec<(String, &str, Vec<(&str, usize)>)> = vec![
        ("*PLASTIC,HARDENING=COMBINED\n250E6,0".into(), "HARDENING=COMBINED", vec![]),
        ("*PLASTIC,HARDENING=JOHNSON COOK\n90,292,0.31,1.09,1356,294".into(), "HARDENING=JOHNSON COOK", vec![]),
        ("*PLASTIC,HARDENING\n250E6,0".into(), "needs a value", vec![]),
        ("*PLASTIC,RATE=0.1\n250E6,0".into(), "parameter RATE", vec![]),
        ("*PLASTIC\n250E6,0,20\n300E6,0.1,20".into(), "temperature", vec![]),
        ("*PLASTIC".into(), "no data lines", vec![]),
        ("*PLASTIC,HARDENING=KINEMATIC\n250E6,0\n300E6,0.1\n350E6,0.2".into(), "at most 2", vec![]),
        ("*PLASTIC,HARDENING=KINEMATIC\n250E6,0.1\n300E6,0.2".into(), "plastic strain 0", vec![]),
        ("*PLASTIC,HARDENING=KINEMATIC\n250E6,0\n200E6,0.1".into(), "hardening modulus", vec![]),
        ("*PLASTIC\n250E6,0.01\n300E6,0.1".into(), "starts at plastic strain 0", vec![]),
        ("*PLASTIC\n250E6,0\n300E6,0.1\n350E6,0.1".into(), "must increase", vec![]),
        ("*PLASTIC\n-250E6,0".into(), "yield stress", vec![]),
        ("*PLASTIC\nNaN,0".into(), "non-finite", vec![]),
        ("*PLASTIC\n250E6,0\n1E400,0.1".into(), "data line 13", vec![]),
        ("*PLASTIC\nsteel,0".into(), "invalid number", vec![]),
        ("*PLASTIC\n\"250,0".into(), "unterminated", vec![]),
        (long, "data lines is not read", vec![]),
        ("*PLASTIC\n250E6,0\n*RATE DEPENDENT,TYPE=POWER LAW\n40.4,5".into(), "*RATE DEPENDENT", vec![("RATEDEPENDENT", PLASTIC_LINE + 2)]),
        ("*PLASTIC\n250E6,0\n*POTENTIAL\n1.0,1.0,1.0,1.0,1.0,1.0".into(), "*POTENTIAL", vec![("POTENTIAL", PLASTIC_LINE + 2)]),
        (
            "*PLASTIC\n250E6,0\n*ANNEAL TEMPERATURE\n800\n*RATE DEPENDENT,TYPE=POWER LAW\n40.4,5".into(),
            "*RATE DEPENDENT",
            vec![("ANNEALTEMPERATURE", PLASTIC_LINE + 2), ("RATEDEPENDENT", PLASTIC_LINE + 4)],
        ),
        (
            "*PLASTIC\n250E6,0\n*ANNEAL TEMPERATURE\n800\n*POTENTIAL\n1.0,1.0,1.0,1.0,1.0,1.0".into(),
            "*POTENTIAL",
            vec![("ANNEALTEMPERATURE", PLASTIC_LINE + 2), ("POTENTIAL", PLASTIC_LINE + 4)],
        ),
        ("*PLASTIC\n250E6,0\n*PLASTIC,RATE=100\n400E6,0".into(), "*PLASTIC, RATE", vec![("PLASTIC", PLASTIC_LINE + 2)]),
        (
            "*PLASTIC\n250E6,0\n*ANNEAL TEMPERATURE\n800\n*PLASTIC,RATE=100\n400E6,0".into(),
            "*PLASTIC, RATE",
            vec![("ANNEALTEMPERATURE", PLASTIC_LINE + 2), ("PLASTIC", PLASTIC_LINE + 4)],
        ),
    ];
    for (block, reason, extra_unknown) in cases {
        let got = read(&deck(&block)).unwrap();
        let steel = got.model.material("Steel").unwrap();
        assert!(steel.plastic.is_none(), "{block}");
        assert_eq!(steel.elastic, Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), "{block}");
        let mut expected_unknown = vec![Unknown { keyword: "PLASTIC".into(), line: PLASTIC_LINE }];
        expected_unknown.extend(extra_unknown.into_iter().map(|(k, line)| Unknown { keyword: k.into(), line }));
        assert_eq!(got.unknown, expected_unknown, "{block}");
        assert_eq!(got.unknown_count, expected_unknown.len(), "{block}");
        let warning = got
            .warnings
            .iter()
            .find(|w| w.starts_with(&format!("line {PLASTIC_LINE}:")) && w.contains("*PLASTIC is unread"))
            .unwrap_or_else(|| panic!("{block}: {:?}", got.warnings));
        assert!(warning.contains(reason), "{block}: {warning}");
    }
    // `*POTENTIAL` preserves the active material context for subsequent definitions.
    let got = read(&deck("*PLASTIC\n250E6,0\n*POTENTIAL\n1,1,1,1,1,1\n*DENSITY\n7850")).unwrap();
    let steel = got.model.material("Steel").unwrap();
    assert!(steel.plastic.is_none());
    assert_eq!(steel.density, Some(7850.0));
}

#[test]
fn plasticity_without_a_material_or_isotropic_elasticity_stays_unread_in_line_order() {
    // Outside a material, and a second block in one material.
    let got = read("*PLASTIC\n250E6,0\n*MATERIAL,NAME=M\n*ELASTIC\n2E11,0.3\n*PLASTIC\n250E6,0\n*PLASTIC\n300E6,0\n").unwrap();
    assert_eq!(
        got.model.material("M").unwrap().plastic,
        Some(Plastic::Bilinear { yield_stress: 250e6, hardening_modulus: 0.0, hardening: Hardening::Isotropic })
    );
    assert_eq!(got.unknown.iter().map(|u| u.line).collect::<Vec<_>>(), vec![1, 8]);
    assert!(got.warnings.first().is_some_and(|w| w.starts_with("line 1:") && w.contains("outside")), "{:?}", got.warnings);
    assert!(got.warnings.get(1).is_some_and(|w| w.starts_with("line 8:") && w.contains("second")), "{:?}", got.warnings);
    // Engineering constants (and no elasticity, with a density) keep the material but not its
    // plasticity, which is reported where it stands among the other unread keywords.
    let text = "*MATERIAL,NAME=Ortho\n*ELASTIC,TYPE=ENGINEERING CONSTANTS\n2E11,1E11,1E11,0.3,0.3,0.3,8E10,4E10,4E10\n*PLASTIC\n250E6,0\n*CONDUCTIVITY\n40\n\
                *MATERIAL,NAME=Bare\n*PLASTIC\n250E6,0\n*DENSITY\n7850\n*EXPANSION\n1E-5\n";
    let got = read(text).unwrap();
    for name in ["Ortho", "Bare"] {
        assert!(got.model.material(name).unwrap().plastic.is_none(), "{name}");
    }
    let unread: Vec<_> = got.unknown.iter().map(|u| (u.keyword.as_str(), u.line)).collect();
    assert_eq!(unread, vec![("PLASTIC", 4), ("CONDUCTIVITY", 6), ("PLASTIC", 9), ("EXPANSION", 13)]);
    assert_eq!(got.unknown_all, got.unknown);
    assert_eq!(got.unknown_count, 4);
    for (line, name) in [(4, "Ortho"), (9, "Bare")] {
        assert!(
            got.warnings.iter().any(|w| w.starts_with(&format!("line {line}:")) && w.contains(&format!("`{name}` needs isotropic"))),
            "{:?}",
            got.warnings
        );
    }
}

#[test]
fn truncated_plastic_decks_never_panic() {
    let text = deck("*PLASTIC,HARDENING=KINEMATIC\n250E6,0\n350E6,0.5\n*MATERIAL,NAME=T\n*ELASTIC\n2E11,0.3\n*PLASTIC\n250E6,0\n300E6,0.1");
    for end in 0..=text.len() {
        let _ = read(text.get(..end).unwrap_or_default());
    }
}

#[test]
fn unread_plastic_warnings_do_not_hide_unread_surface_warnings() {
    let mut text = "*NODE\n1,0,0,0\n*NSET,NSET=Root\n1\n".to_string();
    for i in 0..MAX_UNKNOWN_SHOWN {
        text.push_str(&format!("*MATERIAL,NAME=M{i}\n*ELASTIC\n2E11,0.3\n*PLASTIC,HARDENING=COMBINED\n250E6,0\n"));
    }
    text.push_str("*SURFACE,NAME=S,TYPE=NODE\nRoot\n");
    let got = read(&text).unwrap();
    assert_eq!(got.unknown_count, MAX_UNKNOWN_SHOWN + 1);
    assert!(got.warnings.iter().any(|w| w.contains("*SURFACE TYPE=NODE is unread")), "{:?}", got.warnings);
}
