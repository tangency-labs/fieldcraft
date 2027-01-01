//! `*HYPERELASTIC` import: the writer's forms read back and write again; every other form stays
//! unread with a line-numbered reason and never fails the read.
use super::*;
use fieldcraft_model::{Hyperelastic, NonlinearStatic, Procedure, Step};

/// A one-tet model whose material `Rubber` (in SI) takes the `*HYPERELASTIC` block `hyper` (none
/// when empty) and keeps `*DENSITY` so unread hyperelasticity leaves the material valid.
fn deck(hyper: &str) -> String {
    let hyper = if hyper.is_empty() { String::new() } else { format!("{hyper}\n") };
    format!(
        "*NODE\n1,0,0,0\n2,1,0,0\n3,0,1,0\n4,0,0,1\n*ELEMENT,TYPE=C3D4,ELSET=All\n10,1,2,3,4\n*MATERIAL,NAME=Rubber\n{hyper}*DENSITY\n1100\n*SOLID SECTION,ELSET=All,MATERIAL=Rubber\n,\n"
    )
}

/// The line of the `*HYPERELASTIC` keyword in [`deck`].
const HYPER_LINE: usize = 9;

fn close(a: f64, b: f64, tol: f64) -> bool {
    a.is_finite() && b.is_finite() && (a - b).abs() <= tol * a.abs().max(b.abs()).max(1.0)
}

fn close_material(got: &Material, expected_elastic: Elastic, expected_hyper: Hyperelastic) {
    let Some(Elastic::Isotropic { young: gy, poisson: gp }) = got.elastic else {
        panic!("expected isotropic elasticity, got {:?}", got.elastic);
    };
    let Elastic::Isotropic { young: ey, poisson: ep } = expected_elastic else {
        panic!("expected isotropic elasticity, got {expected_elastic:?}");
    };
    assert!(close(gy, ey, 1e-12), "young: got {gy}, expected {ey}");
    assert!(close(gp, ep, 1e-12), "poisson: got {gp}, expected {ep}");
    match (got.hyperelastic, expected_hyper) {
        (Some(Hyperelastic::NeoHookean {}), Hyperelastic::NeoHookean {}) => {}
        (Some(Hyperelastic::MooneyRivlin { c01: g }), Hyperelastic::MooneyRivlin { c01: e }) => {
            assert!(close(g, e, 1e-12), "c01: got {g}, expected {e}");
        }
        (Some(Hyperelastic::Yeoh { c20: g20, c30: g30 }), Hyperelastic::Yeoh { c20: e20, c30: e30 }) => {
            assert!(close(g20, e20, 1e-12), "c20: got {g20}, expected {e20}");
            assert!(close(g30, e30, 1e-12), "c30: got {g30}, expected {e30}");
        }
        other => panic!("hyperelastic mismatch: {other:?}"),
    }
}

#[test]
fn own_writer_hyperelasticity_reads_back_and_writes_again() {
    let young = 3.0e6;
    let poisson = 0.45;
    let (shear, _) = Hyperelastic::moduli(young, poisson);
    let elastic = Elastic::Isotropic { young, poisson };
    for hyper in [
        Hyperelastic::NeoHookean {},
        Hyperelastic::MooneyRivlin { c01: 0.2 * shear },
        Hyperelastic::MooneyRivlin { c01: 0.0 },
        Hyperelastic::Yeoh { c20: -0.05 * shear, c30: 0.005 * shear },
    ] {
        for preset in [Preset::MKgS, Preset::MmTonneS] {
            let nl_step = || Step::new("Load", Procedure::NonlinearStatic(NonlinearStatic::default()));
            let mut source = read(&deck("")).unwrap().model;
            let rubber = source.material("Rubber").unwrap().clone();
            source.replace_material("Rubber", Material { elastic: Some(elastic), hyperelastic: Some(hyper), ..rubber }).unwrap();
            source.add_step(nl_step(), None).unwrap();
            let text = super::super::write(&source, preset).unwrap();
            assert!(text.contains("*HYPERELASTIC") && !text.contains("*ELASTIC"), "{text}");

            let mut got = read_in(&text, preset).unwrap();
            let imported = got.model.material("Rubber").unwrap();
            close_material(imported, elastic, hyper);
            assert_eq!(imported.density, Some(1100.0));
            assert!(got.unknown.iter().all(|u| u.keyword != "HYPERELASTIC"), "{:?}", got.unknown);
            assert!(got.warnings.iter().all(|w| !w.contains("HYPERELASTIC")), "{:?}", got.warnings);

            got.model.add_step(nl_step(), None).unwrap();
            let rewritten = super::super::write(&got.model, preset).unwrap();
            let again = read_in(&rewritten, preset).unwrap();
            close_material(again.model.material("Rubber").unwrap(), elastic, hyper);
            assert!(again.unknown.iter().all(|u| u.keyword != "HYPERELASTIC"), "{:?}", again.unknown);
            assert!(rewritten.contains("*HYPERELASTIC") && !rewritten.contains("*ELASTIC"));
            assert_eq!(got.model.nodes(), source.nodes());
            assert_eq!(got.model.elements(), source.elements());
        }
    }
}

#[test]
fn mooney_rivlin_with_zero_c10_reads_and_inverts() {
    // C10 = 0, C01 = 0.5, D1 = 2.0 => μ = 1.0, κ = 1.0 => E = 2.25, ν = 0.125.
    let got = read(&deck("*HYPERELASTIC, MOONEY-RIVLIN\n0.0, 0.5, 2.0")).unwrap();
    let m = got.model.material("Rubber").unwrap();
    close_material(m, Elastic::Isotropic { young: 2.25, poisson: 0.125 }, Hyperelastic::MooneyRivlin { c01: 0.5 });
    assert_eq!(got.unknown_count, 0, "{:?}", got.unknown);

    // Pure-C01 inputs where E / (2(1 + ν)) rounds a fraction of an ulp below 2*C01 still read.
    for (c01, d1) in [(0.1, 0.6), (0.3, 0.7), (0.7, 2.6), (1.3, 0.001)] {
        let block = format!("*HYPERELASTIC, MOONEY-RIVLIN\n0.0, {c01}, {d1}");
        let got = read(&deck(&block)).unwrap();
        let m = got.model.material("Rubber").unwrap();
        let shear = 2.0 * c01;
        let bulk = 2.0 / d1;
        let r = shear / bulk;
        let expected_elastic = Elastic::Isotropic { young: 9.0 * shear / (3.0 + r), poisson: 0.5 - (1.5 * r) / (3.0 + r) };
        close_material(m, expected_elastic, Hyperelastic::MooneyRivlin { c01 });
        assert_eq!(got.unknown_count, 0, "{block}: {:?}", got.unknown);
    }

    // Tiny positive C10 that rounds away in C10 + C01 retains the bounded rounding allowance.
    let got = read(&deck("*HYPERELASTIC, MOONEY-RIVLIN\n1e-18, 0.1, 0.6")).unwrap();
    let m = got.model.material("Rubber").unwrap();
    let (shear, bulk) = (0.2, 2.0 / 0.6);
    let r = shear / bulk;
    close_material(
        m,
        Elastic::Isotropic { young: shear * (9.0 / (3.0 + r)), poisson: 0.5 - (1.5 * r) / (3.0 + r) },
        Hyperelastic::MooneyRivlin { c01: 0.1 },
    );
    assert_eq!(got.unknown_count, 0, "{:?}", got.unknown);

    // Small positive C10 near the auxetic limit still reads when μ/2 rounds below C01.
    let (aux_mu, aux_k) = Hyperelastic::moduli(1.0, -0.99);
    let aux_c01 = aux_mu / 2.0;
    let aux_d1 = 2.0 / aux_k;
    let aux_block = format!("*HYPERELASTIC, MOONEY-RIVLIN\n1e-18, {aux_c01:.17e}, {aux_d1:.17e}");
    let got = read(&deck(&aux_block)).unwrap();
    close_material(
        got.model.material("Rubber").unwrap(),
        Elastic::Isotropic { young: 1.0, poisson: -0.99 },
        Hyperelastic::MooneyRivlin { c01: aux_c01 },
    );
    assert_eq!(got.unknown_count, 0, "{aux_block}: {:?}", got.unknown);
}

#[test]
fn handwritten_hyperelastic_maps_each_supported_form_and_unit_preset() {
    // μ = 2.0, κ = 4.0 (C10 = 1.0, D1 = 0.5) => r = μ/κ = 0.5 => E = 18/3.5, ν = 2/7.
    let expected_elastic = Elastic::Isotropic { young: 18.0 / 3.5, poisson: 2.0 / 7.0 };
    let cases = [
        ("*HYPERELASTIC, NEO HOOKE\n1.0, 0.5", expected_elastic, Hyperelastic::NeoHookean {}),
        ("*hyperelastic, neo hooke\n1.D0, 5D-1,", expected_elastic, Hyperelastic::NeoHookean {}),
        ("*HYPERELASTIC, MOONEY-RIVLIN\n0.6, 0.4, 0.5", expected_elastic, Hyperelastic::MooneyRivlin { c01: 0.4 }),
        ("*hyperelastic, mooney - rivlin\n0.6, 0.4, 0.5,", expected_elastic, Hyperelastic::MooneyRivlin { c01: 0.4 }),
        ("*HYPERELASTIC, MOONEY-RIVLIN\n1.0, , 0.5", expected_elastic, Hyperelastic::MooneyRivlin { c01: 0.0 }),
        ("*HYPERELASTIC, YEOH\n1.0, -0.1, 0.02, 0.5", expected_elastic, Hyperelastic::Yeoh { c20: -0.1, c30: 0.02 }),
        ("*hyperelastic, yeoh\n1.0, -0.1, 0.02, 0.5, 0.0, 0.0", expected_elastic, Hyperelastic::Yeoh { c20: -0.1, c30: 0.02 }),
        ("*HYPERELASTIC, YEOH\n1.0, , , 0.5", expected_elastic, Hyperelastic::Yeoh { c20: 0.0, c30: 0.0 }),
        // Auxetic case: μ = 2.0, κ = 1.0 (C10 = 1.0, D1 = 2.0) => E = 3.6, ν = -0.1.
        ("*HYPERELASTIC, NEO HOOKE\n1.0, 2.0", Elastic::Isotropic { young: 3.6, poisson: -0.1 }, Hyperelastic::NeoHookean {}),
    ];
    for (block, elastic, hyper) in cases {
        let got = read(&deck(block)).unwrap();
        close_material(got.model.material("Rubber").unwrap(), elastic, hyper);
        assert_eq!(got.unknown_count, 0, "{block}: {:?}", got.unknown);
    }

    // In mm-t-s-N-MPa: C10 = 1.0 MPa, C20 = -0.1 MPa, C30 = 0.02 MPa, D1 = 0.5 MPa^-1 (κ = 4 MPa).
    let got = read_in(&deck("*HYPERELASTIC, YEOH\n1.0, -0.1, 0.02, 0.5, 0, 0"), Preset::MmTonneS).unwrap();
    close_material(
        got.model.material("Rubber").unwrap(),
        Elastic::Isotropic { young: 18.0e6 / 3.5, poisson: 2.0 / 7.0 },
        Hyperelastic::Yeoh { c20: -0.1e6, c30: 0.02e6 },
    );
    assert_eq!(got.unknown_count, 0, "{:?}", got.unknown);
}

#[test]
fn unsupported_and_invalid_hyperelastic_stays_unread_at_its_line_with_reason() {
    let cases = [
        ("*HYPERELASTIC\n1.0, 0.5", "needs one of"),
        ("*HYPERELASTIC, POLYNOMIAL, N=1\n1.0, 0.0, 0.5", "POLYNOMIAL"),
        ("*HYPERELASTIC, OGDEN, N=1\n1.0, 2.0, 0.5", "OGDEN"),
        ("*HYPERELASTIC, ARRUDA-BOYCE\n1.0, 3.0, 0.5", "ARRUDA-BOYCE"),
        ("*HYPERELASTIC, MARLOW\n", "MARLOW"),
        ("*HYPERELASTIC, REDUCED POLYNOMIAL, N=2\n1.0, 0.1, 0.5", "REDUCEDPOLYNOMIAL"),
        ("*HYPERELASTIC, VAN DER WAALS\n1.0, 5.0, 0.1, 0.0, 0.5", "VANDERWAALS"),
        ("*HYPERELASTIC, NEO HOOKE, TEST DATA INPUT\n", "TESTDATAINPUT"),
        ("*HYPERELASTIC, NEO HOOKE, MODULI=LONG TERM\n1.0, 0.5", "MODULI"),
        ("*HYPERELASTIC, YEOH, N=3\n1.0, -0.1, 0.01, 0.5", "parameter N"),
        ("*HYPERELASTIC, NEO HOOKE, POISSON=0.45\n1.0", "POISSON"),
        ("*HYPERELASTIC, NEO HOOKE, DEPENDENCIES=1\n1.0, 0.5", "DEPENDENCIES"),
        ("*HYPERELASTIC, NEO HOOKE=YES\n1.0, 0.5", "does not take a value"),
        ("*HYPERELASTIC, NEO HOOKE, MOONEY-RIVLIN\n1.0, 0.5", "needs one of"),
        ("*HYPERELASTIC, NEO HOOKE", "no data lines"),
        ("*HYPERELASTIC, NEO HOOKE\n1.0, 0.5\n2.0, 0.5", "multiple data lines"),
        ("*HYPERELASTIC, NEO HOOKE\n1.0, 0.5, 20.0", "temperature"),
        ("*HYPERELASTIC, MOONEY-RIVLIN\n0.6, 0.4, 0.5, 20.0", "temperature"),
        ("*HYPERELASTIC, YEOH\n1.0, -0.1, 0.01, 0.5, 0, 0, 20.0", "temperature"),
        ("*HYPERELASTIC, YEOH\n1.0, -0.1, 0.01, 0.5, 0.01", "D2 and D3"),
        ("*HYPERELASTIC, YEOH\n1.0, -0.1, 0.01, 0.5, 0, 0.01", "D2 and D3"),
        ("*HYPERELASTIC, NEO HOOKE\n1.0", "D1 must be positive"),
        ("*HYPERELASTIC, NEO HOOKE\n1.0, 0.0", "D1 must be positive"),
        ("*HYPERELASTIC, NEO HOOKE\n1.0, -0.5", "D1 must be positive"),
        ("*HYPERELASTIC, MOONEY-RIVLIN\n0.6, 0.4", "D1 must be positive"),
        ("*HYPERELASTIC, YEOH\n1.0, -0.1, 0.01", "D1 must be positive"),
        ("*HYPERELASTIC, NEO HOOKE\n0.0, 0.5", "C10 must be positive"),
        ("*HYPERELASTIC, NEO HOOKE\n-1.0, 0.5", "C10 must be positive"),
        ("*HYPERELASTIC, YEOH\n0.0, -0.1, 0.01, 0.5", "C10 must be positive"),
        ("*HYPERELASTIC, MOONEY-RIVLIN\n-0.1, 0.5, 0.5", "C10 >= 0"),
        ("*HYPERELASTIC, MOONEY-RIVLIN\n-1e-18, 0.1, 0.6", "C10 >= 0"),
        ("*HYPERELASTIC, MOONEY-RIVLIN\n0.5, -0.1, 0.5", "C01 >= 0"),
        ("*HYPERELASTIC, MOONEY-RIVLIN\n0.0, 0.0, 0.5", "C10 + C01 > 0"),
        ("*HYPERELASTIC, NEO HOOKE\nNaN, 0.5", "non-finite"),
        ("*HYPERELASTIC, NEO HOOKE\n1.0, NaN", "non-finite"),
        ("*HYPERELASTIC, NEO HOOKE\n1E400, 0.5", "non-finite"),
        ("*HYPERELASTIC, NEO HOOKE\n1.0, 1E-320", "non-finite bulk modulus"),
        ("*HYPERELASTIC, NEO HOOKE\n1.0, 1E-20", "Poisson's ratio"),
        ("*HYPERELASTIC, NEO HOOKE\n1E10, 1E10", "Poisson's ratio"),
        ("*HYPERELASTIC, NEO HOOKE\n0.5, 2e-16", "lose precision"),
        ("*HYPERELASTIC, NEO HOOKE\n0.5e16, 2.0", "lose precision"),
        ("*HYPERELASTIC, NEO HOOKE\n1E308, 1.0", "moduli must be positive and finite"),
        ("*HYPERELASTIC, NEO HOOKE\n\"1.0, 0.5", "unterminated"),
        ("*HYPERELASTIC, NEO HOOKE\nrubber, 0.5", "invalid number"),
    ];
    for (block, reason) in cases {
        let got = read(&deck(block)).unwrap();
        let rubber = got.model.material("Rubber").unwrap();
        assert!(rubber.elastic.is_none() && rubber.hyperelastic.is_none(), "{block}");
        assert_eq!(rubber.density, Some(1100.0), "{block}");
        assert_eq!(got.unknown, vec![Unknown { keyword: "HYPERELASTIC".into(), line: HYPER_LINE }], "{block}");
        assert_eq!(got.unknown_count, 1, "{block}");
        let warning = got
            .warnings
            .iter()
            .find(|w| w.starts_with(&format!("line {HYPER_LINE}:")) && w.contains("*HYPERELASTIC is unread"))
            .unwrap_or_else(|| panic!("{block}: {:?}", got.warnings));
        assert!(warning.contains(reason), "{block}: {warning}");
    }
    // Overflow during unit scaling (2 / 1e-306 MPa -> 2e312 Pa) stays unread instead of failing.
    let overflow = read_in(&deck("*HYPERELASTIC, NEO HOOKE\n1.0, 1E-306"), Preset::MmTonneS).unwrap();
    let rubber = overflow.model.material("Rubber").unwrap();
    assert!(rubber.elastic.is_none() && rubber.hyperelastic.is_none());
    assert_eq!(rubber.density, Some(DisplaySystem::new(Preset::MmTonneS).to_si(Quantity::Density, 1100.0).unwrap()));
    assert_eq!(overflow.unknown, vec![Unknown { keyword: "HYPERELASTIC".into(), line: HYPER_LINE }]);
    assert!(
        overflow.warnings.iter().any(|w| w.starts_with(&format!("line {HYPER_LINE}:")) && w.contains("*HYPERELASTIC is unread")),
        "{:?}",
        overflow.warnings
    );
}

#[test]
fn outside_duplicate_and_conflicting_hyperelastic_stays_unread_in_line_order() {
    // Outside a material (line 1), valid in M1 (line 4), duplicate in M1 (line 6).
    let text = "\
*HYPERELASTIC, NEO HOOKE
1.0, 0.5
*MATERIAL, NAME=M1
*HYPERELASTIC, NEO HOOKE
1.0, 0.5
*HYPERELASTIC, YEOH
1.0, -0.1, 0.01, 0.5
*DENSITY
1100
*MATERIAL, NAME=WithElasticBefore
*ELASTIC
2E11, 0.3
*HYPERELASTIC, NEO HOOKE
1.0, 0.5
*MATERIAL, NAME=WithElasticAfter
*HYPERELASTIC, NEO HOOKE
1.0, 0.5
*ELASTIC
2E11, 0.3
*MATERIAL, NAME=WithPlastic
*HYPERELASTIC, NEO HOOKE
1.0, 0.5
*PLASTIC
250E6, 0.0
*DENSITY
1100
*MATERIAL, NAME=WithBadPlastic
*HYPERELASTIC, NEO HOOKE
1.0, 0.5
*PLASTIC, HARDENING=COMBINED
250E6, 0.0
*DENSITY
1100
";
    let got = read(text).unwrap();
    let m1 = got.model.material("M1").unwrap();
    close_material(m1, Elastic::Isotropic { young: 18.0 / 3.5, poisson: 2.0 / 7.0 }, Hyperelastic::NeoHookean {});
    assert_eq!(m1.density, Some(1100.0));

    for name in ["WithElasticBefore", "WithElasticAfter"] {
        let m = got.model.material(name).unwrap();
        assert_eq!(m.elastic, Some(Elastic::Isotropic { young: 2e11, poisson: 0.3 }), "{name}");
        assert!(m.hyperelastic.is_none(), "{name}");
    }
    for name in ["WithPlastic", "WithBadPlastic"] {
        let m = got.model.material(name).unwrap();
        assert!(m.elastic.is_none() && m.hyperelastic.is_none() && m.plastic.is_none(), "{name}");
        assert_eq!(m.density, Some(1100.0), "{name}");
    }

    let unread: Vec<_> = got.unknown.iter().map(|u| (u.keyword.as_str(), u.line)).collect();
    assert_eq!(
        unread,
        vec![
            ("HYPERELASTIC", 1),
            ("HYPERELASTIC", 6),
            ("HYPERELASTIC", 13),
            ("HYPERELASTIC", 16),
            ("HYPERELASTIC", 21),
            ("PLASTIC", 23),
            ("HYPERELASTIC", 28),
            ("PLASTIC", 30),
        ]
    );
    assert_eq!(got.unknown_all, got.unknown);
    assert_eq!(got.unknown_count, 8);
    assert!(got.warnings.iter().any(|w| w.starts_with("line 1:") && w.contains("outside")));
    assert!(got.warnings.iter().any(|w| w.starts_with("line 6:") && w.contains("second")));
    assert!(got.warnings.iter().any(|w| w.starts_with("line 13:") && w.contains("*ELASTIC")));
    assert!(got.warnings.iter().any(|w| w.starts_with("line 16:") && w.contains("*ELASTIC")));
    assert!(got.warnings.iter().any(|w| w.starts_with("line 21:") && w.contains("*PLASTIC")));
    assert!(got.warnings.iter().any(|w| w.starts_with("line 28:") && w.contains("*PLASTIC")));
}

#[test]
fn truncated_hyperelastic_decks_never_panic() {
    let text =
        deck("*HYPERELASTIC, MOONEY-RIVLIN\n0.6, 0.4, 0.5\n*MATERIAL, NAME=Y\n*HYPERELASTIC, YEOH\n1.0, -0.1, 0.02, 0.5, 0, 0\n*DENSITY\n1100");
    for end in 0..=text.len() {
        let _ = read(text.get(..end).unwrap_or_default());
    }
}

#[test]
fn unread_hyperelastic_warnings_do_not_hide_other_warnings() {
    let mut text = "*NODE\n1,0,0,0\n*NSET,NSET=Root\n1\n".to_string();
    for i in 0..MAX_UNKNOWN_SHOWN {
        text.push_str(&format!("*MATERIAL,NAME=M{i}\n*HYPERELASTIC,OGDEN,N=1\n1,2,0.5\n*DENSITY\n1100\n"));
    }
    text.push_str("*SURFACE,NAME=S,TYPE=NODE\nRoot\n");
    let got = read(&text).unwrap();
    assert_eq!(got.unknown_count, MAX_UNKNOWN_SHOWN + 1);
    assert!(got.warnings.iter().any(|w| w.contains("*SURFACE TYPE=NODE is unread")), "{:?}", got.warnings);
}

#[test]
fn extreme_valid_moduli_and_auxetic_pure_c01_round_trip() {
    // μ = 3e307, κ = 3e307 => E = 6.75e307, ν = 0.125 (would overflow 9 * μ if multiplied first).
    let got = read(&deck("*HYPERELASTIC, NEO HOOKE\n1.5E307, 6.666666666666666E-308")).unwrap();
    close_material(got.model.material("Rubber").unwrap(), Elastic::Isotropic { young: 6.75e307, poisson: 0.125 }, Hyperelastic::NeoHookean {});
    assert_eq!(got.unknown_count, 0, "{:?}", got.unknown);

    // Strongly auxetic pure-C01 Mooney-Rivlin (C10 = 0, ν = -0.99): cancellation in 1 + ν must
    // not reject the writer's own output in either preset.
    let young = 1.0;
    let poisson = -0.99;
    let (shear, _) = Hyperelastic::moduli(young, poisson);
    let hyper = Hyperelastic::MooneyRivlin { c01: shear / 2.0 };
    let elastic = Elastic::Isotropic { young, poisson };
    for preset in [Preset::MKgS, Preset::MmTonneS] {
        let mut source = read(&deck("")).unwrap().model;
        let rubber = source.material("Rubber").unwrap().clone();
        source.replace_material("Rubber", Material { elastic: Some(elastic), hyperelastic: Some(hyper), ..rubber }).unwrap();
        source.add_step(Step::new("Load", Procedure::NonlinearStatic(NonlinearStatic::default())), None).unwrap();
        let written = super::super::write(&source, preset).unwrap();
        let got = read_in(&written, preset).unwrap();
        close_material(got.model.material("Rubber").unwrap(), elastic, hyper);
        assert!(got.unknown.iter().all(|u| u.keyword != "HYPERELASTIC"), "{preset:?}: {:?}", got.unknown);
    }

    // Realistic near-incompressible rubbers preserve both moduli well within √ε.
    for (block, expected_mu, expected_bulk) in
        [("*HYPERELASTIC, NEO HOOKE\n0.5, 0.02", 1.0, 100.0), ("*HYPERELASTIC, NEO HOOKE\n0.5, 4e-7", 1.0, 5.0e6)]
    {
        let got = read(&deck(block)).unwrap();
        let m = got.model.material("Rubber").unwrap();
        let Some(Elastic::Isotropic { young, poisson }) = m.elastic else {
            panic!("{block}: expected isotropic elasticity, got {:?}", m.elastic);
        };
        let (mu, bulk) = Hyperelastic::moduli(young, poisson);
        assert!(close(mu, expected_mu, 1e-12), "{block}: mu got {mu}, expected {expected_mu}");
        assert!(close(bulk, expected_bulk, 1e-9), "{block}: bulk got {bulk}, expected {expected_bulk}");
        assert_eq!(got.unknown_count, 0, "{block}: {:?}", got.unknown);
    }

    // Extreme moduli where recovered bulk overflows (so writer's 2/κ would become 0) stay unread.
    let overflow = read(&deck("*HYPERELASTIC, NEO HOOKE\n1.0E307, 1.0E-308")).unwrap();
    let rubber = overflow.model.material("Rubber").unwrap();
    assert!(rubber.elastic.is_none() && rubber.hyperelastic.is_none());
    assert_eq!(overflow.unknown, vec![Unknown { keyword: "HYPERELASTIC".into(), line: HYPER_LINE }]);
}

#[test]
fn deferred_hyperelastic_warnings_sort_by_line_before_cap() {
    // Material Z conflicts at line 2 before material A at line 7.
    let ordered =
        "*MATERIAL,NAME=Z\n*HYPERELASTIC,NEO HOOKE\n1,0.5\n*ELASTIC\n2,0.3\n*MATERIAL,NAME=A\n*HYPERELASTIC,NEO HOOKE\n1,0.5\n*ELASTIC\n2,0.3\n";
    let got = read(ordered).unwrap();
    assert_eq!(got.warnings.len(), 2, "{:?}", got.warnings);
    assert!(got.warnings.first().is_some_and(|w| w.starts_with("line 2:")), "{:?}", got.warnings);
    assert!(got.warnings.get(1).is_some_and(|w| w.starts_with("line 7:")), "{:?}", got.warnings);

    // A conflict at line 2 followed by MAX_UNKNOWN_SHOWN unsupported blocks still keeps line 2.
    let mut text = "*MATERIAL,NAME=Z\n*HYPERELASTIC,NEO HOOKE\n1,0.5\n*ELASTIC\n2,0.3\n".to_string();
    for i in 0..MAX_UNKNOWN_SHOWN {
        text.push_str(&format!("*MATERIAL,NAME=M{i}\n*HYPERELASTIC,OGDEN,N=1\n1,2,0.5\n*DENSITY\n1100\n"));
    }
    let got = read(&text).unwrap();
    assert_eq!(got.warnings.len(), MAX_UNKNOWN_SHOWN);
    assert!(got.warnings.first().is_some_and(|w| w.starts_with("line 2:") && w.contains("*ELASTIC")), "{:?}", got.warnings);
}

#[test]
fn unread_hyperelastic_without_other_material_property_fails_cleanly() {
    let err = read("*MATERIAL,NAME=OnlyHyper\n*HYPERELASTIC,OGDEN,N=1\n1,2,0.5\n").unwrap_err().to_string();
    assert!(err.contains("needs elastic constants"), "{err}");
}

#[test]
fn poisson_near_endpoints_round_trips_without_cancellation() {
    let young = 1.0;
    for poisson in [0.4999999999999999, 0.49999999999999994, -0.9999999999999999, 0.125, 0.45, -0.99] {
        let elastic = Elastic::Isotropic { young, poisson };
        let (_, expected_bulk) = Hyperelastic::moduli(young, poisson);
        for preset in [Preset::MKgS, Preset::MmTonneS] {
            let mut source = read(&deck("")).unwrap().model;
            let rubber = source.material("Rubber").unwrap().clone();
            source
                .replace_material("Rubber", Material { elastic: Some(elastic), hyperelastic: Some(Hyperelastic::NeoHookean {}), ..rubber })
                .unwrap();
            source.add_step(Step::new("Load", Procedure::NonlinearStatic(NonlinearStatic::default())), None).unwrap();
            let written = super::super::write(&source, preset).unwrap();
            let got = read_in(&written, preset).unwrap();
            let imported = got.model.material("Rubber").unwrap();
            assert!(got.unknown.iter().all(|u| u.keyword != "HYPERELASTIC"), "ν={poisson}, {preset:?}: {:?}", got.unknown);
            let Some(Elastic::Isotropic { young: gy, poisson: gp }) = imported.elastic else {
                panic!("ν={poisson}, {preset:?}: expected isotropic elasticity, got {:?}", imported.elastic);
            };
            assert!(close(gy, young, 1e-12), "ν={poisson}, {preset:?}: young got {gy}, expected {young}");
            assert_eq!(gp, poisson, "ν={poisson}, {preset:?}: poisson drifted from {poisson} to {gp}");
            let (_, got_bulk) = Hyperelastic::moduli(gy, gp);
            assert!(close(got_bulk, expected_bulk, 1e-12), "ν={poisson}, {preset:?}: bulk got {got_bulk:e}, expected {expected_bulk:e}");
        }
    }
}
