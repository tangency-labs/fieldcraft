//! Decks written by hand here or by our own writer, read back.
use super::*;
use crate::lsdyna::write;
use fieldcraft_model::ElementFace;

const MM: Preset = Preset::MmTonneS;

/// A card of 20-column fields.
fn card(fields: &[&str]) -> String {
    fields.iter().map(|f| format!("{f:>20}")).collect::<String>().trim_end().to_string() + "\n"
}

/// Two tetrahedra on the two sides of a fixed 10 mm right triangle, 10 N along z on the upper apex.
/// The records are in an order the writer never uses, and the force is a factor times a scaled and
/// offset curve: 4 × (0.5 × (2 + 3)) = 10.
fn pair() -> String {
    [
        "*keyword LONG=Y\n$ our own small case\n".to_string(),
        "*Load_Node_Point\n".into(),
        card(&["904", "3", "7", "4.0"]),
        "*PART\nUpper & lower\n".into(),
        card(&["30", "20", "10"]),
        "*DEFINE_CURVE\n".into(),
        card(&["7", "0", "0.5", "0.5", "0.0", "3.0"]),
        card(&["0.0", "-3.0"]),
        card(&["4.0", "2.0"]),
        "*CONTROL_TERMINATION\n".into(),
        card(&["2.0"]),
        "*BOUNDARY_SPC_NODE\n".into(),
        card(&["71", "", "1", "1", "1"]),
        card(&["97", "", "1", "1", "1"]),
        card(&["503", "", "1", "1", "1"]),
        "*ELEMENT_SOLID\n".into(),
        card(&["620", "30"]),
        card(&["71", "503", "97", "11", "11", "11", "11", "11"]),
        "$ a comment between two elements\n".into(),
        card(&["310", "30"]),
        card(&["71", "97", "503", "904", "904", "904", "904", "904", "0", "0"]),
        "*CONTROL_IMPLICIT_SOLUTION\n".into(),
        card(&["1"]),
        "*MAT_ELASTIC_TITLE\nSoft\n".into(),
        card(&["10", "7.8d-9", "2000.0", "0.0"]),
        "*SECTION_SOLID\n".into(),
        card(&["20", "10"]),
        "*NODE\n".into(),
        card(&["904", "0.0", "0.0", "10.0"]),
        card(&["503", "0.0", "10.0", "0.0"]),
        card(&["97", "10.0", "0.0", "0.0"]),
        card(&["71", "0.0", "0.0", "0.0"]),
        card(&["11", "0.0", "0.0", "-10.0"]),
        "\n*CONTROL_IMPLICIT_GENERAL\n".into(),
        card(&["1", "2.0"]),
        "*END\nanything after the end is not part of the deck\n".into(),
    ]
    .concat()
}

fn read(text: &str) -> Result<Read> {
    read_limited(text, MM, Limits::default())
}

fn refused(text: &str) -> String {
    read(text).unwrap_err().to_string()
}

#[test]
fn a_hand_written_deck_in_another_order_is_the_same_case() {
    // The curve is 0.5·(−3 + 3) = 0 at time 0 and 0.5·(2 + 3) = 2.5 at 0.5·4 = 2, the end time.
    let r = read(&pair()).unwrap();
    let m = &r.model;
    assert_eq!(m.nodes().keys().copied().collect::<Vec<_>>(), [11, 71, 97, 503, 904]);
    assert_eq!(m.element(310).unwrap().nodes, [71, 97, 503, 904]);
    assert_eq!(m.element(620).unwrap().nodes, [71, 503, 97, 11]);
    assert_eq!(m.element(620).unwrap().kind, ElementKind::Tet4);
    let near = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs();
    assert!(near(m.node(904).unwrap().xyz[2], 0.01));
    let soft = m.material("Soft").unwrap();
    assert!(near(soft.density.unwrap(), 7800.0));
    assert!(matches!(soft.elastic, Some(Elastic::Isotropic { young, poisson }) if near(young, 2e9) && poisson == 0.0));
    // `Upper & lower` cannot be a name; ids are paired with what they became.
    let part = r.names.iter().find(|n| n.kind == "part").unwrap();
    assert_eq!(part.id, 30);
    assert_eq!(m.set(&part.name).unwrap().elements, [310, 620]);
    assert_eq!(m.sections()[&part.name].material, "Soft");

    let step = &m.steps()[0];
    assert!(matches!(step.procedure, Procedure::Static {}));
    let load = m.loads().values().next().unwrap();
    let Load::Force { target: Target::Set(set), vector, distribution: Distribution::PerNode } = load else { panic!("{load:?}") };
    assert_eq!(m.set(set).unwrap().nodes, [904]);
    assert!(vector[0] == 0.0 && vector[1] == 0.0 && near(vector[2], 10.0), "{vector:?}");
    let bc = m.boundary_conditions().values().next().unwrap();
    let BoundaryCondition::Displacement { target: Target::Set(set), values } = bc else { panic!("{bc:?}") };
    assert_eq!(m.set(set).unwrap().nodes, [71, 97, 503]);
    assert_eq!(*values, [Some(0.0), Some(0.0), Some(0.0), None, None, None]);
    assert_eq!((step.loads.len(), step.boundary_conditions.len()), (1, 1));
    assert!(r.warnings.iter().any(|w| w.contains("*CONTROL_UNITS")), "{:?}", r.warnings);
}

/// One element of each solid kind, each its own section, on a shared base.
fn solids() -> Model {
    let mut m = Model::default();
    m.add_material(
        "Steel",
        Material { elastic: Some(Elastic::Isotropic { young: 210e9, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
    )
    .unwrap();
    let plain = Formulation::default();
    let reduced = Formulation { integration: Integration::Reduced, ..plain };
    let cases = [
        (ElementKind::Tet4, plain),
        (ElementKind::Tet4, Formulation { hybrid: true, ..plain }),
        (ElementKind::Tet10, plain),
        (ElementKind::Pyramid5, plain),
        (ElementKind::Wedge6, plain),
        (ElementKind::Wedge6, reduced),
        (ElementKind::Hex8, plain),
        (ElementKind::Hex8, reduced),
        (ElementKind::Hex8, Formulation { incompatible_modes: true, ..plain }),
        (ElementKind::Hex20, plain),
    ];
    let mut next = 1;
    for (label, (kind, formulation)) in (100u32..).zip(cases) {
        // The reader and the writer take any coordinates; only the order of the nodes matters.
        let nodes: Vec<u32> = (next..).take(kind.node_count()).collect();
        for &n in &nodes {
            m.set_node(n, [f64::from(n), f64::from(n * n % 7), f64::from(n * n % 11)]).unwrap();
        }
        next += nodes.len() as u32;
        m.set_element(label, kind, nodes).unwrap();
        let name = format!("s{label}");
        m.add_set(&name, Set { elements: vec![label], ..Set::default() }).unwrap();
        let section = Section { set: name.clone(), material: "Steel".into(), kind: SectionKind::Solid {}, formulation, reference_point: None };
        m.add_section(&name, section).unwrap();
    }
    m.add_set("held", Set { nodes: vec![1, 2, 3], ..Set::default() }).unwrap();
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("held".into()) }).unwrap();
    m.add_set("pulled", Set { nodes: vec![4, 5], ..Set::default() }).unwrap();
    let pull = Load::Force { target: Target::Set("pulled".into()), vector: [1.5, 0.0, -2.0], distribution: Distribution::PerNode };
    m.add_load("pull", pull).unwrap();
    let mut step = Step::new("Pull", Procedure::Static {});
    step.boundary_conditions.insert("clamp".into());
    step.loads.insert("pull".into());
    m.add_step(step, None).unwrap();
    m
}

#[test]
fn the_writer_s_solid_decks_read_back_in_every_unit_system() {
    let original = solids();
    for units in Preset::ALL {
        let text = write(&original, units).unwrap().text;
        let r = read_limited(&text, units, Limits::default()).unwrap();
        assert!(r.warnings.is_empty(), "{:?}", r.warnings);
        assert_eq!(r.model.elements(), original.elements(), "{units:?}");
        for (label, n) in original.nodes() {
            for (a, b) in n.xyz.iter().zip(r.model.node(*label).unwrap().xyz) {
                assert!((a - b).abs() <= 1e-12 * a.abs(), "{units:?} node {label}: {a} {b}");
            }
        }
        for (name, section) in original.sections() {
            assert_eq!(r.model.sections()[name].formulation, section.formulation, "{units:?} {name}");
        }
        for name in ["held", "pulled", "s100"] {
            assert_eq!(r.model.set(name), original.set(name), "{units:?} {name}");
        }
        assert_eq!(r.model.boundary_conditions(), original.boundary_conditions());
        assert_eq!(r.model.steps()[0].name, "Pull");
        let Some(Load::Force { vector, .. }) = r.model.loads().values().next() else { panic!("{:?}", r.model.loads()) };
        assert!(vector.iter().zip([1.5, 0.0, -2.0]).all(|(a, b)| (a - b).abs() <= 1e-12), "{units:?}: {vector:?}");
    }
    // The deck states its units: another choice is refused, naming the right one.
    let text = write(&original, MM).unwrap().text;
    let e = read_limited(&text, Preset::MKgS, Limits::default()).unwrap_err().to_string();
    assert!(e.contains("mm, sec, mtrc_ton, c") && e.contains(MM.label()), "{e}");
}

#[test]
fn what_the_reader_does_not_know_is_refused_at_its_line() {
    let good = pair();
    let line = |needle: &str| good.lines().position(|l| l == needle).unwrap() + 1;
    let before = |keyword: &str, extra: &str| good.replacen(keyword, &format!("{extra}{keyword}"), 1);
    let swap = |from: String, to: String| good.replacen(&from, &to, 1);
    let end = line("*END");
    for (text, at, reason) in [
        (before("*END", "*INCLUDE\nmesh.k\n"), end, "included files"),
        (before("*END", "*CASE_BEGIN_1\n"), end, "several cases"),
        (before("*END", "*CONTROL_CONTACT\n"), end, "is not read"),
        (before("*END", "*CONTACT_AUTOMATIC_SINGLE_SURFACE\n"), end, "contact"),
        (before("*END", "*MAT_RIGID\n"), end, "only *MAT_ELASTIC"),
        (before("*END", "*LOAD_BODY_Z\n"), end, "is not read"),
        (before("*END", &format!("*CONTROL_TERMINATION\n{}", card(&["1.0"]))), end, "a second *CONTROL_TERMINATION"),
        (swap(card(&["620", "30"]), card(&["620", "31"])), line("*ELEMENT_SOLID") + 1, "part 31"),
        (swap(format!("SOLUTION\n{}", card(&["1"])), format!("SOLUTION\n{}", card(&["2"]))), line("*CONTROL_IMPLICIT_SOLUTION") + 1, "linear"),
        (
            swap(format!("SECTION_SOLID\n{}", card(&["20", "10"])), format!("SECTION_SOLID\n{}", card(&["20", "2"]))),
            line("*SECTION_SOLID") + 1,
            "ELFORM 2",
        ),
        (swap(card(&["4.0", "2.0"]), card(&["3.0", "2.0"])), line("*DEFINE_CURVE") + 1, "does not reach the end time"),
        (swap("*NODE\n".into(), "*NODE\n12,0.0,0.0,0.0\n".into()), line("*NODE") + 1, "comma-separated"),
        (swap("*NODE\n".into(), format!("*NODE\n{}", card(&["12", "1.0", "nan"]))), line("*NODE") + 1, "field 3"),
        (swap("*NODE\n".into(), format!("*NODE\n{}", card(&["71"]))), line("*NODE") + 5, "node 71 is defined twice"),
    ] {
        assert_ne!(text, good, "{reason}: the deck was not changed");
        let e = refused(&text);
        assert!(e.contains(reason) && e.contains(&format!("line {at}:")), "expected `{reason}` at line {at}: {e}");
    }
    for (gone, reason) in [
        (format!("*CONTROL_IMPLICIT_GENERAL\n{}", card(&["1", "2.0"])), "explicit"),
        (format!("*CONTROL_TERMINATION\n{}", card(&["2.0"])), "*CONTROL_TERMINATION"),
    ] {
        let text = good.replacen(&gone, "", 1);
        assert_ne!(text, good);
        assert!(refused(&text).contains(reason), "{}", refused(&text));
    }
    assert!(refused(&good.replacen("*keyword LONG=Y", "*KEYWORD", 1)).contains("long format"));
    assert!(refused("").contains("*KEYWORD"));
    for limits in [Limits { nodes: 4, ..Limits::default() }, Limits { elements: 1, ..Limits::default() }] {
        assert!(read_limited(&good, MM, limits).is_err());
    }
    let sets = write(&solids(), MM).unwrap().text;
    assert!(read_limited(&sets, MM, Limits { members: 4, ..Limits::default() }).unwrap_err().to_string().contains("members"));
}

#[test]
fn a_deck_cut_anywhere_is_an_error_and_never_a_panic() {
    let deck = write(&solids(), MM).unwrap().text;
    for text in [pair(), deck] {
        let end = text.find("*END").unwrap();
        // Every place in the short deck, a spread of them in the long one.
        let stride = (end / 2000).max(1);
        for cut in (0..end + 3).step_by(stride) {
            assert!(read(&text[..cut]).is_err(), "cut at byte {cut}");
        }
        for at in (0..end).step_by(stride) {
            let mut bytes = text.clone().into_bytes();
            bytes[at] = b'9';
            let _ = read(std::str::from_utf8(&bytes).unwrap());
        }
    }
}

#[test]
fn equal_titles_get_different_names() {
    let mut names = Names::default();
    let given: Vec<String> = (1..=3).map(|id| names.unique("rib", "Part", id)).collect();
    assert_eq!(given, ["rib", "rib-2", "rib-3"]);
    assert_eq!(names.unique("", "Part", 9), "Part-9");
    let long = "x".repeat(MAX_NAME_LEN);
    names.unique(&long, "Part", 1);
    let second = names.unique(&long, "Part", 2);
    assert!(second != long && fieldcraft_model::check_name("part", &second).is_ok(), "{second}");
}

#[test]
fn element_faces_keep_their_side() {
    // The shared triangle of the pair, seen from its two elements, is listed in opposite order.
    let m = read(&pair()).unwrap().model;
    let mut orders = Vec::new();
    for (&element, e) in m.elements() {
        for face in 1..=e.kind.faces().len() as u8 {
            let nodes = m.face_nodes(ElementFace { element, face }).unwrap();
            if !nodes.contains(&904) && !nodes.contains(&11) {
                let start = nodes.iter().position(|n| *n == 71).unwrap();
                orders.push([nodes[start], nodes[(start + 1) % 3], nodes[(start + 2) % 3]]);
            }
        }
    }
    orders.sort_unstable();
    assert_eq!(orders, [[71, 97, 503], [71, 503, 97]]);
}

/// The smallest numbers and the widest interval keep their ratio.
#[test]
fn a_curve_is_read_at_any_scale() {
    let at = |x0, x1, x| Curve { points: vec![[x0, 0.0], [x1, 3.0]], line: 1 }.at(x);
    // 1, 2 and 4 times the smallest number: the ratio is a third.
    let [one, two, four] = [1, 2, 4].map(f64::from_bits);
    assert_eq!(at(one, four, two), Some(1.0));
    assert_eq!(at(-f64::MAX, f64::MAX, 0.0), Some(1.5));
    assert_eq!((at(0.0, 2.0, 2.0), at(0.0, 2.0, 3.0)), (Some(3.0), None));
    // Values whose difference overflows.
    let wide = |x| Curve { points: vec![[0.0, -1e308], [2.0, 1e308]], line: 1 }.at(x);
    assert_eq!([0.0, 1.0, 1.5, 2.0].map(wide), [Some(-1e308), Some(0.0), Some(5e307), Some(1e308)]);
    // A small value beside a large one, next to either end: 1 + 2 (1e16 - 1) / 1e16.
    let steep = |points: [[f64; 2]; 2], x| Curve { points: points.to_vec(), line: 1 }.at(x).unwrap();
    assert!((steep([[0.0, 1e16], [1e16, 1.0]], 1e16 - 2.0) - 3.0).abs() < 1e-12);
    assert!((steep([[0.0, 1.0], [1e16, 1e16]], 2.0) - 3.0).abs() < 1e-12);
    // A part of the interval below the smallest number, of a value that makes up for it.
    assert!((steep([[0.0, 0.0], [1e200, 1e200]], 1e-200) / 1e-200 - 1.0).abs() < 1e-12);
}

/// However many parts have no elements, one warning says so.
#[test]
fn parts_without_elements_are_one_warning() {
    let part = |id: &str| "*PART\nSpare\n".to_string() + &card(&[id, "20", "10"]);
    let warnings = |ids: &[&str]| {
        let spare: String = ids.iter().map(|id| part(id)).collect();
        let out = read(&pair().replace("*END\n", &format!("{spare}*END\n"))).unwrap();
        out.warnings.into_iter().filter(|w| w.contains("has no elements")).collect::<Vec<_>>()
    };
    assert_eq!(warnings(&["41"]), ["part 41 has no elements and was left out"]);
    assert_eq!(warnings(&["41", "42", "43"]), ["part 41 (and 2 more) has no elements and was left out"]);
}

/// However many forces end at zero, one warning says so: each *LOAD_NODE_SET block is a force of its own.
#[test]
fn forces_that_end_at_zero_are_one_warning() {
    let block = "*LOAD_NODE_SET\n".to_string() + &card(&["40", "3", "8", "1.0"]);
    let more = ["*SET_NODE_LIST\n".to_string(), card(&["40"]), card(&["904", "11"]), "*DEFINE_CURVE\n".into(), card(&["8"])].concat()
        + &card(&["0.0", "5.0"])
        + &card(&["2.0", "0.0"]);
    let warnings = |blocks: usize| {
        let out = read(&pair().replace("*END\n", &format!("{more}{}*END\n", block.repeat(blocks)))).unwrap();
        assert_eq!(out.model.loads().len(), 1);
        out.warnings.into_iter().filter(|w| w.contains("zero at the end time")).collect::<Vec<_>>()
    };
    assert!(matches!(warnings(1).as_slice(), [one] if !one.contains("more")));
    assert!(matches!(warnings(50).as_slice(), [one] if one.contains("(and 49 more)")));
}
