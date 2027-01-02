//! Thermal strain in explicit dynamics: a temperature load reached slowly over the step expands
//! a free bar by α ΔT L without stress; a bar held at both ends carries σ = −E α ΔT, and with
//! perfectly plastic J2 the stress stops at the yield stress. Solids, trusses, beams and shells.

use fieldcraft_explicit::{Limits, solve_explicit};
use fieldcraft_model::*;

const YOUNG: f64 = 1.0e4;
const ALPHA: f64 = 1.0e-4;
const DT: f64 = 20.0;
const LENGTH: f64 = 4.0;

/// A 4 × 1 × 1 bar of hex8 (one-point) or Kuhn-split tet4 cells, ν = 0, heated by DT over a
/// step much longer than the wave transit, held at x = 0 (and at x = L when `clamped`) along x
/// and on the planes y = 0, z = 0.
fn bar(kind: ElementKind, clamped: bool, plastic: Option<Plastic>) -> Model {
    let mut m = Model::default();
    let n = 4usize;
    let label = |i: usize, j: usize, k: usize| (1 + i + (n + 1) * (j + 2 * k)) as u32;
    for k in 0..2 {
        for j in 0..2 {
            for i in 0..=n {
                m.set_node(label(i, j, k), [i as f64, j as f64, k as f64]).unwrap();
            }
        }
    }
    let corners = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
    let mut next = 1;
    for i in 0..n {
        let at = |c: [usize; 3]| label(i + c[0], c[1], c[2]);
        if kind == ElementKind::Hex8 {
            m.set_element(next, kind, corners.iter().map(|c| at(*c)).collect()).unwrap();
            next += 1;
            continue;
        }
        for perm in [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
            let mut v = [[0usize; 3]; 4];
            for s in 0..3 {
                v[s + 1] = v[s];
                v[s + 1][perm[s]] = 1;
            }
            let x = v.map(|c| c.map(|k| k as f64));
            let e = |a: usize| [0, 1, 2].map(|k| x[a][k] - x[0][k]);
            let (a, b, c) = (e(1), e(2), e(3));
            let vol = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
            if vol < 0.0 {
                v.swap(1, 2);
            }
            m.set_element(next, kind, v.iter().map(|c| at(*c)).collect()).unwrap();
            next += 1;
        }
    }
    let all: Vec<u32> = m.elements().keys().copied().collect();
    let nodes: Vec<u32> = m.nodes().keys().copied().collect();
    let pick = |f: &dyn Fn([f64; 3]) -> bool| -> Vec<u32> { nodes.iter().copied().filter(|l| f(m.node(*l).unwrap().xyz)).collect() };
    let (x0, x1, y0, z0) = (pick(&|p| p[0] == 0.0), pick(&|p| p[0] == LENGTH), pick(&|p| p[1] == 0.0), pick(&|p| p[2] == 0.0));
    m.add_set("all", Set { elements: all, nodes: nodes.clone(), ..Set::default() }).unwrap();
    for (name, set) in [("x0", x0), ("x1", x1), ("y0", y0), ("z0", z0)] {
        m.add_set(name, Set { nodes: set, ..Set::default() }).unwrap();
    }
    let thermal = Thermal { expansion: Some(Directional::Isotropic(ALPHA)), ..Thermal::default() };
    m.add_material(
        "Mat",
        Material {
            elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: 0.0 }),
            density: Some(1.0),
            thermal: Some(thermal),
            plastic,
            ..Material::default()
        },
    )
    .unwrap();
    let integration = if kind == ElementKind::Hex8 { Integration::Reduced } else { Integration::Full };
    let formulation = Formulation { integration, ..Formulation::default() };
    m.add_section("bar", Section { set: "all".into(), material: "Mat".into(), kind: SectionKind::Solid {}, formulation, reference_point: None })
        .unwrap();
    let mut step = Step::new("Heat", Procedure::ExplicitDynamic(ExplicitDynamic::new(20.0)));
    let mut bcs = vec![("x0", Symmetry::X), ("y0", Symmetry::Y), ("z0", Symmetry::Z)];
    if clamped {
        bcs.push(("x1", Symmetry::X));
    }
    for (set, plane) in bcs {
        let name = format!("hold_{set}");
        m.add_boundary_condition(&name, BoundaryCondition::Symmetry { target: Target::Set(set.into()), plane }).unwrap();
        step.boundary_conditions.insert(name);
    }
    // DT above the reference temperature (0 °C by default; temperatures are kelvin).
    m.add_load("warm", Load::Temperature { target: Target::Set("all".into()), value: fieldcraft_model::units::celsius_to_kelvin(DT) }).unwrap();
    step.loads.insert("warm".into());
    m.add_step(step, None).unwrap();
    m
}

#[test]
fn a_free_bar_expands_without_stress() {
    for kind in [ElementKind::Hex8, ElementKind::Tet4] {
        let r = solve_explicit(&bar(kind, false, None), None, &Limits::default()).unwrap();
        let last = r.frames.last().unwrap();
        let tip = r.nodes.iter().position(|l| *l == 5).unwrap();
        let want = ALPHA * DT * LENGTH;
        assert!((last.displacement[tip][0] - want).abs() < 0.02 * want, "{kind:?}: {:?} vs {want}", last.displacement[tip]);
        let worst = last.stress.iter().flatten().fold(0.0f64, |m, s| m.max(s.abs()));
        assert!(worst < 0.02 * YOUNG * ALPHA * DT, "{kind:?}: {worst}");
    }
}

#[test]
fn a_clamped_bar_carries_minus_e_alpha_dt_up_to_yield() {
    let sigma = -YOUNG * ALPHA * DT;
    for kind in [ElementKind::Hex8, ElementKind::Tet4] {
        let r = solve_explicit(&bar(kind, true, None), None, &Limits::default()).unwrap();
        for s in &r.frames.last().unwrap().stress {
            assert!((s[0] - sigma).abs() < 0.02 * sigma.abs(), "{kind:?}: {s:?}");
        }
        // Perfectly plastic at half that stress: the bar yields and the stress stays at −σ_y.
        let plastic = Plastic::Bilinear { yield_stress: 0.5 * sigma.abs(), hardening_modulus: 0.0, hardening: Hardening::Isotropic };
        let r = solve_explicit(&bar(kind, true, Some(plastic)), None, &Limits::default()).unwrap();
        let last = r.frames.last().unwrap();
        for (s, ep) in last.stress.iter().zip(&last.plastic_strain) {
            let mises = fieldcraft_fem::von_mises(s);
            assert!((mises - 0.5 * sigma.abs()).abs() < 0.02 * sigma.abs(), "{kind:?}: {s:?}");
            assert!(*ep > 0.0, "{kind:?}: plastic strain {ep}");
        }
        // A bilinear material follows no temperature: none is reported (not 0 K).
        assert!(!last.temperature.is_empty() && last.temperature.iter().all(|t| t.is_nan()), "{kind:?}: {:?}", last.temperature);
    }
}

#[test]
fn orthotropic_expansion_and_heat_loads_are_refused() {
    let mut m = bar(ElementKind::Hex8, false, None);
    let thermal = Thermal { expansion: Some(Directional::Orthotropic([1e-5, 2e-5, 1e-5])), ..Thermal::default() };
    m.replace_material(
        "Mat",
        Material {
            elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: 0.0 }),
            density: Some(1.0),
            thermal: Some(thermal),
            ..Material::default()
        },
    )
    .unwrap();
    assert!(solve_explicit(&m, None, &Limits::default()).unwrap_err().to_string().contains("orthotropic thermal expansion"));
}

#[test]
fn explicit_steps_start_without_initial_fields_and_say_so() {
    // An initial temperature at the load's temperature would leave no thermal strain if it
    // acted; explicit steps leave it out, so the bar still expands by α ΔT L, with a warning.
    let mut m = bar(ElementKind::Hex8, false, None);
    let values = m.nodes().keys().map(|l| (*l, fieldcraft_model::units::celsius_to_kelvin(DT))).collect();
    m.set_initial_field("Ejected", InitialField::Temperature { values, source: String::new() }).unwrap();
    let r = solve_explicit(&m, None, &Limits::default()).unwrap();
    assert!(r.warnings.iter().any(|w| w.contains("step `Heat` starts without them")), "{:?}", r.warnings);
    let tip = r.nodes.iter().position(|l| *l == 5).unwrap();
    let want = ALPHA * DT * LENGTH;
    assert!((r.frames.last().unwrap().displacement[tip][0] - want).abs() < 0.02 * want);
}

/// A strip of trusses, beams or shells along x, 4 long in four cells (the shells 1 wide and 0.2
/// thick, ν = 0.3, their mid-surface off the nodes by `offset`), heated like [`bar`] and held along
/// x at x = 0 (and at x = L when `clamped`, then flat as well).
fn strip(kind: ElementKind, nonlinear: bool, clamped: bool, offset: f64, plastic: Option<Plastic>) -> Model {
    let mut m = Model::default();
    let shell = matches!(kind, ElementKind::Quad4 | ElementKind::Tri3);
    let (n, rows) = (4u32, if shell { 2 } else { 1 });
    for j in 0..rows {
        for i in 0..=n {
            m.set_node(1 + i + (n + 1) * j, [f64::from(i), f64::from(j), 0.0]).unwrap();
        }
    }
    let mut next = 1;
    for i in 1..=n {
        let above = i + n + 1;
        let cells = match kind {
            ElementKind::Quad4 => vec![vec![i, i + 1, above + 1, above]],
            ElementKind::Tri3 => vec![vec![i, i + 1, above + 1], vec![i, above + 1, above]],
            _ => vec![vec![i, i + 1]],
        };
        for nodes in cells {
            m.set_element(next, kind, nodes).unwrap();
            next += 1;
        }
    }
    let all: Vec<u32> = m.nodes().keys().copied().collect();
    let pick = |f: &dyn Fn([f64; 3]) -> bool| -> Vec<u32> { all.iter().copied().filter(|l| f(m.node(*l).unwrap().xyz)).collect() };
    let (x0, x1, y0) = (pick(&|p| p[0] < 0.5), pick(&|p| p[0] > LENGTH - 0.5), pick(&|p| p[1] < 0.5));
    let elements: Vec<u32> = m.elements().keys().copied().collect();
    m.add_set("all", Set { elements, nodes: all, ..Set::default() }).unwrap();
    for (name, nodes) in [("x0", x0), ("x1", x1), ("y0", y0)] {
        m.add_set(name, Set { nodes, ..Set::default() }).unwrap();
    }
    let material = Material {
        elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: 0.3 }),
        density: Some(1.0),
        thermal: Some(Thermal { expansion: Some(Directional::Isotropic(ALPHA)), ..Thermal::default() }),
        plastic,
        ..Material::default()
    };
    m.add_material("Mat", material).unwrap();
    let section = match kind {
        ElementKind::Rod2 => SectionKind::Rod { area: 0.1 },
        ElementKind::Beam2 => SectionKind::Beam { profile: BeamProfile::Circle { radius: 0.2 }, orientation: [0.0, 1.0, 0.0] },
        _ => SectionKind::Shell { thickness: 0.2, offset, points: 3 },
    };
    let integration = if kind == ElementKind::Quad4 { Integration::Reduced } else { Integration::Full };
    let formulation = Formulation { integration, ..Formulation::default() };
    m.add_section("strip", Section { set: "all".into(), material: "Mat".into(), kind: section, formulation, reference_point: None }).unwrap();
    let mut settings = ExplicitDynamic::new(20.0);
    settings.nonlinear_geometry = nonlinear;
    let mut step = Step::new("Heat", Procedure::ExplicitDynamic(settings));
    let zero = Some(0.0);
    let turns = if kind == ElementKind::Rod2 { None } else { zero };
    // A truss has no stiffness across its axis: its nodes stay on the line.
    let flat = if clamped || kind == ElementKind::Rod2 { "all" } else { "x0" };
    let mut held = vec![
        ("x0", [zero, None, None, None, None, None]),
        ("y0", [None, zero, None, None, None, None]),
        (flat, [None, None, zero, turns, turns, turns]),
    ];
    if clamped {
        held.push(("x1", [zero, None, None, None, None, None]));
    }
    for (k, (set, values)) in held.into_iter().enumerate() {
        let name = format!("hold_{k}");
        m.add_boundary_condition(&name, BoundaryCondition::Displacement { target: Target::Set(set.into()), values }).unwrap();
        step.boundary_conditions.insert(name);
    }
    m.add_load("warm", Load::Temperature { target: Target::Set("all".into()), value: fieldcraft_model::units::celsius_to_kelvin(DT) }).unwrap();
    step.loads.insert("warm".into());
    m.add_step(step, None).unwrap();
    m
}

const STRUCTURAL: [ElementKind; 4] = [ElementKind::Rod2, ElementKind::Beam2, ElementKind::Quad4, ElementKind::Tri3];

#[test]
fn free_trusses_beams_and_shells_expand_without_stress() {
    for kind in STRUCTURAL {
        for nonlinear in [true, false] {
            // An offset shell expands without bending: the strain is uniform through it.
            let r = solve_explicit(&strip(kind, nonlinear, false, 0.05, None), None, &Limits::default()).unwrap();
            assert!(!r.warnings.iter().any(|w| w.contains("no thermal strain")), "{:?}", r.warnings);
            let last = r.frames.last().unwrap();
            let tip = r.nodes.iter().position(|l| *l == 5).unwrap();
            let want = ALPHA * DT * LENGTH;
            let worst = last.stress.iter().flatten().fold(0.0f64, |m, s| m.max(s.abs()));
            eprintln!("free {kind:?}, nonlinear {nonlinear}: tip {:?} against {want}, stress {worst:.2e}", last.displacement[tip]);
            assert!((last.displacement[tip][0] - want).abs() < 0.02 * want, "{kind:?}: {:?} vs {want}", last.displacement[tip]);
            assert!(last.displacement[tip][2].abs() < 0.02 * want, "{kind:?} bends: {:?}", last.displacement[tip]);
            assert!(worst < 0.02 * YOUNG * ALPHA * DT, "{kind:?}: {worst}");
        }
    }
}

#[test]
fn clamped_trusses_beams_and_shells_carry_minus_e_alpha_dt_up_to_yield() {
    let sigma = -YOUNG * ALPHA * DT;
    for kind in STRUCTURAL {
        for nonlinear in [true, false] {
            let r = solve_explicit(&strip(kind, nonlinear, true, 0.0, None), None, &Limits::default()).unwrap();
            for s in &r.frames.last().unwrap().stress {
                assert!((s[0] - sigma).abs() < 0.02 * sigma.abs(), "{kind:?}, nonlinear {nonlinear}: {s:?}");
                assert!(s[1].abs() < 0.02 * sigma.abs(), "free across: {kind:?}, nonlinear {nonlinear}: {s:?}");
            }
            if kind == ElementKind::Beam2 {
                // Explicit beams are elastic.
                continue;
            }
            // Hardening, so that the strain has one distribution along the strip.
            let (yield_stress, h) = (0.5 * sigma.abs(), 0.1 * YOUNG);
            let plastic = Plastic::Bilinear { yield_stress, hardening_modulus: h, hardening: Hardening::Isotropic };
            let stress = (yield_stress + h * ALPHA * DT) / (1.0 + h / YOUNG);
            let r = solve_explicit(&strip(kind, nonlinear, true, 0.0, Some(plastic)), None, &Limits::default()).unwrap();
            let last = r.frames.last().unwrap();
            for (s, ep) in last.stress.iter().zip(&last.plastic_strain) {
                assert!((s[0] + stress).abs() < 0.02 * sigma.abs(), "{kind:?}, nonlinear {nonlinear}: {s:?} against {stress}");
                // The strain α ΔT is σ/E elastic and the rest plastic.
                let want = ALPHA * DT - stress / YOUNG;
                assert!((ep - want).abs() < 0.1 * want, "{kind:?}, nonlinear {nonlinear}: plastic strain {ep} against {want}");
            }
        }
    }
}
