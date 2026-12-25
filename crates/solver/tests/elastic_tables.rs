//! Elastic constants and expansion that follow the temperature in linear static steps
//! (`fieldcraft_model::curves`, `fieldcraft_solver::tables`), against closed-form thermoelasticity
//! with E(T), ν(T) and α(T) as functions of position (B. A. Boley, J. H. Weiner, *Theory of
//! Thermal Stresses*, Wiley 1960; S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd
//! ed., McGraw-Hill 1970; the strip: S. Timoshenko, "Analysis of bi-metal thermostats", J. Opt.
//! Soc. Am. 11 (1925) 233–255). Run with `--nocapture` to see the errors.

mod common;

use std::collections::BTreeMap;

use common::*;
use fieldcraft_model::units::CELSIUS_ZERO;
use fieldcraft_model::*;
use fieldcraft_solver::{FrequencyOptions, Limits, StaticResult, solve_buckle, solve_frequency, solve_nonlinear, solve_static};

/// E falls linearly from 210 GPa at 20 °C to 170 GPa at 400 °C (illustrative values).
const T0: f64 = CELSIUS_ZERO + 20.0;
const T1: f64 = CELSIUS_ZERO + 400.0;
const E0: f64 = 210e9;
const E1: f64 = 170e9;

fn table(points: &[[f64; 2]]) -> TemperatureTable {
    TemperatureTable(points.to_vec())
}

fn falling() -> TemperatureTable {
    table(&[[T0, E0], [T1, E1]])
}

/// A material of constants E0, `nu` and 1e-5 per kelvin from 0 °C with the tables `d`.
fn material(nu: f64, d: TemperatureDependent) -> Material {
    Material {
        elastic: Some(iso(E0, nu)),
        thermal: Some(Thermal { expansion: Some(Directional::Isotropic(1e-5)), ..Thermal::default() }),
        temperature_dependent: (!d.is_empty()).then_some(d),
        ..Material::default()
    }
}

fn hybrid() -> Formulation {
    Formulation { hybrid: true, ..Formulation::default() }
}

/// Every solid element and formulation, the hybrid ones included.
fn solids() -> Vec<(ElementKind, Formulation, &'static str)> {
    let mut v = variants();
    v.extend([
        (ElementKind::Hex8, hybrid(), "hex8 hybrid"),
        (ElementKind::Hex20, hybrid(), "hex20 hybrid"),
        (ElementKind::Tet10, hybrid(), "tet10 hybrid"),
    ]);
    v
}

fn define(g: &mut Grid, m: Material, f: Formulation) {
    g.define(iso(E0, 0.3), None, f, Procedure::Static {});
    g.model.replace_material("Mat", m).unwrap();
}

/// A temperature field written in metres and kelvin.
fn field(g: &mut Grid, expression: String) {
    g.node_set("everything", |_| true);
    let target = Target::Set("everything".into());
    g.load("warm", Load::TemperatureField { target, expression, length_unit: "m".into(), temperature_unit: "K".into() });
}

fn initial(g: &mut Grid, t: impl Fn([f64; 3]) -> f64) {
    let values: BTreeMap<u32, f64> = g.model.nodes().iter().map(|(l, n)| (*l, t(n.xyz))).collect();
    g.model.set_initial_field("start", InitialField::Temperature { values, source: String::new() }).unwrap();
}

fn displace(g: &mut Grid, name: &str, values: [Option<f64>; 6], f: impl Fn([f64; 3]) -> bool) {
    g.node_set(name, f);
    g.bc(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values });
}

fn solve(g: &Grid) -> StaticResult {
    solve_static(&g.model, None, &Limits::default()).unwrap()
}

fn mean_ux(g: &Grid, r: &StaticResult, x: f64) -> f64 {
    let labels = g.nodes_where(|p| near(p[0], x));
    labels.iter().map(|l| r.displacement[r.nodes.binary_search(l).unwrap()][0]).sum::<f64>() / labels.len() as f64
}

/// The bar of issue #1787: 200 mm long, 400 mm² in section, pulled with 1000 N, 20 °C at one end
/// and 400 °C at the other. σ = F/A is uniform (ν = 0, so the sections do not contract and the
/// uniaxial solution is exact in 3D), ε = σ/E(x), and u = F L / (A (E₀ − E₁)) ln(E₀/E₁).
#[test]
fn a_bar_with_a_hot_end_stretches_as_its_modulus_falls() {
    let (l, a, force) = (0.2, 4e-4, 1000.0);
    let want = force * l / (a * (E0 - E1)) * (E0 / E1).ln();
    assert!((want - 2.6414e-6).abs() < 1e-10, "{want}");
    let elongation = |kind, f, nx: usize| {
        let mut g = grid([nx, nx / 2, nx / 2], kind, |p| [l * p[0], 0.02 * p[1], 0.02 * p[2]]);
        let mut m = material(0.0, TemperatureDependent { young: Some(falling()), ..TemperatureDependent::default() });
        // No expansion: the stretch alone.
        m.thermal = None;
        define(&mut g, m, f);
        field(&mut g, format!("{T0} + {} * x", (T1 - T0) / l));
        displace(&mut g, "root", [Some(0.0), Some(0.0), Some(0.0), None, None, None], |p| near(p[0], 0.0));
        g.face_set("end", |p| near(p[0], 1.0));
        g.load("pull", Load::Traction { set: "end".into(), vector: [force / a, 0.0, 0.0] });
        let r = solve(&g);
        assert!(r.table_ranges.is_empty(), "{:?}", r.table_ranges);
        for p in r.elements.iter().flat_map(|e| &e.points) {
            let error = (p.stress[0] - force / a).abs() / (force / a);
            assert!(error < 0.2 / nx as f64, "{kind:?}: {error}");
        }
        mean_ux(&g, &r, 1.0)
    };
    // Free to move sideways, a column of reduced hex20 has their zero-energy mode, which the
    // solver reports as singular; the confined column below covers them.
    for (kind, f, name) in solids().into_iter().filter(|v| v.2 != "hex20 reduced") {
        let [first, coarse, fine] = [2, 4, 8].map(|n| (elongation(kind, f, n) - want).abs() / want);
        println!("{name}: elongation error {first:.2e} with 2 elements, {coarse:.2e} with 4, {fine:.2e} with 8");
        assert!(fine < 2e-4, "{name}: {fine}");
        // Second order, where the error is not already below a millionth.
        assert!(fine < coarse / 3.5 || fine < 1e-6, "{name}: {coarse} then {fine}");
    }
    // The constant alone is 10.9 % off.
    assert!((want / (force * l / (a * E0)) - 1.109).abs() < 1e-3);
}

/// A column that cannot widen, under a uniform pressure: σ_x is uniform and ε_x = σ_x / M(x) with
/// M = E (1 − ν) / ((1 + ν)(1 − 2ν)), so with E and ν both linear in x the shortening is ∫ σ/M dx
/// (Simpson's rule here). The volume changes, so the pressure of the hybrid elements works against
/// a bulk modulus that varies within each element.
#[test]
fn a_confined_column_follows_both_constants_in_every_formulation() {
    let (l, sigma) = (0.2, -1e8);
    let (nu0, nu1) = (0.27, 0.33);
    let compliance = |s: f64| {
        let (e, nu) = (E0 + (E1 - E0) * s, nu0 + (nu1 - nu0) * s);
        (1.0 + nu) * (1.0 - 2.0 * nu) / (e * (1.0 - nu))
    };
    let n = 200;
    let integral: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * compliance(i as f64 / n as f64)
        })
        .sum::<f64>()
        / (3 * n) as f64;
    let want = sigma * l * integral;
    for (kind, f, name) in solids() {
        let shortening = |nx: usize| {
            let mut g = grid([nx, nx / 2, nx / 2], kind, |p| [l * p[0], 0.02 * p[1], 0.02 * p[2]]);
            let d = TemperatureDependent { young: Some(falling()), poisson: Some(table(&[[T0, nu0], [T1, nu1]])), ..TemperatureDependent::default() };
            define(&mut g, Material { thermal: None, ..material(nu0, d) }, f);
            field(&mut g, format!("{T0} + {} * x", (T1 - T0) / l));
            displace(&mut g, "sides", [None, Some(0.0), Some(0.0), None, None, None], |_| true);
            displace(&mut g, "root", [Some(0.0), None, None, None, None, None], |p| near(p[0], 0.0));
            g.face_set("end", |p| near(p[0], 1.0));
            g.load("press", Load::Traction { set: "end".into(), vector: [sigma, 0.0, 0.0] });
            mean_ux(&g, &solve(&g), 1.0)
        };
        let [first, coarse, fine] = [2, 4, 8].map(|n| (shortening(n) - want).abs() / want.abs());
        println!("{name}: shortening error {first:.2e} with 2 elements, {coarse:.2e} with 4, {fine:.2e} with 8");
        assert!(fine < 5e-4, "{name}: {fine}");
        assert!(fine < coarse / 3.5 || fine < 1e-6, "{name}: {coarse} then {fine}");
    }
}

/// Constant tables give the constants' result bit for bit, in a temperature that varies.
#[test]
fn constant_tables_reproduce_the_constant_material_exactly() {
    for (kind, f, name) in solids() {
        let run = |tables: bool| {
            let mut g = grid([3, 2, 2], kind, |p| [0.1 * p[0] + 0.01 * p[1] * p[2], 0.03 * p[1], 0.03 * p[2]]);
            let flat = |v: f64| table(&[[200.0, v], [900.0, v]]);
            let d = TemperatureDependent {
                young: Some(flat(E0)),
                poisson: Some(flat(0.3)),
                // Its own reference temperature drops out of a constant coefficient.
                expansion: Some(MeanExpansion { table: flat(1e-5), reference_temperature: 250.0 }),
                ..TemperatureDependent::default()
            };
            define(&mut g, material(0.3, if tables { d } else { TemperatureDependent::default() }), f);
            field(&mut g, "350 + 2000 * x + 900 * y * y - 500 * z".into());
            initial(&mut g, |x| 280.0 + 300.0 * x[0]);
            g.fixed("root", |p| near(p[0], 0.0));
            solve(&g)
        };
        let (constant, tabled) = (run(false), run(true));
        assert_eq!(constant.displacement, tabled.displacement, "{name}");
        assert_eq!(constant.reaction, tabled.reaction, "{name}");
        for (a, b) in constant.elements.iter().zip(&tabled.elements) {
            assert_eq!(a.points, b.points, "{name}");
        }
        assert_eq!(constant.warnings, tabled.warnings, "{name}");
        assert!(tabled.table_ranges.is_empty(), "{name}");
    }
}

/// A mean coefficient measured from 20 °C, on a part that is free of stress at another
/// temperature: ε = α(T) (T − T_ref) − α(T_i) (T_i − T_ref), uniform, so a free block has no
/// stress.
#[test]
fn free_expansion_from_a_start_that_is_not_the_reference_is_stress_free() {
    let expansion = MeanExpansion { table: table(&[[T0, 11e-6], [T0 + 200.0, 13e-6], [T0 + 600.0, 14e-6]]), reference_temperature: T0 };
    let (start, end) = (T0 + 100.0, T0 + 400.0);
    // α(T_i) = 12e-6 and α(T) = 13.5e-6 by hand.
    let strain = 13.5e-6 * 400.0 - 12e-6 * 100.0;
    // α ΔT with the coefficient at the end temperature would be 3.6 % off.
    assert!((13.5e-6 * 300.0 / strain - 1.0_f64).abs() > 0.03);
    for (kind, f, name) in solids() {
        for from_field in [true, false] {
            let mut g = grid([2, 2, 2], kind, |p| [0.1 * p[0], 0.08 * p[1] + 0.01 * p[0], 0.05 * p[2]]);
            let mut m =
                material(0.3, TemperatureDependent { expansion: Some(expansion.clone()), young: Some(falling()), ..TemperatureDependent::default() });
            if let Some(t) = &mut m.thermal {
                t.reference_temperature = if from_field { 0.0 } else { start };
            }
            define(&mut g, m, f);
            field(&mut g, format!("{end}"));
            if from_field {
                initial(&mut g, |_| start);
            }
            let at = |a: [f64; 3]| move |p: [f64; 3]| (0..3).all(|k| near(p[k], a[k]));
            displace(&mut g, "a", [Some(0.0), Some(0.0), Some(0.0), None, None, None], at([0.0; 3]));
            displace(&mut g, "b", [None, Some(0.0), Some(0.0), None, None, None], at([1.0, 0.0, 0.0]));
            displace(&mut g, "c", [None, None, Some(0.0), None, None, None], at([0.0, 1.0, 0.0]));
            let r = solve(&g);
            for p in r.elements.iter().flat_map(|e| &e.points) {
                assert!(p.stress.iter().all(|s| s.abs() < 1e-9 * E0 * strain), "{name}: {:?}", p.stress);
                assert!((0..3).all(|k| (p.strain[k] - strain).abs() < 1e-9 * strain), "{name}: {:?} vs {strain}", p.strain);
            }
        }
    }
}

/// A bar held between two walls and heated evenly: σ = −E(T) ε_th(T).
#[test]
fn a_clamped_bar_heated_evenly_carries_the_modulus_of_its_temperature() {
    let expansion = MeanExpansion { table: table(&[[T0, 11e-6], [T1, 14e-6]]), reference_temperature: T0 };
    let t = T0 + 0.25 * (T1 - T0);
    let want = -(E0 + 0.25 * (E1 - E0)) * 11.75e-6 * (t - T0);
    for (kind, f, name) in solids() {
        let mut g = grid([3, 1, 1], kind, |p| [0.2 * p[0], 0.02 * p[1], 0.02 * p[2]]);
        let mut m =
            material(0.3, TemperatureDependent { expansion: Some(expansion.clone()), young: Some(falling()), ..TemperatureDependent::default() });
        if let Some(th) = &mut m.thermal {
            th.reference_temperature = T0;
        }
        define(&mut g, m, f);
        field(&mut g, format!("{t}"));
        displace(&mut g, "walls", [Some(0.0), None, None, None, None, None], |p| near(p[0], 0.0) || near(p[0], 1.0));
        g.symmetry("y", Symmetry::Y, |p| near(p[1], 0.0));
        g.symmetry("z", Symmetry::Z, |p| near(p[2], 0.0));
        for p in solve(&g).elements.iter().flat_map(|e| &e.points) {
            assert!((p.stress[0] - want).abs() < 1e-9 * want.abs(), "{name}: {} vs {want}", p.stress[0]);
            assert!(p.stress[1..].iter().all(|s| s.abs() < 1e-9 * want.abs()), "{name}: {:?}", p.stress);
        }
    }
}

/// Timoshenko's strip of two metals with the values of both read from their tables: layers of
/// thickness t₁ = t₂, n = E₁/E₂, curvature 6 Δε (1 + m)² / (h (3 (1 + m)² + (1 + m n)(m² + 1/(m n)))),
/// m = 1.
#[test]
fn a_strip_of_two_metals_bends_with_the_values_at_its_temperature() {
    let (len, h) = (20.0, 1.0);
    let t = T0 + 190.0;
    let mut g = grid([20, 1, 4], ElementKind::Hex20, |p| [len * p[0], p[1], h * p[2]]);
    let all: Vec<u32> = g.model.elements().keys().copied().collect();
    let (bottom, top): (Vec<u32>, Vec<u32>) =
        all.into_iter().partition(|e| g.model.element(*e).unwrap().nodes.iter().all(|n| g.param[n][2] <= 0.5 + 1e-12));
    // Each metal: E and mean α at 20 and 400 °C.
    let metals = [("Low", bottom, [210e9, 170e9], [11e-6, 13e-6]), ("High", top, [70e9, 50e9], [23e-6, 26e-6])];
    for (name, elements, e, a) in metals.clone() {
        g.model.add_set(name, Set { elements, ..Set::default() }).unwrap();
        let d = TemperatureDependent {
            young: Some(table(&[[T0, e[0]], [T1, e[1]]])),
            expansion: Some(MeanExpansion { table: table(&[[T0, a[0]], [T1, a[1]]]), reference_temperature: T0 }),
            ..TemperatureDependent::default()
        };
        let mut m = material(0.0, d);
        if let Some(th) = &mut m.thermal {
            th.reference_temperature = T0;
        }
        g.model.add_material(name, m).unwrap();
        let section = Section { set: name.into(), material: name.into(), kind: SectionKind::Solid {}, formulation: full(), reference_point: None };
        g.model.add_section(name, section).unwrap();
    }
    g.model.add_step(Step::new("Step", Procedure::Static {}), None).unwrap();
    g.fixed("root", |p| near(p[0], 0.0));
    field(&mut g, format!("{t}"));
    let r = solve(&g);
    let [low, high] = metals.map(|(_, _, e, a)| (0.5 * (e[0] + e[1]), 0.5 * (a[0] + a[1]) * (t - T0)));
    let n = low.0 / high.0;
    let kappa = 24.0 * (high.1 - low.1) / (h * (12.0 + (1.0 + n) * (1.0 + 1.0 / n)));
    let want = -kappa * len * len / 2.0;
    let labels = g.nodes_where(|p| near(p[0], 1.0) && near(p[2], 0.5));
    for l in labels {
        let w = r.displacement[r.nodes.binary_search(&l).unwrap()][2];
        println!("strip: tip {w:.6} vs {want:.6}");
        assert!((w - want).abs() < 0.02 * want.abs(), "{w} vs {want}");
    }
}

/// A truss member with one hot end: the bar's elongation, plus the free expansion ∫ ε_th dx.
#[test]
fn a_truss_member_follows_its_tables() {
    let (l, area, force) = (0.2, 4e-4, 1000.0);
    let expansion = MeanExpansion { table: table(&[[T0, 11e-6], [T1, 14e-6]]), reference_temperature: T0 };
    let stretch = force * l / (area * (E0 - E1)) * (E0 / E1).ln();
    // ε_th = (α₀ + (α₁ − α₀) s)(T₁ − T₀) s over s = x/L.
    let free = l * (T1 - T0) * (11e-6 / 2.0 + 3e-6 / 3.0);
    for (kind, n) in [(ElementKind::Rod2, 32u32), (ElementKind::Rod3, 4)] {
        let mut m = Model::default();
        let per = if kind == ElementKind::Rod3 { 2 } else { 1 };
        let last = n * per + 1;
        for i in 0..last {
            m.set_node(i + 1, [l * f64::from(i) / f64::from(last - 1), 0.0, 0.0]).unwrap();
        }
        for e in 0..n {
            let a = e * per + 1;
            let nodes = if per == 2 { vec![a, a + 2, a + 1] } else { vec![a, a + 1] };
            m.set_element(e + 1, kind, nodes).unwrap();
        }
        m.add_set("bar", Set { elements: (1..=n).collect(), nodes: (1..=last).collect(), ..Set::default() }).unwrap();
        let mut steel =
            material(0.3, TemperatureDependent { young: Some(falling()), expansion: Some(expansion.clone()), ..TemperatureDependent::default() });
        if let Some(th) = &mut steel.thermal {
            th.reference_temperature = T0;
        }
        m.add_material("Mat", steel).unwrap();
        let section =
            Section { set: "bar".into(), material: "Mat".into(), kind: SectionKind::Rod { area }, formulation: full(), reference_point: None };
        m.add_section("bar", section).unwrap();
        m.add_step(Step::new("Step", Procedure::Static {}), None).unwrap();
        m.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
        m.add_set("end", Set { nodes: vec![last], ..Set::default() }).unwrap();
        m.add_boundary_condition(
            "root",
            BoundaryCondition::Displacement { target: Target::Set("root".into()), values: [Some(0.0), None, None, None, None, None] },
        )
        .unwrap();
        m.add_boundary_condition(
            "line",
            BoundaryCondition::Displacement { target: Target::Set("bar".into()), values: [None, Some(0.0), Some(0.0), None, None, None] },
        )
        .unwrap();
        m.add_load("pull", Load::Force { target: Target::Set("end".into()), vector: [force, 0.0, 0.0], distribution: Distribution::default() })
            .unwrap();
        let expression = format!("{T0} + {} * x", (T1 - T0) / l);
        m.add_load(
            "warm",
            Load::TemperatureField { target: Target::Set("bar".into()), expression, length_unit: "m".into(), temperature_unit: "K".into() },
        )
        .unwrap();
        for bc in ["root", "line"] {
            m.set_boundary_condition_active("Step", bc, true).unwrap();
        }
        for load in ["pull", "warm"] {
            m.set_load_active("Step", load, true).unwrap();
        }
        let r = solve_static(&m, None, &Limits::default()).unwrap();
        let u = r.displacement[r.nodes.binary_search(&last).unwrap()][0];
        println!("{kind:?}: {u:.9e} vs {:.9e}", stretch + free);
        assert!((u - stretch - free).abs() < 1e-4 * (stretch + free), "{kind:?}: {u} vs {}", stretch + free);
    }
}

fn block(d: TemperatureDependent, procedure: Procedure) -> Grid {
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| [0.1 * p[0], 0.05 * p[1], 0.05 * p[2]]);
    g.define(iso(E0, 0.3), Some(7850.0), full(), procedure);
    g.model.replace_material("Mat", Material { density: Some(7850.0), ..material(0.3, d) }).unwrap();
    g.fixed("root", |p| near(p[0], 0.0));
    g
}

#[test]
fn temperatures_outside_a_table_hold_its_end_and_are_counted() {
    let mut g = block(TemperatureDependent { young: Some(falling()), ..TemperatureDependent::default() }, Procedure::Static {});
    // 0 °C at the root and 100 °C at the end: of the two elements' 2 × 2 × 2 points each, the
    // four nearest the root (at 10.6 °C) are below the table's 20 °C.
    field(&mut g, format!("{CELSIUS_ZERO} + 1000 * x"));
    let r = solve(&g);
    let [range] = r.table_ranges.as_slice() else { panic!("{:?}", r.table_ranges) };
    assert_eq!((range.material.as_str(), range.points), ("Mat", Some([4, 16])));
    assert_eq!(range.tables, vec![("Young's modulus".to_string(), [T0, T1])]);
    assert!(range.to_string().contains("4 of its 16 integration points"), "{range}");
}

/// A part at exactly the table's last temperature is inside it, whatever its interpolation rounds to.
#[test]
fn a_part_at_the_end_of_a_table_is_not_reported_outside_it() {
    for (kind, f, name) in solids() {
        let mut g = grid([2, 2, 2], kind, |p| [0.1 * p[0], 0.05 * p[1], 0.05 * p[2]]);
        define(&mut g, material(0.3, TemperatureDependent { young: Some(falling()), ..TemperatureDependent::default() }), f);
        field(&mut g, format!("{T1}"));
        g.fixed("root", |p| near(p[0], 0.0));
        let r = solve(&g);
        assert!(r.table_ranges.is_empty(), "{name}: {:?}", r.table_ranges);
    }
}

#[test]
fn a_step_without_temperatures_keeps_the_constants_and_says_so() {
    let pull = |g: &mut Grid| {
        g.face_set("end", |p| near(p[0], 1.0));
        g.load("pull", Load::Traction { set: "end".into(), vector: [1e6, 0.0, 0.0] });
    };
    let mut tabled =
        block(TemperatureDependent { young: Some(table(&[[T0, E1], [T1, E1]])), ..TemperatureDependent::default() }, Procedure::Static {});
    pull(&mut tabled);
    let mut plain = block(TemperatureDependent::default(), Procedure::Static {});
    pull(&mut plain);
    let (tabled_result, plain_result) = (solve(&tabled), solve(&plain));
    assert_eq!(tabled_result.displacement, plain_result.displacement);
    assert!(tabled_result.warnings.iter().any(|w| w.contains("`Mat` keeps the elastic constants")), "{:?}", tabled_result.warnings);
    // An initial temperature is a temperature: the table is read at it.
    initial(&mut tabled, |_| T0);
    let warm = solve(&tabled);
    assert!(warm.warnings.is_empty(), "{:?}", warm.warnings);
    let ratio = mean_ux(&tabled, &warm, 1.0) / mean_ux(&plain, &plain_result, 1.0);
    assert!((ratio - E0 / E1).abs() < 1e-9, "{ratio}");
    // Without a stress-free temperature, a node the step gives no temperature is an error.
    let mut partial = block(TemperatureDependent { young: Some(falling()), ..TemperatureDependent::default() }, Procedure::Static {});
    let m = partial.model.material("Mat").unwrap().clone();
    partial.model.replace_material("Mat", Material { thermal: None, ..m }).unwrap();
    partial.node_set("half", |p| p[0] < 0.6);
    partial.load("warm", Load::Temperature { target: Target::Set("half".into()), value: T1 });
    let e = solve_static(&partial.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("`Mat`") && e.contains("temperature load"), "{e}");
}

#[test]
fn steps_and_sections_that_do_not_follow_the_tables_refuse_them_by_name() {
    let limits = Limits::default();
    for (d, what) in [
        (TemperatureDependent { young: Some(falling()), ..TemperatureDependent::default() }, "Young's modulus"),
        (TemperatureDependent { poisson: Some(table(&[[T0, 0.3], [T1, 0.32]])), ..TemperatureDependent::default() }, "Poisson's ratio"),
        (
            TemperatureDependent {
                expansion: Some(MeanExpansion { table: table(&[[T0, 1e-5], [T1, 2e-5]]), reference_temperature: T0 }),
                ..TemperatureDependent::default()
            },
            "expansion",
        ),
    ] {
        let modes = Procedure::Frequency { modes: 1, min_hz: None, max_hz: None };
        let errors = [
            solve_frequency(&block(d.clone(), modes).model, None, &FrequencyOptions::default(), &limits).err().map(|e| e.to_string()),
            solve_buckle(&block(d.clone(), Procedure::Buckle { modes: 1, shift: None }).model, None, &limits).err().map(|e| e.to_string()),
            solve_nonlinear(&block(d.clone(), Procedure::NonlinearStatic(NonlinearStatic::default())).model, None, &limits)
                .err()
                .map(|e| e.to_string()),
        ];
        for e in errors {
            let e = e.expect("refused");
            assert!(e.contains("`Mat`") && e.contains(what) && e.contains("not follow yet"), "{e}");
        }
    }
}
