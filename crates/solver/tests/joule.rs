//! Joule heating (docs/manual/structural/heat-transfer.md): the resistance of a uniform bar, of two
//! materials in series and of a hollow quarter cylinder, the heat a current leaves, and the
//! temperatures, elongation and reaction it causes.

mod common;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Limits, joule_heating, solve_heat, solve_static};

/// A bar 0.1 × 0.01 × 0.01 m of σ = 10⁵ S/m, k = 50 W/(m·K), E = 200 GPa, α = 12·10⁻⁶/K, with faces
/// `left` and `right`.
fn bar(n: [usize; 3], kind: ElementKind, f: Formulation, procedure: Procedure) -> Grid {
    let mut g = grid(n, kind, |p| [0.1 * p[0], 0.01 * p[1], 0.01 * p[2]]);
    g.define(iso(2e11, 0.3), None, f, procedure);
    g.model.replace_material("Mat", conductor(1e5)).unwrap();
    g.face_set("left", |p| near(p[0], 0.0));
    g.face_set("right", |p| near(p[0], 1.0));
    g
}

fn conductor(sigma: f64) -> Material {
    let thermal = Thermal {
        conductivity: Some(Directional::Isotropic(50.0)),
        expansion: Some(Directional::Isotropic(12e-6)),
        reference_temperature: 300.0,
        ..Thermal::default()
    };
    Material { elastic: Some(iso(2e11, 0.3)), electrical_conductivity: Some(sigma), thermal: Some(thermal), ..Material::default() }
}

/// The current of the set `all` between the given terminals.
fn current(terminals: &[(&str, f64)]) -> Load {
    let terminals = terminals.iter().map(|(set, potential)| Terminal { set: (*set).into(), potential: *potential }).collect();
    Load::JouleHeating { set: "all".into(), terminals }
}

fn hold(g: &mut Grid, name: &str, value: f64, f: impl Fn([f64; 3]) -> bool) {
    g.node_set(name, f);
    g.bc(name, BoundaryCondition::Temperature { target: Target::Set(name.into()), value });
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs()
}

const HEAT: Procedure = Procedure::HeatTransfer { transient: None };

/// 0.1 V over R = L/(σA) = 0.01 Ω: 10 A, 1 W, 100 000 W/m³ everywhere, whichever way it flows.
#[test]
fn a_uniform_bar_has_its_resistance_and_uniform_heat() {
    for (kind, f, name) in variants() {
        for sign in [1.0, -1.0] {
            let mut g = bar([4, 1, 1], kind, f, HEAT);
            g.load("busbar", current(&[("left", 0.1 * sign), ("right", 0.0)]));
            let r = joule_heating(&g.model, None, &Limits::default()).unwrap();
            let r = &r[0];
            assert!(close(r.terminals[0].current, 10.0 * sign, 1e-9) && close(r.terminals[1].current, -10.0 * sign, 1e-9), "{name}: {r:?}");
            assert!(close(r.loss, 1.0, 1e-9) && close(r.terminal_power(), r.loss, 1e-9) && r.imbalance().abs() < 1e-8, "{name}");
            for (l, v) in r.nodes.iter().zip(&r.potential) {
                assert!((v - 0.1 * sign * (1.0 - g.param[l][0])).abs() < 1e-12, "{name} node {l}: {v}");
            }
            for e in &r.elements {
                for p in &e.points {
                    assert!(close(p.flux[0], 1e5 * sign, 1e-8) && close(e.field(p.flux)[0], sign, 1e-8), "{name}: {:?}", p.flux);
                    assert!(close(e.heat_density(p.flux), 1e5, 1e-8), "{name}");
                }
            }
        }
    }
}

/// With both ends at 300 K, T = 300 + q x (L − x)/(2k): 302.5 K in the middle, half a watt out of
/// each end.
#[test]
fn the_heated_bar_is_parabolic_and_loses_half_at_each_end() {
    for (kind, f, name) in variants().into_iter().filter(|v| matches!(v.0, ElementKind::Hex20 | ElementKind::Tet10)) {
        let mut g = bar([4, 1, 1], kind, f, HEAT);
        hold(&mut g, "cold", 300.0, |p| near(p[0], 0.0) || near(p[0], 1.0));
        g.load("busbar", current(&[("left", 0.0), ("right", 0.1)]));
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        for (l, t) in r.nodes.iter().zip(r.temperature()) {
            let x = g.param[l][0];
            assert!((t - (300.0 + 10.0 * x * (1.0 - x))).abs() < 1e-7, "{name} node {l}: {t}");
        }
        for end in [0.0, 1.0] {
            let out: f64 = g.nodes_where(|p| near(p[0], end)).iter().map(|l| r.reaction[r.nodes.binary_search(l).unwrap()]).sum();
            assert!((out + 0.5).abs() < 1e-7, "{name}: {out}");
        }
        assert_eq!((r.loads.len(), r.loads[0].kind.as_str()), (1, "joule_heating"));
        assert!(close(r.loads[0].heat, 1.0, 1e-9) && close(r.applied_total, 1.0, 1e-7) && r.warnings.is_empty(), "{name}: {:?}", r.warnings);
    }
}

/// The left half at σ and the right at 4σ in series: R = L/(2A) (1/σ + 1/4σ), the potential between
/// them at 1/5 of the drop from the right.
#[test]
fn two_materials_in_series_add_their_resistances() {
    let mut g = bar([4, 2, 1], ElementKind::Hex8, full(), HEAT);
    let half = |g: &Grid, right: bool| -> Vec<u32> {
        let in_half = |nodes: &[u32]| nodes.iter().all(|n| if right { g.param[n][0] > 0.499 } else { g.param[n][0] < 0.501 });
        g.model.elements().iter().filter(|(_, e)| in_half(&e.nodes)).map(|(l, _)| *l).collect()
    };
    for (name, right) in [("low", false), ("high", true)] {
        let elements = half(&g, right);
        g.model.add_set(name, Set { elements, ..Set::default() }).unwrap();
    }
    g.model.add_material("Better", conductor(4e5)).unwrap();
    let section = |set: &str, material: &str| Section {
        set: set.into(),
        material: material.into(),
        kind: SectionKind::Solid {},
        formulation: full(),
        reference_point: None,
    };
    g.model.replace_section("solid", section("low", "Mat")).unwrap();
    g.model.add_section("better", section("high", "Better")).unwrap();
    g.load("busbar", current(&[("left", 0.1), ("right", 0.0)]));
    let r = &joule_heating(&g.model, None, &Limits::default()).unwrap()[0];
    let resistance = 0.05 / 1e-4 * (1e-5 + 0.25e-5);
    assert!(close(r.terminals[0].current, 0.1 / resistance, 1e-9) && close(r.loss, 0.01 / resistance, 1e-9), "{:?}", r.terminals);
    for l in g.nodes_where(|p| near(p[0], 0.5)) {
        if let Ok(i) = r.nodes.binary_search(&l) {
            assert!(close(r.potential[i], 0.02, 1e-9), "{}", r.potential[i]);
        }
    }
}

/// Radial current through a quarter of a hollow cylinder r = 1..2 of height h: the conductance is
/// (π/2) σ h / ln 2. The solution's is never below it (φ minimises the dissipation) and closes on
/// it as the mesh is refined.
#[test]
fn a_hollow_cylinder_converges_to_its_resistance_from_below() {
    let exact = std::f64::consts::FRAC_PI_2 * 1e5 * 0.3 / 2f64.ln();
    let error = |n: usize| {
        let mut g = grid([n, n, 1], ElementKind::Hex20, |p| {
            let (r, th) = (1.0 + p[0], std::f64::consts::FRAC_PI_2 * p[1]);
            [r * th.cos(), r * th.sin(), 0.3 * p[2]]
        });
        g.define(iso(2e11, 0.3), None, full(), HEAT);
        g.model.replace_material("Mat", conductor(1e5)).unwrap();
        g.face_set("inner", |p| near(p[0], 0.0));
        g.face_set("outer", |p| near(p[0], 1.0));
        g.load("disc", current(&[("inner", 1.0), ("outer", 0.0)]));
        let r = &joule_heating(&g.model, None, &Limits::default()).unwrap()[0];
        assert!(close(r.loss, r.terminal_power(), 1e-9), "{r:?}");
        (r.loss - exact).abs() / exact
    };
    let (coarse, fine) = (error(2), error(4));
    assert!(coarse < 1e-2 && fine < 1e-3 && fine < 0.2 * coarse, "{coarse} {fine}");
}

/// The temperature the current leaves strains the bar: with one end free the elongation is α L times
/// the mean rise, 5/3 K: 2 µm. Held at both ends the reaction is E A α 5/3 = 400 N.
///
/// The rise varies along the bar, so the bar widens unevenly and its end warps. By reciprocity with
/// uniaxial tension (which the elements hold exactly) the elongation is exact for the end's area
/// average, not for the plain average of its nodes.
#[test]
fn the_heated_bar_expands_by_its_mean_temperature() {
    for held in [false, true] {
        let mut g = bar([10, 1, 1], ElementKind::Hex20, full(), Procedure::CoupledTemperatureDisplacement {});
        hold(&mut g, "cold", 300.0, |p| near(p[0], 0.0) || near(p[0], 1.0));
        g.load("busbar", current(&[("left", 0.1), ("right", 0.0)]));
        g.symmetry("x0", Symmetry::X, |p| near(p[0], 0.0));
        g.symmetry("y0", Symmetry::Y, |p| near(p[1], 0.0));
        g.symmetry("z0", Symmetry::Z, |p| near(p[2], 0.0));
        if held {
            g.symmetry("x1", Symmetry::X, |p| near(p[0], 1.0));
        }
        let r = solve_static(&g.model, None, &Limits::default()).unwrap();
        let end = g.nodes_where(|p| near(p[0], 1.0));
        let at = |l: &u32| r.nodes.binary_search(l).unwrap();
        if held {
            let force: f64 = end.iter().map(|l| r.reaction[at(l)][0]).sum();
            assert!(close(force, -400.0, 1e-6), "{force}");
        } else {
            // The end is one quad8: ∫N dA/A is −1/12 at a corner and 1/3 at a mid-side node.
            let weight = |l: &u32| if g.param[l][1..].iter().any(|c| near(*c, 0.5)) { 1.0 / 3.0 } else { -1.0 / 12.0 };
            assert!(end.len() == 8 && close(end.iter().map(weight).sum(), 1.0, 1e-12));
            let mean: f64 = end.iter().map(|l| weight(l) * r.displacement[at(l)][0]).sum();
            assert!(close(mean, 2e-6, 1e-6), "{mean}");
        }
    }
}

#[test]
fn conductors_that_cannot_be_solved_are_refused_by_name() {
    let refused = |change: &dyn Fn(&mut Grid), says: &str| {
        let mut g = bar([4, 1, 1], ElementKind::Hex8, full(), HEAT);
        hold(&mut g, "cold", 300.0, |p| near(p[0], 0.0));
        change(&mut g);
        let heat = solve_heat(&g.model, None, &Limits::default()).unwrap_err().to_string();
        let query = joule_heating(&g.model, None, &Limits::default()).unwrap_err().to_string();
        assert!(heat.contains(says) && query.contains(says), "{says}: {heat} / {query}");
    };
    let load = |g: &mut Grid| g.load("busbar", current(&[("left", 0.1), ("right", 0.0)]));
    refused(
        &|g| {
            g.model.replace_material("Mat", Material { electrical_conductivity: None, ..conductor(1.0) }).unwrap();
            load(g);
        },
        "no electrical conductivity",
    );
    // Only the ends conduct, and both terminals are on the left one: the right one floats.
    refused(
        &|g| {
            let ends = g.model.elements().iter().filter(|(_, e)| e.nodes.iter().all(|n| (g.param[n][0] - 0.5).abs() > 0.24)).map(|(l, _)| *l);
            let elements = ends.collect();
            g.model.add_set("ends", Set { elements, ..Set::default() }).unwrap();
            g.face_set("cut", |p| near(p[0], 0.25));
            let faces = g.model.set("cut").unwrap().faces.iter().copied().filter(|f| g.model.set("ends").unwrap().elements.contains(&f.element));
            let faces = faces.collect();
            g.model.replace_set("cut", Set { faces, ..Set::default() }).unwrap();
            let terminals = vec![Terminal { set: "left".into(), potential: 0.1 }, Terminal { set: "cut".into(), potential: 0.0 }];
            g.load("busbar", Load::JouleHeating { set: "ends".into(), terminals });
        },
        "floating",
    );
    // Two terminals that meet along an edge at different potentials.
    refused(
        &|g| {
            g.face_set("side", |p| near(p[1], 0.0));
            g.load("busbar", current(&[("left", 0.1), ("side", 0.0)]));
        },
        "short circuit",
    );
    // A terminal without faces is named by the model's own check.
    refused(
        &|g| {
            g.node_set("dots", |p| near(p[0], 1.0));
            g.load("busbar", current(&[("left", 0.1), ("dots", 0.0)]));
        },
        "dots",
    );
}
