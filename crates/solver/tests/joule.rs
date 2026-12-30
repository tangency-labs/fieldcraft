//! Joule heating (docs/manual/structural/heat-transfer.md): the resistance of a uniform bar, of two
//! materials in series and of a hollow quarter cylinder, the heat a current leaves, and the
//! temperatures, elongation and reaction it causes; and thermoelectric conductors: the currents and
//! heat flows between held temperatures, the Peltier cooler, the couple and the generator.

mod common;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{HeatResult, Limits, joule_heating, solve_heat, solve_static};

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
                for (p, field) in e.points.iter().zip(&e.field) {
                    assert!(close(p.flux[0], 1e5 * sign, 1e-8) && close(field[0], sign, 1e-8), "{name}: {:?}", p.flux);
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

/// [`bar`] with its left half (x < L/2) of one material and its right half of another.
fn halves(low: Material, high: Material) -> Grid {
    let mut g = bar([4, 2, 1], ElementKind::Hex8, full(), HEAT);
    let half = |g: &Grid, right: bool| -> Vec<u32> {
        let in_half = |nodes: &[u32]| nodes.iter().all(|n| if right { g.param[n][0] > 0.499 } else { g.param[n][0] < 0.501 });
        g.model.elements().iter().filter(|(_, e)| in_half(&e.nodes)).map(|(l, _)| *l).collect()
    };
    for (name, right) in [("low", false), ("high", true)] {
        let elements = half(&g, right);
        g.model.add_set(name, Set { elements, ..Set::default() }).unwrap();
    }
    g.model.replace_material("Mat", low).unwrap();
    g.model.add_material("Better", high).unwrap();
    let section = |set: &str, material: &str| Section {
        set: set.into(),
        material: material.into(),
        kind: SectionKind::Solid {},
        formulation: full(),
        reference_point: None,
    };
    g.model.replace_section("solid", section("low", "Mat")).unwrap();
    g.model.add_section("better", section("high", "Better")).unwrap();
    g
}

/// The left half at σ and the right at 4σ in series: R = L/(2A) (1/σ + 1/4σ), the potential between
/// them at 1/5 of the drop from the right.
#[test]
fn two_materials_in_series_add_their_resistances() {
    let mut g = halves(conductor(1e5), conductor(4e5));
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

/// S = 200 µV/K, k = 1.5 W/(m·K), σ = 10⁵ S/m: with [`bar`]'s size R = 0.01 Ω and K = kA/L = 1.5 mW/K.
const SEEBECK: f64 = 2e-4;
const RESISTANCE: f64 = 0.01;
const CONDUCTANCE: f64 = 1.5e-3;

fn thermoelectric(seebeck: f64) -> Material {
    let base = conductor(1e5);
    let thermal = base.thermal.map(|t| Thermal { conductivity: Some(Directional::Isotropic(1.5)), ..t });
    Material { seebeck_coefficient: Some(seebeck), thermal, ..base }
}

/// The heat the held nodes where `f` holds supply.
fn supplied(g: &Grid, r: &HeatResult, f: impl Fn([f64; 3]) -> bool) -> f64 {
    g.nodes_where(f).iter().map(|l| r.reaction[r.nodes.binary_search(l).unwrap()]).sum()
}

/// Between ends held at T₀ and T_L the current is I = (V − S (T_L − T₀))/R, the temperature the straight
/// line and the parabola of the Joule heat (S T J adds nothing inside where S is constant), and the
/// heat the ends supply S T₀ I − I²R/2 + K (T₀ − T_L) and −S T_L I − I²R/2 + K (T_L − T₀) (H. J.
/// Goldsmid, *Introduction to Thermoelectricity*, 2nd ed., Springer 2016, ch. 2).
#[test]
fn a_thermoelectric_bar_between_held_temperatures() {
    for (kind, f, name) in variants() {
        let mut g = bar([4, 1, 1], kind, f, HEAT);
        g.model.replace_material("Mat", thermoelectric(SEEBECK)).unwrap();
        hold(&mut g, "near", 300.0, |p| near(p[0], 0.0));
        hold(&mut g, "far", 350.0, |p| near(p[0], 1.0));
        g.load("leg", current(&[("left", 0.05), ("right", 0.0)]));
        let i = (0.05 - SEEBECK * 50.0) / RESISTANCE;
        let (joule, conducted) = (i * i * RESISTANCE, 50.0 * CONDUCTANCE);
        let e = &joule_heating(&g.model, None, &Limits::default()).unwrap()[0];
        assert!(close(e.terminals[0].current, i, 1e-6) && close(e.terminals[1].current, -i, 1e-6), "{name}: {:?}", e.terminals);
        assert!(
            close(e.loss, joule, 1e-6) && close(e.converted, SEEBECK * i * 50.0, 1e-6) && e.difference() < 1e-6,
            "{name}: {} {}",
            e.loss,
            e.converted
        );
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        let line = |s: f64| 300.0 + 50.0 * s + joule / (2.0 * CONDUCTANCE) * s * (1.0 - s);
        // The nodal temperatures of tets and wedges with linear shape functions are not exact here.
        let exact = !matches!(kind, ElementKind::Tet4 | ElementKind::Wedge6);
        // Nor quite those of quadratic tets: their four points integrate ∇N · S T J, a cubic, only nearly.
        let tolerance = if kind == ElementKind::Tet10 { 2e-3 } else { 1e-4 };
        for (l, t) in r.nodes.iter().zip(r.temperature()).filter(|_| exact) {
            assert!((t - line(g.param[l][0])).abs() < tolerance, "{name} node {l}: {t}");
        }
        let ends = [supplied(&g, &r, |p| near(p[0], 0.0)), supplied(&g, &r, |p| near(p[0], 1.0))];
        assert!(close(ends[0], SEEBECK * 300.0 * i - 0.5 * joule - conducted, 1e-5), "{name}: {ends:?}");
        assert!(close(ends[1], -SEEBECK * 350.0 * i - 0.5 * joule + conducted, 1e-5), "{name}: {ends:?}");
        assert!(close(r.loads[0].heat, 0.05 * i, 1e-6) && r.warnings.is_empty(), "{name}: {:?} {:?}", r.loads, r.warnings);
        // The flux S T J − k ∇T, where the elements hold the parabola.
        if kind == ElementKind::Hex20 {
            for p in r.elements.iter().flat_map(|e| &e.points) {
                let s = p.xyz[0] / 0.1;
                let slope = 50.0 + joule / (2.0 * CONDUCTANCE) * (1.0 - 2.0 * s);
                assert!(close(p.flux[0] * 1e-4, SEEBECK * line(s) * i - CONDUCTANCE * slope, 1e-5), "{name}: {p:?}");
            }
        }
    }
}

/// A couple of a +S and a −S leg, its outer ends held at T_h and its junction free: at V = 2 S T_h, the
/// best there is, the junction is at T_c = (√(1 + 2 Z T_h) − 1)/Z with Z = S²σ/k, where the cooling
/// S T_c I just meets half the Joule heat and the conduction, ΔT = Z T_c²/2 (Goldsmid 2016, ch. 2). The
/// opposite current heats the junction instead, and any other voltage cools it less.
#[test]
fn a_peltier_couple_reaches_its_lowest_temperature() {
    let z = SEEBECK * SEEBECK * 1e5 / 1.5;
    let cold = ((1.0 + 2.0 * z * 300.0_f64).sqrt() - 1.0) / z;
    let junction = |voltage: f64| {
        let mut g = halves(thermoelectric(SEEBECK), thermoelectric(-SEEBECK));
        hold(&mut g, "sink", 300.0, |p| near(p[0], 0.0) || near(p[0], 1.0));
        g.load("couple", current(&[("left", 0.0), ("right", voltage)]));
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        let e = &joule_heating(&g.model, None, &Limits::default()).unwrap()[0];
        assert!(r.warnings.is_empty() && e.difference() < 1e-6, "{:?}", r.warnings);
        let l = g.nodes_where(|p| near(p[0], 0.5))[0];
        (r.temperature()[r.nodes.binary_search(&l).unwrap()], e.terminals[1].current)
    };
    let best = 2.0 * SEEBECK * 300.0;
    let (t, i) = junction(best);
    assert!((t - cold).abs() < 1e-3 && close(i, 2.0 * SEEBECK * cold / RESISTANCE, 1e-5), "{t} vs {cold}, {i}");
    assert!(junction(0.8 * best).0 > t + 0.1 && junction(1.2 * best).0 > t + 0.1);
    // Without a bound on the current it would run away; the Seebeck voltage of the hot junction holds it.
    assert!(junction(-4.0 * best).0 > 1000.0);
}

/// A generator between 500 and 300 K: no current at the open-circuit voltage S ΔT, and at half of it
/// the most power, (S ΔT)²/(4R), taken from the heat.
#[test]
fn a_generator_gives_its_open_circuit_voltage_and_matched_power() {
    let run = |voltage: f64| {
        let mut g = bar([4, 1, 1], ElementKind::Hex20, full(), HEAT);
        g.model.replace_material("Mat", thermoelectric(SEEBECK)).unwrap();
        hold(&mut g, "hot", 500.0, |p| near(p[0], 0.0));
        hold(&mut g, "cold", 300.0, |p| near(p[0], 1.0));
        g.load("leg", current(&[("left", 0.0), ("right", voltage)]));
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        (joule_heating(&g.model, None, &Limits::default()).unwrap().remove(0), r.reaction_total)
    };
    let emf = SEEBECK * 200.0;
    let (open, _) = run(emf);
    assert!(open.terminals[0].current.abs() < 1e-6 && open.loss.abs() < 1e-9, "{:?}", open.terminals);
    let (matched, heat) = run(0.5 * emf);
    let most = emf * emf / (4.0 * RESISTANCE);
    assert!(close(matched.terminal_power(), -most, 1e-6) && close(matched.converted, -2.0 * most, 1e-6), "{matched:?}");
    assert!(close(matched.loss, most, 1e-6) && close(heat, most, 1e-5), "{heat}");
    assert!(matched.temperatures.is_some_and(|[low, high]| close(low, 300.0, 1e-9) && close(high, 500.0, 1e-9)));
}

/// Whatever the shape, a conductor of constant properties between two terminals at T_a, T_b has
/// ψ = φ + S T harmonic, and so I = σ G (ψ_a − ψ_b) and the heat S T_a I + k G (T_a − T_b) − I²R/2 at a, G the
/// shape factor: (π/2) h / ln 2 for the quarter cylinder r = 1..2.
#[test]
fn a_thermoelectric_hollow_cylinder_keeps_the_bars_laws() {
    let mut g = grid([4, 4, 1], ElementKind::Hex20, |p| {
        let (r, th) = (1.0 + p[0], std::f64::consts::FRAC_PI_2 * p[1]);
        [r * th.cos(), r * th.sin(), 0.3 * p[2]]
    });
    g.define(iso(2e11, 0.3), None, full(), HEAT);
    g.model.replace_material("Mat", thermoelectric(SEEBECK)).unwrap();
    g.face_set("inner", |p| near(p[0], 0.0));
    g.face_set("outer", |p| near(p[0], 1.0));
    hold(&mut g, "near", 300.0, |p| near(p[0], 0.0));
    hold(&mut g, "far", 320.0, |p| near(p[0], 1.0));
    g.load("disc", current(&[("inner", 0.05), ("outer", 0.0)]));
    let shape = std::f64::consts::FRAC_PI_2 * 0.3 / 2f64.ln();
    let drop = 0.05 - SEEBECK * 20.0;
    let i = 1e5 * shape * drop;
    let e = &joule_heating(&g.model, None, &Limits::default()).unwrap()[0];
    assert!(close(e.terminals[0].current, i, 1e-3) && e.difference() < 1e-6, "{:?} vs {i}", e.terminals);
    let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
    let inner = supplied(&g, &r, |p| near(p[0], 0.0));
    let exact = SEEBECK * 300.0 * i - 1.5 * shape * 20.0 - 0.5 * i * drop;
    assert!(close(inner, exact, 5e-3) && r.warnings.is_empty(), "{inner} vs {exact}, {:?}", r.warnings);
}

/// The far end gives its heat to the air or to its surroundings: what arrives there,
/// S T I + I²R/2 − K (T − T₀), is what leaves it.
#[test]
fn a_thermoelectric_bar_cooled_at_its_end_balances() {
    let (film, emissivity) = (100.0, 0.9);
    for radiates in [false, true] {
        let mut g = bar([4, 1, 1], ElementKind::Hex8, full(), HEAT);
        g.model.replace_material("Mat", thermoelectric(SEEBECK)).unwrap();
        hold(&mut g, "near", 300.0, |p| near(p[0], 0.0));
        g.load("leg", current(&[("left", 0.05), ("right", 0.0)]));
        let set = "right".to_string();
        let end = if radiates { Load::Radiation { set, emissivity, ambient: 300.0 } } else { Load::Convection { set, film, sink: 300.0 } };
        g.load("air", end);
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        let i = joule_heating(&g.model, None, &Limits::default()).unwrap()[0].terminals[0].current;
        let l = g.nodes_where(|p| near(p[0], 1.0))[0];
        let t = r.temperature()[r.nodes.binary_search(&l).unwrap()];
        assert!(t > 310.0 && close(i, (0.05 - SEEBECK * (t - 300.0)) / RESISTANCE, 1e-6), "{t} {i}");
        let arrives = SEEBECK * t * i + 0.5 * i * i * RESISTANCE - CONDUCTANCE * (t - 300.0);
        let per_area = if radiates { emissivity * STEFAN_BOLTZMANN * (t.powi(4) - 300f64.powi(4)) } else { film * (t - 300.0) };
        let leaves = per_area * 1e-4;
        let air = r.loads.iter().find(|l| l.kind != "joule_heating").unwrap();
        assert!(close(arrives, leaves, 1e-4) && close(-air.heat, leaves, 1e-6), "{radiates}: {arrives} vs {leaves}, {:?}", r.loads);
        assert!((r.applied_total + r.reaction_total).abs() < 1e-6 && r.warnings.is_empty(), "{:?}", r.warnings);
    }
}

#[test]
fn a_transient_step_refuses_a_thermoelectric_conductor() {
    let transient = Transient { end_time: 1.0, increment: 0.5, initial_temperature: 300.0, theta: 1.0 };
    let mut g = bar([4, 1, 1], ElementKind::Hex8, full(), Procedure::HeatTransfer { transient: Some(transient) });
    let mut material = thermoelectric(SEEBECK);
    material.density = Some(7000.0);
    material.thermal = material.thermal.map(|t| Thermal { specific_heat: Some(200.0), ..t });
    g.model.replace_material("Mat", material).unwrap();
    hold(&mut g, "near", 300.0, |p| near(p[0], 0.0));
    g.load("leg", current(&[("left", 0.05), ("right", 0.0)]));
    let e = solve_heat(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("thermoelectric") && e.contains("transient"), "{e}");
    // Nor does the query answer when every temperature is held, and there is no heat to solve.
    hold(&mut g, "every", 300.0, |_| true);
    let e = joule_heating(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("thermoelectric") && e.contains("transient"), "{e}");
}

/// A weak circuit settles to its own tolerance beside one of forty times its voltage. The two meet at a
/// plane of held temperature, so neither warms the other.
#[test]
fn a_strong_circuit_does_not_hide_an_unsettled_weak_one() {
    let weak = |strong: Option<f64>| {
        let mut g = halves(thermoelectric(SEEBECK), thermoelectric(SEEBECK));
        hold(&mut g, "start", 300.0, |p| near(p[0], 0.0));
        hold(&mut g, "middle", 300.0, |p| near(p[0], 0.5));
        for (name, half) in [("low_end", "low"), ("high_end", "high")] {
            let inside = g.model.set(half).unwrap().elements.clone();
            let faces = g.faces_where(|p| near(p[0], 0.5)).into_iter().filter(|f| inside.contains(&f.element)).collect();
            g.model.add_set(name, Set { faces, ..Set::default() }).unwrap();
        }
        let load = |set: &str, terminals: [(&str, f64); 2]| {
            let terminals = terminals.iter().map(|(set, potential)| Terminal { set: (*set).into(), potential: *potential }).collect();
            Load::JouleHeating { set: set.into(), terminals }
        };
        g.load("weak", load("high", [("high_end", 0.0), ("right", 0.05)]));
        if let Some(voltage) = strong {
            g.load("strong", load("low", [("left", voltage), ("low_end", 0.0)]));
        }
        let e = joule_heating(&g.model, None, &Limits::default()).unwrap().into_iter().find(|e| e.load == "weak").unwrap();
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        let l = g.nodes_where(|p| near(p[0], 1.0))[0];
        (e.terminals[1].current, r.temperature()[r.nodes.binary_search(&l).unwrap()])
    };
    let (alone, beside) = (weak(None), weak(Some(2.0)));
    // Against V/R of half the bar.
    assert!((alone.0 - beside.0).abs() < 1e-7 * (0.05 / (0.5 * RESISTANCE)), "{alone:?} {beside:?}");
    assert!((alone.1 - beside.1).abs() < 1e-4, "{alone:?} {beside:?}");
}

/// With every temperature held the held values are the state, but a tie between solids held at different
/// temperatures is still refused.
#[test]
fn held_temperatures_must_agree_across_a_tie() {
    let run = |block: f64| {
        let mut g = bar([2, 1, 1], ElementKind::Hex8, full(), HEAT);
        g.model.replace_material("Mat", thermoelectric(SEEBECK)).unwrap();
        hold(&mut g, "every", 300.0, |_| true);
        g.load("leg", current(&[("left", 0.05), ("right", 0.0)]));
        // A block against the right end, on its own nodes.
        let corners =
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
        let nodes: Vec<u32> = (5001..5009).collect();
        for (l, c) in nodes.iter().zip(corners) {
            g.model.set_node(*l, [0.1 + 0.05 * c[0], 0.01 * c[1], 0.01 * c[2]]).unwrap();
        }
        g.model.set_element(5001, ElementKind::Hex8, nodes.clone()).unwrap();
        g.model.add_set("block", Set { elements: vec![5001], nodes, ..Set::default() }).unwrap();
        let kind = SectionKind::Solid {};
        let section = Section { set: "block".into(), material: "Mat".into(), kind, formulation: full(), reference_point: None };
        g.model.add_section("block", section).unwrap();
        let face = ElementKind::Hex8.faces().iter().position(|f| f.iter().all(|k| corners[*k][0] == 0.0)).unwrap();
        let faces = vec![ElementFace { element: 5001, face: face as u8 + 1 }];
        g.model.add_set("block_left", Set { faces, ..Set::default() }).unwrap();
        g.model.add_tie("joint", Tie::new("right", "block_left")).unwrap();
        g.bc("block", BoundaryCondition::Temperature { target: Target::Set("block".into()), value: block });
        joule_heating(&g.model, None, &Limits::default())
    };
    assert!(close(run(300.0).unwrap()[0].terminals[0].current, 0.05 / RESISTANCE, 1e-6));
    let e = run(350.0).unwrap_err().to_string();
    assert!(e.contains("joint") && e.contains("contradicts the prescribed values"), "{e}");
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
