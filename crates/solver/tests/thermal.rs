//! Analytic verification of heat transfer and thermal stress (docs/manual/structural/heat-transfer.md):
//! steady conduction through a slab (prescribed temperatures, a heat source, convection),
//! radial conduction through a thick cylinder, transient conduction into a semi-infinite solid
//! (erfc), free and constrained thermal expansion, a bimetal strip (Timoshenko 1925) and the
//! coupled temperature–displacement step.

mod common;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Limits, solve_heat, solve_static};

const K: f64 = 45.0;

/// Replace the grid's material with `elastic` plus thermal properties.
fn thermal(g: &mut Grid, elastic: Elastic, density: Option<f64>, t: Thermal) {
    g.model.replace_material("Mat", Material { elastic: Some(elastic), density, thermal: Some(t), ..Material::default() }).unwrap();
}

fn conductor(k: f64) -> Thermal {
    Thermal { conductivity: Some(Directional::Isotropic(k)), ..Thermal::default() }
}

fn hold(g: &mut Grid, name: &str, value: f64, f: impl Fn([f64; 3]) -> bool) {
    g.node_set(name, f);
    g.bc(name, BoundaryCondition::Temperature { target: Target::Set(name.into()), value });
}

fn temperature_at(r: &fieldcraft_solver::HeatResult, label: u32) -> f64 {
    r.temperature()[r.nodes.binary_search(&label).unwrap()]
}

/// Abramowitz & Stegun 7.1.26 is too coarse here; erfc by its continued fraction for large x and
/// the Taylor series for small x, both to ~1e-15.
fn erfc(x: f64) -> f64 {
    if x < 2.0 {
        // erf x = 2/√π Σ (−1)ⁿ x^(2n+1) / (n! (2n + 1)).
        let mut sum = 0.0;
        let mut term = x;
        for n in 0..200 {
            let t = term / (2 * n + 1) as f64;
            sum += t;
            term *= -x * x / (n + 1) as f64;
            if t.abs() < 1e-17 {
                break;
            }
        }
        1.0 - 2.0 / std::f64::consts::PI.sqrt() * sum
    } else {
        // Lentz evaluation of erfc x = e^(−x²)/√π · 1/(x + ½/(x + 1/(x + 3/2/(x + …)))).
        let mut f = x;
        for n in (1..200).rev() {
            f = x + n as f64 / 2.0 / f;
        }
        (-x * x).exp() / std::f64::consts::PI.sqrt() / f
    }
}

#[test]
fn erfc_matches_reference_values() {
    for (x, want) in [(0.0, 1.0), (0.5, 0.479_500_122_186_953_5), (1.0, 0.157_299_207_050_285_1), (2.5, 4.069_520_174_449_59e-4)] {
        assert!((erfc(x) - want).abs() < 1e-13 * want.max(1e-3), "{x}: {} vs {want}", erfc(x));
    }
}

#[test]
fn slab_steady_conduction_is_linear_with_the_fourier_flux() {
    // A 4 × 1 × 1 slab, 20 at x = 0 and 100 at x = 4: T linear, q_x = −k ΔT / L everywhere.
    for (kind, f, name) in variants() {
        let mut g = grid([4, 1, 1], kind, |p| [4.0 * p[0], p[1], p[2]]);
        g.define(iso(2e5, 0.3), None, f, Procedure::HeatTransfer { transient: None });
        thermal(&mut g, iso(2e5, 0.3), None, conductor(K));
        hold(&mut g, "cold", 20.0, |p| near(p[0], 0.0));
        hold(&mut g, "hot", 100.0, |p| near(p[0], 1.0));
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        for (l, p) in &g.param {
            let t = temperature_at(&r, *l);
            assert!((t - (20.0 + 80.0 * p[0])).abs() < 1e-9, "{name} node {l}: {t}");
        }
        for e in &r.elements {
            for p in &e.points {
                assert!((p.flux[0] + K * 20.0).abs() < 1e-8 && p.flux[1].abs() < 1e-8 && p.flux[2].abs() < 1e-8, "{name}: {:?}", p.flux);
            }
        }
        // The heat entering at the hot face leaves at the cold one: q A = k ΔT / L · 1.
        let hot: f64 = g.nodes_where(|p| near(p[0], 1.0)).iter().map(|l| r.reaction[r.nodes.binary_search(l).unwrap()]).sum();
        assert!((hot - K * 20.0).abs() < 1e-8, "{name}: {hot}");
        assert!(r.reaction_total.abs() < 1e-8 && r.warnings.iter().all(|w| !w.contains("differ")), "{name}");
    }
}

#[test]
fn slab_with_a_heat_source_and_convection() {
    // Uniform source Q in a slab of length L held at 0 at x = 0, convecting to T∞ at x = L:
    // T(x) = −Q x²/(2k) + a x with k a − Q L = h (T∞ − T(L)) from the energy balance at x = L,
    // a = (Q L + h T∞ + h Q L²/(2k)) / (k + h L). Quadratic in x: exact at the nodes of the
    // quadratic elements.
    let (q, h, sink, l) = (300.0, 25.0, 60.0, 2.0);
    let a = (q * l + h * sink + h * q * l * l / (2.0 * K)) / (K + h * l);
    let exact = |x: f64| -q * x * x / (2.0 * K) + a * x;
    for (kind, f, name) in variants().into_iter().filter(|v| matches!(v.0, ElementKind::Hex20 | ElementKind::Tet10)) {
        let mut g = grid([4, 1, 1], kind, |p| [l * p[0], 0.5 * p[1], 0.5 * p[2]]);
        g.define(iso(2e5, 0.3), None, f, Procedure::HeatTransfer { transient: None });
        thermal(&mut g, iso(2e5, 0.3), None, conductor(K));
        hold(&mut g, "base", 0.0, |p| near(p[0], 0.0));
        g.face_set("end", |p| near(p[0], 1.0));
        g.load("film", Load::Convection { set: "end".into(), film: h, sink });
        g.load("source", Load::HeatSource { set: "all".into(), power: q });
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        for (lb, p) in &g.param {
            let t = temperature_at(&r, *lb);
            assert!((t - exact(l * p[0])).abs() < 1e-9 * exact(l).abs(), "{name} x = {}: {t} vs {}", l * p[0], exact(l * p[0]));
        }
        // Steady balance: what the source and the film supply leaves through the held face,
        // (Q L + h (T∞ − T(L))) A.
        let supplied = (q * l + h * (sink - exact(l))) * 0.25;
        assert!((r.reaction_total + supplied).abs() < 1e-9 * supplied, "{name}: {} vs {supplied}", -r.reaction_total);
        assert!((r.applied_total - supplied).abs() < 1e-9 * supplied, "{name}");
    }
    // A flux on a face instead of convection: T = −Q x²/(2k) + (Q L + q″) x / k.
    let qs = 700.0;
    let mut g = grid([4, 1, 1], ElementKind::Hex20, |p| [l * p[0], 0.5 * p[1], 0.5 * p[2]]);
    g.define(iso(2e5, 0.3), None, full(), Procedure::HeatTransfer { transient: None });
    thermal(&mut g, iso(2e5, 0.3), None, conductor(K));
    hold(&mut g, "base", 0.0, |p| near(p[0], 0.0));
    g.face_set("end", |p| near(p[0], 1.0));
    g.load("flux", Load::SurfaceFlux { set: "end".into(), flux: qs });
    g.load("source", Load::HeatSource { set: "all".into(), power: q });
    let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
    for (lb, p) in &g.param {
        let x = l * p[0];
        let want = -q * x * x / (2.0 * K) + (q * l + qs) * x / K;
        assert!((temperature_at(&r, *lb) - want).abs() < 1e-9 * want.abs().max(1.0));
    }
}

#[test]
fn thick_cylinder_radial_conduction() {
    // A quarter of a hollow cylinder r = 1..2 held at 100 inside and 0 outside:
    // T = 100 (1 − ln r / ln 2). The cut faces are insulated by symmetry.
    for (kind, n, tol) in [(ElementKind::Hex20, [6, 6, 1], 2e-4), (ElementKind::Hex8, [16, 16, 1], 2e-3)] {
        let mut g = grid(n, kind, |p| {
            let (r, th) = (1.0 + p[0], std::f64::consts::FRAC_PI_2 * p[1]);
            [r * th.cos(), r * th.sin(), 0.3 * p[2]]
        });
        g.define(iso(2e5, 0.3), None, full(), Procedure::HeatTransfer { transient: None });
        thermal(&mut g, iso(2e5, 0.3), None, conductor(K));
        hold(&mut g, "inner", 100.0, |p| near(p[0], 0.0));
        hold(&mut g, "outer", 0.0, |p| near(p[0], 1.0));
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        let mut worst: f64 = 0.0;
        for (l, p) in &g.param {
            let rad = 1.0 + p[0];
            worst = worst.max((temperature_at(&r, *l) - 100.0 * (1.0 - rad.ln() / 2f64.ln())).abs());
        }
        assert!(worst < tol * 100.0, "{kind:?}: {worst}");
        // The heat flow through the quarter: Q = (π/2) k L ΔT / ln 2.
        let q_exact = std::f64::consts::FRAC_PI_2 * K * 0.3 * 100.0 / 2f64.ln();
        let q_in: f64 = g.nodes_where(|p| near(p[0], 0.0)).iter().map(|l| r.reaction[r.nodes.binary_search(l).unwrap()]).sum::<f64>().abs();
        assert!((q_in - q_exact).abs() < 10.0 * tol * q_exact, "{kind:?}: {q_in} vs {q_exact}");
    }
}

#[test]
fn transient_conduction_into_a_semi_infinite_solid() {
    // A long bar at 0 whose end x = 0 is held at 1 from t = 0: T = erfc(x / (2√(κt))), κ = k/(ρc),
    // until the front reaches the far end (here 2√(κt) ≤ L/4).
    let (rho, c, length): (f64, f64, f64) = (7.8, 0.46, 10.0);
    let kappa = K / (rho * c);
    let end = (length / 8.0).powi(2) / kappa;
    for (theta, increments) in [(0.5, 200usize), (1.0, 800)] {
        let mut g = grid([100, 1, 1], ElementKind::Hex8, |p| [length * p[0], 0.1 * p[1], 0.1 * p[2]]);
        let tr = Transient { end_time: end, increment: end / increments as f64, theta, initial_temperature: 0.0 };
        g.define(iso(2e5, 0.3), Some(rho), full(), Procedure::HeatTransfer { transient: Some(tr) });
        thermal(&mut g, iso(2e5, 0.3), Some(rho), Thermal { specific_heat: Some(c), ..conductor(K) });
        hold(&mut g, "end", 1.0, |p| near(p[0], 0.0));
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        assert_eq!(*r.times.last().unwrap(), end);
        let mut worst: f64 = 0.0;
        for (l, p) in &g.param {
            let x = length * p[0];
            worst = worst.max((temperature_at(&r, *l) - erfc(x / (2.0 * (kappa * end).sqrt()))).abs());
        }
        assert!(worst < 5e-3, "θ = {theta}: {worst}");
        // Frames start at the initial temperature.
        assert!(r.frames[0].iter().all(|t| *t == 0.0) && r.times[0] == 0.0);
    }
}

/// A 4 × 1 × 1 bar of `kind` heated by `dt` through a temperature load, held as `hold` says.
fn heated_bar(kind: ElementKind, f: Formulation, alpha: Directional, dt: f64, poisson: f64) -> Grid {
    let mut g = grid([4, 1, 1], kind, |p| [4.0 * p[0], p[1], p[2]]);
    g.define(iso(2e5, poisson), None, f, Procedure::Static {});
    thermal(&mut g, iso(2e5, poisson), None, Thermal { expansion: Some(alpha), reference_temperature: 20.0, ..Thermal::default() });
    g.node_set("everything", |_| true);
    g.load("heat", Load::Temperature { target: Target::Set("everything".into()), value: 20.0 + dt, thickness_difference: None });
    g
}

#[test]
fn free_thermal_expansion_is_stress_free() {
    // Held only against rigid motion (3-2-1 by symmetry planes through a corner): ΔL = α L ΔT
    // along each axis, no stress.
    let alpha = [1.2e-5, 2.0e-5, 0.8e-5];
    for (kind, f, name) in variants() {
        let mut g = heated_bar(kind, f, Directional::Orthotropic(alpha), 80.0, 0.3);
        g.symmetry("x0", Symmetry::X, |p| near(p[0], 0.0));
        g.symmetry("y0", Symmetry::Y, |p| near(p[1], 0.0));
        g.symmetry("z0", Symmetry::Z, |p| near(p[2], 0.0));
        let r = solve_static(&g.model, None, &Limits::default()).unwrap();
        for (i, l) in r.nodes.iter().enumerate() {
            let x = g.model.node(*l).unwrap().xyz;
            for k in 0..3 {
                assert!((r.displacement[i][k] - alpha[k] * 80.0 * x[k]).abs() < 1e-12, "{name} node {l}");
            }
            assert!(r.stress[i].iter().all(|s| s.abs() < 1e-6), "{name}: {:?}", r.stress[i]);
        }
        assert!(r.reaction.iter().flatten().all(|v| v.abs() < 1e-6), "{name}");
    }
}

#[test]
fn constrained_bar_carries_minus_e_alpha_dt() {
    // Both ends held axially, the sides free: σ_xx = −E α ΔT, the others zero, for any ν.
    for (kind, f, name) in variants() {
        let mut g = heated_bar(kind, f, Directional::Isotropic(1.2e-5), 50.0, 0.3);
        g.symmetry("x0", Symmetry::X, |p| near(p[0], 0.0));
        g.symmetry("x1", Symmetry::X, |p| near(p[0], 1.0));
        g.symmetry("y0", Symmetry::Y, |p| near(p[1], 0.0));
        g.symmetry("z0", Symmetry::Z, |p| near(p[2], 0.0));
        let r = solve_static(&g.model, None, &Limits::default()).unwrap();
        let want = -2e5 * 1.2e-5 * 50.0;
        for s in &r.stress {
            assert!((s[0] - want).abs() < 1e-8 * want.abs(), "{name}: {s:?}");
            assert!(s[1..].iter().all(|v| v.abs() < 1e-8 * want.abs()), "{name}: {s:?}");
        }
        // The ends push back with σ A.
        let rx: f64 = g.nodes_where(|p| near(p[0], 1.0)).iter().map(|l| r.reaction[r.nodes.binary_search(l).unwrap()][0]).sum();
        assert!((rx - want).abs() < 1e-8 * want.abs(), "{name}: {rx}");
    }
}

#[test]
fn bimetal_strip_bends_as_timoshenko_says() {
    // Two equal layers (thickness t each, same E, ν = 0) with α₁, α₂, heated by ΔT, clamped at
    // x = 0: curvature κ = 3 Δα ΔT / (2 h) with h = 2t (Timoshenko 1925, m = n = 1), tip rise
    // κ L² / 2.
    let (len, t, dt, a1, a2) = (20.0, 0.5, 100.0, 1.0e-5, 2.0e-5);
    let mut g = grid([20, 1, 4], ElementKind::Hex20, |p| [len * p[0], 1.0 * p[1], 2.0 * t * p[2]]);
    let all: Vec<u32> = g.model.elements().keys().copied().collect();
    let (bottom, top): (Vec<u32>, Vec<u32>) =
        all.into_iter().partition(|e| g.model.element(*e).unwrap().nodes.iter().all(|n| g.param[n][2] <= 0.5 + 1e-12));
    g.model.add_set("bottom", Set { elements: bottom, ..Set::default() }).unwrap();
    g.model.add_set("top", Set { elements: top, ..Set::default() }).unwrap();
    for (name, alpha) in [("Low", a1), ("High", a2)] {
        g.model
            .add_material(
                name,
                Material {
                    elastic: Some(iso(2e5, 0.0)),
                    density: None,
                    thermal: Some(Thermal { expansion: Some(Directional::Isotropic(alpha)), reference_temperature: 0.0, ..Thermal::default() }),
                    ..Material::default()
                },
            )
            .unwrap();
    }
    g.model
        .add_section(
            "low",
            Section { set: "bottom".into(), material: "Low".into(), kind: SectionKind::Solid {}, formulation: full(), reference_point: None },
        )
        .unwrap();
    g.model
        .add_section(
            "high",
            Section { set: "top".into(), material: "High".into(), kind: SectionKind::Solid {}, formulation: full(), reference_point: None },
        )
        .unwrap();
    g.model.add_step(Step::new("Step", Procedure::Static {}), None).unwrap();
    g.fixed("root", |p| near(p[0], 0.0));
    g.node_set("everything", |_| true);
    g.load("heat", Load::Temperature { target: Target::Set("everything".into()), value: dt, thickness_difference: None });
    let r = solve_static(&g.model, None, &Limits::default()).unwrap();
    let kappa = 1.5 * (a2 - a1) * dt / (2.0 * t);
    let want = -kappa * len * len / 2.0;
    // The tip's mid-height nodes (the high-α layer on top lengthens, so the strip curls down).
    let tip: Vec<f64> = g
        .param
        .iter()
        .filter(|(_, p)| near(p[0], 1.0) && near(p[2], 0.5))
        .map(|(l, _)| r.displacement[r.nodes.binary_search(l).unwrap()][2])
        .collect();
    assert!(!tip.is_empty());
    for w in tip {
        assert!((w - want).abs() < 0.02 * want.abs(), "{w} vs {want}");
    }
}

#[test]
fn coupled_step_matches_heat_then_static() {
    // A slab held at 20 and 100 at its ends, free to expand (3-2-1): the coupled step gives the
    // heat step's temperatures and the static step's displacements for that field.
    let (alpha, tref) = (1.2e-5, 20.0);
    let build = |procedure: Procedure| {
        let mut g = grid([4, 1, 1], ElementKind::Hex20, |p| [4.0 * p[0], p[1], p[2]]);
        g.define(iso(2e5, 0.3), None, full(), procedure);
        let t = Thermal { expansion: Some(Directional::Isotropic(alpha)), reference_temperature: tref, ..conductor(K) };
        thermal(&mut g, iso(2e5, 0.3), None, t);
        g
    };
    let mut c = build(Procedure::CoupledTemperatureDisplacement {});
    hold(&mut c, "cold", 20.0, |p| near(p[0], 0.0));
    hold(&mut c, "hot", 100.0, |p| near(p[0], 1.0));
    c.symmetry("x0", Symmetry::X, |p| near(p[0], 0.0));
    c.symmetry("y0", Symmetry::Y, |p| near(p[1], 0.0));
    c.symmetry("z0", Symmetry::Z, |p| near(p[2], 0.0));
    let r = solve_static(&c.model, None, &Limits::default()).unwrap();
    let temps = r.temperature.clone().unwrap();
    for (i, l) in r.nodes.iter().enumerate() {
        let x = c.model.node(*l).unwrap().xyz;
        assert!((temps[i] - (20.0 + 20.0 * x[0])).abs() < 1e-9);
    }
    // The heat step alone gives the same temperatures.
    let mut h = build(Procedure::HeatTransfer { transient: None });
    hold(&mut h, "cold", 20.0, |p| near(p[0], 0.0));
    hold(&mut h, "hot", 100.0, |p| near(p[0], 1.0));
    let hr = solve_heat(&h.model, None, &Limits::default()).unwrap();
    assert_eq!(hr.temperature(), temps.as_slice());
    // A static step with the same field as temperature loads (one per plane x = const) gives the
    // same displacements and stresses.
    let mut s = build(Procedure::Static {});
    s.symmetry("x0", Symmetry::X, |p| near(p[0], 0.0));
    s.symmetry("y0", Symmetry::Y, |p| near(p[1], 0.0));
    s.symmetry("z0", Symmetry::Z, |p| near(p[2], 0.0));
    for k in 0..=8 {
        let name = format!("plane{k}");
        s.node_set(&name, |p| near(p[0], k as f64 / 8.0));
        s.load(&name, Load::Temperature { target: Target::Set(name.clone()), value: 20.0 + 20.0 * 4.0 * k as f64 / 8.0, thickness_difference: None });
    }
    let sr = solve_static(&s.model, None, &Limits::default()).unwrap();
    let scale = sr.displacement.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    assert!(scale > 0.0);
    for (a, b) in r.displacement.iter().flatten().zip(sr.displacement.iter().flatten()) {
        assert!((a - b).abs() < 1e-12 * scale, "{a} vs {b}");
    }
    for (a, b) in r.stress.iter().flatten().zip(sr.stress.iter().flatten()) {
        assert!((a - b).abs() < 1e-6, "{a} vs {b}");
    }
    assert!(sr.temperature.is_none());
}

#[test]
fn heat_steps_refuse_what_they_cannot_solve() {
    // Nothing holds the temperature level.
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| p);
    g.define(iso(2e5, 0.3), None, full(), Procedure::HeatTransfer { transient: None });
    thermal(&mut g, iso(2e5, 0.3), None, conductor(K));
    g.face_set("end", |p| near(p[0], 1.0));
    g.load("flux", Load::SurfaceFlux { set: "end".into(), flux: 10.0 });
    let e = solve_heat(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("undetermined"), "{e}");
    // No conductivity: the model check says so.
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| p);
    g.define(iso(2e5, 0.3), None, full(), Procedure::HeatTransfer { transient: None });
    hold(&mut g, "end", 1.0, |p| near(p[0], 0.0));
    let e = solve_heat(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("conductivity"), "{e}");
    // Transient without a specific heat.
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| p);
    g.define(iso(2e5, 0.3), Some(1.0), full(), Procedure::HeatTransfer { transient: Some(Transient::new(1.0, 0.1)) });
    thermal(&mut g, iso(2e5, 0.3), Some(1.0), conductor(K));
    hold(&mut g, "end", 1.0, |p| near(p[0], 0.0));
    let e = solve_heat(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("specific heat"), "{e}");
    // Conflicting prescribed temperatures.
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| p);
    g.define(iso(2e5, 0.3), None, full(), Procedure::HeatTransfer { transient: None });
    thermal(&mut g, iso(2e5, 0.3), None, conductor(K));
    hold(&mut g, "a", 1.0, |p| near(p[0], 0.0));
    hold(&mut g, "b", 2.0, |p| near(p[0], 0.0));
    assert!(solve_heat(&g.model, None, &Limits::default()).is_err());
    // A hard cap on the unknowns.
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| p);
    g.define(iso(2e5, 0.3), None, full(), Procedure::HeatTransfer { transient: None });
    thermal(&mut g, iso(2e5, 0.3), None, conductor(K));
    hold(&mut g, "a", 1.0, |p| near(p[0], 0.0));
    let tight = Limits { max_dofs: 3, ..Limits::default() };
    assert!(solve_heat(&g.model, None, &tight).unwrap_err().to_string().contains("limit"));
    // A static step is not a heat step.
    let g = heated_bar(ElementKind::Hex8, full(), Directional::Isotropic(1e-5), 10.0, 0.3);
    assert!(solve_heat(&g.model, None, &Limits::default()).is_err());
}

/// One rod3 or two rod2 along X over [0, `len`], heated by `dt`, fixed at x = 0, the other
/// nodes held in Y and Z, and the end held along X too when `held`.
fn heated_rod(kind: ElementKind, len: f64, alpha: [f64; 3], dt: f64, held: bool) -> fieldcraft_solver::StaticResult {
    let mut m = Model::default();
    for (label, x) in [(1, 0.0), (2, len), (3, 0.5 * len)] {
        m.set_node(label, [x, 0.0, 0.0]).unwrap();
    }
    // One rod3, or two rod2 in a row.
    let elements = if kind == ElementKind::Rod3 {
        m.set_element(1, kind, vec![1, 2, 3]).unwrap();
        vec![1]
    } else {
        m.set_element(1, kind, vec![1, 3]).unwrap();
        m.set_element(2, kind, vec![3, 2]).unwrap();
        vec![1, 2]
    };
    m.add_set("rod", Set { elements, nodes: vec![1, 2, 3], ..Set::default() }).unwrap();
    m.add_set("a", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_set("b", Set { nodes: vec![2], ..Set::default() }).unwrap();
    m.add_set("c", Set { nodes: vec![3], ..Set::default() }).unwrap();
    let thermal = Thermal { expansion: Some(Directional::Orthotropic(alpha)), reference_temperature: 0.0, ..Thermal::default() };
    m.add_material("Mat", Material { elastic: Some(iso(2e5, 0.3)), thermal: Some(thermal), ..Material::default() }).unwrap();
    m.add_section(
        "rod",
        Section { set: "rod".into(), material: "Mat".into(), kind: SectionKind::Rod { area: 4.0 }, formulation: full(), reference_point: None },
    )
    .unwrap();
    let mut step = Step::new("Step", Procedure::Static {});
    let lateral = [None, Some(0.0), Some(0.0)];
    for (name, v) in [("a", [Some(0.0); 3]), ("b", if held { [Some(0.0); 3] } else { lateral }), ("c", lateral)] {
        let values = [v[0], v[1], v[2], None, None, None];
        m.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values }).unwrap();
        step.boundary_conditions.insert(name.into());
    }
    m.add_load("warm", Load::Temperature { target: Target::Set("rod".into()), value: dt, thickness_difference: None }).unwrap();
    step.loads.insert("warm".into());
    m.add_step(step, None).unwrap();
    solve_static(&m, None, &Limits::default()).unwrap()
}

#[test]
fn trusses_take_thermal_strain_along_their_axis() {
    // Along X the member's thermal strain is αₓ ΔT (the projection Σ αₖ tₖ² is checked on the
    // kernel): free it lengthens by αₓ ΔT L stress-free; held at both ends it carries −E αₓ ΔT.
    let alpha = [1.0e-5, 2.0e-5, 3.0e-5];
    let (e, area, dt, len) = (2e5, 4.0, 50.0, 3.0);
    let sigma = -e * alpha[0] * dt;
    for kind in [ElementKind::Rod2, ElementKind::Rod3] {
        let r = heated_rod(kind, len, alpha, dt, true);
        for p in r.elements.iter().flat_map(|el| &el.points) {
            assert!((p.stress[0] - sigma).abs() < 1e-9 * sigma.abs(), "{kind:?}: {:?}", p.stress);
        }
        let reaction = r.reaction[r.nodes.binary_search(&2).unwrap()][0];
        assert!((reaction - sigma * area).abs() < 1e-9 * (sigma * area).abs(), "{kind:?}: {reaction}");
        let r = heated_rod(kind, len, alpha, dt, false);
        let u = r.displacement[r.nodes.binary_search(&2).unwrap()][0];
        assert!((u - alpha[0] * dt * len).abs() < 1e-12, "{kind:?}: {u}");
        assert!(r.elements.iter().flat_map(|el| &el.points).all(|p| p.stress[0].abs() < 1e-9));
    }
}

#[test]
fn heat_factor_cap_reports_value_bytes_before_allocation() {
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| [2.0 * p[0], p[1], p[2]]);
    g.define(iso(1000.0, 0.3), None, full(), Procedure::HeatTransfer { transient: None });
    thermal(&mut g, iso(1000.0, 0.3), None, conductor(K));
    hold(&mut g, "cold", 0.0, |p| near(p[0], 0.0));
    let before = g.model.clone();
    let tight = Limits { max_factor_entries: 1, ..Limits::default() };
    let e = solve_heat(&g.model, None, &tight).unwrap_err().to_string();
    assert!(e.contains("bytes of factor values alone") && e.contains("limit is 1 entries"), "{e}");
    assert_eq!(g.model, before);
    assert!(solve_heat(&g.model, None, &Limits::default()).is_ok());
}

/// An insulated cube heated by a uniform source q that follows the ramp a(t) = t / T: the
/// temperature stays uniform with ρc dT/dt = q a(t), T(t) = T₀ + q t² / (2 ρc T). Crank–Nicolson
/// integrates the linear a exactly, so every frame matches to round-off: ρc = 7.8 × 0.46 = 3.588,
/// q = 3, T = 2, at the end T₀ + 3 × 4 / (2 × 3.588 × 2) = 10 + 0.836120401337… .
#[test]
fn heat_source_follows_a_ramp_amplitude() {
    let (rho, c, q, end, t0) = (7.8, 0.46, 3.0, 2.0, 10.0);
    let mut g = grid([2, 2, 2], ElementKind::Hex8, |p| p);
    let tr = Transient { end_time: end, increment: 0.2, theta: 0.5, initial_temperature: t0 };
    g.define(iso(2e5, 0.3), Some(rho), full(), Procedure::HeatTransfer { transient: Some(tr) });
    thermal(&mut g, iso(2e5, 0.3), Some(rho), Thermal { specific_heat: Some(c), ..conductor(K) });
    g.load("q", Load::HeatSource { set: "all".into(), power: q });
    let ramp = Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 0.0 }, AmplitudePoint { time: end, value: 1.0 }].into() };
    g.model.add_amplitude("ramp", ramp).unwrap();
    g.model.set_load_amplitude("q", Some("ramp")).unwrap();
    let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
    assert_eq!(r.times.len(), 11);
    for (t, frame) in r.times.iter().zip(&r.frames) {
        let exact = t0 + q * t * t / (2.0 * rho * c * end);
        let worst = frame.iter().map(|x| (x - exact).abs()).fold(0.0, f64::max);
        assert!(worst < 1e-10, "t = {t}: {worst}");
    }
    assert!((temperature_at(&r, 1) - 10.836_120_401_337_79).abs() < 1e-10);
    // The same source without the amplitude: T₀ + q t / ρc, 10 + 6 / 3.588 = 11.672… at the end.
    g.model.set_load_amplitude("q", None).unwrap();
    let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
    assert!((temperature_at(&r, 1) - (t0 + q * end / (rho * c))).abs() < 1e-10);
}

/// A prescribed temperature that follows a smooth step from (0, 0) to (1, 1) is 300 a(tₙ) at
/// every frame, exactly (the held value is set, not solved for): 150 at t = 0.5.
#[test]
fn prescribed_temperature_follows_its_amplitude() {
    let (rho, c) = (7.8, 0.46);
    let mut g = grid([4, 1, 1], ElementKind::Hex8, |p| [4.0 * p[0], p[1], p[2]]);
    let tr = Transient { end_time: 1.0, increment: 0.1, theta: 1.0, initial_temperature: 0.0 };
    g.define(iso(2e5, 0.3), Some(rho), full(), Procedure::HeatTransfer { transient: Some(tr) });
    thermal(&mut g, iso(2e5, 0.3), Some(rho), Thermal { specific_heat: Some(c), ..conductor(K) });
    hold(&mut g, "end", 300.0, |p| near(p[0], 0.0));
    let smooth = Amplitude::SmoothStep { start_time: 0.0, start_value: 0.0, end_time: 1.0, end_value: 1.0 };
    g.model.add_amplitude("warm_up", smooth.clone()).unwrap();
    g.model.set_boundary_condition_amplitude("end", Some("warm_up")).unwrap();
    let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
    let held = g.nodes_where(|p| near(p[0], 0.0));
    let index = |l: u32| r.nodes.binary_search(&l).unwrap();
    for (t, frame) in r.times.iter().zip(&r.frames).skip(1) {
        for l in &held {
            assert_eq!(frame[index(*l)], 300.0 * smooth.value(*t), "node {l} at t = {t}");
        }
    }
    assert_eq!(smooth.value(0.5), 0.5);
    assert_eq!(temperature_at(&r, held[0]), 300.0);
    // The far end has warmed, but less than the held end.
    let far = g.nodes_where(|p| near(p[0], 1.0));
    let t_far = temperature_at(&r, far[0]);
    assert!(t_far > 0.0 && t_far < 300.0, "{t_far}");
}

/// A steady heat step has no time: an amplitude on its loads or conditions is refused by name.
#[test]
fn steady_heat_refuses_amplitudes() {
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| p);
    g.define(iso(2e5, 0.3), Some(7.8), full(), Procedure::HeatTransfer { transient: None });
    thermal(&mut g, iso(2e5, 0.3), Some(7.8), conductor(K));
    hold(&mut g, "end", 300.0, |p| near(p[0], 0.0));
    g.model.add_amplitude("a", Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 1.0 }].into() }).unwrap();
    g.model.set_boundary_condition_amplitude("end", Some("a")).unwrap();
    let e = solve_heat(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("boundary condition `end` follows amplitude `a`") && e.contains("no time"), "{e}");
}

/// A 100 × 10 × 10 mm slab of k = 10, ρ = 1000, c = 1000 (SI) at 20 °C whose end x = 0 steps to
/// 120 °C, the other held at 20 °C, by backward Euler (#1647).
fn stepped_slab(cells: usize, increment: f64) -> Grid {
    let mut g = grid([cells, 1, 1], ElementKind::Hex8, |p| [0.1 * p[0], 0.01 * p[1], 0.01 * p[2]]);
    let tr = Transient { end_time: 100.0, increment, theta: 1.0, initial_temperature: 293.15 };
    g.define(iso(2e5, 0.3), Some(1000.0), full(), Procedure::HeatTransfer { transient: Some(tr) });
    thermal(&mut g, iso(2e5, 0.3), Some(1000.0), Thermal { specific_heat: Some(1000.0), ..conductor(10.0) });
    hold(&mut g, "hot", 393.15, |p| near(p[0], 0.0));
    hold(&mut g, "cold", 293.15, |p| near(p[0], 1.0));
    g
}

#[test]
fn a_coarse_transient_reports_the_temperatures_outside_its_bounds() {
    // Two cells: with a = ρ c h/6 and b = Δt k/h, the middle node's first increment is
    // (4a + 2b) T = 6 a T₀ − (a − b)(T_hot + T₀).
    for increment in [10.0, 5.0] {
        let g = stepped_slab(2, increment);
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        let (a, b) = (1e6 * 0.05 / 6.0, increment * 10.0 / 0.05);
        let want = (6.0 * a * 293.15 - (a - b) * (393.15 + 293.15)) / (4.0 * a + 2.0 * b);
        let h = r.history.unwrap();
        assert!((h.min.value - want).abs() < 1e-9 * want, "{h:?} against {want}");
        assert_eq!((h.min.time, h.min.increment, h.min.frame), (increment, 1, Some(1)));
        assert!(near(g.param[&h.min.node][0], 0.5), "{h:?}");
        assert_eq!((h.lower, h.upper), (Some(293.15), Some(393.15)));
        assert!(h.below().is_some() && h.above().is_none(), "{h:?}");
        let message = h.message(|t| format!("{t:.3} K"), |t| format!("{t} s")).unwrap();
        assert!(message.contains(&format!("{want:.3} K at node {} at time {increment} s (increment 1, frame 1)", h.min.node)), "{message}");
        // The end of the step looks right.
        assert!(r.temperature().iter().all(|t| *t > 293.15 - 1e-9), "{:?}", r.temperature());
    }
    // A finer mesh with an increment to match keeps the bounds.
    let fine = solve_heat(&stepped_slab(8, 100.0).model, None, &Limits::default()).unwrap().history.unwrap();
    assert!(fine.below().is_none() && fine.above().is_none() && fine.message(|t| t.to_string(), |t| t.to_string()).is_none(), "{fine:?}");
}

#[test]
fn heat_bounds_stand_only_where_the_conditions_set_them() {
    // Uniform: nothing moves, and round-off is no excursion.
    let mut uniform = stepped_slab(2, 10.0);
    uniform.model.replace_boundary_condition("hot", BoundaryCondition::Temperature { target: Target::Set("hot".into()), value: 293.15 }).unwrap();
    let h = solve_heat(&uniform.model, None, &Limits::default()).unwrap().history.unwrap();
    assert!(h.message(|t| t.to_string(), |t| t.to_string()).is_none(), "{h:?}");
    // A source lifts the upper bound, a heat sink the lower one; the other one stands.
    for (power, lower, upper) in [(1e6, Some(293.15), None), (-1e6, None, Some(393.15))] {
        let mut g = stepped_slab(2, 10.0);
        g.load("source", Load::HeatSource { set: "all".into(), power });
        let h = solve_heat(&g.model, None, &Limits::default()).unwrap().history.unwrap();
        assert_eq!((h.lower, h.upper), (lower, upper));
    }
    // A convection's sink widens the range.
    let mut g = stepped_slab(2, 10.0);
    g.face_set("side", |p| near(p[1], 1.0));
    g.load("film", Load::Convection { set: "side".into(), film: 5.0, sink: 250.0 });
    let h = solve_heat(&g.model, None, &Limits::default()).unwrap().history.unwrap();
    assert_eq!((h.lower, h.upper), (Some(250.0), Some(393.15)));
    // A convection on a set without faces cools nothing, and widens nothing.
    let mut g = stepped_slab(2, 10.0);
    g.load("film", Load::Convection { set: "hot".into(), film: 5.0, sink: 250.0 });
    let h = solve_heat(&g.model, None, &Limits::default()).unwrap().history.unwrap();
    assert_eq!((h.lower, h.upper), (Some(293.15), Some(393.15)));
    // A temperature on a node no element has is never held, and widens nothing.
    let mut g = stepped_slab(2, 10.0);
    g.model.set_node(9999, [5.0, 0.0, 0.0]).unwrap();
    g.model.add_set("loose", Set { nodes: vec![9999], ..Set::default() }).unwrap();
    g.bc("loose", BoundaryCondition::Temperature { target: Target::Set("loose".into()), value: 1000.0 });
    let h = solve_heat(&g.model, None, &Limits::default()).unwrap().history.unwrap();
    assert_eq!((h.lower, h.upper), (Some(293.15), Some(393.15)));
    // A temperature ramped from 0 K is held from the first increment's end on, so 0 K is never imposed.
    let ramp = Amplitude::Tabular { points: vec![AmplitudePoint { time: 0.0, value: 0.0 }, AmplitudePoint { time: 10.0, value: 1.0 }].into() };
    let mut g = stepped_slab(2, 10.0);
    g.model.add_amplitude("ramp", ramp).unwrap();
    g.model.set_boundary_condition_amplitude("hot", Some("ramp")).unwrap();
    let h = solve_heat(&g.model, None, &Limits::default()).unwrap().history.unwrap();
    assert_eq!((h.lower, h.upper), (Some(293.15), Some(393.15)));
}

#[test]
fn beams_expand_freely_and_carry_axial_force_when_clamped() {
    let (e, nu, alpha, dt, len) = (2.0e11, 0.3, 1.2e-5, 50.0, 3.0);
    let profile = BeamProfile::Rectangle { width: 0.04, height: 0.06 };
    let area = profile.properties(nu).area;
    let force_want = e * area * alpha * dt;
    // 3D two-node beams (Timoshenko & Euler–Bernoulli) and three-node Timoshenko beams.
    for (kind, theory) in
        [(ElementKind::Beam2, BeamTheory::Timoshenko), (ElementKind::Beam2, BeamTheory::EulerBernoulli), (ElementKind::Beam3, BeamTheory::Timoshenko)]
    {
        for held in [false, true] {
            let mut m = Model::default();
            if kind == ElementKind::Beam3 {
                m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
                m.set_node(2, [len, 0.0, 0.0]).unwrap();
                m.set_node(3, [0.5 * len, 0.0, 0.0]).unwrap();
                m.set_element(1, ElementKind::Beam3, vec![1, 2, 3]).unwrap();
                m.add_set("beam", Set { elements: vec![1], nodes: vec![1, 2, 3], ..Set::default() }).unwrap();
            } else {
                m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
                m.set_node(3, [0.5 * len, 0.0, 0.0]).unwrap();
                m.set_node(2, [len, 0.0, 0.0]).unwrap();
                m.set_element(1, ElementKind::Beam2, vec![1, 3]).unwrap();
                m.set_element(2, ElementKind::Beam2, vec![3, 2]).unwrap();
                m.add_set("beam", Set { elements: vec![1, 2], nodes: vec![1, 2, 3], ..Set::default() }).unwrap();
            }
            m.add_set("a", Set { nodes: vec![1], ..Set::default() }).unwrap();
            m.add_set("b", Set { nodes: vec![2], ..Set::default() }).unwrap();
            let thermal = Thermal { expansion: Some(Directional::Isotropic(alpha)), reference_temperature: 20.0, ..Thermal::default() };
            m.add_material("Mat", Material { elastic: Some(iso(e, nu)), thermal: Some(thermal), ..Material::default() }).unwrap();
            m.add_section(
                "beam",
                Section {
                    set: "beam".into(),
                    material: "Mat".into(),
                    kind: SectionKind::Beam { profile, orientation: [0.0, 1.0, 0.0] },
                    formulation: Formulation { beam_theory: theory, ..Formulation::default() },
                    reference_point: None,
                },
            )
            .unwrap();
            let mut step = Step::new("Step", Procedure::Static {});
            m.add_boundary_condition("a", BoundaryCondition::Fixed { target: Target::Set("a".into()) }).unwrap();
            step.boundary_conditions.insert("a".into());
            if held {
                m.add_boundary_condition("b", BoundaryCondition::Fixed { target: Target::Set("b".into()) }).unwrap();
                step.boundary_conditions.insert("b".into());
            }
            m.add_load("warm", Load::Temperature { target: Target::Set("beam".into()), value: 20.0 + dt, thickness_difference: None }).unwrap();
            step.loads.insert("warm".into());
            m.add_step(step, None).unwrap();
            let r = solve_static(&m, None, &Limits::default()).unwrap();
            assert!(!r.warnings.iter().any(|w| w.contains("no thermal strain")), "{:?}", r.warnings);
            let expected_beams = if kind == ElementKind::Beam3 { 1 } else { 2 };
            if held {
                assert_eq!(r.beams.len(), expected_beams, "{kind:?} {theory:?}: expected {expected_beams} beam results");
                for b in &r.beams {
                    for end in b.forces.ends {
                        assert!((end[0] + force_want).abs() < 1e-8 * force_want, "{kind:?} {theory:?}: {end:?}");
                    }
                }
                let rx_a = r.reaction[r.nodes.binary_search(&1).unwrap()][0];
                let rx_b = r.reaction[r.nodes.binary_search(&2).unwrap()][0];
                assert!((rx_a - force_want).abs() < 1e-8 * force_want && (rx_b + force_want).abs() < 1e-8 * force_want, "{rx_a} {rx_b}");
            } else {
                let u_end = r.displacement[r.nodes.binary_search(&2).unwrap()][0];
                assert!((u_end - alpha * dt * len).abs() < 1e-12, "{kind:?} {theory:?}: {u_end}");
                assert_eq!(r.beams.len(), expected_beams, "{kind:?} {theory:?}: expected {expected_beams} beam results");
                for b in &r.beams {
                    assert!(b.forces.ends.iter().flatten().all(|v| v.abs() < 1e-8 * force_want), "{kind:?} {theory:?}: {:?}", b.forces);
                }
                assert!(r.reaction.iter().flatten().all(|v| v.abs() < 1e-8 * force_want));
            }
        }
    }

    // Curved 3-node beam: free expansion of a quarter circle expands radially and axially with zero forces.
    let radius = 2.0;
    let mut curved = Model::default();
    let s = std::f64::consts::FRAC_1_SQRT_2;
    curved.set_node(1, [radius, 0.0, 0.0]).unwrap();
    curved.set_node(2, [0.0, radius, 0.0]).unwrap();
    curved.set_node(3, [radius * s, radius * s, 0.0]).unwrap();
    curved.set_element(1, ElementKind::Beam3, vec![1, 2, 3]).unwrap();
    curved.add_set("beam", Set { elements: vec![1], nodes: vec![1, 2, 3], ..Set::default() }).unwrap();
    curved.add_set("pin", Set { nodes: vec![1], ..Set::default() }).unwrap();
    let th = Thermal { expansion: Some(Directional::Isotropic(alpha)), reference_temperature: 0.0, ..Thermal::default() };
    curved.add_material("Mat", Material { elastic: Some(iso(e, nu)), thermal: Some(th), ..Material::default() }).unwrap();
    curved
        .add_section(
            "beam",
            Section {
                set: "beam".into(),
                material: "Mat".into(),
                kind: SectionKind::Beam { profile, orientation: [0.0, 0.0, 1.0] },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    curved.add_boundary_condition("pin", BoundaryCondition::Fixed { target: Target::Set("pin".into()) }).unwrap();
    curved.add_load("warm", Load::Temperature { target: Target::Set("beam".into()), value: dt, thickness_difference: None }).unwrap();
    let mut step = Step::new("Step", Procedure::Static {});
    step.boundary_conditions.insert("pin".into());
    step.loads.insert("warm".into());
    curved.add_step(step, None).unwrap();
    let r = solve_static(&curved, None, &Limits::default()).unwrap();
    let u2 = r.displacement[r.nodes.binary_search(&2).unwrap()];
    assert!((u2[0] + alpha * dt * radius).abs() < 1e-11 && (u2[1] - alpha * dt * radius).abs() < 1e-11, "{u2:?}");
    assert!(r.beams[0].forces.ends.iter().flatten().all(|v| v.abs() < 1e-6 * force_want), "{:?}", r.beams[0].forces);

    // 2D plane-frame beam alongside a plane-stress plate: free and clamped axial response.
    for held in [false, true] {
        let mut p2 = Model::default();
        p2.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        p2.set_node(2, [1.0, 0.0, 0.0]).unwrap();
        p2.set_node(3, [1.0, 1.0, 0.0]).unwrap();
        p2.set_node(4, [0.0, 1.0, 0.0]).unwrap();
        p2.set_node(5, [len, 0.0, 0.0]).unwrap();
        p2.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        p2.set_element(2, ElementKind::Beam2, vec![1, 5]).unwrap();
        p2.add_set("plate", Set { elements: vec![1], ..Set::default() }).unwrap();
        p2.add_set("beam", Set { elements: vec![2], nodes: vec![1, 5], ..Set::default() }).unwrap();
        p2.add_set("all", Set { nodes: vec![1, 2, 3, 4, 5], ..Set::default() }).unwrap();
        p2.add_set("left", Set { nodes: vec![1, 4], ..Set::default() }).unwrap();
        p2.add_set("bot", Set { nodes: vec![1, 2], ..Set::default() }).unwrap();
        p2.add_set("end", Set { nodes: vec![5], ..Set::default() }).unwrap();
        let th = Thermal { expansion: Some(Directional::Isotropic(alpha)), reference_temperature: 0.0, ..Thermal::default() };
        p2.add_material("Mat", Material { elastic: Some(iso(e, nu)), thermal: Some(th), ..Material::default() }).unwrap();
        p2.add_section(
            "plate",
            Section {
                set: "plate".into(),
                material: "Mat".into(),
                kind: SectionKind::PlaneStress { thickness: 0.1 },
                formulation: full(),
                reference_point: None,
            },
        )
        .unwrap();
        p2.add_section(
            "beam",
            Section {
                set: "beam".into(),
                material: "Mat".into(),
                kind: SectionKind::Beam { profile, orientation: [0.0, 0.0, 1.0] },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        p2.add_boundary_condition("x0", BoundaryCondition::Symmetry { target: Target::Set("left".into()), plane: Symmetry::X }).unwrap();
        p2.add_boundary_condition("y0", BoundaryCondition::Symmetry { target: Target::Set("bot".into()), plane: Symmetry::Y }).unwrap();
        let mut step = Step::new("Step", Procedure::Static {});
        step.boundary_conditions.insert("x0".into());
        step.boundary_conditions.insert("y0".into());
        if held {
            p2.add_boundary_condition("fix_end", BoundaryCondition::Fixed { target: Target::Set("end".into()) }).unwrap();
            step.boundary_conditions.insert("fix_end".into());
        }
        p2.add_load("warm", Load::Temperature { target: Target::Set("all".into()), value: dt, thickness_difference: None }).unwrap();
        step.loads.insert("warm".into());
        p2.add_step(step, None).unwrap();
        let r = solve_static(&p2, None, &Limits::default()).unwrap();
        if held {
            for end in r.beams[0].forces.ends {
                assert!((end[0] + force_want).abs() < 1e-8 * force_want, "{end:?}");
            }
        } else {
            let u5 = r.displacement[r.nodes.binary_search(&5).unwrap()][0];
            assert!((u5 - alpha * dt * len).abs() < 1e-12, "{u5}");
            assert!(r.beams[0].forces.ends.iter().flatten().all(|v| v.abs() < 1e-8 * force_want));
        }
    }
}

#[test]
fn trusses_in_2d_expand_and_carry_axial_force() {
    let (e, nu, alpha, dt, area, len) = (2.0e11, 0.3, 1.2e-5, 50.0, 1e-4, 2.0);
    let force_want = e * area * alpha * dt;
    for held in [false, true] {
        let mut m = Model::default();
        m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        m.set_node(2, [1.0, 0.0, 0.0]).unwrap();
        m.set_node(3, [1.0, 1.0, 0.0]).unwrap();
        m.set_node(4, [0.0, 1.0, 0.0]).unwrap();
        m.set_node(5, [len, 0.0, 0.0]).unwrap();
        m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        m.set_element(2, ElementKind::Rod2, vec![1, 5]).unwrap();
        m.add_set("plate", Set { elements: vec![1], ..Set::default() }).unwrap();
        m.add_set("rod", Set { elements: vec![2], nodes: vec![1, 5], ..Set::default() }).unwrap();
        m.add_set("all", Set { nodes: vec![1, 2, 3, 4, 5], ..Set::default() }).unwrap();
        m.add_set("left", Set { nodes: vec![1, 4], ..Set::default() }).unwrap();
        m.add_set("bot", Set { nodes: vec![1, 2], ..Set::default() }).unwrap();
        m.add_set("end", Set { nodes: vec![5], ..Set::default() }).unwrap();
        let th = Thermal { expansion: Some(Directional::Isotropic(alpha)), reference_temperature: 0.0, ..Thermal::default() };
        m.add_material("Mat", Material { elastic: Some(iso(e, nu)), thermal: Some(th), ..Material::default() }).unwrap();
        m.add_section(
            "plate",
            Section {
                set: "plate".into(),
                material: "Mat".into(),
                kind: SectionKind::PlaneStress { thickness: 0.1 },
                formulation: full(),
                reference_point: None,
            },
        )
        .unwrap();
        m.add_section(
            "rod",
            Section { set: "rod".into(), material: "Mat".into(), kind: SectionKind::Rod { area }, formulation: full(), reference_point: None },
        )
        .unwrap();
        m.add_boundary_condition("x0", BoundaryCondition::Symmetry { target: Target::Set("left".into()), plane: Symmetry::X }).unwrap();
        m.add_boundary_condition("y0", BoundaryCondition::Symmetry { target: Target::Set("bot".into()), plane: Symmetry::Y }).unwrap();
        let mut step = Step::new("Step", Procedure::Static {});
        step.boundary_conditions.insert("x0".into());
        step.boundary_conditions.insert("y0".into());
        if held {
            m.add_boundary_condition("fix_end", BoundaryCondition::Fixed { target: Target::Set("end".into()) }).unwrap();
            step.boundary_conditions.insert("fix_end".into());
        } else {
            m.add_boundary_condition("guide_end", BoundaryCondition::Symmetry { target: Target::Set("end".into()), plane: Symmetry::Y }).unwrap();
            step.boundary_conditions.insert("guide_end".into());
        }
        m.add_load("warm", Load::Temperature { target: Target::Set("all".into()), value: dt, thickness_difference: None }).unwrap();
        step.loads.insert("warm".into());
        m.add_step(step, None).unwrap();
        let r = solve_static(&m, None, &Limits::default()).unwrap();
        if held {
            let rx = r.reaction[r.nodes.binary_search(&5).unwrap()][0];
            assert!((rx + force_want).abs() < 1e-8 * force_want, "{rx} vs -{force_want}");
            let s_rod = r.elements.iter().find(|el| el.label == 2).unwrap().points[0].stress[0];
            assert!((s_rod + e * alpha * dt).abs() < 1e-8 * e * alpha * dt);
        } else {
            let u5 = r.displacement[r.nodes.binary_search(&5).unwrap()][0];
            assert!((u5 - alpha * dt * len).abs() < 1e-12, "{u5}");
            let s_rod = r.elements.iter().find(|el| el.label == 2).unwrap().points[0].stress[0];
            assert!(s_rod.abs() < 1e-8 * e * alpha * dt);
        }
    }
}

#[test]
fn shells_expand_freely_and_bend_to_exact_thermal_curvature() {
    let (e, nu, alpha, t, lx, ly) = (2.0e11, 0.3, 1.2e-5, 0.05, 4.0, 2.0);
    let (dt_mid, dt_diff) = (60.0, 40.0);
    let kappa = alpha * dt_diff / t;
    let build_plate = |kind: ElementKind, offset: f64, poisson: f64| {
        let mut m = Model::default();
        let (nx, ny) = (4usize, 2usize);
        let label = |i: usize, j: usize| (1 + i + (nx + 1) * j) as u32;
        for j in 0..=ny {
            for i in 0..=nx {
                m.set_node(label(i, j), [lx * i as f64 / nx as f64, ly * j as f64 / ny as f64, 0.0]).unwrap();
            }
        }
        let mut elems = Vec::new();
        let mut el_id = 0u32;
        for j in 0..ny {
            for i in 0..nx {
                let (a, b, c, d) = (label(i, j), label(i + 1, j), label(i + 1, j + 1), label(i, j + 1));
                if kind == ElementKind::Quad4 {
                    el_id += 1;
                    m.set_element(el_id, ElementKind::Quad4, vec![a, b, c, d]).unwrap();
                    elems.push(el_id);
                } else {
                    el_id += 1;
                    m.set_element(el_id, ElementKind::Tri3, vec![a, b, c]).unwrap();
                    elems.push(el_id);
                    el_id += 1;
                    m.set_element(el_id, ElementKind::Tri3, vec![a, c, d]).unwrap();
                    elems.push(el_id);
                }
            }
        }
        let all_nodes: Vec<u32> = (1..=((nx + 1) * (ny + 1)) as u32).collect();
        m.add_set("all", Set { elements: elems, nodes: all_nodes, ..Set::default() }).unwrap();
        let th = Thermal { expansion: Some(Directional::Isotropic(alpha)), reference_temperature: 20.0, ..Thermal::default() };
        m.add_material("Mat", Material { elastic: Some(iso(e, poisson)), thermal: Some(th), ..Material::default() }).unwrap();
        m.add_section(
            "shell",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Shell { thickness: t, offset, points: 5 },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        m
    };

    for offset in [0.0, 0.25] {
        for kind in [ElementKind::Quad4, ElementKind::Tri3] {
            // 1. Free plate under uniform ΔT + through-thickness ΔT_diff (3-2-1 kinematic support on translations only).
            let mut free = build_plate(kind, offset, nu);
            free.add_set("origin", Set { nodes: vec![1], ..Set::default() }).unwrap();
            free.add_set("x_end", Set { nodes: vec![5], ..Set::default() }).unwrap();
            free.add_set("y_end", Set { nodes: vec![11], ..Set::default() }).unwrap();
            free.add_boundary_condition(
                "pin",
                BoundaryCondition::Displacement { target: Target::Set("origin".into()), values: [Some(0.0), Some(0.0), Some(0.0), None, None, None] },
            )
            .unwrap();
            free.add_boundary_condition(
                "guide_x",
                BoundaryCondition::Displacement { target: Target::Set("x_end".into()), values: [None, Some(0.0), Some(0.0), None, None, None] },
            )
            .unwrap();
            free.add_boundary_condition(
                "guide_y",
                BoundaryCondition::Displacement { target: Target::Set("y_end".into()), values: [None, None, Some(0.0), None, None, None] },
            )
            .unwrap();
            free.add_load("temp", Load::Temperature { target: Target::Set("all".into()), value: 20.0 + dt_mid, thickness_difference: Some(dt_diff) })
                .unwrap();
            let mut step = Step::new("Step", Procedure::Static {});
            for bc in ["pin", "guide_x", "guide_y"] {
                step.boundary_conditions.insert(bc.into());
            }
            step.loads.insert("temp".into());
            free.add_step(step, None).unwrap();
            let r = solve_static(&free, None, &Limits::default()).unwrap();
            assert!(!r.warnings.iter().any(|w| w.contains("no thermal strain")), "{:?}", r.warnings);
            let e_off = -offset * t;
            let eps0 = alpha * dt_mid - e_off * kappa;
            // Rigid tilts removing w(0, ly) = 0 and w(lx, 0) = 0.
            let (tilt_rx, tilt_ry) = (0.5 * kappa * ly, -0.5 * kappa * lx);
            for (i, &lbl) in r.nodes.iter().enumerate() {
                let p = free.node(lbl).unwrap().xyz;
                let (x, y) = (p[0], p[1]);
                let want_u = eps0 * x;
                let want_v = eps0 * y;
                let want_w = -0.5 * kappa * (x * x + y * y - lx * x - ly * y);
                let want_rx = -kappa * y + tilt_rx;
                let want_ry = kappa * x + tilt_ry;
                assert!((r.displacement[i][0] - want_u).abs() < 1e-11, "{kind:?} off={offset} u: {:?}", r.displacement[i]);
                assert!((r.displacement[i][1] - want_v).abs() < 1e-11, "{kind:?} off={offset} v: {:?}", r.displacement[i]);
                assert!((r.displacement[i][2] - want_w).abs() < 1e-11, "{kind:?} off={offset} w: {:?} vs {want_w}", r.displacement[i]);
                assert!((r.rotation[i][0] - want_rx).abs() < 1e-11, "{kind:?} off={offset} rx: {:?}", r.rotation[i]);
                assert!((r.rotation[i][1] - want_ry).abs() < 1e-11, "{kind:?} off={offset} ry: {:?}", r.rotation[i]);
            }
            let expected_shells = if kind == ElementKind::Quad4 { 8 } else { 16 };
            let expected_forces = if kind == ElementKind::Quad4 { 4 } else { 3 };
            assert_eq!(r.shells.len(), expected_shells, "{kind:?} free plate shell count");
            for s in &r.shells {
                assert_eq!(s.stress.forces.len(), expected_forces, "{kind:?} free plate forces per element");
                assert!(s.stress.forces.iter().flatten().all(|v| v.abs() < 1e-7 * e * t * alpha * dt_mid), "{kind:?}: {:?}", s.stress.forces);
            }
            assert!(r.stress.iter().flatten().all(|v| v.abs() < 1e-7 * e * alpha * dt_mid));

            // 2. Clamped outer patch (leaving interior node 8 free): uniform patch equilibrium gives u ≈ 0 and exact N, M everywhere.
            let mut held = build_plate(kind, offset, nu);
            held.add_set("clamp_ring", Set { nodes: (1..=15).filter(|&n| n != 8).collect(), ..Set::default() }).unwrap();
            held.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("clamp_ring".into()) }).unwrap();
            held.add_load("temp", Load::Temperature { target: Target::Set("all".into()), value: 20.0 + dt_mid, thickness_difference: Some(dt_diff) })
                .unwrap();
            let mut step = Step::new("Step", Procedure::Static {});
            step.boundary_conditions.insert("fix".into());
            step.loads.insert("temp".into());
            held.add_step(step, None).unwrap();
            let rh = solve_static(&held, None, &Limits::default()).unwrap();
            let want_n = -e * t * alpha * dt_mid / (1.0 - nu);
            let want_m = want_n * e_off - e * t * t * alpha * dt_diff / (12.0 * (1.0 - nu));
            assert_eq!(rh.shells.len(), expected_shells, "{kind:?} clamped plate shell count");
            for s in &rh.shells {
                assert_eq!(s.stress.forces.len(), expected_forces, "{kind:?} clamped plate forces per element");
                for f in &s.stress.forces {
                    assert!((f[0] - want_n).abs() < 1e-8 * want_n.abs() && (f[1] - want_n).abs() < 1e-8 * want_n.abs());
                    assert!((f[3] - want_m).abs() < 1e-8 * want_m.abs() && (f[4] - want_m).abs() < 1e-8 * want_m.abs());
                }
            }
        }
    }

    // Cantilever plate strip (clamped at x = 0, cylindrical bending along Y, ν = 0) under pure thickness_difference: tip deflection w(L) = -κ L² / 2.
    let mut cant = build_plate(ElementKind::Quad4, 0.0, 0.0);
    cant.add_set("root", Set { nodes: vec![1, 6, 11], ..Set::default() }).unwrap();
    cant.add_set("strip", Set { nodes: vec![2, 3, 4, 5, 7, 8, 9, 10, 12, 13, 14, 15], ..Set::default() }).unwrap();
    cant.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    cant.add_boundary_condition(
        "cylindrical",
        BoundaryCondition::Displacement { target: Target::Set("strip".into()), values: [None, Some(0.0), None, Some(0.0), None, None] },
    )
    .unwrap();
    cant.add_load("grad", Load::Temperature { target: Target::Set("all".into()), value: 20.0, thickness_difference: Some(dt_diff) }).unwrap();
    let mut step = Step::new("Step", Procedure::Static {});
    step.boundary_conditions.insert("clamp".into());
    step.boundary_conditions.insert("cylindrical".into());
    step.loads.insert("grad".into());
    cant.add_step(step, None).unwrap();
    let rc = solve_static(&cant, None, &Limits::default()).unwrap();
    let want_tip = -0.5 * kappa * lx * lx;
    for tip_node in [5u32, 10, 15] {
        let idx = rc.nodes.binary_search(&tip_node).unwrap();
        assert!((rc.displacement[idx][2] - want_tip).abs() < 1e-11, "tip node {tip_node}: {:?} vs {want_tip}", rc.displacement[idx]);
        assert!((rc.rotation[idx][1] - kappa * lx).abs() < 1e-11);
    }

    // Axisymmetric shell: free circular plate under thickness_difference curls to exact spherical curvature u_y = ½ κ r².
    let (r_max, n_seg) = (1.5, 4usize);
    let mut axi = Model::default();
    for i in 0..=n_seg {
        axi.set_node(i as u32 + 1, [r_max * i as f64 / n_seg as f64, 0.0, 0.0]).unwrap();
    }
    for i in 1..=n_seg as u32 {
        axi.set_element(i, ElementKind::Beam2, vec![i, i + 1]).unwrap();
    }
    axi.add_set("all", Set { elements: (1..=n_seg as u32).collect(), nodes: (1..=n_seg as u32 + 1).collect(), ..Set::default() }).unwrap();
    axi.add_set("pole", Set { nodes: vec![1], ..Set::default() }).unwrap();
    let th = Thermal { expansion: Some(Directional::Isotropic(alpha)), reference_temperature: 0.0, ..Thermal::default() };
    axi.add_material("Mat", Material { elastic: Some(iso(e, nu)), thermal: Some(th), ..Material::default() }).unwrap();
    axi.add_section(
        "wall",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::AxisymmetricShell { thickness: t },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    axi.add_boundary_condition("pole", BoundaryCondition::Fixed { target: Target::Set("pole".into()) }).unwrap();
    axi.add_load("grad", Load::Temperature { target: Target::Set("all".into()), value: 0.0, thickness_difference: Some(dt_diff) }).unwrap();
    let mut step = Step::new("Step", Procedure::Static {});
    step.boundary_conditions.insert("pole".into());
    step.loads.insert("grad".into());
    axi.add_step(step, None).unwrap();
    let ra = solve_static(&axi, None, &Limits::default()).unwrap();
    for (i, &lbl) in ra.nodes.iter().enumerate() {
        let r_pos = axi.node(lbl).unwrap().xyz[0];
        let want_y = 0.5 * kappa * r_pos * r_pos;
        assert!((ra.displacement[i][1] - want_y).abs() < 1e-11, "node {lbl}: {:?} vs {want_y}", ra.displacement[i]);
        assert!((ra.rotation[i][2] - kappa * r_pos).abs() < 1e-11);
    }
    assert_eq!(ra.shells.len(), n_seg, "axisymmetric shell count");
    for s in &ra.shells {
        assert_eq!(s.stress.forces.len(), 2, "axisymmetric shell forces per element");
        assert!(s.stress.forces.iter().flatten().all(|v| v.abs() < 1e-7 * e * t * t * kappa), "{:?}", s.stress.forces);
    }
}

#[test]
fn through_thickness_temperature_difference_refuses_non_shells() {
    // Solid element: refused cleanly.
    let mut g = heated_bar(ElementKind::Hex8, full(), Directional::Isotropic(1.2e-5), 50.0, 0.3);
    g.fixed("x0", |p| near(p[0], 0.0));
    g.model
        .replace_load("heat", Load::Temperature { target: Target::Set("everything".into()), value: 70.0, thickness_difference: Some(15.0) })
        .unwrap();
    let err = solve_static(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("through-thickness temperature difference acts on shells only"), "{err}");

    // Beam element: refused cleanly.
    let mut m = Model::default();
    m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    m.set_node(2, [1.0, 0.0, 0.0]).unwrap();
    m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
    m.add_set("all", Set { elements: vec![1], nodes: vec![1, 2], ..Set::default() }).unwrap();
    m.add_set("a", Set { nodes: vec![1], ..Set::default() }).unwrap();
    let th = Thermal { expansion: Some(Directional::Isotropic(1.2e-5)), reference_temperature: 20.0, ..Thermal::default() };
    m.add_material("Mat", Material { elastic: Some(iso(2e11, 0.3)), thermal: Some(th), ..Material::default() }).unwrap();
    m.add_section(
        "beam",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.1, height: 0.1 }, orientation: [0.0, 1.0, 0.0] },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_boundary_condition("a", BoundaryCondition::Fixed { target: Target::Set("a".into()) }).unwrap();
    m.add_load("warm", Load::Temperature { target: Target::Set("all".into()), value: 50.0, thickness_difference: Some(10.0) }).unwrap();
    let mut step = Step::new("Step", Procedure::Static {});
    step.boundary_conditions.insert("a".into());
    step.loads.insert("warm".into());
    m.add_step(step, None).unwrap();
    let err = solve_static(&m, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("through-thickness temperature difference acts on shells only"), "{err}");
}

#[test]
fn coupled_step_refuses_nonzero_thickness_difference() {
    let mut g = grid([1, 1, 1], ElementKind::Hex8, |p| p);
    g.define(iso(2.0e11, 0.3), None, full(), Procedure::CoupledTemperatureDisplacement {});
    thermal(&mut g, iso(2.0e11, 0.3), None, conductor(K));
    g.fixed("fix", |p| near(p[0], 0.0));
    hold(&mut g, "hot", 120.0, |p| near(p[0], 0.0));
    g.load("diff", Load::Temperature { target: Target::Set("all".into()), value: 100.0, thickness_difference: Some(15.0) });
    let err = solve_static(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("through-thickness temperature difference is not supported in coupled"), "{err}");
}

#[test]
fn cyclic_symmetry_normalizes_zero_and_missing_thickness_difference() {
    let mut m = Model::default();
    let angle = std::f64::consts::FRAC_PI_4;
    let (c, s) = (angle.cos(), angle.sin());
    // Single quad4 shell sector spanning 45° around Z at z = 0, fixed along the inner bore r = 1.
    m.set_node(1, [1.0, 0.0, 0.0]).unwrap();
    m.set_node(2, [2.0, 0.0, 0.0]).unwrap();
    m.set_node(3, [2.0 * c, 2.0 * s, 0.0]).unwrap();
    m.set_node(4, [c, s, 0.0]).unwrap();
    m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
    m.add_set("all", Set { elements: vec![1], nodes: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
    m.add_set("low", Set { nodes: vec![1, 2], ..Set::default() }).unwrap();
    m.add_set("high", Set { nodes: vec![4, 3], ..Set::default() }).unwrap();
    m.add_set("bore", Set { nodes: vec![1, 4], ..Set::default() }).unwrap();
    let th = Thermal { expansion: Some(Directional::Isotropic(1.2e-5)), reference_temperature: 20.0, ..Thermal::default() };
    m.add_material("Mat", Material { elastic: Some(iso(2.0e11, 0.3)), thermal: Some(th), ..Material::default() }).unwrap();
    m.add_section(
        "shell",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Shell { thickness: 0.05, offset: 0.0, points: 5 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_cyclic_symmetry(
        "sym",
        fieldcraft_model::CyclicSymmetry {
            low: "low".into(),
            high: "high".into(),
            axis_origin: [0.0; 3],
            axis_direction: [0.0, 0.0, 1.0],
            sectors: 8,
            tolerance: None,
        },
    )
    .unwrap();
    m.add_boundary_condition("bore", BoundaryCondition::Fixed { target: Target::Set("bore".into()) }).unwrap();
    // Uniform temperature on all nodes + explicit thickness_difference: Some(0.0) on low cut only.
    m.add_load("warm", Load::Temperature { target: Target::Set("all".into()), value: 120.0, thickness_difference: None }).unwrap();
    m.add_load("zero_diff", Load::Temperature { target: Target::Set("low".into()), value: 120.0, thickness_difference: Some(0.0) }).unwrap();
    let mut step = Step::new("Step", Procedure::Static {});
    step.boundary_conditions.insert("bore".into());
    step.loads.insert("warm".into());
    step.loads.insert("zero_diff".into());
    m.add_step(step, None).unwrap();
    // Some(0.0) on low vs None on high are both zero and must pass.
    solve_static(&m, None, &Limits::default()).unwrap();

    // A nonzero thickness difference on low only still differs from None (= 0) on high and is refused.
    m.add_load("bad_diff", Load::Temperature { target: Target::Set("low".into()), value: 120.0, thickness_difference: Some(10.0) }).unwrap();
    m.set_load_active("Step", "zero_diff", false).unwrap();
    m.set_load_active("Step", "bad_diff", true).unwrap();
    assert!(solve_static(&m, None, &Limits::default()).is_err());
}

#[test]
fn warped_quad4_free_thermal_expansion_is_stress_free() {
    let (e, nu, alpha, dt, h) = (2.0e11, 0.3, 1.2e-5, 100.0, 0.05);
    let mut m = Model::default();
    m.set_node(1, [-1.0, -1.0, h]).unwrap();
    m.set_node(2, [1.0, -1.0, -h]).unwrap();
    m.set_node(3, [1.0, 1.0, h]).unwrap();
    m.set_node(4, [-1.0, 1.0, -h]).unwrap();
    m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
    m.add_set("all", Set { elements: vec![1], nodes: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
    m.add_set("n1", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_set("n2", Set { nodes: vec![2], ..Set::default() }).unwrap();
    m.add_set("n4", Set { nodes: vec![4], ..Set::default() }).unwrap();
    let th = Thermal { expansion: Some(Directional::Isotropic(alpha)), reference_temperature: 0.0, ..Thermal::default() };
    m.add_material("Mat", Material { elastic: Some(iso(e, nu)), thermal: Some(th), ..Material::default() }).unwrap();
    m.add_section(
        "shell",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Shell { thickness: 0.02, offset: 0.0, points: 5 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    // Statically determinate 3-2-1 support removing only the 6 rigid-body modes.
    m.add_boundary_condition(
        "p1",
        BoundaryCondition::Displacement { target: Target::Set("n1".into()), values: [Some(0.0), Some(0.0), Some(0.0), None, None, None] },
    )
    .unwrap();
    m.add_boundary_condition(
        "p2",
        BoundaryCondition::Displacement { target: Target::Set("n2".into()), values: [None, Some(0.0), Some(0.0), None, None, None] },
    )
    .unwrap();
    m.add_boundary_condition(
        "p4",
        BoundaryCondition::Displacement { target: Target::Set("n4".into()), values: [None, None, Some(0.0), None, None, None] },
    )
    .unwrap();
    m.add_load("warm", Load::Temperature { target: Target::Set("all".into()), value: dt, thickness_difference: None }).unwrap();
    let mut step = Step::new("Step", Procedure::Static {});
    for bc in ["p1", "p2", "p4"] {
        step.boundary_conditions.insert(bc.into());
    }
    step.loads.insert("warm".into());
    m.add_step(step, None).unwrap();
    let r = solve_static(&m, None, &Limits::default()).unwrap();
    let clamped_stress = e * alpha * dt / (1.0 - nu);
    let max_vm = r.von_mises.iter().copied().fold(0.0_f64, f64::max);
    let edge_ext = |a: u32, b: u32| {
        let p0 = m.node(a).unwrap().xyz;
        let p1 = m.node(b).unwrap().xyz;
        let u0 = r.displacement[r.nodes.binary_search(&a).unwrap()];
        let u1 = r.displacement[r.nodes.binary_search(&b).unwrap()];
        let len0 = ((p1[0] - p0[0]).powi(2) + (p1[1] - p0[1]).powi(2) + (p1[2] - p0[2]).powi(2)).sqrt();
        let len1 =
            (((p1[0] + u1[0]) - (p0[0] + u0[0])).powi(2) + ((p1[1] + u1[1]) - (p0[1] + u0[1])).powi(2) + ((p1[2] + u1[2]) - (p0[2] + u0[2])).powi(2))
                .sqrt();
        (len1 - len0) / len0
    };
    // Flat-projected Quad4 shells carry thermal strain purely in the mean (x, y) plane; with
    // node warping ±h the 3D edge extension scales by 1 / (1 + h²) (plus O((αΔT)²) terms) while
    // in-plane extension equals αΔT and stresses/reactions vanish.
    let plane_ext = |a: u32, b: u32| {
        let p0 = m.node(a).unwrap().xyz;
        let p1 = m.node(b).unwrap().xyz;
        let u0 = r.displacement[r.nodes.binary_search(&a).unwrap()];
        let u1 = r.displacement[r.nodes.binary_search(&b).unwrap()];
        let len0 = ((p1[0] - p0[0]).powi(2) + (p1[1] - p0[1]).powi(2)).sqrt();
        let len1 = (((p1[0] + u1[0]) - (p0[0] + u0[0])).powi(2) + ((p1[1] + u1[1]) - (p0[1] + u0[1])).powi(2)).sqrt();
        (len1 - len0) / len0
    };
    let expected_strain = alpha * dt;
    let expected_3d = expected_strain / (1.0 + h * h);
    let pext12 = plane_ext(1, 2);
    let pext14 = plane_ext(1, 4);
    let ext12 = edge_ext(1, 2);
    let ext14 = edge_ext(1, 4);
    assert!((pext12 - expected_strain).abs() < 1e-6 * expected_strain, "warped quad4 in-plane edge 1-2 strain {pext12} vs {expected_strain}");
    assert!((pext14 - expected_strain).abs() < 1e-6 * expected_strain, "warped quad4 in-plane edge 1-4 strain {pext14} vs {expected_strain}");
    assert!((ext12 - expected_3d).abs() < 1e-4 * expected_3d, "warped quad4 3D edge 1-2 strain {ext12} vs {expected_3d}");
    assert!((ext14 - expected_3d).abs() < 1e-4 * expected_3d, "warped quad4 3D edge 1-4 strain {ext14} vs {expected_3d}");
    assert!(max_vm < 1e-6 * clamped_stress, "warped quad4 residual von Mises {max_vm} vs clamped {clamped_stress}");
    assert!(r.reaction.iter().flatten().all(|v| v.abs() < 1e-6 * clamped_stress));
}
