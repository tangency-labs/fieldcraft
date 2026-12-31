//! Kinematic growth (F = F_e F_g: E. K. Rodriguez, A. Hoger, A. D. McCulloch, J. Biomech.
//! 27:455–467, 1994) in nonlinear static steps against closed forms: a block that grows with its
//! whole surface held, free growth along oblique directions, a bar held at its ends whose growth
//! goes on in a second step, the residual stress of a thick tube that grows round its hoop, and
//! what growth refuses.

mod common;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Limits, StaticResult, solve_nonlinear, solve_static};

const E: f64 = 10.0;
const NU: f64 = 0.3;

/// Directions at right angles to each other, oblique to every global axis, and their unit
/// vectors with the third one.
const AXIS_1: [f64; 3] = [1.0, 2.0, 2.0];
const AXIS_2: [f64; 3] = [2.0, 1.0, -2.0];
const UNITS: [[f64; 3]; 3] = [[1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0], [2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0], [-2.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0]];

fn moduli() -> (f64, f64) {
    (E / (2.0 * (1.0 + NU)), E / (3.0 * (1.0 - 2.0 * NU)))
}

fn along_global_axes(stretches: [f64; 3]) -> Growth {
    Growth { stretches, axis_1: [1.0, 0.0, 0.0], axis_2: [0.0, 1.0, 0.0] }
}

fn tissue(young: f64, poisson: f64, growth: Growth) -> Material {
    Material { elastic: Some(iso(young, poisson)), hyperelastic: Some(Hyperelastic::NeoHookean {}), growth: Some(growth), ..Material::default() }
}

fn block(kind: ElementKind, formulation: Formulation, growth: Growth) -> Grid {
    let mut g = grid([2, 2, 2], kind, |x| x);
    g.define(iso(E, NU), None, formulation, Procedure::NonlinearStatic(NonlinearStatic::default()));
    g.model.replace_material("Mat", tissue(E, NU, growth)).unwrap();
    g
}

fn hybrid() -> Formulation {
    Formulation { hybrid: true, ..Formulation::default() }
}

fn solve(g: &Grid) -> StaticResult {
    solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap()
}

/// With its whole surface held the block cannot move, so F_e = F_g⁻¹ everywhere: the
/// neo-Hookean stress of b = Σ gₐ⁻² aₐ ⊗ aₐ and J = 1/(g₁ g₂ g₃).
#[test]
fn a_held_block_takes_the_stress_of_the_inverse_growth() {
    let stretches: [f64; 3] = [1.2, 0.9, 1.05];
    let (mu, kappa) = moduli();
    let j = 1.0 / stretches.iter().product::<f64>();
    let b = stretches.map(|g| 1.0 / (g * g));
    let mean = b.iter().sum::<f64>() / 3.0;
    let principal = b.map(|b| mu * j.powf(-5.0 / 3.0) * (b - mean) + kappa * (j - 1.0));
    let sigma = |i: usize, k: usize| (0..3).map(|a| principal[a] * UNITS[a][i] * UNITS[a][k]).sum::<f64>();
    let want = [sigma(0, 0), sigma(1, 1), sigma(2, 2), sigma(0, 1), sigma(0, 2), sigma(1, 2)];
    for (kind, formulation) in [(ElementKind::Hex20, full()), (ElementKind::Hex20, hybrid()), (ElementKind::Tet10, full())] {
        let mut g = block(kind, formulation, Growth { stretches, axis_1: AXIS_1, axis_2: AXIS_2 });
        g.fixed("surface", |x| x.iter().any(|c| near(*c, 0.0) || near(*c, 1.0)));
        let r = solve(&g);
        for s in &r.stress {
            assert!(s.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-7 * kappa), "{kind:?} {formulation:?}: {s:?} vs {want:?}");
        }
    }
}

/// Held only against rigid motion, the block grows freely: no stress, and the logarithmic
/// strain has the principal values ln gₐ (compared by its trace and its sum of squares, since
/// the supports let the body turn).
#[test]
fn free_growth_is_stress_free() {
    let stretches: [f64; 3] = [1.3, 1.0, 0.85];
    let (_, kappa) = moduli();
    let ln = stretches.map(f64::ln);
    let (trace, squares) = (ln.iter().sum::<f64>(), ln.iter().map(|l| l * l).sum::<f64>());
    for (kind, formulation) in [(ElementKind::Hex20, full()), (ElementKind::Hex20, hybrid()), (ElementKind::Tet10, full())] {
        let mut g = block(kind, formulation, Growth { stretches, axis_1: AXIS_1, axis_2: AXIS_2 });
        let zero = Some(0.0);
        for (name, at, values) in [
            ("o", [0.0, 0.0, 0.0], [zero, zero, zero, None, None, None]),
            ("x", [1.0, 0.0, 0.0], [None, zero, zero, None, None, None]),
            ("y", [0.0, 1.0, 0.0], [None, None, zero, None, None, None]),
        ] {
            g.node_set(name, |p| p.iter().zip(at).all(|(a, b)| near(*a, b)));
            g.bc(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values });
        }
        let r = solve(&g);
        assert!(r.stress.iter().flatten().all(|s| s.abs() < 1e-5 * kappa), "{kind:?} {formulation:?}: {:?}", r.stress[0]);
        for p in r.elements.iter().flat_map(|e| &e.points) {
            let e = p.strain;
            let got = e[0] * e[0] + e[1] * e[1] + e[2] * e[2] + 0.5 * (e[3] * e[3] + e[4] * e[4] + e[5] * e[5]);
            assert!((e[0] + e[1] + e[2] - trace).abs() < 1e-5 && (got - squares).abs() < 1e-5, "{kind:?} {formulation:?}: {e:?}");
        }
    }
}

/// The lateral elastic stretch and the axial Cauchy stress of a compressible neo-Hookean bar at
/// the elastic stretch `axial`, free of lateral stress (bisection).
fn uniaxial(axial: f64) -> f64 {
    let (mu, kappa) = moduli();
    let stress = |l: f64| {
        let (j, i1) = (axial * l * l, axial * axial + 2.0 * l * l);
        let c = mu * j.powf(-5.0 / 3.0);
        (c * (axial * axial - i1 / 3.0) + kappa * (j - 1.0), c * (l * l - i1 / 3.0) + kappa * (j - 1.0))
    };
    let (mut lo, mut hi) = (0.1, 1.5);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if stress(mid).1 > 0.0 { hi = mid } else { lo = mid }
    }
    stress(0.5 * (lo + hi)).0
}

/// A bar that grows along its length between fixed ends is compressed to the elastic stretch
/// 1/g. A first step stops at half the growth; the step that continues from it starts there and
/// ends at the whole of it.
#[test]
fn a_bar_held_at_its_ends_goes_on_growing_in_a_second_step() {
    let mut g = block(ElementKind::Hex8, full(), along_global_axes([1.2, 1.0, 1.0]));
    for (name, plane, k) in [("x0", Symmetry::X, 0), ("y0", Symmetry::Y, 1), ("z0", Symmetry::Z, 2)] {
        g.symmetry(name, plane, |x| near(x[k], 0.0));
    }
    g.symmetry("x1", Symmetry::X, |x| near(x[0], 1.0));
    let mut half = g.model.step("Step").unwrap().clone();
    half.name = "Half".into();
    half.procedure = Procedure::NonlinearStatic(NonlinearStatic { load_path: Some(vec![[0.0, 0.0], [1.0, 0.5]]), ..NonlinearStatic::default() });
    let mut rest = half.clone();
    rest.name = "Rest".into();
    rest.procedure = Procedure::NonlinearStatic(NonlinearStatic { continues_from: Some("Half".into()), ..NonlinearStatic::default() });
    g.model.add_step(half, None).unwrap();
    g.model.add_step(rest, None).unwrap();
    for (step, stretch) in [("Half", 1.1), ("Rest", 1.2), ("Step", 1.2)] {
        let r = solve_nonlinear(&g.model, Some(step), &Limits::default()).unwrap();
        let want = uniaxial(1.0 / stretch);
        for s in &r.stress {
            assert!((s[0] - want).abs() < 1e-6 * E && s[1].abs() < 1e-6 * E && s[2].abs() < 1e-6 * E, "{step}: {s:?} vs {want}");
        }
    }
}

/// An incompressible neo-Hookean tube (shear modulus 1, radii 1 and 2 before growth, length
/// held) that grows by `g` round its hoop with free surfaces: r² = a² + g (R² − 1), elastic
/// stretches λ_θ = r/(R g) and λ_r = 1/λ_θ, and the bore radius a from radial equilibrium,
/// ∫ (λ_θ² − λ_r²) dr/r = 0. Returns a and the hoop stress less the radial one at the radii
/// `at` before growth.
fn grown_tube(g: f64, at: [f64; 2]) -> (f64, [f64; 2]) {
    let radius = |a: f64, big: f64| (a * a + g * (big * big - 1.0)).sqrt();
    let difference = |a: f64, big: f64| {
        let hoop = radius(a, big) / (big * g);
        hoop * hoop - 1.0 / (hoop * hoop)
    };
    // Simpson's rule over R, with dr = g R dR / r.
    let pull = |a: f64| {
        let n = 400;
        let h = 1.0 / n as f64;
        let term = |i: usize| {
            let big = 1.0 + i as f64 * h;
            let r = radius(a, big);
            difference(a, big) * g * big / (r * r)
        };
        let inner: f64 = (1..n).map(|i| if i % 2 == 1 { 4.0 * term(i) } else { 2.0 * term(i) }).sum();
        h / 3.0 * (term(0) + inner + term(n))
    };
    let (mut lo, mut hi) = (0.5, 2.5);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if pull(mid) < 0.0 { lo = mid } else { hi = mid }
    }
    let a = 0.5 * (lo + hi);
    (a, at.map(|big| difference(a, big)))
}

/// `n` × 1 quad8 cells on [`x0`, `x0` + 1] × [0, 0.1], held along y at both ends.
fn strip(n: usize, x0: f64, kind: SectionKind, formulation: Formulation, material: Material) -> Model {
    let mut m = Model::default();
    let label = |i: usize, j: usize| (1 + i + (2 * n + 1) * j) as u32;
    for j in 0..=2 {
        for i in 0..=2 * n {
            m.set_node(label(i, j), [x0 + i as f64 / (2 * n) as f64, 0.05 * j as f64, 0.0]).unwrap();
        }
    }
    for c in 0..n {
        let i = 2 * c;
        let nodes = [(i, 0), (i + 2, 0), (i + 2, 2), (i, 2), (i + 1, 0), (i + 2, 1), (i + 1, 2), (i, 1)].map(|(i, j)| label(i, j));
        m.set_element(c as u32 + 1, ElementKind::Quad8, nodes.to_vec()).unwrap();
    }
    m.add_set("all", Set { elements: (1..=n as u32).collect(), ..Set::default() }).unwrap();
    m.add_set("ends", Set { nodes: (0..=2 * n).flat_map(|i| [label(i, 0), label(i, 2)]).collect(), ..Set::default() }).unwrap();
    m.add_material("Mat", material).unwrap();
    m.add_section("s", Section { set: "all".into(), material: "Mat".into(), kind, formulation, reference_point: None }).unwrap();
    let values = [None, Some(0.0), None, None, None, None];
    m.add_boundary_condition("ends", BoundaryCondition::Displacement { target: Target::Set("ends".into()), values }).unwrap();
    let mut step = Step::new("Step", Procedure::NonlinearStatic(NonlinearStatic::default()));
    step.boundary_conditions = ["ends".to_string()].into_iter().collect();
    m.add_step(step, None).unwrap();
    m
}

/// The tube's bore and the residual stress left in it, growing and shrinking. The hoop stress is
/// compared less the radial one, which the element's constant pressure does not enter, at the
/// centres of the first and last elements: an element's stress is most accurate there, while the
/// value extrapolated to a free surface is off by an amount only halved by halving the elements
/// (5 % at the bore with these).
#[test]
fn hoop_growth_leaves_a_thick_tube_its_residual_stress() {
    let nu = 0.4999;
    let centres = [1.025, 1.975];
    for g in [1.2, 0.8] {
        let (bore, hoop) = grown_tube(g, centres);
        let material = tissue(2.0 * (1.0 + nu), nu, along_global_axes([1.0, 1.0, g]));
        let m = strip(20, 1.0, SectionKind::Axisymmetric { twist: false }, hybrid(), material);
        let r = solve_nonlinear(&m, None, &Limits::default()).unwrap();
        let i = r.nodes.iter().position(|l| near(m.node(*l).unwrap().xyz[0], 1.0)).unwrap();
        let u = r.displacement[i][0];
        assert!((u - (bore - 1.0)).abs() < 1e-3 * (bore - 1.0).abs(), "g = {g}: bore moves {u} vs {}", bore - 1.0);
        for (at, want) in centres.into_iter().zip(hoop) {
            let mut points = r.elements.iter().flat_map(|e| &e.points);
            let p = points.find(|p| near(p.xyz[0], at) && near(p.xyz[1], 0.05)).unwrap();
            let got = p.stress[2] - p.stress[0];
            assert!((got - want).abs() < 0.005 * want.abs(), "g = {g}, R = {at}: hoop less radial stress {got} vs {want}");
        }
    }
    // The values worked out separately for the free surfaces, where the radial stress is zero.
    let (a, s) = grown_tube(1.2, [1.0, 2.0]);
    assert!((a - 1.288_959).abs() < 1e-5 && (s[0] - 0.287_029).abs() < 1e-5 && (s[1] + 0.181_323).abs() < 1e-5, "{a} {s:?}");
}

/// Growth needs large displacements, runs without arc length and stays in a 2D section's plane;
/// a linear step leaves it out and says so.
#[test]
fn growth_is_refused_or_reported_where_it_does_not_act() {
    let growth = along_global_axes([1.2, 1.0, 1.0]);
    let refused = |procedure: NonlinearStatic, why: &str| {
        let mut g = grid([1, 1, 1], ElementKind::Hex8, |x| x);
        g.define(iso(E, NU), None, full(), Procedure::NonlinearStatic(procedure));
        g.model.replace_material("Mat", Material { elastic: Some(iso(E, NU)), growth: Some(growth), ..Material::default() }).unwrap();
        g.fixed("root", |x| near(x[0], 0.0));
        let e = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap_err().to_string();
        assert!(e.contains(why), "{e}");
    };
    refused(NonlinearStatic { nonlinear_geometry: false, ..NonlinearStatic::default() }, "growth without nonlinear geometry");
    refused(NonlinearStatic { arc_length: Some(ArcLength::default()), ..NonlinearStatic::default() }, "growth with arc-length control");

    let oblique = Growth { stretches: [1.2, 1.0, 1.0], axis_1: [1.0, 0.0, 1.0], axis_2: [0.0, 1.0, 0.0] };
    let m = strip(1, 0.0, SectionKind::PlaneStrain { thickness: 1.0 }, full(), tissue(E, NU, oblique));
    let e = solve_nonlinear(&m, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("oblique to its plane"), "{e}");

    let mut g = grid([1, 1, 1], ElementKind::Hex8, |x| x);
    g.define(iso(E, NU), None, full(), Procedure::Static {});
    g.model.replace_material("Mat", tissue(E, NU, growth)).unwrap();
    g.fixed("root", |x| near(x[0], 0.0));
    let r = solve_static(&g.model, Some("Step"), &Limits::default()).unwrap();
    assert!(r.warnings.iter().any(|w| w.contains("leaves its growth out")), "{:?}", r.warnings);
}
