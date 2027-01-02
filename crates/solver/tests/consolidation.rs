//! Consolidation ([`fieldcraft_solver::consolidation`]) against closed forms.
//!
//! - **A column loaded and drained at its top** (K. Terzaghi, *Theoretical Soil Mechanics*, Wiley
//!   1943; with a compressible fluid and grains, O. Coussy, *Poromechanics*, Wiley 2004): with the
//!   constrained modulus M and the storage s, the load P raises the pressure to
//!   p₀ = P α/(α² + s M), which decays as Terzaghi's series at c = κ M/(α² + s M).
//! - **A long cylinder squeezed and drained at its surface** (E. de Leeuw, *The theory of
//!   three-dimensional consolidation applied to cylindrical bodies*, Proc. 6th ICSMFE, 1965). For
//!   grains and fluid that do not compress, p = M(ε − ε(a)) and ε̇ = c ∇²ε with
//!   M ε(a) − 2G u(a)/a = −P. The transform of ε is −(P/s) I₀(qr)/(M I₀(qa) − 2G I₁(qa)/(qa)),
//!   whose residues at the roots of M α J₀(α) = 2G J₁(α) give
//!   p(0, t) = Σ 2PM (1 − J₀(α)) e^{−α² ct/a²}/(α M J₁(α) − 2G J₂(α)). The pressure at the middle
//!   first rises above P, the Mandel–Cryer effect.

mod common;

use std::f64::consts::PI;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{ConsolidationInput, ConsolidationResult, Error, Limits, solve_consolidation, solve_static};

const YOUNG: f64 = 10e6;
const POISSON: f64 = 0.25;
const P: f64 = 100e3;
/// Hydraulic conductivity over the fluid's weight, m⁴/(N·s).
const MOBILITY: f64 = 1e-12;

fn shear() -> f64 {
    YOUNG / (2.0 * (1.0 + POISSON))
}

/// The constrained modulus λ + 2G.
fn constrained() -> f64 {
    YOUNG * (1.0 - POISSON) / ((1.0 + POISSON) * (1.0 - 2.0 * POISSON))
}

fn input(duration: f64, nodes: Vec<u32>) -> ConsolidationInput {
    ConsolidationInput {
        conductivity: MOBILITY * 9.8e3,
        fluid_weight: 9.8e3,
        fluid_bulk_modulus: None,
        porosity: None,
        biot: 1.0,
        drained: vec!["drained".into()],
        duration,
        stages: 8,
        increments: 10,
        nodes,
    }
}

fn solve(m: &Model, i: &ConsolidationInput) -> ConsolidationResult {
    solve_consolidation(m, Some("Step"), i, &Limits::default()).unwrap()
}

/// A column 1 m tall and 0.1 m square, its base and sides held along their normals, loaded and
/// drained at its top, in `layers`.
fn column(kind: ElementKind, layers: usize) -> Grid {
    let mut g = grid([1, 1, layers], kind, |p| [0.1 * p[0], 0.1 * p[1], p[2]]);
    g.define(iso(YOUNG, POISSON), None, full(), Procedure::Static {});
    g.symmetry("x", Symmetry::X, |p| near(p[0], 0.0) || near(p[0], 1.0));
    g.symmetry("y", Symmetry::Y, |p| near(p[1], 0.0) || near(p[1], 1.0));
    g.symmetry("base", Symmetry::Z, |p| near(p[2], 0.0));
    g.face_set("drained", |p| near(p[2], 1.0));
    g.load("squash", Load::Pressure { set: "drained".into(), magnitude: P });
    g
}

/// Terzaghi's pressure at the base as a share of the first, and the average one, at time factor `t`.
fn terzaghi(t: f64) -> (f64, f64) {
    (0..60).fold((0.0, 0.0), |(base, mean), k| {
        let m = f64::from(2 * k + 1) * PI / 2.0;
        let decay = (-m * m * t).exp();
        let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
        (base + 2.0 / m * sign * decay, mean + 2.0 / (m * m) * decay)
    })
}

#[test]
fn a_column_consolidates_as_terzaghi_says() {
    let m = constrained();
    for (kind, biot, porosity, fluid) in
        [(ElementKind::Hex20, 1.0, None, None), (ElementKind::Tet10, 1.0, None, None), (ElementKind::Hex20, 0.8, Some(0.2), Some(20e6))]
    {
        // Tetrahedra resolve the front less well than bricks of the same height.
        let g = column(kind, if kind == ElementKind::Tet10 { 20 } else { 10 });
        let (base, top) = (g.nodes_where(|p| p == [0.0; 3])[0], g.nodes_where(|p| p == [0.0, 0.0, 1.0])[0]);
        let bulk = YOUNG / (3.0 * (1.0 - 2.0 * POISSON));
        let storage = porosity.zip(fluid).map_or(0.0, |(n, k)| n / k + (biot - n) * (1.0 - biot) / bulk);
        let first = P * biot / (biot * biot + storage * m);
        let c = MOBILITY * m / (biot * biot + storage * m);
        let i = ConsolidationInput { biot, porosity, fluid_bulk_modulus: fluid, ..input(1.5 / c, vec![base, top]) };
        let r = solve(&g.model, &i);
        assert_eq!(r.times.len(), 80);
        assert!((r.times[79] * c / 1.5 - 1.0).abs() < 1e-12);
        let mut compared = 0;
        for (j, t) in r.times.iter().enumerate().filter(|(_, t)| **t * c > 0.03) {
            let (at_base, mean) = terzaghi(t * c);
            let near = |got: f64, want: f64, what: &str| assert!((got - want).abs() < 4e-3, "{kind:?} {what} at {}: {got} against {want}", t * c);
            near(r.histories[0].pressure[j] / first, at_base, "base pressure");
            near(r.mean_pressure[j] / first, mean, "mean pressure");
            // The skeleton carries what the fluid does not.
            near(-r.histories[1].displacement[j][2] / (P / m), 1.0 - biot * first / P * mean, "settlement");
            assert_eq!(r.histories[1].pressure[j], 0.0);
            compared += 1;
        }
        assert!(compared > 30, "{compared}");
        let settled = r.nodes.iter().position(|n| *n == top).map(|k| r.displacement[k][2]).unwrap();
        assert_eq!(settled, r.histories[1].displacement[79][2]);
    }
}

/// A column whose skeleton already carries half the load answers as one under the other half, and ends
/// where the static solve with the same initial stress does.
#[test]
fn an_initial_stress_carries_its_share_of_the_load() {
    let plain = column(ElementKind::Hex20, 4);
    let mut stressed = column(ElementKind::Hex20, 4);
    let values = stressed.model.nodes().keys().map(|n| (*n, [0.0, 0.0, -0.5 * P, 0.0, 0.0, 0.0])).collect();
    stressed.model.set_initial_field("rest", InitialField::Stress { values, source: String::new() }).unwrap();
    let (base, top) = (plain.nodes_where(|p| p == [0.0; 3])[0], plain.nodes_where(|p| p == [0.0, 0.0, 1.0])[0]);
    // At a time factor of 8 the pressure left is e^{−2π²}, 3e-9 of the first.
    let i = input(8.0 / (MOBILITY * constrained()), vec![base, top]);
    let (whole, half) = (solve(&plain.model, &i), solve(&stressed.model, &i));
    for j in 0..whole.times.len() {
        let same = |got: f64, want: f64, size: f64| assert!((got - 0.5 * want).abs() < 1e-6 * size, "{j}: {got} against half of {want}");
        same(half.histories[0].pressure[j], whole.histories[0].pressure[j], P);
        same(half.mean_pressure[j], whole.mean_pressure[j], P);
        same(half.histories[1].displacement[j][2], whole.histories[1].displacement[j][2], P / constrained());
    }
    let fixed = solve_static(&stressed.model, Some("Step"), &Limits::default()).unwrap();
    assert_eq!(fixed.nodes, half.nodes);
    for (a, b) in half.displacement.iter().flatten().zip(fixed.displacement.iter().flatten()) {
        assert!((a - b).abs() < 1e-6 * P / constrained(), "{a} {b}");
    }
}

/// `F(α) = M α J₀(α) − 2G J₁(α)`, whose roots are the cylinder's decay rates.
fn roots(count: usize) -> Vec<f64> {
    let f = |a: f64| constrained() * a * libm::j0(a) - 2.0 * shear() * libm::j1(a);
    let (mut out, mut a) = (Vec::new(), 0.01);
    while out.len() < count {
        let (mut low, mut high) = (a, a + 0.05);
        if f(low) * f(high) < 0.0 {
            for _ in 0..60 {
                let middle = 0.5 * (low + high);
                if f(low) * f(middle) <= 0.0 { high = middle } else { low = middle }
            }
            out.push(0.5 * (low + high));
        }
        a += 0.05;
    }
    out
}

#[test]
fn a_squeezed_cylinder_shows_the_mandel_cryer_effect() {
    // A strip of 16 cells along the radius, 1 m long, held along the axis.
    let (cells, mut model) = (16u32, Model::default());
    let label = |i: u32, j: u32| 1 + i + (2 * cells + 1) * j;
    for j in 0..3 {
        for i in (0..=2 * cells).filter(|i| i % 2 == 0 || j % 2 == 0) {
            model.set_node(label(i, j), [f64::from(i) / f64::from(2 * cells), 0.05 * f64::from(j), 0.0]).unwrap();
        }
    }
    for e in 0..cells {
        let i = 2 * e;
        let nodes = [(i, 0), (i + 2, 0), (i + 2, 2), (i, 2), (i + 1, 0), (i + 2, 1), (i + 1, 2), (i, 1)].map(|(a, b)| label(a, b));
        model.set_element(e + 1, ElementKind::Quad8, nodes.to_vec()).unwrap();
    }
    model.add_set("all", Set { elements: (1..=cells).collect(), ..Set::default() }).unwrap();
    model.add_material("Mat", Material { elastic: Some(iso(YOUNG, POISSON)), ..Material::default() }).unwrap();
    let kind = SectionKind::Axisymmetric { twist: false };
    model.add_section("ring", Section { set: "all".into(), material: "Mat".into(), kind, formulation: full(), reference_point: None }).unwrap();
    model.add_step(Step::new("Step", Procedure::Static {}), None).unwrap();
    let axis = (0..3).map(|j| label(0, j)).collect();
    let ends = (0..=2 * cells).flat_map(|i| [label(i, 0), label(i, 2)]).collect();
    for (name, nodes, plane) in [("axis", axis, Symmetry::X), ("ends", ends, Symmetry::Y)] {
        model.add_set(name, Set { nodes, ..Set::default() }).unwrap();
        model.add_boundary_condition(name, BoundaryCondition::Symmetry { target: Target::Set(name.into()), plane }).unwrap();
        model.set_boundary_condition_active("Step", name, true).unwrap();
    }
    model.add_set("drained", Set { edges: vec![ElementEdge { element: cells, edge: 2 }], ..Set::default() }).unwrap();
    model.add_load("squeeze", Load::Pressure { set: "drained".into(), magnitude: P }).unwrap();
    model.set_load_active("Step", "squeeze", true).unwrap();

    let (m, g) = (constrained(), shear());
    let c = MOBILITY * m;
    let r = solve(&model, &input(2.0 / c, vec![label(0, 0), label(2 * cells, 0)]));
    let roots = roots(40);
    let mut highest = 0.0f64;
    for (j, t) in r.times.iter().enumerate() {
        let got = r.histories[0].pressure[j] / P;
        highest = highest.max(got);
        if t * c < 0.01 {
            continue;
        }
        let want: f64 = roots
            .iter()
            .map(|a| {
                let (j0, j1) = (libm::j0(*a), libm::j1(*a));
                let j2 = 2.0 * j1 / a - j0;
                2.0 * m * (1.0 - j0) / (a * m * j1 - 2.0 * g * j2) * (-a * a * t * c).exp()
            })
            .sum();
        assert!((got - want).abs() < 6e-3, "at {}: {got} against {want}", t * c);
    }
    assert!((1.14..1.18).contains(&highest), "{highest}");
    // Drained, the cylinder is Lamé's: u(a) = −P a/(2 (λ + G)).
    let end = r.histories[1].displacement[79][0];
    assert!((end / (-P / (2.0 * (m - g))) - 1.0).abs() < 1e-3, "{end}");
}

#[test]
fn what_cannot_consolidate_is_refused() {
    let limits = Limits::default();
    let g = column(ElementKind::Hex20, 10);
    let good = input(1.0, Vec::new());
    let refused = |m: &Model, i: &ConsolidationInput| solve_consolidation(m, None, i, &limits).unwrap_err().to_string();
    let e = refused(&g.model, &ConsolidationInput { drained: Vec::new(), ..good.clone() });
    assert!(e.contains("drained"), "{e}");
    assert!(solve_consolidation(&g.model, None, &ConsolidationInput { drained: vec!["absent".into()], ..good.clone() }, &limits).is_err());
    let e = refused(&g.model, &ConsolidationInput { drained: vec!["all".into()], ..good.clone() });
    assert!(e.contains("every corner node is drained"), "{e}");
    let e = refused(&g.model, &ConsolidationInput { nodes: vec![99_999], ..good.clone() });
    assert!(e.contains("99999"), "{e}");
    let e = refused(&column(ElementKind::Hex8, 10).model, &good);
    assert!(e.contains("hex8") && e.contains("hex20"), "{e}");
    let small = Limits { max_factor_entries: 10, ..Limits::default() };
    assert!(matches!(solve_consolidation(&g.model, None, &good, &small), Err(Error::Limit(_))));
}
