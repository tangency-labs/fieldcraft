//! Axisymmetric shells in nonlinear static steps with large rotations, against closed forms: a wide
//! ring rolled up by an end moment, a cylinder blown up by a pressure that follows it, Hencky's
//! circular membrane, and the linear solution under a small load; and what these steps refuse.
//!
//! Every expected value is a closed form or a published series; nothing comes from another program.

use std::f64::consts::PI;

use fieldcraft_model::*;
use fieldcraft_solver::{Error, Limits, StaticResult, solve_nonlinear, solve_static};

const POISSON: f64 = 0.3;

/// A meridian of beam2 elements through `points` (radius, axial), nodes 1.. in order.
fn meridian(points: &[[f64; 2]], young: f64, thickness: f64, step: Procedure) -> Model {
    let mut m = Model::default();
    for (i, p) in points.iter().enumerate() {
        m.set_node(i as u32 + 1, [p[0], p[1], 0.0]).unwrap();
    }
    let n = points.len() as u32 - 1;
    for e in 1..=n {
        m.set_element(e, ElementKind::Beam2, vec![e, e + 1]).unwrap();
    }
    m.add_set("all", Set { elements: (1..=n).collect(), ..Set::default() }).unwrap();
    m.add_set("skin", Set { edges: (1..=n).map(|e| ElementEdge { element: e, edge: 1 }).collect(), ..Set::default() }).unwrap();
    m.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: POISSON }), ..Material::default() }).unwrap();
    let kind = SectionKind::AxisymmetricShell { thickness };
    m.add_section("wall", Section { set: "all".into(), material: "Mat".into(), kind, formulation: Formulation::default(), reference_point: None })
        .unwrap();
    m.add_step(Step::new("Step", step), None).unwrap();
    m
}

/// Hold the degrees of freedom `dofs` (1 = Ux, 2 = Uy, 6 = Rz) of `nodes`.
fn hold(m: &mut Model, name: &str, nodes: Vec<u32>, dofs: &[usize]) {
    let mut values = [None; 6];
    for d in dofs {
        values[d - 1] = Some(0.0);
    }
    m.add_set(name, Set { nodes, ..Set::default() }).unwrap();
    m.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values }).unwrap();
    m.set_boundary_condition_active("Step", name, true).unwrap();
}

fn load(m: &mut Model, name: &str, l: Load) {
    m.add_load(name, l).unwrap();
    m.set_load_active("Step", name, true).unwrap();
}

fn nonlinear(settings: NonlinearStatic) -> Procedure {
    Procedure::NonlinearStatic(settings)
}

fn solve(m: &Model) -> StaticResult {
    solve_nonlinear(m, None, &Limits::default()).unwrap()
}

fn node(r: &StaticResult, label: u32) -> usize {
    r.nodes.binary_search(&label).unwrap()
}

/// A flat ring of width L at a radius R ≫ L, held at its inner edge: the hoop takes no part, and the edge
/// moment 2π D/L per unit of circumference, D = E t³/(12 (1 − ν²)), closes its meridian into a circle. What the
/// hoop does is of the order L/R (5·10⁻⁵ L here), so the closed form is met to 10⁻⁴ L.
#[test]
fn an_edge_moment_rolls_a_wide_ring_up() {
    let (radius, length, t, young) = (1e5, 10.0, 0.5, 1.2e6);
    let n = 8u32;
    let points: Vec<[f64; 2]> = (0..=n).map(|i| [radius + length * f64::from(i) / f64::from(n), 0.0]).collect();
    let mut m = meridian(&points, young, t, nonlinear(NonlinearStatic::default()));
    hold(&mut m, "root", vec![1], &[1, 2, 6]);
    m.add_set("tip", Set { nodes: vec![n + 1], ..Set::default() }).unwrap();
    let moment = 2.0 * PI * young * t.powi(3) / (12.0 * (1.0 - POISSON * POISSON)) / length;
    let vector = [0.0, 0.0, moment * 2.0 * PI * (radius + length)];
    load(&mut m, "roll", Load::Moment { target: Target::Set("tip".into()), vector, distribution: Distribution::Total });
    let r = solve(&m);
    let tip = node(&r, n + 1);
    let (u, turn) = (r.displacement[tip], r.rotation[tip][2]);
    eprintln!("rolled ring: tip {u:?}, turn {turn}");
    assert!((u[0] + length).abs() < 1e-4 * length && u[1].abs() < 1e-4 * length, "{u:?}");
    assert!((turn - 2.0 * PI).abs() < 1e-3, "a whole turn is reported as one: {turn}");
    for f in r.shells.iter().flat_map(|s| &s.stress.forces) {
        assert!((f[3] - moment).abs() < 1e-3 * moment, "{f:?} against {moment}");
    }
}

/// A cylinder (R, t) held at its length under internal pressure p, which follows the wall out: per reference area
/// p (1 + e) = E t e/((1 − ν²) R) with e = u/R, so u = p R²/(E′ t − p R). Nothing bends, so any mesh is exact.
#[test]
fn a_cylinder_grows_as_the_pressure_follows_it() {
    let (radius, t, young, n) = (2.0, 0.05, 1000.0, 3u32);
    let p = 0.15 * young * t / radius;
    let points: Vec<[f64; 2]> = (0..=n).map(|i| [radius, 3.0 * (f64::from(i) / f64::from(n)).powf(1.3)]).collect();
    let mut m = meridian(&points, young, t, nonlinear(NonlinearStatic::default()));
    hold(&mut m, "length", (1..=n + 1).collect(), &[2]);
    // The meridian goes up, so its normal points out and the inside pressure pushes along it.
    load(&mut m, "inside", Load::Pressure { set: "skin".into(), magnitude: -p });
    let r = solve(&m);
    let u = p * radius * radius / (young / (1.0 - POISSON * POISSON) * t - p * radius);
    assert!(u > 0.15 * radius);
    for (x, q) in r.displacement.iter().zip(&r.rotation) {
        assert!((x[0] / u - 1.0).abs() < 1e-5 && q[2].abs() < 1e-6, "{x:?} against {u}");
    }
}

/// The centre deflection of a clamped circular membrane under a uniform load, over a (q a/(E t))^(1/3): H. Hencky's
/// power series (1915), with the coefficients of W. B. Fichter (NASA TP-3658, 1997).
fn hencky(poisson: f64) -> f64 {
    let stress =
        |b: f64| [b, -1.0 / b.powi(2), -2.0 / 3.0 / b.powi(5), -13.0 / 18.0 / b.powi(8), -17.0 / 18.0 / b.powi(11), -37.0 / 27.0 / b.powi(14)];
    // No radial displacement at the edge.
    let edge = |b: f64| stress(b).iter().enumerate().map(|(k, v)| (2.0 * k as f64 + 1.0 - poisson) * v).sum::<f64>();
    let (mut low, mut high) = (1.5, 2.5);
    assert!(edge(low) < 0.0 && edge(high) > 0.0);
    for _ in 0..60 {
        let middle = 0.5 * (low + high);
        if edge(middle) < 0.0 { low = middle } else { high = middle }
    }
    let b = low;
    1.0 / b + 0.5 / b.powi(4) + 5.0 / 9.0 / b.powi(7) + 55.0 / 72.0 / b.powi(10) + 7.0 / 6.0 / b.powi(13) + 205.0 / 108.0 / b.powi(16)
}

/// A clamped circular plate so thin that it carries a pressure as a membrane, its centre at 33 thicknesses. The
/// bending near the edge and the slope's square (0.4 %) are what Hencky's membrane leaves out.
#[test]
fn a_thin_clamped_plate_is_hencky_s_membrane() {
    let (a, t, young, n) = (1.0, 1e-3, 1e6, 40u32);
    let scale: f64 = 0.05;
    let p = scale.powi(3) * young * t / a;
    let points: Vec<[f64; 2]> = (0..=n).map(|i| [a * (1.0 - (1.0 - f64::from(i) / f64::from(n)).powf(1.5)), 0.0]).collect();
    let settings = NonlinearStatic { initial_increment: 0.05, max_iterations: 20, line_search: true, ..NonlinearStatic::default() };
    let mut m = meridian(&points, young, t, nonlinear(settings));
    hold(&mut m, "centre", vec![1], &[1, 6]);
    hold(&mut m, "edge", vec![n + 1], &[1, 2, 6]);
    load(&mut m, "p", Load::Pressure { set: "skin".into(), magnitude: p });
    let r = solve(&m);
    let w = r.displacement[node(&r, 1)][1].abs();
    let want = hencky(POISSON) * a * scale;
    eprintln!("membrane: {w} against {want}: {:.2e}", w / want - 1.0);
    assert!(w > 30.0 * t && (w / want - 1.0).abs() < 1e-2, "{w} against {want}");
}

/// Under a load small enough to turn nothing much, the linear static step's solution.
#[test]
fn a_small_load_gives_the_linear_solution() {
    let n = 16u32;
    let points: Vec<[f64; 2]> = (0..=n)
        .map(|i| {
            let phi = 0.5 * PI * f64::from(i) / f64::from(n);
            [if i == n { 0.0 } else { phi.cos() }, phi.sin()]
        })
        .collect();
    let dome = |step: Procedure| {
        let mut m = meridian(&points, 2e11, 0.02, step);
        hold(&mut m, "foot", vec![1], &[1, 2, 6]);
        hold(&mut m, "pole", vec![n + 1], &[1, 6]);
        load(&mut m, "p", Load::Pressure { set: "skin".into(), magnitude: 10.0 });
        m
    };
    let linear = solve_static(&dome(Procedure::Static {}), Some("Step"), &Limits::default()).unwrap();
    let r = solve(&dome(nonlinear(NonlinearStatic::default())));
    let size = linear.displacement.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    assert!(size > 0.0);
    for (a, b) in r.displacement.iter().zip(&linear.displacement) {
        assert!(a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-5 * size), "{a:?} against {b:?}");
    }
    let size = linear.stress.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    for (a, b) in r.stress.iter().zip(&linear.stress) {
        assert!(a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-5 * size), "{a:?} against {b:?}");
    }
}

#[test]
fn unsupported_axisymmetric_shell_steps_are_refused_by_name() {
    let ring = |settings: NonlinearStatic| {
        let mut m = meridian(&[[1.0, 0.0], [1.0, 1.0]], 1e6, 0.1, nonlinear(settings));
        hold(&mut m, "root", vec![1], &[1, 2, 6]);
        load(&mut m, "p", Load::Pressure { set: "skin".into(), magnitude: 1.0 });
        m
    };
    let refusal = |m: &Model| match solve_nonlinear(m, None, &Limits::default()) {
        Err(Error::NotSupported(m)) => m,
        other => panic!("{other:?}"),
    };
    let small = refusal(&ring(NonlinearStatic { nonlinear_geometry: false, ..NonlinearStatic::default() }));
    assert!(small.contains("without nonlinear geometry"), "{small}");
    let mut rubber = ring(NonlinearStatic::default());
    let mut material = rubber.material("Mat").unwrap().clone();
    material.hyperelastic = Some(Hyperelastic::NeoHookean {});
    rubber.replace_material("Mat", material).unwrap();
    let rubber = refusal(&rubber);
    assert!(rubber.contains("plastic or hyperelastic"), "{rubber}");
}
