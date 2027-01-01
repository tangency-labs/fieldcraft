//! Frictionless and cylindrical supports and remote displacements (#980) against closed-form
//! solutions: the frictionless patch test on flat and on curved faces, the thick-walled cylinder
//! under internal pressure (Lamé) and under a prescribed bore expansion, and the equilibrium of a
//! remote point that holds a loaded block through a rigid or a deformable coupling. Run with
//! `--nocapture` to see the errors.

mod common;

use std::f64::consts::FRAC_PI_2;

use common::*;
use fieldcraft_model::{
    BoundaryCondition, Coupling, CouplingKind, Distribution, Dofs, ElementKind, Load, NonlinearStatic, Procedure, ReferencePoint, Set, Target,
    Tolerances,
};
use fieldcraft_solver::{Limits, StaticResult, solve_nonlinear, solve_static};

fn solve(g: &Grid) -> StaticResult {
    solve_static(&g.model, Some("Step"), &Limits::default()).unwrap()
}

fn set(name: &str) -> Target {
    Target::Set(name.into())
}

/// A frictionless support on the element faces where `f` holds (parametric coordinates).
fn frictionless(g: &mut Grid, name: &str, f: impl Fn([f64; 3]) -> bool) {
    g.face_set(name, f);
    g.bc(name, BoundaryCondition::Frictionless { target: set(name) });
}

/// The largest absolute value of a list of vectors' components.
fn largest<const N: usize>(v: &[[f64; N]]) -> f64 {
    v.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()))
}

/// The patch test of a frictionless support: a block 2 × 1.5 × 1 on a frictionless base (z = 0)
/// and against two frictionless walls (x = 0, y = 0), under a uniform pressure p on its top. The
/// exact state is uniaxial: σzz = −p, σxx = σyy = σxy = σxz = σyz = 0, and the block expands
/// sideways freely, u = (ν p x / E, ν p y / E, −p z / E) (lateral strain +ν p / E under the
/// compression −p). With E = 1000, ν = 0.3, p = 2: u_z(top) = −2e-3, u_x(x = 2) = 1.2e-3,
/// u_y(y = 1.5) = 9e-4. The field is linear, so every element reproduces it to round-off, on a
/// coarse mesh whose inside nodes are moved off the grid (the faces stay flat).
#[test]
fn frictionless_patch_test_on_flat_faces() {
    let (young, nu, p) = (1000.0, 0.3, 2.0);
    let size = [2.0, 1.5, 1.0];
    // Zero on every face of the unit cube: only inside nodes move.
    let bump = |q: [f64; 3]| 6.4 * q[0] * (1.0 - q[0]) * q[1] * (1.0 - q[1]) * q[2] * (1.0 - q[2]);
    let map = |q: [f64; 3]| {
        let b = bump(q);
        [size[0] * q[0] + 0.5 * b, size[1] * q[1] - 0.4 * b, size[2] * q[2] + 0.3 * b]
    };
    for (kind, name) in [
        (ElementKind::Hex8, "hex8"),
        (ElementKind::Hex20, "hex20"),
        (ElementKind::Tet4, "tet4"),
        (ElementKind::Tet10, "tet10"),
        (ElementKind::Wedge6, "wedge6"),
    ] {
        let mut g = grid([2, 2, 2], kind, map);
        g.define(iso(young, nu), None, full(), Procedure::Static {});
        frictionless(&mut g, "x0", |q| near(q[0], 0.0));
        frictionless(&mut g, "y0", |q| near(q[1], 0.0));
        frictionless(&mut g, "base", |q| near(q[2], 0.0));
        g.face_set("top", |q| near(q[2], 1.0));
        g.load("press", Load::Pressure { set: "top".into(), magnitude: p });
        let r = solve(&g);
        let scale = largest(&r.displacement);
        let mut worst: f64 = 0.0;
        for (label, u) in r.nodes.iter().zip(&r.displacement) {
            let x = g.model.node(*label).unwrap().xyz;
            let exact = [nu * p * x[0] / young, nu * p * x[1] / young, -p * x[2] / young];
            worst = worst.max((0..3).map(|k| (u[k] - exact[k]).abs()).fold(0.0, f64::max));
        }
        let mut stress: f64 = 0.0;
        for s in &r.stress {
            let exact = [0.0, 0.0, -p, 0.0, 0.0, 0.0];
            stress = stress.max((0..6).map(|k| (s[k] - exact[k]).abs()).fold(0.0, f64::max));
        }
        eprintln!("frictionless patch {name}: displacement error {:.1e} of {scale:.3e}, stress error {:.1e} of {p}", worst, stress);
        assert!((scale - 2e-3).abs() < 1e-12, "{name}: largest displacement {scale}");
        assert!(worst < 1e-10 * scale, "{name}: {worst}");
        assert!(stress < 1e-9 * p, "{name}: {stress}");
        // The supports carry the load: the reactions balance the pressure's p × 2 × 1.5 = 6.
        assert!((r.reaction_total[2] - 6.0).abs() < 1e-9 && (r.applied_total[2] + 6.0).abs() < 1e-9, "{name}: {:?}", r.reaction_total);
    }
}

/// The same patch test with one frictionless support over the three orthogonal faces (x = 0,
/// y = 0, z = 0) of the block: the nodes on the edges where two of them meet are held along both
/// normals, the corner at the origin along all three (fully held), exactly as by three supports.
/// Held along the average of the normals instead, an edge node could slide along the edge's
/// bisecting direction and the uniaxial state would be lost. Uniaxial stress σzz = −p,
/// u = (ν p x / E, ν p y / E, −p z / E): u_z(top) = −2e-3, reaction 6.
#[test]
fn one_frictionless_support_over_three_orthogonal_faces_holds_each_of_them() {
    let (young, nu, p) = (1000.0, 0.3, 2.0);
    let size = [2.0, 1.5, 1.0];
    let bump = |q: [f64; 3]| 6.4 * q[0] * (1.0 - q[0]) * q[1] * (1.0 - q[1]) * q[2] * (1.0 - q[2]);
    let map = |q: [f64; 3]| {
        let b = bump(q);
        [size[0] * q[0] + 0.5 * b, size[1] * q[1] - 0.4 * b, size[2] * q[2] + 0.3 * b]
    };
    for (kind, name) in [
        (ElementKind::Hex8, "hex8"),
        (ElementKind::Hex20, "hex20"),
        (ElementKind::Tet4, "tet4"),
        (ElementKind::Tet10, "tet10"),
        (ElementKind::Wedge6, "wedge6"),
    ] {
        let mut g = grid([2, 2, 2], kind, map);
        g.define(iso(young, nu), None, full(), Procedure::Static {});
        // Each plane's faces on their own (a face whose nodes all lie on some plane but not on
        // one is inside the block).
        let faces: Vec<_> = (0..3).flat_map(|k| g.faces_where(move |q| near(q[k], 0.0))).collect();
        g.model.add_set("walls", Set { faces, ..Set::default() }).unwrap();
        g.bc("walls", BoundaryCondition::Frictionless { target: set("walls") });
        g.face_set("top", |q| near(q[2], 1.0));
        g.load("press", Load::Pressure { set: "top".into(), magnitude: p });
        let r = solve(&g);
        let scale = largest(&r.displacement);
        let mut worst: f64 = 0.0;
        for (label, u) in r.nodes.iter().zip(&r.displacement) {
            let x = g.model.node(*label).unwrap().xyz;
            let exact = [nu * p * x[0] / young, nu * p * x[1] / young, -p * x[2] / young];
            worst = worst.max((0..3).map(|k| (u[k] - exact[k]).abs()).fold(0.0, f64::max));
        }
        let mut stress: f64 = 0.0;
        for s in &r.stress {
            let exact = [0.0, 0.0, -p, 0.0, 0.0, 0.0];
            stress = stress.max((0..6).map(|k| (s[k] - exact[k]).abs()).fold(0.0, f64::max));
        }
        eprintln!("one frictionless support on three faces, {name}: displacement error {worst:.1e} of {scale:.3e}, stress error {stress:.1e} of {p}");
        assert!((scale - 2e-3).abs() < 1e-12, "{name}: largest displacement {scale}");
        assert!(worst < 1e-10 * scale, "{name}: {worst}");
        assert!(stress < 1e-9 * p, "{name}: {stress}");
        assert!((r.reaction_total[2] - 6.0).abs() < 1e-9, "{name}: {:?}", r.reaction_total);
    }
}

/// A quarter of a thick tube, a ≤ r ≤ b, 0 ≤ θ ≤ π/2, 0 ≤ z ≤ h: parametric (r, θ, z).
fn tube(n: [usize; 3], kind: ElementKind, a: f64, b: f64, h: f64) -> Grid {
    grid(n, kind, |q| {
        let (r, t) = (a + (b - a) * q[0], FRAC_PI_2 * q[1]);
        [r * libm::cos(t), r * libm::sin(t), h * q[2]]
    })
}

/// The patch test on curved faces: a quarter tube (a = 1, b = 2, h = 1) in a frictionless
/// sleeve (r = 2) over a frictionless core (r = 1), on a frictionless base, between the two
/// frictionless planes of the quarter (x = 0, y = 0), pressed by p on its top. The faces' normals
/// change from node to node, and the exact state is uniaxial strain: u = (0, 0, ε z) with
/// ε = −p (1 + ν)(1 − 2ν) / (E (1 − ν)), σzz = −p, σrr = σθθ = −p ν / (1 − ν). With E = 1000,
/// ν = 0.3, p = 2: ε = −1.04 / 700 = −1.4857e-3 and σrr = σθθ = −0.857143. On linear faces the
/// support's nodal normal is the consistent one, ∫ Nᵢ n dA, the direction the exact stress pushes
/// each node in, so the field is reproduced to round-off on a faceted mesh.
#[test]
fn frictionless_patch_test_on_curved_faces() {
    let (young, nu, p) = (1000.0, 0.3, 2.0);
    let strain = -p * (1.0 + nu) * (1.0 - 2.0 * nu) / (young * (1.0 - nu));
    let lateral = -p * nu / (1.0 - nu);
    for (kind, name) in [(ElementKind::Hex8, "hex8"), (ElementKind::Tet4, "tet4"), (ElementKind::Wedge6, "wedge6")] {
        let mut g = tube([2, 4, 2], kind, 1.0, 2.0, 1.0);
        g.define(iso(young, nu), None, full(), Procedure::Static {});
        frictionless(&mut g, "core", |q| near(q[0], 0.0));
        frictionless(&mut g, "sleeve", |q| near(q[0], 1.0));
        frictionless(&mut g, "y0", |q| near(q[1], 0.0));
        frictionless(&mut g, "x0", |q| near(q[1], 1.0));
        frictionless(&mut g, "base", |q| near(q[2], 0.0));
        g.face_set("top", |q| near(q[2], 1.0));
        g.load("press", Load::Pressure { set: "top".into(), magnitude: p });
        let r = solve(&g);
        let mut worst: f64 = 0.0;
        for (label, u) in r.nodes.iter().zip(&r.displacement) {
            let x = g.model.node(*label).unwrap().xyz;
            let exact = [0.0, 0.0, strain * x[2]];
            worst = worst.max((0..3).map(|k| (u[k] - exact[k]).abs()).fold(0.0, f64::max));
        }
        let mut stress: f64 = 0.0;
        for s in &r.stress {
            let exact = [lateral, lateral, -p, 0.0, 0.0, 0.0];
            stress = stress.max((0..6).map(|k| (s[k] - exact[k]).abs()).fold(0.0, f64::max));
        }
        eprintln!("frictionless curved patch {name}: displacement error {worst:.1e} of {:.3e}, stress error {stress:.1e}", strain.abs());
        assert!(worst < 1e-10 * strain.abs(), "{name}: {worst}");
        assert!(stress < 1e-9 * p, "{name}: {stress}");
    }
}

/// A cylindrical support on both end faces of a quarter tube holding the axial and tangential
/// displacements at zero and leaving the radial one free, frictionless planes on the quarter's
/// cuts, internal pressure p on the bore: plane strain, Lamé's thick-walled cylinder (S. P.
/// Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd ed., McGraw-Hill 1970, §33):
/// u_r = p a² / (E (b² − a²)) ((1 − ν − 2ν²) r + (1 + ν) b² / r),
/// σ_r = p a² / (b² − a²) (1 − b² / r²), σ_θ = p a² / (b² − a²) (1 + b² / r²),
/// σ_z = ν (σ_r + σ_θ), u_θ = u_z = 0. With a = 1, b = 2, E = 1000, ν = 0.3, p = 1:
/// u_r(1) = 5.72 / 3000 = 1.906667e-3, u_r(2) = 3.64 / 3000 = 1.213333e-3, σ_θ(1) = 5/3,
/// σ_θ(2) = 2/3, σ_r(1) = −1, σ_z = 0.2. Quadratic hex20, 6 × 6 × 1 elements: the displacement
/// within 0.3 %, the nodal stresses within 3 % of σ_θ(a).
#[test]
fn lame_cylinder_held_at_its_ends_by_a_cylindrical_support() {
    let (a, b, young, nu, p) = (1.0, 2.0, 1000.0, 0.3, 1.0);
    let c = p * a * a / (b * b - a * a);
    let u_r = |r: f64| c / young * ((1.0 - nu - 2.0 * nu * nu) * r + (1.0 + nu) * b * b / r);
    let sigma = |r: f64| (c * (1.0 - b * b / (r * r)), c * (1.0 + b * b / (r * r)), 2.0 * nu * c);
    assert!((u_r(1.0) - 5.72 / 3000.0).abs() < 1e-15 && (u_r(2.0) - 3.64 / 3000.0).abs() < 1e-15);
    let mut g = tube([6, 6, 1], ElementKind::Hex20, a, b, 0.5);
    g.define(iso(young, nu), None, full(), Procedure::Static {});
    frictionless(&mut g, "y0", |q| near(q[1], 0.0));
    frictionless(&mut g, "x0", |q| near(q[1], 1.0));
    g.node_set("ends", |q| near(q[2], 0.0) || near(q[2], 1.0));
    let ends = BoundaryCondition::Cylindrical {
        target: set("ends"),
        origin: [0.0; 3],
        axis: [0.0, 0.0, 1.0],
        radial: None,
        axial: Some(0.0),
        tangential: Some(0.0),
    };
    g.bc("ends", ends);
    g.face_set("bore", |q| near(q[0], 0.0));
    g.load("p", Load::Pressure { set: "bore".into(), magnitude: p });
    let r = solve(&g);
    let (mut radial, mut other, mut stress): (f64, f64, f64) = (0.0, 0.0, 0.0);
    for ((label, u), s) in r.nodes.iter().zip(&r.displacement).zip(&r.stress) {
        let x = g.model.node(*label).unwrap().xyz;
        let rr = x[0].hypot(x[1]);
        let (cos, sin) = (x[0] / rr, x[1] / rr);
        let ur = u[0] * cos + u[1] * sin;
        let ut = -u[0] * sin + u[1] * cos;
        radial = radial.max((ur - u_r(rr)).abs() / u_r(a));
        other = other.max(ut.abs().max(u[2].abs()) / u_r(a));
        let (sr, st, sz) = sigma(rr);
        let s_rr = s[0] * cos * cos + s[1] * sin * sin + 2.0 * s[3] * sin * cos;
        let s_tt = s[0] * sin * sin + s[1] * cos * cos - 2.0 * s[3] * sin * cos;
        stress = stress.max([(s_rr - sr).abs(), (s_tt - st).abs(), (s[2] - sz).abs()].into_iter().fold(0.0, f64::max) / sigma(a).1);
    }
    eprintln!("Lamé, cylindrical ends: u_r error {radial:.2e}, u_θ and u_z {other:.1e} (of u_r(a)), stress error {stress:.2e} (of σ_θ(a))");
    assert!(radial < 3e-3, "{radial}");
    assert!(other < 1e-9, "{other}");
    assert!(stress < 3e-2, "{stress}");
}

/// A cylindrical support holding the bore's radial displacement at δ = 1e-3, the outer face free,
/// the ends held axially (plane strain) and the quarter's cuts frictionless: u_r = A r + B / r
/// with σ_r(b) = 0, A = (1 − 2ν) B / b², and u_r(a) = δ, so B = δ / ((1 − 2ν) a / b² + 1 / a).
/// With a = 1, b = 2, ν = 0.3: B = δ / 1.1, A = B / 10 and u_r(b) = 0.7 B = 6.363636e-4. The bore's
/// nodes are at δ exactly (to round-off): the value is part of the constraint.
#[test]
fn a_cylindrical_support_prescribes_a_radial_displacement() {
    let (a, b, young, nu, delta) = (1.0, 2.0, 1000.0, 0.3, 1e-3);
    let big_b = delta / ((1.0 - 2.0 * nu) * a / (b * b) + 1.0 / a);
    let u_r = |r: f64| (1.0 - 2.0 * nu) * big_b / (b * b) * r + big_b / r;
    assert!((u_r(b) - 0.7 * delta / 1.1).abs() < 1e-15 && (u_r(a) - delta).abs() < 1e-15);
    let mut g = tube([4, 6, 1], ElementKind::Hex20, a, b, 0.5);
    g.define(iso(young, nu), None, full(), Procedure::Static {});
    frictionless(&mut g, "y0", |q| near(q[1], 0.0));
    frictionless(&mut g, "x0", |q| near(q[1], 1.0));
    // About the Z axis, given by another point on it and a direction of length 2.
    let about_z = |name: &str, radial: Option<f64>, axial: Option<f64>| BoundaryCondition::Cylindrical {
        target: set(name),
        origin: [0.0, 0.0, -3.0],
        axis: [0.0, 0.0, 2.0],
        radial,
        axial,
        tangential: None,
    };
    g.node_set("ends", |q| near(q[2], 0.0) || near(q[2], 1.0));
    g.bc("ends", about_z("ends", None, Some(0.0)));
    g.node_set("bore", |q| near(q[0], 0.0));
    g.bc("bore", about_z("bore", Some(delta), None));
    let r = solve(&g);
    let (mut on_bore, mut radial): (f64, f64) = (0.0, 0.0);
    for (label, u) in r.nodes.iter().zip(&r.displacement) {
        let x = g.model.node(*label).unwrap().xyz;
        let rr = x[0].hypot(x[1]);
        let ur = (u[0] * x[0] + u[1] * x[1]) / rr;
        radial = radial.max((ur - u_r(rr)).abs() / delta);
        if near(rr, a) {
            on_bore = on_bore.max((ur - delta).abs() / delta);
        }
    }
    eprintln!("prescribed bore expansion: bore error {on_bore:.1e}, u_r error {radial:.2e} (of δ)");
    assert!(on_bore < 1e-12, "{on_bore}");
    assert!(radial < 3e-3, "{radial}");
}

/// A frequency step holds a cylindrical support's components at zero, whatever their values: the
/// same modes with the bore at δ as with it at zero.
#[test]
fn a_frequency_step_holds_cylindrical_values_at_zero() {
    let modes = |delta: f64| {
        let mut g = tube([2, 3, 1], ElementKind::Hex20, 1.0, 2.0, 0.5);
        g.define(iso(1000.0, 0.3), Some(1.0), full(), Procedure::Frequency { modes: 3, min_hz: None, max_hz: None });
        g.node_set("bore", |q| near(q[0], 0.0));
        let bore = BoundaryCondition::Cylindrical {
            target: set("bore"),
            origin: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
            radial: Some(delta),
            axial: Some(0.0),
            tangential: Some(0.0),
        };
        g.bc("bore", bore);
        let f = fieldcraft_solver::solve_frequency(&g.model, Some("Step"), &fieldcraft_solver::FrequencyOptions::default(), &Limits::default());
        f.unwrap().modes.iter().map(|m| m.frequency).collect::<Vec<f64>>()
    };
    let (held, moved) = (modes(0.0), modes(1e-3));
    assert_eq!(held.len(), 3);
    assert_eq!(held, moved);
}

/// A frictionless support needs faces, and a cylindrical support's on-axis nodes are reported:
/// a set of nodes only is refused by the check; a solid cylinder's end face, whose centre node is
/// on the axis, holds that node axially only and says so.
#[test]
fn supports_refuse_what_they_cannot_hold_and_report_the_axis() {
    let mut g = grid([2, 2, 1], ElementKind::Hex8, |q| [q[0], q[1], q[2]]);
    g.define(iso(1000.0, 0.3), None, full(), Procedure::Static {});
    g.node_set("points", |q| near(q[2], 0.0));
    g.bc("slide", BoundaryCondition::Frictionless { target: set("points") });
    let e = solve_static(&g.model, Some("Step"), &Limits::default()).err().map(|e| e.to_string()).unwrap_or_default();
    assert!(e.contains("set `points` has no element faces"), "{e}");

    // The base held by a cylindrical support about the vertical axis through its centre node
    // (0.5, 0.5, 0) in all three directions, plus the axial one alone at the centre.
    let mut g = grid([2, 2, 1], ElementKind::Hex8, |q| [q[0], q[1], q[2]]);
    g.define(iso(1000.0, 0.3), None, full(), Procedure::Static {});
    g.node_set("base", |q| near(q[2], 0.0));
    let base = BoundaryCondition::Cylindrical {
        target: set("base"),
        origin: [0.5, 0.5, -1.0],
        axis: [0.0, 0.0, 1.0],
        radial: Some(0.0),
        axial: Some(0.0),
        tangential: Some(0.0),
    };
    g.bc("base", base);
    g.face_set("top", |q| near(q[2], 1.0));
    g.load("press", Load::Pressure { set: "top".into(), magnitude: 1.0 });
    let r = solve(&g);
    assert!(r.warnings.iter().any(|w| w.contains("boundary condition `base`: 1 node(s) lie on the cylindrical support's axis")), "{:?}", r.warnings);
    // Every base node, the centre too, is held axially.
    let base: Vec<u32> = g.nodes_where(|q| near(q[2], 0.0));
    for (label, u) in r.nodes.iter().zip(&r.displacement) {
        if base.contains(label) {
            assert!(u[2].abs() < 1e-15, "node {label}: {u:?}");
        }
    }
}

/// A remote point held fixed in all six directions and coupled to the end face x = 3 of a
/// 3 × 1.2 × 0.8 block, rigidly (kinematic) or deformably (distributing), the other end loaded
/// by a uniform traction t = (−0.3, 0.5, 0.7): the point's reaction balances the load, force
/// −t A with A = 0.96, moment −(c − x_r) × t A about the point, c = (0, 0.6, 0.4) the loaded
/// face's centroid and x_r = (4, 0.2, 0.9) the point, off the face.
#[test]
fn a_remote_point_balances_the_load_through_either_coupling() {
    let traction = [-0.3, 0.5, 0.7];
    let (area, c, xr) = (0.96, [0.0, 0.6, 0.4], [4.0, 0.2, 0.9]);
    let force = traction.map(|t| t * area);
    let lever = [c[0] - xr[0], c[1] - xr[1], c[2] - xr[2]];
    let moment = [lever[1] * force[2] - lever[2] * force[1], lever[2] * force[0] - lever[0] * force[2], lever[0] * force[1] - lever[1] * force[0]];
    for kind in [CouplingKind::Kinematic, CouplingKind::Distributing] {
        let mut g = grid([3, 2, 2], ElementKind::Hex20, |q| [3.0 * q[0], 1.2 * q[1], 0.8 * q[2]]);
        g.define(iso(1000.0, 0.3), None, full(), Procedure::Static {});
        // What model.boundary_condition.remote makes: a point, a coupling and a displacement.
        g.face_set("grip", |q| near(q[0], 1.0));
        g.model.add_reference_point("Remote", ReferencePoint { xyz: xr, label: 0 }).unwrap();
        g.model.add_coupling("Remote", Coupling { reference_point: "Remote".into(), set: "grip".into(), kind, dofs: Dofs::all() }).unwrap();
        g.bc("Remote", BoundaryCondition::Displacement { target: Target::ReferencePoint("Remote".into()), values: [Some(0.0); 6] });
        g.face_set("pull", |q| near(q[0], 0.0));
        g.load("pull", Load::Traction { set: "pull".into(), vector: traction });
        let r = solve(&g);
        let p = &r.reference_points[0];
        let want = [-force[0], -force[1], -force[2], -moment[0], -moment[1], -moment[2]];
        let worst = (0..6).map(|k| (p.reaction[k] - want[k]).abs()).fold(0.0, f64::max);
        eprintln!("remote point, {kind:?}: reaction {:?}, error {worst:.1e}", p.reaction);
        assert!(worst < 1e-9, "{kind:?}: {:?} vs {want:?}", p.reaction);
    }
}

/// A loaded remote point held by a frictionless support through a kinematic coupling, on the
/// path every static step takes (`analysis::reduction`: the supports' rows before the
/// couplings'). A unit cube (one hex8) on a frictionless base (z = 0) between two frictionless
/// walls (x = 0, y = 0); the point x_r = (0.5, 0.5, −1) below it is coupled rigidly to the base,
/// u_s = u_r + θ × (x_s − x_r). The base is held along z at its four corners and along x and y at
/// two each, so the rigid base and the point cannot move: u_rz, θx, θy from the four z rows,
/// θz and u_rx from the two x rows (corners (0, 0, 0) and (0, 1, 0)), u_ry from the y rows. The
/// point and the base corners off the walls (x of (1, 0, 0) and (1, 1, 0), y of (0, 1, 0) and
/// (1, 1, 0)) are held entirely through the coupling, never named by a support's row. Loads: a
/// force F = (2, −3, 5) on the point and a pressure p = 2 on the top (force (0, 0, −2) on the
/// unit area), so the applied total is (2, −3, 3) and the reactions must total (−2, 3, −3). The
/// point has no stiffness: its reaction is its out-of-balance force, −F = (−2, 3, −5), and no
/// moment (none is applied). Before, the point and those base directions were not counted
/// (their out-of-balance force was dropped): the total missed the point's load and the base's
/// element forces along x and y.
#[test]
fn a_remote_point_coupled_to_a_frictionless_base_reports_its_load_as_a_reaction() {
    let (force, p, xr) = ([2.0, -3.0, 5.0], 2.0, [0.5, 0.5, -1.0]);
    let mut g = grid([1, 1, 1], ElementKind::Hex8, |q| q);
    g.define(iso(1000.0, 0.3), None, full(), Procedure::Static {});
    frictionless(&mut g, "x0", |q| near(q[0], 0.0));
    frictionless(&mut g, "y0", |q| near(q[1], 0.0));
    frictionless(&mut g, "base", |q| near(q[2], 0.0));
    g.couple_faces("Remote", xr, CouplingKind::Kinematic, &[1, 2, 3, 4, 5, 6], |q| near(q[2], 0.0));
    g.load("pull", Load::Force { target: Target::ReferencePoint("Remote".into()), vector: force, distribution: Distribution::default() });
    g.face_set("top", |q| near(q[2], 1.0));
    g.load("press", Load::Pressure { set: "top".into(), magnitude: p });
    let r = solve(&g);
    let applied = [2.0, -3.0, 3.0];
    let worst = (0..3).map(|k| (r.applied_total[k] - applied[k]).abs().max((r.reaction_total[k] + applied[k]).abs())).fold(0.0, f64::max);
    let point = &r.reference_points[0];
    let want = [-2.0, 3.0, -5.0, 0.0, 0.0, 0.0];
    let at_point = (0..6).map(|k| (point.reaction[k] - want[k]).abs()).fold(0.0, f64::max);
    eprintln!("remote point on a frictionless base: reaction total {:?}, point reaction {:?}", r.reaction_total, point.reaction);
    assert!(worst < 1e-9, "applied {:?}, reactions {:?}", r.applied_total, r.reaction_total);
    assert!(at_point < 1e-12, "{:?} vs {want:?}", point.reaction);
    assert!(point.displacement.iter().all(|x| x.abs() < 1e-15), "{:?}", point.displacement);
    assert!(!r.warnings.iter().any(|w| w.contains("loads and reactions differ")), "{:?}", r.warnings);
}

/// A block pressed on both ends with equal pressures and held only against rigid motion (three
/// corners): the loads cancel and the supports carry nothing, so the totals are rounding. That is
/// no imbalance, while the forces at the nodes set the scale: linear and nonlinear steps alike.
#[test]
fn loads_that_cancel_are_no_imbalance() {
    let size = [100.0, 60.0, 37.0];
    let pressed = |kind, procedure| {
        let mut g = grid([7, 5, 3], kind, |q| [size[0] * q[0], size[1] * q[1], size[2] * q[2]]);
        g.define(iso(210_000.0, 0.3), None, full(), procedure);
        let corners: [(&str, [f64; 3], [Option<f64>; 6]); 3] = [
            ("a", [0.0, 0.0, 0.0], [Some(0.0), Some(0.0), Some(0.0), None, None, None]),
            ("b", [1.0, 0.0, 0.0], [None, Some(0.0), Some(0.0), None, None, None]),
            ("c", [0.0, 1.0, 0.0], [None, None, Some(0.0), None, None, None]),
        ];
        for (name, at, values) in corners {
            g.node_set(name, |q| (0..3).all(|k| near(q[k], at[k])));
            g.bc(name, BoundaryCondition::Displacement { target: set(name), values });
        }
        for (name, x) in [("left", 0.0), ("right", 1.0)] {
            g.face_set(name, |q| near(q[0], x));
            g.load(name, Load::Pressure { set: name.into(), magnitude: 100.0 });
        }
        g
    };
    let check = |r: &StaticResult, what: &str| {
        assert!((largest(&r.stress) - 100.0).abs() < 1e-3, "{what}: {}", largest(&r.stress));
        assert!(!r.warnings.iter().any(|w| w.contains("loads and reactions differ")), "{what}: {:?}", r.warnings);
    };
    for kind in [ElementKind::Hex8, ElementKind::Hex20, ElementKind::Tet4, ElementKind::Tet10] {
        check(&solve(&pressed(kind, Procedure::Static {})), &format!("{kind:?}"));
    }
    let small = NonlinearStatic { nonlinear_geometry: false, ..NonlinearStatic::default() };
    let g = pressed(ElementKind::Hex8, Procedure::NonlinearStatic(small));
    check(&solve_nonlinear(&g.model, None, &Limits::default()).unwrap(), "nonlinear step");
}

/// A cantilever pushed and let go again within one step, clamped at its nodes and held at a reference point: at
/// its end neither loads nor reactions are left but rounding, which is no imbalance beside what the support
/// carried on the way.
#[test]
fn a_load_taken_off_again_leaves_no_imbalance() {
    for at_a_point in [false, true] {
        let mut g = grid([10, 1, 1], ElementKind::Hex8, |q| [100.0 * q[0], 10.0 * q[1], 10.0 * q[2]]);
        let load_path = Some(vec![[0.0, 0.0], [0.5, 1.0], [1.0, 0.0]]);
        let step = NonlinearStatic { load_path, initial_increment: 0.25, max_increment: 0.25, ..NonlinearStatic::default() };
        g.define(iso(210_000.0, 0.3), None, full(), Procedure::NonlinearStatic(step));
        if at_a_point {
            g.couple_faces("Root", [0.0, 5.0, 5.0], CouplingKind::Kinematic, &[1, 2, 3, 4, 5, 6], |q| near(q[0], 0.0));
            g.bc("root", BoundaryCondition::Fixed { target: Target::ReferencePoint("Root".into()) });
        } else {
            g.fixed("root", |q| near(q[0], 0.0));
        }
        g.face_set("tip", |q| near(q[0], 1.0));
        g.load("down", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.0, -1000.0], distribution: Distribution::default() });
        let r = solve_nonlinear(&g.model, None, &Limits::default()).unwrap();
        assert!(
            largest(&[r.applied_total]) < 1e-9 && largest(&[r.reaction_total]) < 1e-2,
            "applied {:?}, reactions {:?}",
            r.applied_total,
            r.reaction_total
        );
        assert!(!r.warnings.iter().any(|w| w.contains("loads and reactions differ")), "{at_a_point}: {:?}", r.warnings);
    }
}

/// Loads that cancel do not hide a step that is out of balance: a cantilever pushed down at its
/// tip and up as hard half way along it, taken in one increment with tolerances so loose that it stops
/// before equilibrium, is reported, its imbalance far above rounding.
#[test]
fn an_imbalance_under_loads_that_cancel_is_reported() {
    let mut g = grid([10, 1, 1], ElementKind::Hex8, |q| [100.0 * q[0], 10.0 * q[1], 10.0 * q[2]]);
    let tolerances = Tolerances { force: 0.3, displacement: 0.9, energy: 0.9 };
    let step = NonlinearStatic { initial_increment: 1.0, tolerances, ..NonlinearStatic::default() };
    g.define(iso(210_000.0, 0.3), None, full(), Procedure::NonlinearStatic(step));
    g.fixed("root", |q| near(q[0], 0.0));
    g.face_set("tip", |q| near(q[0], 1.0));
    g.node_set("middle", |q| near(q[0], 0.5) && near(q[1], 0.0) && near(q[2], 0.0));
    for (name, set, z) in [("down", "tip", -20_000.0), ("up", "middle", 20_000.0)] {
        g.load(name, Load::Force { target: Target::Set(set.into()), vector: [0.0, 0.0, z], distribution: Distribution::default() });
    }
    let r = solve_nonlinear(&g.model, None, &Limits::default()).unwrap();
    let left = (0..3).map(|k| (r.applied_total[k] + r.reaction_total[k]).abs()).fold(0.0, f64::max);
    assert!(largest(&[r.applied_total]) < 1e-6 && left > 0.1, "applied {:?}, reactions {:?}", r.applied_total, r.reaction_total);
    assert!(r.warnings.iter().any(|w| w.contains("loads and reactions differ")), "{left}: {:?}", r.warnings);
}
