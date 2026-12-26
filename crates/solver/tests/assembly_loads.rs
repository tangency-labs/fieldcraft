//! Hydrostatic, bearing and remote loads against statics: what a support reacts.

mod common;

use common::*;
use fieldcraft_model::{ElementKind, Load, Procedure};
use fieldcraft_solver::{Limits, StaticResult, solve_static};

fn solve(g: &Grid) -> StaticResult {
    solve_static(&g.model, Some("Step"), &Limits::default()).unwrap()
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// Σ R and Σ (x − about) × R over every node's reaction.
fn reactions(g: &Grid, r: &StaticResult, about: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let (mut total, mut moment) = ([0.0; 3], [0.0; 3]);
    for (label, reaction) in r.nodes.iter().zip(&r.reaction) {
        let x = g.model.node(*label).unwrap().xyz;
        let arm = cross([x[0] - about[0], x[1] - about[1], x[2] - about[2]], *reaction);
        total = [0, 1, 2].map(|k| total[k] + reaction[k]);
        moment = [0, 1, 2].map(|k| moment[k] + arm[k]);
    }
    (total, moment)
}

/// A cantilever 8 × 1 × 1 clamped at x = 0, with a remote load at x_r = (10, 0.5, 0.5) on its end
/// face x = 8. F = (0, 0, −1) and M = (0.5, 0, 0): the clamp reacts −F = (0, 0, 1) and, about
/// its centre x_s = (0, 0.5, 0.5), −(M + (x_r − x_s) × F) = −((0.5, 0, 0) + (10, 0, 0) × (0, 0, −1))
/// = −((0.5, 0, 0) + (0, 10, 0)) = (−0.5, −10, 0). A pure moment M = (0, 0, 2) applies no net
/// force, and the clamp reacts (0, 0, −2).
#[test]
fn a_remote_load_is_carried_to_the_support() {
    let cases = [([0.0, 0.0, -1.0], [0.5, 0.0, 0.0], [0.0, 0.0, 1.0], [-0.5, -10.0, 0.0]), ([0.0; 3], [0.0, 0.0, 2.0], [0.0; 3], [0.0, 0.0, -2.0])];
    for (force, moment, reaction, reaction_moment) in cases {
        let mut g = grid([8, 1, 1], ElementKind::Hex8, |q| [8.0 * q[0], q[1], q[2]]);
        g.define(iso(1000.0, 0.3), None, full(), Procedure::Static { inertia_relief: false });
        g.fixed("clamp", |q| near(q[0], 0.0));
        g.face_set("end", |q| near(q[0], 1.0));
        g.load("remote", Load::RemoteLoad { set: "end".into(), point: [10.0, 0.5, 0.5], force, moment });
        let r = solve(&g);
        let (total, about) = reactions(&g, &r, [0.0, 0.5, 0.5]);
        eprintln!("remote load {force:?} {moment:?}: reaction {total:?}, moment {about:?}");
        assert!((0..3).all(|k| (r.applied_total[k] - force[k]).abs() < 1e-12), "{:?}", r.applied_total);
        assert!((0..3).all(|k| (total[k] - reaction[k]).abs() < 1e-9 && (r.reaction_total[k] - reaction[k]).abs() < 1e-9), "{total:?}");
        assert!((0..3).all(|k| (about[k] - reaction_moment[k]).abs() < 1e-8), "{about:?}");
    }
}

/// Water (ρ = 1000, g = 9.81) up to the top of a wall 2 wide (y) and 3 deep (z), the face x = 0
/// of a block clamped at x = 0.5: the load is ½ ρ g b H² = 0.5 × 1000 × 9.81 × 2 × 9 = 88 290
/// along +x, and the clamp reacts −88 290.
#[test]
fn hydrostatic_pressure_is_reacted_by_the_support() {
    let mut g = grid([1, 2, 3], ElementKind::Hex8, |q| [0.5 * q[0], 2.0 * q[1], 3.0 * q[2]]);
    g.define(iso(1000.0, 0.3), None, full(), Procedure::Static { inertia_relief: false });
    g.fixed("back", |q| near(q[0], 1.0));
    g.face_set("wall", |q| near(q[0], 0.0));
    g.load("water", Load::HydrostaticPressure { set: "wall".into(), density: 1000.0, level: 3.0, gravity: Some(9.81), up: Some([0.0, 0.0, 1.0]) });
    let r = solve(&g);
    assert!((r.applied_total[0] - 88_290.0).abs() < 1e-9 * 88_290.0, "{:?}", r.applied_total);
    assert!((r.reaction_total[0] + 88_290.0).abs() < 1e-9 * 88_290.0, "{:?}", r.reaction_total);
    assert!(r.reaction_total[1].abs() < 1e-9 * 88_290.0 && r.reaction_total[2].abs() < 1e-9 * 88_290.0, "{:?}", r.reaction_total);
}

/// A ring (bore radius 1, outer radius 2, 16 segments, 1 long) held on its outer face, with a
/// bearing load F = (0, 500, 0) about the z axis in its bore: the hold reacts −F = (0, −500, 0).
#[test]
fn a_bearing_load_is_reacted_by_the_support() {
    let mut g = grid([1, 16, 1], ElementKind::Hex8, |q| {
        let t = 2.0 * std::f64::consts::PI * q[1];
        [(1.0 + q[0]) * libm::cos(t), (1.0 + q[0]) * libm::sin(t), q[2]]
    });
    g.define(iso(1000.0, 0.3), None, full(), Procedure::Static { inertia_relief: false });
    g.fixed("outside", |q| near(q[0], 1.0));
    g.face_set("bore", |q| near(q[0], 0.0));
    g.load("pin", Load::BearingLoad { set: "bore".into(), origin: [0.0; 3], axis: [0.0, 0.0, 1.0], force: [0.0, 500.0, 0.0] });
    let r = solve(&g);
    assert!((r.applied_total[1] - 500.0).abs() < 1e-9 && r.applied_total[0].abs() < 1e-9 && r.applied_total[2].abs() < 1e-9, "{:?}", r.applied_total);
    assert!((r.reaction_total[1] + 500.0).abs() < 1e-8 && r.reaction_total[0].abs() < 1e-8, "{:?}", r.reaction_total);
}
