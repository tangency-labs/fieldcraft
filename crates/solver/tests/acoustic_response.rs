//! The sound of moving walls ([`fieldcraft_solver::acoustic_response`]) against closed forms.
//!
//! - **A tube with a piston** at x = 0 and an end of specific impedance ζ at x = L (A. D. Pierce,
//!   *Acoustics*, 3rd ed., Springer 2019, ch. 3): p = ρcv (e^{−ikx} + R e^{ik(x − 2L)})/(1 − R e^{−2ikL}),
//!   R = (ζ − 1)/(ζ + 1); R = 1 for a rigid end and −1 for an open one.
//! - **A pulsating sphere** of radius a: p(r) = ρcv ika/(1 + ika) (a/r) e^{−ik(r − a)}, the sound
//!   radiated into an unbounded fluid (ch. 4), cut off at r = b by the impedance the wave has
//!   there, ζ = ikb/(1 + ikb).

mod common;

use std::f64::consts::{PI, TAU};

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::acoustic_response::{AcousticResponse, AcousticResponseInput, Lining, MovingWall, solve_acoustic_response};
use fieldcraft_solver::{Error, Limits};
use num_complex::Complex64;

const C: f64 = 343.0;
const RHO: f64 = 1.2;
const V: f64 = 0.01;
/// The tube's length, and the side of its square section.
const L: f64 = 1.0;
const SIDE: f64 = 0.05;

fn input(hz: f64) -> AcousticResponseInput {
    AcousticResponseInput {
        sound_speed: C,
        density: RHO,
        start_hz: hz,
        stop_hz: hz,
        points: 1,
        spacing: Spacing::Linear,
        region: None,
        open: Vec::new(),
        moving: vec![MovingWall { set: "inner".into(), velocity: V }],
        linings: Vec::new(),
        nodes: Vec::new(),
    }
}

fn lined(hz: f64, z: Complex64) -> AcousticResponseInput {
    AcousticResponseInput { linings: vec![Lining { set: "outer".into(), resistance: z.re, reactance: z.im }], ..input(hz) }
}

/// A grid with the faces across its first direction named.
fn named(cells: [usize; 3], kind: ElementKind, map: impl Fn([f64; 3]) -> [f64; 3]) -> Grid {
    let mut g = grid(cells, kind, map);
    g.face_set("inner", |p| p[0] == 0.0);
    g.face_set("outer", |p| p[0] == 1.0);
    g
}

fn tube(kind: ElementKind) -> Grid {
    named([12, 1, 1], kind, |p| [L * p[0], SIDE * p[1], SIDE * p[2]])
}

/// Every node's pressure at each frequency, with the response.
fn solve(g: &Grid, i: &AcousticResponseInput) -> AcousticResponse {
    let nodes = g.model.nodes().keys().copied().collect();
    let r = solve_acoustic_response(&g.model, &AcousticResponseInput { nodes, ..i.clone() }, &Limits::default()).unwrap();
    assert!(r.frames.iter().all(|f| f.pressure.len() == g.model.nodes().len()));
    r
}

/// The largest error over the nodes of the first frame, as a share of the largest `exact`.
fn error(g: &Grid, r: &AcousticResponse, exact: impl Fn([f64; 3]) -> Complex64) -> f64 {
    let (mut worst, mut largest) = (0.0f64, 0.0f64);
    for (node, [re, im]) in g.model.nodes().values().zip(&r.frames[0].pressure) {
        let want = exact(node.xyz);
        let off = (Complex64::new(*re, *im) - want).norm();
        assert!(off.is_finite(), "node at {:?}: {re} {im}", node.xyz);
        worst = worst.max(off);
        largest = largest.max(want.norm());
    }
    worst / largest
}

/// The tube's pressure at x for the reflection R at its end.
fn standing(hz: f64, reflection: Complex64) -> impl Fn([f64; 3]) -> Complex64 {
    let k = TAU * hz / C;
    let turn = |angle: f64| Complex64::new(angle.cos(), angle.sin());
    move |x| RHO * C * V * (turn(-k * x[0]) + reflection * turn(k * (x[0] - 2.0 * L))) / (1.0 - reflection * turn(-2.0 * k * L))
}

fn close(got: f64, want: f64, tolerance: f64) {
    assert!((got / want - 1.0).abs() < tolerance, "{got} vs {want}");
}

#[test]
fn a_tube_with_a_lined_end_has_its_standing_wave() {
    let area = SIDE * SIDE;
    for kind in [ElementKind::Hex20, ElementKind::Tet10] {
        let g = tube(kind);
        for (hz, z) in [(200.0, Complex64::new(1.0, 0.0)), (431.0, Complex64::new(1.7, -0.6)), (300.0, Complex64::new(0.3, 2.0))] {
            let r = solve(&g, &lined(hz, z));
            let exact = standing(hz, (z - 1.0) / (z + 1.0));
            let e = error(&g, &r, &exact);
            assert!(e < 5e-3, "{kind:?} at {hz} Hz: {e}");
            let f = &r.frames[0];
            close(f.power, 0.5 * V * area * exact([0.0; 3]).re, 1e-2);
            // What goes in is taken out, to round-off.
            close(f.absorbed[0], f.power, 1e-9);
            assert!(r.warnings.is_empty(), "{:?}", r.warnings);
        }
    }
}

/// ζ = 1 sends nothing back: |p| = ρcv everywhere, its root mean square 1/√2 of that.
#[test]
fn a_matched_end_leaves_a_travelling_wave() {
    let g = tube(ElementKind::Hex20);
    let f = &solve(&g, &lined(200.0, Complex64::new(1.0, 0.0))).frames[0];
    close(f.peak.1, RHO * C * V, 1e-3);
    close(f.rms, RHO * C * V / 2f64.sqrt(), 1e-3);
    close(f.power, 0.5 * RHO * C * V * V * SIDE * SIDE, 1e-3);
}

#[test]
fn rigid_and_open_ends_take_no_power() {
    let g = tube(ElementKind::Hex20);
    let rigid = solve(&g, &input(120.0));
    let open = solve(&g, &AcousticResponseInput { open: vec!["outer".into()], ..input(120.0) });
    for (r, reflection) in [(&rigid, 1.0), (&open, -1.0)] {
        let e = error(&g, r, standing(120.0, Complex64::new(reflection, 0.0)));
        assert!(e < 1e-3, "{reflection}: {e}");
        assert!(r.frames[0].power.abs() < 1e-12 * RHO * C * V * V, "{}", r.frames[0].power);
        assert!(r.warnings.iter().any(|w| w.contains("no wall absorbs")), "{:?}", r.warnings);
    }
}

/// A patch of the shell between the sphere and r = b: its sides are radial, where the wave does not
/// cross.
#[test]
fn a_pulsating_sphere_radiates_into_the_open() {
    let (a, b, hz) = (0.1, 0.4, 500.0);
    let k = TAU * hz / C;
    let (low, span) = (0.4 * PI, 0.2 * PI);
    let g = named([10, 2, 2], ElementKind::Hex20, |p| {
        let (r, theta, phi) = (a + (b - a) * p[0], low + span * p[1], span * p[2]);
        [r * theta.sin() * phi.cos(), r * theta.sin() * phi.sin(), r * theta.cos()]
    });
    let at = |r: f64| Complex64::new(0.0, k * r) / Complex64::new(1.0, k * r);
    let r = solve(&g, &lined(hz, at(b)));
    let exact = |x: [f64; 3]| {
        let r = x.iter().map(|v| v * v).sum::<f64>().sqrt();
        RHO * C * V * at(a) * (a / r) * Complex64::new((k * (r - a)).cos(), -(k * (r - a)).sin())
    };
    let e = error(&g, &r, exact);
    assert!(e < 5e-3, "{e}");
    close(r.frames[0].absorbed[0], r.frames[0].power, 1e-9);
}

/// Two walls moving into the tube at once are the sum of each alone, and a sweep is its
/// frequencies one by one.
#[test]
fn walls_add_and_frequencies_do_not_mix() {
    let g = tube(ElementKind::Hex8);
    let mut one = lined(100.0, Complex64::new(2.0, 0.0));
    let other = AcousticResponseInput { moving: vec![MovingWall { set: "outer".into(), velocity: -2.0 * V }], ..one.clone() };
    let both = AcousticResponseInput { moving: [one.moving.clone(), other.moving.clone()].concat(), ..one.clone() };
    let [p, q, sum] = [&one, &other, &both].map(|i| solve(&g, i).frames[0].pressure.clone());
    for ((p, q), sum) in p.iter().zip(&q).zip(&sum) {
        for c in 0..2 {
            assert!((p[c] + q[c] - sum[c]).abs() < 1e-9 * RHO * C * V);
        }
    }
    (one.stop_hz, one.points) = (200.0, 3);
    let sweep = solve(&g, &one);
    assert_eq!(sweep.frames.iter().map(|f| f.frequency).collect::<Vec<_>>(), [100.0, 150.0, 200.0]);
    assert_eq!(sweep.frames[0].pressure, p);
    (one.stop_hz, one.points) = (3000.0, 2);
    let coarse = solve(&g, &one);
    assert!(coarse.warnings.iter().any(|w| w.contains("coarse at 3000 Hz")), "{:?}", coarse.warnings);
}

#[test]
fn what_cannot_sound_is_refused() {
    let mut g = tube(ElementKind::Hex8);
    g.face_set("middle", |p| p[0] == 0.5);
    g.node_set("every", |_| true);
    g.node_set("inner_nodes", |p| p[0] == 0.0);
    g.node_set("outer_nodes", |p| p[0] == 1.0);
    let good = lined(100.0, Complex64::new(1.0, 0.0));
    let run = |i: &AcousticResponseInput, limits: Limits| solve_acoustic_response(&g.model, i, &limits).map(|r| r.frames.len());
    assert_eq!(run(&good, Limits::default()).unwrap(), 1);
    // An impedance whose square is no number still absorbs its little.
    let r = solve_acoustic_response(&g.model, &lined(100.0, Complex64::new(1e200, 0.0)), &Limits::default()).unwrap();
    assert!(r.frames[0].absorbed[0] > 0.0, "{:?}", r.frames[0].absorbed);
    let wall = |set: &str, velocity: f64| MovingWall { set: set.into(), velocity };
    let lining = |set: &str, resistance: f64, reactance: f64| Lining { set: set.into(), resistance, reactance };
    let bad = [
        AcousticResponseInput { sound_speed: 0.0, ..good.clone() },
        AcousticResponseInput { density: 0.0, ..good.clone() },
        AcousticResponseInput { density: f64::NAN, ..good.clone() },
        AcousticResponseInput { start_hz: 0.0, ..good.clone() },
        AcousticResponseInput { stop_hz: 50.0, points: 2, ..good.clone() },
        AcousticResponseInput { points: 0, ..good.clone() },
        AcousticResponseInput { moving: Vec::new(), ..good.clone() },
        AcousticResponseInput { moving: vec![wall("inner", f64::INFINITY)], ..good.clone() },
        AcousticResponseInput { moving: vec![wall("none", V)], ..good.clone() },
        AcousticResponseInput { moving: vec![wall("every", V)], ..good.clone() },
        AcousticResponseInput { moving: vec![wall("middle", V)], ..good.clone() },
        AcousticResponseInput { moving: vec![wall("inner", V), wall("inner", V)], ..good.clone() },
        AcousticResponseInput { linings: vec![lining("outer", -1.0, 0.0)], ..good.clone() },
        AcousticResponseInput { linings: vec![lining("outer", 0.0, 0.0)], ..good.clone() },
        AcousticResponseInput { linings: vec![lining("outer", f64::NAN, 1.0)], ..good.clone() },
        // Its reciprocal is no number.
        AcousticResponseInput { linings: vec![lining("outer", 1e-310, 0.0)], ..good.clone() },
        AcousticResponseInput { open: vec!["every".into()], ..good.clone() },
        // A face whose nodes are all open would act on no pressure: refused, not dropped.
        AcousticResponseInput { open: vec!["inner_nodes".into()], ..good.clone() },
        AcousticResponseInput { open: vec!["outer_nodes".into()], ..good.clone() },
        AcousticResponseInput { nodes: vec![4_000_000], ..good.clone() },
    ];
    for i in bad {
        assert!(run(&i, Limits::default()).is_err(), "{i:?}");
    }
    assert!(matches!(run(&good, Limits { max_dofs: 5, ..Limits::default() }), Err(Error::Limit(_))));
    // The matrices' pattern is refused while it is built.
    let e = run(&good, Limits { max_factor_entries: 5, ..Limits::default() }).unwrap_err();
    assert!(matches!(&e, Error::Limit(m) if m.contains("node pairs")), "{e}");
    // One frequency keeps two values for the node and one for the lining.
    let one = AcousticResponseInput { nodes: g.model.nodes().keys().copied().take(1).collect(), ..good.clone() };
    let e = run(&one, Limits { max_result_values: 2, ..Limits::default() }).unwrap_err();
    assert!(matches!(&e, Error::Limit(m) if m.contains("keep 3 values")), "{e}");
    assert_eq!(run(&one, Limits { max_result_values: 3, ..Limits::default() }).unwrap(), 1);
}

#[test]
fn tiny_wall_velocities_are_scaled_or_refused() {
    let g = tube(ElementKind::Hex8);
    let at = |velocity: f64| AcousticResponseInput {
        moving: vec![MovingWall { set: "inner".into(), velocity }],
        ..lined(100.0, Complex64::new(1.0, 0.0))
    };
    // Pressures of 1e-100 still have squares and products that are representable: rms, peak and power are positive.
    let r = solve_acoustic_response(&g.model, &at(1e-100), &Limits::default()).unwrap();
    let frame = &r.frames[0];
    assert!(frame.rms > 0.0 && frame.peak.1 > 0.0 && frame.power != 0.0, "rms {} peak {:?} power {}", frame.rms, frame.peak, frame.power);
    // At 1e-172 the power is below what a float holds: refused rather than reported as zero.
    assert!(matches!(solve_acoustic_response(&g.model, &at(1e-172), &Limits::default()), Err(Error::Invalid(_))));
}
