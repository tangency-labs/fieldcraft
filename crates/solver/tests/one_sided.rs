//! One-sided supports (#1849) against closed-form solutions: the patch test on every solid
//! element, a sprung bar pushed on, pulled off and moved across a gap, a column pressed off its
//! centre inside and outside the kern of its base, a beam on three rests by statics, a tube in a
//! rigid bore, and what refuses them. Run with `--nocapture` to see the errors.

mod common;

use std::f64::consts::FRAC_PI_2;

use common::*;
use fieldcraft_model::{BoundaryCondition, Direction, ElementKind, Load, NonlinearStatic, Procedure, Set, Spring, Step, Symmetry, Target};
use fieldcraft_solver::contact::Status;
use fieldcraft_solver::{FrequencyOptions, Limits, StaticResult, solve_frequency, solve_nonlinear, solve_nonlinear_from, solve_static};

const KINDS: [(ElementKind, &str); 5] = [
    (ElementKind::Hex8, "hex8"),
    (ElementKind::Hex20, "hex20"),
    (ElementKind::Tet4, "tet4"),
    (ElementKind::Tet10, "tet10"),
    (ElementKind::Wedge6, "wedge6"),
];

fn nonlinear(geometry: bool) -> Procedure {
    Procedure::NonlinearStatic(NonlinearStatic { nonlinear_geometry: geometry, initial_increment: 0.5, ..NonlinearStatic::default() })
}

fn solve(g: &Grid) -> StaticResult {
    solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap()
}

fn stop(name: &str, blocked: Option<[f64; 3]>, gap: f64) -> BoundaryCondition {
    BoundaryCondition::OneSided { target: Target::Set(name.into()), blocked, gap }
}

fn boxed(size: [f64; 3]) -> impl Fn([f64; 3]) -> [f64; 3] {
    move |q| [size[0] * q[0], size[1] * q[1], size[2] * q[2]]
}

/// The mean, over a set's nodes, of a displacement component.
fn mean(g: &Grid, r: &StaticResult, k: usize, f: impl Fn([f64; 3]) -> bool) -> f64 {
    let nodes = g.nodes_where(f);
    nodes.iter().map(|l| r.displacement[r.nodes.binary_search(l).unwrap()][k]).sum::<f64>() / nodes.len() as f64
}

/// A block pressed evenly onto a one-sided base: every element carries the uniform stress, every
/// node of the base is closed and none pulls, whatever the element, with a direction and with the
/// faces' own normal, in small and in large displacements. A quadratic face carries an even
/// pressure with no force or a pull at its corners, which a node-by-node stop would let go.
#[test]
fn an_even_pressure_keeps_every_node_closed() {
    let (young, p) = (1000.0, 2.0);
    for (kind, name) in KINDS {
        for (blocked, geometry) in [(Some([0.0, 0.0, -3.0]), false), (None, false), (None, true)] {
            let mut g = grid([2, 2, 2], kind, |q| {
                let b = 6.4 * q[0] * (1.0 - q[0]) * q[1] * (1.0 - q[1]) * q[2] * (1.0 - q[2]);
                [2.0 * q[0] + 0.3 * b, 1.5 * q[1] - 0.2 * b, q[2] + 0.2 * b]
            });
            g.define(iso(young, 0.3), None, full(), nonlinear(geometry));
            g.symmetry("x0", Symmetry::X, |q| near(q[0], 0.0));
            g.symmetry("y0", Symmetry::Y, |q| near(q[1], 0.0));
            g.face_set("base", |q| near(q[2], 0.0));
            g.bc("base", stop("base", blocked, 0.0));
            g.face_set("top", |q| near(q[2], 1.0));
            g.load("p", Load::Traction { set: "top".into(), vector: [0.0, 0.0, -p] });
            let r = solve(&g);
            let c = &r.contacts[0];
            assert!(c.status.iter().all(|s| *s == Status::Closed), "{name}: {:?}", c.status);
            // Nominal pressure, and the total force on the base.
            let uneven = c.pressure.iter().map(|q| (q - p).abs()).fold(0.0, f64::max) / p;
            let total = (r.reaction_total[2] - p * 3.0).abs() / (p * 3.0);
            let szz: Vec<f64> = r.elements.iter().flat_map(|e| e.nodal.iter().map(|s| s[2])).collect();
            let spread = szz.iter().map(|s| (s - szz[0]).abs()).fold(0.0, f64::max) / p;
            let sunk = mean(&g, &r, 2, |q| near(q[2], 0.0)).abs();
            eprintln!(
                "{name} (normal {}, geometry {geometry}): pressure {uneven:.1e}, force {total:.1e}, stress {spread:.1e}, base {sunk:.1e}",
                blocked.is_none()
            );
            let tol = if geometry { 1e-5 } else { 1e-6 };
            assert!(uneven < tol && total < tol && spread < tol && sunk < 1e-7, "{name}");
            assert!(!r.warnings.iter().any(|w| w.contains("augmentations")), "{:?}", r.warnings);
        }
    }
}

/// The bar of the issue: 100 × 20 × 20, E = 210000, ν = 0, one end against the stop at x = 0, the
/// other on springs of 100 in total, pushed or pulled with 1000 at the sprung end. Pulled, it
/// lifts off by 1000/100 = 10 with no reaction. Pushed, it is a spring EA/L beside the others:
/// u = −1000/(EA/L + 100), reaction EA/L |u| (999.88). With a gap g ahead of the stop it moves
/// g first: reaction (1000 − 100 g) (EA/L)/(EA/L + 100).
#[test]
fn a_sprung_bar_is_held_one_way() {
    let (young, k, f) = (210_000.0, 100.0, 1000.0);
    let axial = young * 400.0 / 100.0;
    for (kind, name) in KINDS {
        for (load, gap, end, reaction) in [
            (f, 0.0, 10.0, 0.0),
            (-f, 0.0, -f / (axial + k), f * axial / (axial + k)),
            (-f, 0.5, -0.5 - (f - 0.5 * k) / (axial + k), (f - 0.5 * k) * axial / (axial + k)),
        ] {
            let mut g = grid([5, 2, 2], kind, boxed([100.0, 20.0, 20.0]));
            g.define(iso(young, 0.0), None, full(), nonlinear(false));
            g.symmetry("y0", Symmetry::Y, |q| near(q[1], 0.0));
            g.symmetry("z0", Symmetry::Z, |q| near(q[2], 0.0));
            g.face_set("root", |q| near(q[0], 0.0));
            g.bc("root", stop("root", Some([-1.0, 0.0, 0.0]), gap));
            g.face_set("tip", |q| near(q[0], 1.0));
            let tips = g.nodes_where(|q| near(q[0], 1.0)).len() as f64;
            let spring = Spring::Spring { first: Target::Set("tip".into()), second: None, direction: Direction::Dof(1), stiffness: k / tips };
            g.model.add_spring("ks", spring).unwrap();
            g.load("f", Load::Traction { set: "tip".into(), vector: [load / 400.0, 0.0, 0.0] });
            let r = solve(&g);
            let u = mean(&g, &r, 0, |q| near(q[0], 1.0));
            let held: f64 = g.nodes_where(|q| near(q[0], 0.0)).iter().map(|l| r.reaction[r.nodes.binary_search(l).unwrap()][0]).sum();
            eprintln!("{name}, load {load}, gap {gap}: tip {u:.6} ({end:.6}), reaction {held:.4} ({reaction:.4}), closed {}", r.contacts[0].closed());
            // The springs sit at the nodes, not as an even traction: a local effect, small in the end's mean.
            assert!((u - end).abs() < 1e-4 * end.abs().max(1e-3) + 1e-5, "{name}: {u} vs {end}");
            assert!((held - reaction).abs() < 1e-4 * f, "{name}: {held} vs {reaction}");
            assert_eq!(r.contacts[0].closed() == 0, reaction == 0.0, "{name}");
        }
    }
}

/// A column of base b × a and height h with ν = 0, pressed by N at an eccentricity e (as a linear
/// traction on its top). Its sections stay plane, so within the kern, e ≤ b/6, the base stays
/// closed with the linear pressure N/A (1 + 12 e x/b²), exact in quadratic elements. Beyond it
/// the far side lifts, and the pressure left still balances the force and its moment.
#[test]
fn a_column_lifts_outside_the_kern_of_its_base() {
    let (b, a, h, n) = (3.0, 1.0, 6.0, 30.0);
    for (kind, name) in [(ElementKind::Hex20, "hex20"), (ElementKind::Tet10, "tet10"), (ElementKind::Hex8, "hex8")] {
        for e in [0.9, 1.6, 2.2].map(|k| k * b / 6.0) {
            let mut g = grid([6, 1, 6], kind, |q| [b * (q[0] - 0.5), a * q[1], h * q[2]]);
            g.define(iso(1.0e4, 0.0), None, full(), nonlinear(false));
            g.symmetry("y0", Symmetry::Y, |q| near(q[1], 0.0));
            // Held sideways at one line of the base's middle.
            g.node_set("mid", |q| near(q[0], 0.5) && near(q[2], 0.0));
            g.bc("mid", BoundaryCondition::Displacement { target: Target::Set("mid".into()), values: [Some(0.0), None, None, None, None, None] });
            g.face_set("base", |q| near(q[2], 0.0));
            g.bc("base", stop("base", None, 0.0));
            // The linear traction by strips: each column of top faces carries its mean, so the
            // eccentricity is that of the strips' resultant.
            let mut moment = 0.0;
            for i in 0..6 {
                let (x0, x1) = (i as f64 / 6.0, (i + 1) as f64 / 6.0);
                let x = b * (0.5 * (x0 + x1) - 0.5);
                let t = n / (a * b) * (1.0 + 12.0 * e * x / (b * b));
                moment += t * a * b / 6.0 * x;
                let s = format!("top{i}");
                g.face_set(&s, move |q| near(q[2], 1.0) && q[0] > x0 - 1e-9 && q[0] < x1 + 1e-9);
                g.load(&s, Load::Traction { set: s.clone(), vector: [0.0, 0.0, -t] });
            }
            let r = solve(&g);
            let c = &r.contacts[0];
            let (mut force, mut turning, mut pull) = (0.0, 0.0, 0.0f64);
            for (l, f) in r.nodes.iter().zip(&r.reaction) {
                let x = g.model.node(*l).unwrap().xyz;
                force += f[2];
                turning += f[2] * x[0];
            }
            for q in &c.multiplier {
                pull = pull.min(*q);
            }
            eprintln!(
                "{name} e/b {:.3}: force {force:.6} ({n}), moment {turning:.6} ({moment:.6}), closed {} of {}",
                e / b,
                c.closed(),
                c.nodes.len()
            );
            assert!((force - n).abs() < 1e-6 * n && (turning - moment).abs() < 1e-6 * n * b, "{name}");
            assert!(pull >= 0.0, "{name}: a stop never pulls ({pull})");
            assert_eq!(c.closed() == c.nodes.len(), e < b / 6.0, "{name} e/b {}: {} of {}", e / b, c.closed(), c.nodes.len());
        }
    }
}

/// A beam 20 long on three rests (lines of nodes) at 0, 10 and 20, loaded downwards at 5: its far
/// end lifts, and the two rests that stay closed share the load as statics says, half each.
/// Held both ways, the far rest would pull (−3/32 of the load by the three-moment equation).
#[test]
fn the_far_end_of_a_beam_on_three_rests_lifts() {
    let p = 8.0;
    let mut g = grid([20, 1, 2], ElementKind::Hex20, boxed([20.0, 1.0, 1.0]));
    g.define(iso(1.0e5, 0.3), None, full(), nonlinear(false));
    g.node_set("one", |q| near(q[0], 0.0) && near(q[2], 0.0));
    g.bc("one", BoundaryCondition::Displacement { target: Target::Set("one".into()), values: [Some(0.0), None, None, None, None, None] });
    g.symmetry("y0", Symmetry::Y, |q| near(q[1], 0.0));
    g.node_set("rests", |q| (near(q[0], 0.0) || near(q[0], 0.5) || near(q[0], 1.0)) && near(q[2], 0.0));
    g.bc("rests", stop("rests", Some([0.0, 0.0, -1.0]), 0.0));
    g.face_set("load", |q| near(q[2], 1.0) && q[0] > 0.2 - 1e-9 && q[0] < 0.3 + 1e-9);
    g.load("p", Load::Traction { set: "load".into(), vector: [0.0, 0.0, -p / 2.0] });
    let r = solve(&g);
    let at = |x: f64| -> f64 {
        g.nodes_where(|q| near(q[0], x) && near(q[2], 0.0)).iter().map(|l| r.reaction[r.nodes.binary_search(l).unwrap()][2]).sum()
    };
    let up = mean(&g, &r, 2, |q| near(q[0], 1.0) && near(q[2], 0.0));
    eprintln!("rests {:.6} {:.6} {:.6}, far end {up:.4e}", at(0.0), at(0.5), at(1.0));
    assert!((at(0.0) - 0.5 * p).abs() < 1e-6 * p && (at(0.5) - 0.5 * p).abs() < 1e-6 * p && at(1.0) == 0.0);
    assert!(up > 1e-4);
}

/// A tube under internal pressure in a rigid bore: blocked along the normals of its curved outside,
/// it is the tube whose outside is held radially, which a frictionless support gives.
#[test]
fn a_tube_presses_evenly_on_a_rigid_bore() {
    for (kind, name) in [(ElementKind::Hex8, "hex8"), (ElementKind::Hex20, "hex20"), (ElementKind::Tet10, "tet10")] {
        let build = |bc: &dyn Fn() -> BoundaryCondition| {
            let mut g = grid([3, 8, 1], kind, |q| {
                let (r, th) = (1.0 + q[0], FRAC_PI_2 * q[1]);
                [r * th.cos(), r * th.sin(), 0.25 * q[2]]
            });
            g.define(iso(1000.0, 0.3), None, full(), nonlinear(false));
            g.symmetry("y0", Symmetry::Y, |q| near(q[1], 0.0));
            g.symmetry("x0", Symmetry::X, |q| near(q[1], 1.0));
            g.node_set("ends", |q| near(q[2], 0.0) || near(q[2], 1.0));
            g.bc("ends", BoundaryCondition::Symmetry { target: Target::Set("ends".into()), plane: Symmetry::Z });
            g.face_set("out", |q| near(q[0], 1.0));
            g.bc("out", bc());
            g.face_set("bore", |q| near(q[0], 0.0));
            g.load("p", Load::Pressure { set: "bore".into(), magnitude: 10.0 });
            g
        };
        let one = solve(&build(&|| stop("out", None, 0.0)));
        let both = solve(&build(&|| BoundaryCondition::Frictionless { target: Target::Set("out".into()) }));
        let c = &one.contacts[0];
        // Lamé, u = A (r − b²/r) in plane strain: σr = 2G A (1/(1 − 2ν) + b²/r²), −p at the bore.
        let (b2, m) = (4.0, 1.0 / (1.0 - 2.0 * 0.3));
        let want = 10.0 * (m + 1.0) / (m + b2);
        let largest = both.displacement.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
        let apart = one.displacement.iter().flatten().zip(both.displacement.iter().flatten()).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
        let (lo, hi) = c.pressure.iter().fold((f64::INFINITY, 0.0f64), |(l, h), p| (l.min(*p), h.max(*p)));
        eprintln!(
            "{name}: against held both ways {:.1e}, pressure {lo:.4}..{hi:.4} ({want:.4}), closed {} of {}",
            apart / largest,
            c.closed(),
            c.nodes.len()
        );
        assert_eq!(c.closed(), c.nodes.len(), "{name}");
        assert!(apart < 0.02 * largest && (lo - want).abs() < 0.03 * want && (hi - want).abs() < 0.03 * want, "{name}");
    }
}

/// A second step that continues the first keeps the support's state: pressed in one step and pulled
/// in the next, the block lifts off and leaves no reaction. A second step without the support is
/// refused, since its force would be left hanging.
#[test]
fn a_following_step_lifts_the_block_again() {
    let build = |second: &[&str]| {
        let mut g = grid([2, 2, 2], ElementKind::Hex20, |q| q);
        g.define(iso(1000.0, 0.3), None, full(), nonlinear(false));
        g.symmetry("x0", Symmetry::X, |q| near(q[0], 0.0));
        g.symmetry("y0", Symmetry::Y, |q| near(q[1], 0.0));
        g.face_set("base", |q| near(q[2], 0.0));
        g.bc("base", stop("base", Some([0.0, 0.0, -1.0]), 0.0));
        g.node_set("top", |q| near(q[2], 1.0));
        let moved = |z: f64| BoundaryCondition::Displacement { target: Target::Set("top".into()), values: [None, None, Some(z), None, None, None] };
        g.bc("down", moved(-0.01));
        g.model.add_boundary_condition("up", moved(0.02)).unwrap();
        let continued =
            NonlinearStatic { continues_from: Some("Step".into()), nonlinear_geometry: false, initial_increment: 0.5, ..NonlinearStatic::default() };
        g.model.add_step(Step::new("Next", Procedure::NonlinearStatic(continued)), None).unwrap();
        // A new step starts with the previous one's boundary conditions.
        for name in ["x0", "y0", "base", "down", "up"] {
            g.model.set_boundary_condition_active("Next", name, second.contains(&name)).unwrap();
        }
        g
    };
    let g = build(&["x0", "y0", "base", "up"]);
    let first = solve(&g);
    assert!((first.reaction_total[2]).abs() < 1e-6 && first.contacts[0].closed() == first.contacts[0].nodes.len());
    let next = solve_nonlinear_from(&g.model, Some("Next"), &Limits::default(), Some(&first)).unwrap();
    let base = mean(&g, &next, 2, |q| near(q[2], 0.0));
    eprintln!("lifted: base {base:.9}, force {:?}", next.contacts[0].force);
    assert!((base - 0.02).abs() < 1e-8 && next.contacts[0].closed() == 0 && next.contacts[0].force == [0.0; 3]);
    let g = build(&["x0", "y0", "up"]);
    let e = solve_nonlinear_from(&g.model, Some("Next"), &Limits::default(), Some(&solve(&g))).unwrap_err().to_string();
    assert!(e.contains("one-sided supports") && e.contains("`base`"), "{e}");
}

/// What a one-sided support refuses, each with the reason: linear steps, faces meeting at an edge
/// without a direction, nodes on no face without one, arc-length control.
#[test]
fn what_one_sided_supports_refuse() {
    let build = |procedure: Procedure, blocked: Option<[f64; 3]>| {
        let mut g = grid([2, 2, 2], ElementKind::Hex8, |q| q);
        g.define(iso(1000.0, 0.3), Some(1.0), full(), procedure);
        g.face_set("base", |q| near(q[2], 0.0));
        g.bc("base", stop("base", blocked, 0.0));
        g.face_set("top", |q| near(q[2], 1.0));
        g.load("p", Load::Pressure { set: "top".into(), magnitude: 1.0 });
        g
    };
    let e = solve_static(&build(Procedure::Static {}, None).model, Some("Step"), &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("one-sided support") && e.contains("nonlinear_static"), "{e}");
    let modes = Procedure::Frequency { modes: 2, min_hz: None, max_hz: None };
    let e = solve_frequency(&build(modes, None).model, Some("Step"), &FrequencyOptions::default(), &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("one-sided support") && e.contains("nonlinear_static"), "{e}");
    let refused = |g: &Grid| solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap_err().to_string();
    let mut g = build(nonlinear(false), None);
    g.face_set("both", |q| near(q[2], 0.0) || near(q[0], 0.0));
    g.bc("both", stop("both", None, 0.0));
    let e = refused(&g);
    assert!(e.contains("two directions") && e.contains("blocked"), "{e}");
    let mut g = build(nonlinear(false), None);
    g.model.add_set("line", Set { nodes: g.nodes_where(|q| near(q[0], 1.0) && near(q[2], 0.0)), ..Set::default() }).unwrap();
    g.bc("line", stop("line", None, 0.0));
    let e = refused(&g);
    assert!(e.contains("blocked"), "{e}");
    for bad in
        [stop("base", Some([0.0; 3]), 0.0), stop("base", Some([f64::NAN, 0.0, 0.0]), 0.0), stop("base", None, -1.0), stop("base", None, f64::NAN)]
    {
        assert!(g.model.add_boundary_condition("bad", bad).is_err());
    }
}
