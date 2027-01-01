//! Geometrically exact beams in nonlinear static steps against closed forms: the cantilever rolled
//! into a circle by an end moment, the elastica under an end force, a round bar wound into a helix
//! by an oblique end moment, a shallow arch's snap-through by arc length; the independence of the
//! load path; section forces under a distributed load; released ends against supports that turn and the von Mises
//! truss; and what these steps refuse.
//!
//! Every expected value is a closed form or a quadrature of one; nothing comes from another program.

use std::f64::consts::PI;

use fieldcraft_model::*;
use fieldcraft_solver::nonlinear::CriticalKind;
use fieldcraft_solver::{Error, Limits, StaticResult, solve_nonlinear};

const FREE: Option<f64> = None;
const HELD: Option<f64> = Some(0.0);
const YOUNG: f64 = 1.2e6;
const KINDS: [ElementKind; 2] = [ElementKind::Beam2, ElementKind::Beam3];

/// A line of beams; nodes 1.. along it in order.
struct Bar {
    model: Model,
    last: u32,
}

impl Bar {
    fn new(n: u32, kind: ElementKind, section: SectionKind, poisson: f64, step: NonlinearStatic, map: impl Fn(f64) -> [f64; 3]) -> Bar {
        let mut model = Model::default();
        let elastic = Elastic::Isotropic { young: YOUNG, poisson };
        model.add_material("Mat", Material { elastic: Some(elastic), density: Some(1.0), ..Material::default() }).unwrap();
        model.add_step(Step::new("Step", Procedure::NonlinearStatic(step)), None).unwrap();
        let per = if kind == ElementKind::Beam3 { 2 } else { 1 };
        let last = n * per + 1;
        for i in 0..last {
            model.set_node(i + 1, map(f64::from(i) / f64::from(last - 1))).unwrap();
        }
        for e in 0..n {
            let a = e * per + 1;
            let nodes = if per == 2 { vec![a, a + 2, a + 1] } else { vec![a, a + 1] };
            model.set_element(e + 1, kind, nodes).unwrap();
        }
        model.add_set("all", Set { elements: (1..=n).collect(), ..Set::default() }).unwrap();
        model
            .add_section(
                "beam",
                Section { set: "all".into(), material: "Mat".into(), kind: section, formulation: Formulation::default(), reference_point: None },
            )
            .unwrap();
        Bar { model, last }
    }

    fn hold(&mut self, name: &str, nodes: Vec<u32>, values: [Option<f64>; 6]) {
        self.model.add_set(name, Set { nodes, ..Set::default() }).unwrap();
        self.model.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values }).unwrap();
        self.model.set_boundary_condition_active("Step", name, true).unwrap();
    }

    fn load(&mut self, name: &str, load: Load) {
        self.model.add_load(name, load).unwrap();
        self.model.set_load_active("Step", name, true).unwrap();
    }

    fn at_node(&mut self, name: &str, node: u32, vector: [f64; 3], moment: bool) {
        self.model.add_set(name, Set { nodes: vec![node], ..Set::default() }).unwrap();
        let (target, distribution) = (Target::Set(name.into()), Distribution::Total);
        self.load(name, if moment { Load::Moment { target, vector, distribution } } else { Load::Force { target, vector, distribution } });
    }

    fn solve(&self) -> StaticResult {
        solve_nonlinear(&self.model, None, &Limits::default()).unwrap()
    }
}

/// b = 1 along y and h = 0.1 along z, for beams along X: bending about Y is about the thin side.
fn strip() -> SectionKind {
    SectionKind::Beam { profile: BeamProfile::Rectangle { width: 1.0, height: 0.1 }, orientation: [0.0, 1.0, 0.0] }
}

const STRIP_INERTIA: f64 = 1e-3 / 12.0;

fn displacement(r: &StaticResult, label: u32) -> [f64; 3] {
    r.displacement[r.nodes.binary_search(&label).unwrap()]
}

fn close(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)
}

/// The end moment 2πEI/L closes the bar into a circle: u = −L, w = 0. With constant curvature in
/// each element and chords of one length, the polygon closes whatever the number of elements.
#[test]
fn an_end_moment_rolls_a_bar_into_a_circle() {
    let length = 12.0;
    let moment = 2.0 * PI * YOUNG * STRIP_INERTIA / length;
    for kind in KINDS {
        let mut bar = Bar::new(6, kind, strip(), 0.0, NonlinearStatic::default(), |s| [length * s, 0.0, 0.0]);
        bar.hold("root", vec![1], [HELD; 6]);
        bar.at_node("tip", bar.last, [0.0, -moment, 0.0], true);
        let r = bar.solve();
        let u = displacement(&r, bar.last);
        assert!(close(u, [-length, 0.0, 0.0]) < 1e-5 * length, "{kind:?}: {u:?}");
        // The moment is the same in every section, however far it has turned.
        assert_eq!(r.beams.len(), 6);
        for end in r.beams.iter().flat_map(|b| b.forces.ends) {
            assert!((end[4].abs() - moment).abs() < 1e-5 * moment, "{kind:?}: {end:?} against {moment}");
        }
    }
}

/// The tip of an inextensible, shear-rigid cantilever under a transverse dead end force
/// α = P L²/(EI), by shooting on EI θ″ = −P cos θ (K. Mattiasson, IJNME 17:145–153, 1981).
fn elastica(alpha: f64) -> [f64; 2] {
    let shoot = |start: f64| {
        let steps = 4000;
        let h = 1.0 / f64::from(steps);
        let rate = |y: [f64; 4]| [y[1], -alpha * y[0].cos(), y[0].cos(), y[0].sin()];
        let mut y = [0.0, start, 0.0, 0.0];
        for _ in 0..steps {
            let ahead = |k: [f64; 4], c: f64| std::array::from_fn(|i| y[i] + c * h * k[i]);
            let k1 = rate(y);
            let k2 = rate(ahead(k1, 0.5));
            let k3 = rate(ahead(k2, 0.5));
            let k4 = rate(ahead(k3, 1.0));
            y = std::array::from_fn(|i| y[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]));
        }
        y
    };
    let (mut low, mut high) = (0.0, alpha);
    for _ in 0..60 {
        let mid = 0.5 * (low + high);
        if shoot(mid)[1] > 0.0 { high = mid } else { low = mid }
    }
    let y = shoot(0.5 * (low + high));
    [y[2] - 1.0, y[3]]
}

#[test]
fn an_end_force_bends_a_bar_into_the_elastica() {
    let [u, w] = elastica(4.0);
    for (kind, n, tolerance) in [(ElementKind::Beam2, 32, 3e-4), (ElementKind::Beam3, 8, 1e-4)] {
        let mut bar = Bar::new(n, kind, strip(), 0.0, NonlinearStatic::default(), |s| [10.0 * s, 0.0, 0.0]);
        bar.hold("root", vec![1], [HELD; 6]);
        bar.at_node("tip", bar.last, [0.0, 0.0, 4.0 * YOUNG * STRIP_INERTIA / 100.0], false);
        let r = bar.solve();
        let tip = displacement(&r, bar.last).map(|v| v / 10.0);
        eprintln!("{kind:?}: {tip:?} against {u:.5}, {w:.5}");
        assert!(close(tip, [u, 0.0, w]) < tolerance, "{kind:?}: {tip:?} against {u}, {w}");
        // Quadratic near the solution: one correction gains at least four digits, more than a
        // linear rate would. The one after it may already be at round-off and gain less.
        let last = r.nonlinear.as_ref().unwrap().increments.last().unwrap();
        let force: Vec<f64> = last.iterations.iter().map(|i| i.force).collect();
        assert!(force.windows(2).any(|w| w[1] < 1e-4 * w[0]), "{kind:?}: {force:?}");
    }
}

/// A round bar under a dead end moment M oblique to it. The moment is M in every section, and with
/// equal bending stiffnesses the spatial curvature is M/(EI) plus a twist about the tangent, so
/// t′ = M/(EI) × t whatever G J: the axis is a helix about M, and its tip
/// x(L) = (t₀·m) m L + sin(ωL)/ω (t₀ − (t₀·m) m) + (1 − cos ωL)/ω m × t₀, ω = |M|/(EI), m = M/|M|.
#[test]
fn an_oblique_end_moment_winds_a_round_bar_into_a_helix() {
    let (length, radius) = (10.0, 0.1f64);
    let inertia = PI * radius.powi(4) / 4.0;
    let omega = 1.5 * PI / length;
    let m = [0.6, 0.0, 0.8];
    let (sin, cos) = (omega * length).sin_cos();
    // t₀ = (1, 0, 0): t₀·m = 0.6 and m × t₀ = (0, 0.8, 0).
    let exact: [f64; 3] = std::array::from_fn(|k| {
        let t0 = [1.0, 0.0, 0.0][k];
        let across = [0.0, 0.8, 0.0][k];
        0.6 * m[k] * length + sin / omega * (t0 - 0.6 * m[k]) + (1.0 - cos) / omega * across
    });
    let section = || SectionKind::Beam { profile: BeamProfile::Circle { radius }, orientation: [0.0, 0.0, 1.0] };
    let error = |kind, n| {
        let step = NonlinearStatic { initial_increment: 0.05, max_increment: 0.05, max_iterations: 25, ..NonlinearStatic::default() };
        let mut bar = Bar::new(n, kind, section(), 0.3, step, |s| [length * s, 0.0, 0.0]);
        bar.hold("root", vec![1], [HELD; 6]);
        bar.at_node("tip", bar.last, m.map(|c| c * omega * YOUNG * inertia), true);
        let u = displacement(&bar.solve(), bar.last);
        let e = close([u[0] + length, u[1], u[2]], exact) / length;
        eprintln!("{kind:?} {n}: {e:.2e}");
        e
    };
    let (coarse, fine) = (error(ElementKind::Beam2, 8), error(ElementKind::Beam2, 16));
    assert!(fine < 3e-3 && coarse / fine > 3.5, "second order: {coarse} → {fine}");
    let (coarse, fine) = (error(ElementKind::Beam3, 4), error(ElementKind::Beam3, 8));
    assert!(fine < 2e-5 && coarse / fine > 10.0, "fourth order: {coarse} → {fine}");
}

/// The bend of K.-J. Bathe, S. Bolourchi, *Large displacement analysis of three-dimensional beam
/// structures*, IJNME 14:961–986, 1979: 45° of a circle of radius 100, 1 × 1, under an out-of-plane
/// end force. Bending, twist and shear in space: the end state is the same by few or many
/// increments, and the two elements agree.
#[test]
fn a_curved_bar_reaches_the_same_state_by_any_increments() {
    let run = |kind, n, increment: f64| {
        let step = NonlinearStatic {
            initial_increment: increment,
            max_increment: increment,
            tolerances: Tolerances { force: 1e-9, displacement: 1e-9, ..Tolerances::default() },
            ..NonlinearStatic::default()
        };
        let section = SectionKind::Beam { profile: BeamProfile::Rectangle { width: 1.0, height: 1.0 }, orientation: [0.0, 0.0, 1.0] };
        let mut bar = Bar::new(n, kind, section, 0.0, step, |s| [100.0 * (0.25 * PI * s).sin(), 100.0 * (1.0 - (0.25 * PI * s).cos()), 0.0]);
        bar.hold("root", vec![1], [HELD; 6]);
        // 600 at E = 10⁷ there.
        bar.at_node("tip", bar.last, [0.0, 0.0, 600.0 * YOUNG / 1e7], false);
        displacement(&bar.solve(), bar.last)
    };
    let ends = KINDS.map(|kind| {
        let n = if kind == ElementKind::Beam2 { 16 } else { 4 };
        let (few, many) = (run(kind, n, 0.25), run(kind, n, 0.05));
        assert!(close(few, many) < 1e-6, "{kind:?}: {few:?} {many:?}");
        many
    });
    eprintln!("{ends:?}");
    assert!(ends[0][2] > 50.0 && close(ends[0], ends[1]) < 0.1, "{ends:?}");
}

/// The shallow sinusoidal arch of `nonlinear_shells.rs` and `arc_length.rs` on pins:
/// q₀ = EI k⁴ [c + (a − c)(2ac − c²)/(4r²)] (Timoshenko & Gere 1961, §7.6), limit points at
/// c = a ∓ r √((a²/r² − 4)/3).
#[test]
fn a_shallow_arch_of_beams_snaps_through() {
    let (span, n) = (100.0, 20u32);
    let r = 1.0 / 12f64.sqrt();
    let a = 3.5 * r;
    let k = PI / span;
    let load = |c: f64| YOUNG / 12.0 * k.powi(4) * (c + (a - c) * (2.0 * a * c - c * c) / (4.0 * r * r));
    let d = r * ((a * a / (r * r) - 4.0) / 3.0).sqrt();
    let reference = load(a - d);
    let arc = ArcLength {
        displacement_limit: Some(DisplacementLimit { node: n + 1, direction: 3, displacement: -2.2 * a }),
        max_load_factor: 10.0,
        ..ArcLength::default()
    };
    let step = NonlinearStatic { arc_length: Some(arc), initial_increment: 0.1, max_increments: 200, ..NonlinearStatic::default() };
    let section = SectionKind::Beam { profile: BeamProfile::Rectangle { width: 1.0, height: 1.0 }, orientation: [0.0, 1.0, 0.0] };
    let mut bar = Bar::new(n, ElementKind::Beam3, section, 0.0, step, |s| [span * s, 0.0, a * (PI * s).sin()]);
    // In its plane, and free to turn in it only.
    bar.hold("pins", vec![1, bar.last], [HELD, HELD, HELD, HELD, FREE, HELD]);
    bar.hold("plane", (2..bar.last).collect(), [FREE, HELD, FREE, HELD, FREE, HELD]);
    let spacing = span / f64::from(bar.last - 1);
    for i in 2..bar.last {
        let s = f64::from(i - 1) / f64::from(bar.last - 1);
        // Simpson's weights of a quadratic element: 4/3 at the middle nodes, 2/3 at the shared ends.
        let weight = if i % 2 == 0 { 4.0 / 3.0 } else { 2.0 / 3.0 };
        bar.at_node(&format!("q{i}"), i, [0.0, 0.0, -reference * (PI * s).sin() * spacing * weight], false);
    }
    let result = bar.solve();
    let h = result.nonlinear.as_ref().unwrap();
    let at = result.nodes.binary_search(&(n + 1)).unwrap();
    let worst = h.frames.iter().map(|f| (f.load_factor * reference - load(-f.displacement[at][2])).abs() / reference).fold(0.0f64, f64::max);
    eprintln!("{} increments, worst path error {worst:.4}, {:?}", h.increments.len(), h.critical_points);
    assert!(worst < 0.02, "{worst}");
    let [peak, valley] = h.critical_points.as_slice() else { panic!("{:?}", h.critical_points) };
    assert_eq!((peak.kind, valley.kind), (CriticalKind::Limit, CriticalKind::Limit));
    assert!((peak.load_factor - 1.0).abs() < 0.02 && (valley.load_factor - load(a + d) / reference).abs() < 0.02, "{peak:?} {valley:?}");
}

/// Under a small body force the section forces at the ends are the linear beam's: no shear or
/// moment at the free end, q L and q L²/2 at the root, not the nodal shares of the load.
#[test]
fn section_forces_leave_out_the_distributed_load() {
    let q = 1e-4;
    for kind in KINDS {
        let mut bar = Bar::new(4, kind, strip(), 0.0, NonlinearStatic::default(), |s| [10.0 * s, 0.0, 0.0]);
        bar.hold("root", vec![1], [HELD; 6]);
        bar.load("weight", Load::BodyForce { set: "all".into(), vector: [0.0, 0.0, -q / 0.1] });
        let r = bar.solve();
        let (root, tip) = (r.beams[0].forces.ends[0], r.beams[3].forces.ends[1]);
        assert!((root[2].abs() - 10.0 * q).abs() < 1e-4 * 10.0 * q, "{kind:?}: {root:?}");
        assert!((root[4].abs() - 50.0 * q).abs() < 1e-3 * 50.0 * q, "{kind:?}: {root:?}");
        assert!(tip[2].abs() < 1e-3 * 10.0 * q && tip[4].abs() < 1e-3 * 50.0 * q, "{kind:?}: {tip:?}");
    }
}

/// A bar on a pin and a roller, its supports free to turn, or held against it with the bar's own ends pinned to them.
fn supported(n: u32, pinned: bool) -> Bar {
    let mut bar = Bar::new(n, ElementKind::Beam2, strip(), 0.3, NonlinearStatic::default(), |s| [10.0 * s, 0.0, 0.0]);
    let turn = if pinned { HELD } else { FREE };
    bar.hold("pin", vec![1], [HELD, HELD, HELD, HELD, turn, HELD]);
    bar.hold("roller", vec![bar.last], [FREE, HELD, HELD, HELD, turn, HELD]);
    if pinned {
        bar.model.set_beam_releases(1, BeamReleases([BeamReleases::PINNED, [false; 6]])).unwrap();
        bar.model.set_beam_releases(n, BeamReleases([[false; 6], BeamReleases::PINNED])).unwrap();
    }
    bar
}

/// Ends pinned to supports that do not turn are supports that turn: the same large deflection under a force, and no
/// moment at the pins. EI = 100 and L = 10, so that the linear slope at the ends, P L²/(16 EI), is 0.75.
#[test]
fn a_pinned_end_is_a_support_that_turns() {
    let force = 12.0;
    let run = |pinned| {
        let mut bar = supported(10, pinned);
        bar.at_node("middle", 6, [0.0, 0.0, -force], false);
        bar.solve()
    };
    let (own, want) = (run(true), run(false));
    for node in 1..=11 {
        let (a, b) = (displacement(&own, node), displacement(&want, node));
        assert!(close(a, b) < 1e-5 * 10.0, "node {node}: {a:?} against {b:?}");
    }
    assert!(displacement(&own, 6)[2] < -1.0, "a large deflection: {:?}", displacement(&own, 6));
    for end in [own.beams[0].forces.ends[0], own.beams[9].forces.ends[1]] {
        assert!(end[4].abs() < 1e-5 * force * 10.0 && end[5].abs() < 1e-5 * force * 10.0, "{end:?}");
    }
}

/// The same under a load along the bar, which also bends the elements between their nodes; the supports carry all of it.
#[test]
fn a_load_along_a_pinned_bar_turns_its_ends() {
    let q = 1.8;
    let run = |pinned| {
        let mut bar = supported(20, pinned);
        bar.load("weight", Load::BodyForce { set: "all".into(), vector: [0.0, 0.0, -q / 0.1] });
        bar.solve()
    };
    let (own, want) = (run(true), run(false));
    for node in 1..=21 {
        let (a, b) = (displacement(&own, node), displacement(&want, node));
        assert!(close(a, b) < 2e-3 * 10.0, "node {node}: {a:?} against {b:?}");
    }
    let carried: f64 = own.reaction.iter().map(|r| r[2]).sum();
    assert!((carried - 10.0 * q).abs() < 1e-5 * 10.0 * q, "{carried}");
    let end = own.beams[0].forces.ends[0];
    assert!(end[4].abs() < 1e-4 * q * 100.0, "{end:?}");
}

/// Two bars pinned at both ends (the von Mises truss): at the apex every beam is released, so the node's own rotation is
/// nothing's. Equilibrium on the deformed shape, P = 2 EA (l₀ − l)/l₀ · h/l with h the height left and l the length. It
/// snaps through at the largest P, 457.3 at h = 0.576: the load stays below it.
#[test]
fn a_toggle_of_pinned_bars_follows_its_closed_form() {
    let (half, rise, force) = (10.0, 1.0, 400.0);
    let section = SectionKind::Beam { profile: BeamProfile::Rectangle { width: 1.0, height: 1.0 }, orientation: [0.0, 1.0, 0.0] };
    let map = |s: f64| [2.0 * half * s, 0.0, rise * (1.0 - (2.0 * s - 1.0).abs())];
    let mut bar = Bar::new(2, ElementKind::Beam2, section, 0.3, NonlinearStatic::default(), map);
    for e in [1, 2] {
        bar.model.set_beam_releases(e, BeamReleases([BeamReleases::PINNED; 2])).unwrap();
    }
    bar.hold("feet", vec![1, 3], [HELD; 6]);
    bar.hold("plane", vec![2], [FREE, HELD, FREE, FREE, FREE, FREE]);
    bar.at_node("apex", 2, [0.0, 0.0, -force], false);
    let r = bar.solve();
    let height = rise + displacement(&r, 2)[2];
    let (before, now) = (half.hypot(rise), half.hypot(height));
    let want = 2.0 * YOUNG * (before - now) / before * height / now;
    assert!(height < 0.95 * rise && (want - force).abs() < 1e-4 * force, "{want} at a height of {height}");
    // A moment there has nothing to carry it.
    bar.at_node("twist", 2, [0.0, 1.0, 0.0], true);
    let e = solve_nonlinear(&bar.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("carries a moment"), "{e}");
}

/// The same two bars followed by arc length through the snap, past it and up the other side: P(h) on every increment, down
/// from its limit to the opposite one. On the way down the apex has a negative stiffness, which is not a free joint.
#[test]
fn a_toggle_of_pinned_bars_snaps_through() {
    let (half, rise, force) = (10.0_f64, 1.0, 400.0);
    let carried = |h: f64| {
        let (before, now) = (half.hypot(rise), half.hypot(h));
        2.0 * YOUNG * (before - now) / before * h / now
    };
    let arc = ArcLength {
        displacement_limit: Some(DisplacementLimit { node: 2, direction: 3, displacement: -2.1 * rise }),
        max_load_factor: 10.0,
        ..ArcLength::default()
    };
    let step = NonlinearStatic { arc_length: Some(arc), initial_increment: 0.1, max_increments: 200, ..NonlinearStatic::default() };
    let section = SectionKind::Beam { profile: BeamProfile::Rectangle { width: 1.0, height: 1.0 }, orientation: [0.0, 1.0, 0.0] };
    let mut bar = Bar::new(2, ElementKind::Beam2, section, 0.3, step, |s| [2.0 * half * s, 0.0, rise * (1.0 - (2.0 * s - 1.0).abs())]);
    for e in [1, 2] {
        bar.model.set_beam_releases(e, BeamReleases([BeamReleases::PINNED; 2])).unwrap();
    }
    bar.hold("feet", vec![1, 3], [HELD; 6]);
    bar.hold("plane", vec![2], [HELD, HELD, FREE, FREE, FREE, FREE]);
    bar.at_node("apex", 2, [0.0, 0.0, -force], false);
    let result = bar.solve();
    let h = result.nonlinear.as_ref().unwrap();
    let at = result.nodes.binary_search(&2).unwrap();
    let height = |f: &[[f64; 3]]| rise + f[at][2];
    let worst = h.frames.iter().map(|f| (f.load_factor * force - carried(height(&f.displacement))).abs()).fold(0.0f64, f64::max);
    assert!(worst < 1e-3 * force, "{worst}");
    assert!(h.frames.iter().any(|f| height(&f.displacement).abs() < 0.5), "it passes through the middle");
    assert!(height(&result.displacement) < -rise, "{}", height(&result.displacement));
    let limit = (1..1000).map(|i| carried(f64::from(i) / 1000.0)).fold(0.0, f64::max) / force;
    let [peak, valley] = h.critical_points.as_slice() else { panic!("{:?}", h.critical_points) };
    assert_eq!((peak.kind, valley.kind), (CriticalKind::Limit, CriticalKind::Limit));
    assert!((peak.load_factor - limit).abs() < 0.02 && (valley.load_factor + limit).abs() < 0.02, "{peak:?} {valley:?} {limit}");
}

/// A slender tie of one element, pinned at both ends, drawn to fifty times 12 EI/L² (12 here): it stretches by N L/(EA)
/// and stays straight. A dashpot on the turning of its free joint, which no beam resists, does nothing in a static step,
/// and the step says so.
#[test]
fn a_slender_pinned_tie_carries_any_tension() {
    let force = 600.0;
    let mut bar = Bar::new(1, ElementKind::Beam2, strip(), 0.3, NonlinearStatic::default(), |s| [10.0 * s, 0.0, 0.0]);
    bar.model.set_beam_releases(1, BeamReleases([BeamReleases::PINNED; 2])).unwrap();
    bar.hold("root", vec![1], [HELD; 6]);
    bar.hold("line", vec![2], [FREE, HELD, HELD, FREE, FREE, FREE]);
    bar.at_node("pull", 2, [force, 0.0, 0.0], false);
    let without = bar.solve();
    let want = force * 10.0 / (YOUNG * 0.1);
    assert!(close(displacement(&without, 2), [want, 0.0, 0.0]) < 1e-6 * want, "{:?}", displacement(&without, 2));
    for end in without.beams[0].forces.ends {
        assert!((end[0] - force).abs() < 1e-6 * force && end[1..].iter().all(|v| v.abs() < 1e-6 * force), "{end:?}");
    }
    let dashpot = Spring::Dashpot { first: Target::Set("line".into()), second: None, direction: Direction::Dof(5), coefficient: 1e5 };
    bar.model.add_spring("damper", dashpot).unwrap();
    let with = bar.solve();
    assert_eq!(with.displacement, without.displacement);
    assert!(with.warnings.iter().any(|w| w.contains("dashpots `damper`") && w.contains("ignores them")), "{:?}", with.warnings);
}

#[test]
fn beam_results_do_not_depend_on_the_thread_count() {
    let run = |threads| {
        fieldcraft_parallel::with_threads(threads, || {
            let mut bar = Bar::new(40, ElementKind::Beam2, strip(), 0.3, NonlinearStatic::default(), |s| [10.0 * s, s, 0.0]);
            bar.hold("root", vec![1], [HELD; 6]);
            bar.at_node("tip", bar.last, [0.1, 0.5, 2.0], false);
            bar.solve()
        })
    };
    let one = run(1);
    for threads in [2, 7] {
        assert_eq!(run(threads), one, "{threads} threads");
    }
}

#[test]
fn unsupported_beam_steps_are_refused_by_name() {
    let bar = |step: NonlinearStatic, section: SectionKind| {
        let mut bar = Bar::new(2, ElementKind::Beam2, section, 0.0, step, |s| [s, 0.0, 0.0]);
        bar.hold("root", vec![1], [HELD; 6]);
        bar.at_node("tip", 3, [0.0, 0.0, 1.0], false);
        bar
    };
    let refusal = |b: &Bar| match solve_nonlinear(&b.model, None, &Limits::default()) {
        Err(Error::NotSupported(m)) => m,
        other => panic!("{other:?}"),
    };
    let small = refusal(&bar(NonlinearStatic { nonlinear_geometry: false, ..NonlinearStatic::default() }, strip()));
    assert!(small.contains("beams without nonlinear geometry"), "{small}");
    let pipe = SectionKind::Beam { profile: BeamProfile::Pipe { radius: 0.1, thickness: 0.01 }, orientation: [0.0, 0.0, 1.0] };
    let mut pressed = bar(NonlinearStatic::default(), pipe);
    pressed.load("p", Load::PipePressure { set: "all".into(), internal: 1.0, external: 0.0 });
    let pressed = refusal(&pressed);
    assert!(pressed.contains("pipe pressures"), "{pressed}");
    let mut plastic = bar(NonlinearStatic::default(), strip());
    let mut material = plastic.model.material("Mat").unwrap().clone();
    material.hyperelastic = Some(Hyperelastic::NeoHookean {});
    plastic.model.replace_material("Mat", material).unwrap();
    let plastic = refusal(&plastic);
    assert!(plastic.contains("plastic or hyperelastic"), "{plastic}");
}
