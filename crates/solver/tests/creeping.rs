//! Creeping flow ([`fieldcraft_solver::creeping`]) against closed forms (R. B. Bird, R. C. Armstrong,
//! O. Hassager, *Dynamics of Polymeric Liquids*, vol. 1, 2nd ed., Wiley 1987, ch. 4).
//!
//! - **A slit** of half height h, length L and width W under a pressure drop P: for a Newtonian
//!   fluid u = P (h² − y²)/(2μL), Q = P W h³/(3μL) for the half. The velocity is quadratic and the
//!   pressure linear, so the elements have it exactly, at any angle to the axes.
//! - **A pipe** of radius R: the wall's stress is τ = PR/(2L) whatever the fluid, and
//!   Q = πR³/τ³ ∫₀^τ t² γ̇(t) dt (the Weissenberg–Rabinowitsch equation), γ̇(t) the rate at which the
//!   fluid's stress μ(γ̇)γ̇ is t; for a power law Q = πR³/(1/n + 3) (τ/K)^{1/n}.
//! - **A dragged film**: a wall moving at V a height H over another, the rate V/H everywhere.

mod common;

use std::collections::BTreeMap;
use std::f64::consts::PI;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::creeping::{CreepingInput, CreepingResult, GivenVelocity, MAX_BOUNDARIES, Opening, OpeningCondition, solve_creeping_flow};
use fieldcraft_solver::{Error, Limits};

fn melt(m: &mut Model, fluid: Fluid) {
    m.add_material("Melt", Material { density: Some(1000.0), fluid: Some(fluid), ..Material::default() }).unwrap();
}

fn opening(set: &str, condition: OpeningCondition) -> Opening {
    Opening { set: set.into(), condition }
}

/// In at a pressure and out at none.
fn through(pressure: f64) -> CreepingInput {
    CreepingInput {
        material: "Melt".into(),
        temperature: None,
        region: None,
        velocities: Vec::new(),
        openings: vec![opening("in", OpeningCondition::Pressure(pressure)), opening("out", OpeningCondition::Pressure(0.0))],
        symmetry: Vec::new(),
    }
}

fn solve(m: &Model, i: &CreepingInput) -> CreepingResult {
    solve_creeping_flow(m, i, &Limits::default()).unwrap()
}

fn close(got: f64, want: f64, tolerance: f64) {
    assert!((got / want - 1.0).abs() < tolerance, "{got} vs {want}");
}

/// A box with its faces across x and y named, and those across z together with the lower y as
/// symmetry planes.
fn slit(cells: [usize; 3], kind: ElementKind, map: impl Fn([f64; 3]) -> [f64; 3]) -> Grid {
    let mut g = grid(cells, kind, map);
    g.face_set("in", |p| p[0] == 0.0);
    g.face_set("out", |p| p[0] == 1.0);
    g.face_set("low", |p| p[1] == 0.0);
    g.face_set("high", |p| p[1] == 1.0);
    g.face_set("left", |p| p[2] == 0.0);
    g.face_set("right", |p| p[2] == 1.0);
    g
}

/// Turned about two axes.
fn turned([x, y, z]: [f64; 3]) -> [f64; 3] {
    let ((s, c), (t, d)) = (0.7f64.sin_cos(), 0.4f64.sin_cos());
    let (x, y) = (c * x - s * y, s * x + c * y);
    [x, d * y - t * z, t * y + d * z]
}

#[test]
fn a_newtonian_slit_is_exact_at_any_angle() {
    let (length, h, width, mu, drop) = (0.03, 0.002, 0.01, 800.0, 2e5);
    for kind in [ElementKind::Hex20, ElementKind::Tet10] {
        for turn in [false, true] {
            let place = |p: [f64; 3]| {
                let at = [length * p[0], h * p[1], width * p[2]];
                if turn { turned(at) } else { at }
            };
            let mut g = slit([3, 2, 2], kind, place);
            melt(&mut g.model, Fluid::Newtonian { viscosity: mu });
            let sides = ["low", "left", "right"].map(String::from).to_vec();
            let r = solve(&g.model, &CreepingInput { symmetry: sides, ..through(drop) });
            let fastest = drop * h * h / (2.0 * mu * length);
            let ahead = if turn { turned([1.0, 0.0, 0.0]) } else { [1.0, 0.0, 0.0] };
            for ((n, u), p) in r.nodes.iter().zip(&r.velocity).zip(&r.pressure) {
                let at = g.param[n];
                let want = fastest * (1.0 - at[1] * at[1]);
                for c in 0..3 {
                    assert!((u[c] - want * ahead[c]).abs() < 1e-6 * fastest, "{kind:?} {turn} node {n}: {u:?} vs {want}");
                }
                assert!((p - drop * (1.0 - at[0])).abs() < 1e-6 * drop, "{kind:?} {turn} node {n}: {p}");
            }
            let q = drop * width * h.powi(3) / (3.0 * mu * length);
            close(r.openings[0].flow_rate, q, 1e-6);
            close(r.openings[1].flow_rate, -q, 1e-6);
            // The pressure's work is the heat made.
            close(r.dissipation, drop * q, 1e-6);
            close(r.volume, length * h * width, 1e-9);
            assert!(r.iterations <= 4 && r.warnings.is_empty(), "{} {:?}", r.iterations, r.warnings);
            assert!(r.reynolds.is_some_and(|re| re > 0.0 && re < 1.0), "{:?}", r.reynolds);
            // The same wall, named and given no velocity.
            let velocities = vec![GivenVelocity { set: "high".into(), velocity: [0.0; 3] }];
            let symmetry = ["low", "left", "right"].map(String::from).to_vec();
            let named = solve(&g.model, &CreepingInput { velocities, symmetry, ..through(drop) });
            close(named.reynolds.unwrap(), r.reynolds.unwrap(), 1e-9);
        }
    }
}

const RADIUS: f64 = 0.004;
const LENGTH: f64 = 0.01;

/// An axisymmetric section of a pipe along y, `n` elements across and along.
fn pipe(n: [usize; 2], kind: ElementKind, fluid: Fluid) -> Model {
    let mut m = Model::default();
    let label = |i: usize, j: usize| (1 + i + (2 * n[0] + 1) * j) as u32;
    let (mut place, mut next) = (BTreeMap::new(), 1);
    let mut element = |m: &mut Model, corners: &[[usize; 2]]| {
        let mut at = corners.to_vec();
        for k in 0..corners.len() {
            let (a, b) = (corners[k], corners[(k + 1) % corners.len()]);
            at.push([(a[0] + b[0]) / 2, (a[1] + b[1]) / 2]);
        }
        let nodes: Vec<u32> = at
            .iter()
            .map(|[i, j]| {
                let l = label(*i, *j);
                let xyz = [RADIUS * *i as f64 / (2 * n[0]) as f64, LENGTH * *j as f64 / (2 * n[1]) as f64, 0.0];
                if place.insert(l, xyz).is_none() {
                    m.set_node(l, xyz).unwrap();
                }
                l
            })
            .collect();
        m.set_element(next, kind, nodes).unwrap();
        next += 1;
    };
    for j in 0..n[1] {
        for i in 0..n[0] {
            let [a, b, c, d] = [[2 * i, 2 * j], [2 * i + 2, 2 * j], [2 * i + 2, 2 * j + 2], [2 * i, 2 * j + 2]];
            if kind == ElementKind::Quad8 {
                element(&mut m, &[a, b, c, d]);
            } else {
                element(&mut m, &[a, b, c]);
                element(&mut m, &[a, c, d]);
            }
        }
    }
    for (name, y) in [("in", 0.0), ("out", LENGTH)] {
        let mut edges = Vec::new();
        for (l, e) in m.elements() {
            for (k, edge) in e.kind.edges().iter().enumerate() {
                if edge.iter().all(|a| (place[&e.nodes[*a]][1] - y).abs() < 1e-12) {
                    edges.push(ElementEdge { element: *l, edge: k as u8 + 1 });
                }
            }
        }
        m.add_set(name, Set { edges, ..Set::default() }).unwrap();
    }
    melt(&mut m, fluid);
    m
}

/// The pipe's flow by the Weissenberg–Rabinowitsch equation, on 2000 intervals of Simpson's rule.
fn rabinowitsch(fluid: &Fluid, drop: f64) -> f64 {
    let wall = drop * RADIUS / (2.0 * LENGTH);
    let rate = |t: f64| {
        let (mut low, mut high) = (0.0f64, 1e12f64);
        for _ in 0..200 {
            let middle = 0.5 * (low + high);
            if fluid.viscosity(middle, 0.0) * middle < t { low = middle } else { high = middle }
        }
        0.5 * (low + high)
    };
    let n = 2000;
    let h = wall / n as f64;
    let sum: f64 = (1..=n)
        .map(|i| {
            let t = h * i as f64;
            let weight = if i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            weight * t * t * rate(t)
        })
        .sum();
    PI * RADIUS.powi(3) / wall.powi(3) * sum * h / 3.0
}

fn carreau() -> Fluid {
    Fluid::CarreauYasuda { zero_shear_viscosity: 5000.0, infinite_shear_viscosity: 0.0, time_constant: 0.5, a: 2.0, index: 0.35 }
}

#[test]
fn a_power_law_pipe_has_its_flow() {
    for (index, tolerance) in [(1.0, 1e-6), (0.5, 1e-3), (0.3, 5e-3), (1.4, 1e-3), (3.0, 5e-3), (5.0, 5e-3)] {
        for kind in [ElementKind::Quad8, ElementKind::Tri6] {
            let consistency = 3000.0;
            let m = pipe([4, 2], kind, Fluid::PowerLaw { consistency, index, reference_shear_rate: None });
            let drop = 2e5;
            let r = solve(&m, &through(drop));
            let stress = drop * RADIUS / (2.0 * LENGTH);
            let q = PI * RADIUS.powi(3) / (1.0 / index + 3.0) * (stress / consistency).powf(1.0 / index);
            close(r.openings[0].flow_rate, q, tolerance);
            close(r.openings[0].flow_rate, -r.openings[1].flow_rate, 1e-6);
            close(r.dissipation, drop * r.openings[0].flow_rate, 1e-6);
            assert!(r.iterations < 40, "{index}: {}", r.iterations);
        }
    }
}

#[test]
fn a_carreau_melt_has_its_flow_and_its_pressure() {
    let fluid = carreau();
    let drop = 1e6;
    let q = rabinowitsch(&fluid, drop);
    let m = pipe([6, 2], ElementKind::Quad8, fluid);
    let r = solve(&m, &through(drop));
    close(r.openings[0].flow_rate, q, 1e-3);
    assert!(r.viscosity[0] < r.viscosity[1] && r.viscosity[1] <= 5000.0, "{:?}", r.viscosity);
    // The other way round: the flow given, the pressure found.
    let rated = CreepingInput {
        openings: vec![opening("in", OpeningCondition::FlowRate(q)), opening("out", OpeningCondition::Pressure(1e5))],
        ..through(0.0)
    };
    let r = solve(&m, &rated);
    close(r.openings[0].pressure - 1e5, drop, 1e-3);
    close(r.openings[0].flow_rate, q, 1e-8);
    close(-r.openings[1].flow_rate, q, 1e-6);
}

/// Two pipes that do not touch are two flows: refused together, and solved one at a time.
#[test]
fn a_fluid_in_two_parts_is_refused() {
    let mut m = pipe([3, 2], ElementKind::Quad8, Fluid::Newtonian { viscosity: 800.0 });
    let alone = solve(&m, &through(1e5));
    let first: Vec<u32> = m.elements().keys().copied().collect();
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.5, 0.0], [1.0, 0.5], [0.5, 1.0], [0.0, 0.5]];
    let nodes: Vec<u32> = (9001..9009).collect();
    for (n, [x, y]) in nodes.iter().zip(corners) {
        m.set_node(*n, [RADIUS * (2.0 + x), LENGTH * y, 0.0]).unwrap();
    }
    m.set_element(9001, ElementKind::Quad8, nodes).unwrap();
    let e = solve_creeping_flow(&m, &through(1e5), &Limits::default()).unwrap_err();
    assert!(matches!(&e, Error::Invalid(why) if why.contains("do not touch") && why.contains("9001")), "{e}");
    m.add_set("first", Set { elements: first, ..Set::default() }).unwrap();
    let r = solve(&m, &CreepingInput { region: Some("first".into()), ..through(1e5) });
    assert_eq!(r.openings, alone.openings);
}

/// The film's rate is the same everywhere, so any fluid's velocity is linear, and the heat made is
/// μγ̇² of the volume.
#[test]
fn a_dragged_film_is_linear() {
    let (length, height, width, speed) = (0.02, 0.001, 0.003, 0.05);
    let mut g = slit([2, 2, 1], ElementKind::Hex20, |p| [length * p[0], height * p[1], width * p[2]]);
    let fluid = Fluid::Cross { zero_shear_viscosity: 900.0, time_constant: 0.1, index: 0.4 };
    let viscosity = fluid.viscosity(speed / height, 0.0);
    melt(&mut g.model, fluid);
    let moving = CreepingInput {
        velocities: vec![GivenVelocity { set: "high".into(), velocity: [speed, 0.0, 0.0] }],
        symmetry: vec!["left".into(), "right".into()],
        ..through(0.0)
    };
    let r = solve(&g.model, &moving);
    for (n, u) in r.nodes.iter().zip(&r.velocity) {
        let want = speed * g.param[n][1];
        assert!((u[0] - want).abs() < 1e-7 * speed && u[1].abs() < 1e-7 * speed, "node {n}: {u:?} vs {want}");
    }
    close(r.largest_rate, speed / height, 1e-6);
    close(r.viscosity[0], viscosity, 1e-6);
    close(r.dissipation, viscosity * (speed / height).powi(2) * length * height * width, 1e-6);
    // Both walls count, the moving one too: four times the volume over them is twice the height.
    close(r.reynolds.unwrap(), 1000.0 * speed * 2.0 * height / viscosity, 1e-6);
}

/// The same pressure at both ends moves nothing, however high it is.
#[test]
fn equal_pressures_leave_the_fluid_at_rest() {
    let m = pipe([3, 2], ElementKind::Quad8, Fluid::Newtonian { viscosity: 800.0 });
    let both = CreepingInput { openings: ["in", "out"].map(|set| opening(set, OpeningCondition::Pressure(1e5))).to_vec(), ..through(0.0) };
    let r = solve(&m, &both);
    assert_eq!(r.reynolds, Some(0.0));
    // 1e5 Pa would drive some 0.05 m/s.
    assert!(r.velocity.iter().flatten().all(|u| u.abs() < 1e-12), "{:?}", r.velocity);
    assert!(r.pressure.iter().all(|p| (p / 1e5 - 1.0).abs() < 1e-9), "{:?}", r.pressure);
}

/// Only the difference of two pressures drives the flow: a tiny one under a high pressure at both ends drives what it does
/// alone.
#[test]
fn a_common_pressure_changes_no_flow() {
    let m = pipe([3, 2], ElementKind::Quad8, Fluid::PowerLaw { consistency: 5000.0, index: 0.4, reference_shear_rate: None });
    let run = |high: f64, low: f64| {
        let openings = vec![opening("in", OpeningCondition::Pressure(high)), opening("out", OpeningCondition::Pressure(low))];
        solve(&m, &CreepingInput { openings, ..through(0.0) })
    };
    let (common, high) = (1e8, 1e8 + 1e-5);
    let (alone, under) = (run(high - common, 0.0), run(high, common));
    assert!(alone.openings[0].flow_rate > 0.0);
    close(under.openings[0].flow_rate, alone.openings[0].flow_rate, 1e-9);
    assert_eq!([under.openings[0].pressure, under.openings[1].pressure], [high, common]);
    assert!(under.pressure.iter().all(|p| (p / common - 1.0).abs() < 1e-12), "{:?}", under.pressure);
}

/// What a slow inlet brings in goes out, however high the pressure outside.
#[test]
fn a_slow_inlet_keeps_its_volume_under_a_high_pressure() {
    let m = pipe([3, 2], ElementKind::Quad8, Fluid::Newtonian { viscosity: 800.0 });
    let out = |pressure: f64| {
        let velocities = vec![GivenVelocity { set: "in".into(), velocity: [0.0, 1e-12, 0.0] }];
        let r = solve(&m, &CreepingInput { velocities, openings: vec![opening("out", OpeningCondition::Pressure(pressure))], ..through(0.0) });
        r.openings[0].flow_rate
    };
    assert!(out(0.0) < 0.0);
    close(out(1e8), out(0.0), 1e-9);
}

/// The wall of a bent channel is as large as its arcs, not as their chords.
#[test]
fn the_reynolds_number_counts_the_whole_of_a_curved_wall() {
    let (inner, outer, width, mu) = (0.01, 0.02, 0.01, 800.0);
    // One element round the quarter turn.
    let mut g = slit([1, 2, 1], ElementKind::Hex20, |p| {
        let ((s, c), r) = ((0.5 * PI * p[0]).sin_cos(), inner + (outer - inner) * p[1]);
        [r * s, r * c, width * p[2]]
    });
    melt(&mut g.model, Fluid::Newtonian { viscosity: mu });
    let r = solve(&g.model, &CreepingInput { symmetry: vec!["left".into(), "right".into()], ..through(1e3) });
    let fastest = r.velocity.iter().map(|u| u.iter().map(|x| x * x).sum::<f64>().sqrt()).fold(0.0, f64::max);
    let walls = 0.5 * PI * (inner + outer) * width;
    close(r.reynolds.unwrap(), 1000.0 * fastest * (4.0 * r.volume / walls) / mu, 0.02);
}

/// A prescribed velocity keeps to the axis and to the symmetry planes that it meets; one along them is taken.
#[test]
fn a_velocity_crosses_neither_the_axis_nor_a_symmetry_plane() {
    let inlet = |velocity: [f64; 3]| CreepingInput {
        velocities: vec![GivenVelocity { set: "in".into(), velocity }],
        openings: vec![opening("out", OpeningCondition::Pressure(0.0))],
        ..through(0.0)
    };
    let m = pipe([3, 2], ElementKind::Quad8, Fluid::Newtonian { viscosity: 800.0 });
    let run = |velocity: [f64; 3]| solve_creeping_flow(&m, &inlet(velocity), &Limits::default());
    assert!(matches!(run([0.01, 0.01, 0.0]), Err(Error::Invalid(why)) if why.contains("on the axis")));
    run([0.0, 0.01, 0.0]).unwrap();

    let mut g = slit([2, 2, 2], ElementKind::Hex20, |p| p);
    melt(&mut g.model, Fluid::Newtonian { viscosity: 10.0 });
    let dragged = |velocity: [f64; 3]| {
        let sides = vec!["left".into(), "right".into()];
        let i = CreepingInput { velocities: vec![GivenVelocity { set: "high".into(), velocity }], symmetry: sides, ..through(0.0) };
        solve_creeping_flow(&g.model, &i, &Limits::default())
    };
    assert!(matches!(dragged([0.1, 0.0, 0.1]), Err(Error::Invalid(why)) if why.contains("symmetry plane")));
    dragged([0.1, 0.0, 0.0]).unwrap();
}

/// A lid that drags the fluid round a closed box: no opening, so the pressures are about zero.
#[test]
fn a_closed_box_turns_under_its_lid() {
    let mut g = slit([3, 3, 1], ElementKind::Hex20, |p| [p[0], p[1], 0.3 * p[2]]);
    melt(&mut g.model, Fluid::Newtonian { viscosity: 10.0 });
    let lid = |velocity: [f64; 3]| CreepingInput {
        velocities: vec![GivenVelocity { set: "high".into(), velocity }],
        openings: Vec::new(),
        symmetry: vec!["left".into(), "right".into()],
        ..through(0.0)
    };
    let r = solve(&g.model, &lid([0.1, 0.0, 0.0]));
    assert!(r.warnings.iter().any(|w| w.contains("from their mean")), "{:?}", r.warnings);
    let largest = r.pressure.iter().fold(0.0f64, |m, p| m.max(p.abs()));
    // The flow is the same seen from behind, backwards: p(1 − x) = −p(x).
    for (n, p) in r.nodes.iter().zip(&r.pressure) {
        let [x, y, z] = g.param[n];
        let mirrored = |q: [f64; 3]| q[1] == y && q[2] == z && (q[0] - (1.0 - x)).abs() < 1e-12;
        let other = r.nodes.iter().position(|m| mirrored(g.param[m])).unwrap();
        assert!((p + r.pressure[other]).abs() < 1e-5 * largest, "node {n}");
    }
    assert!(r.dissipation > 0.0 && r.openings.is_empty());
    // A lid that pushes in has nowhere to push the fluid.
    assert!(matches!(solve_creeping_flow(&g.model, &lid([0.0, -0.1, 0.0]), &Limits::default()), Err(Error::Invalid(_))));
}

#[test]
fn what_cannot_flow_is_refused() {
    let mut g = slit([2, 3, 2], ElementKind::Hex20, |p| p);
    g.face_set("middle", |p| p[0] == 0.5);
    g.face_set("corner", |p| p[0] == 1.0 || p[1] == 1.0);
    g.node_set("every", |_| true);
    melt(&mut g.model, Fluid::Newtonian { viscosity: 1.0 });
    g.model.add_material("Dry", Material { density: Some(1.0), ..Material::default() }).unwrap();
    let wlf = Fluid::CrossWlf { d1: 1e12, d2: 373.0, a1: 28.0, a2: 51.6, critical_stress: 3e4, index: 0.3 };
    g.model.add_material("Hot", Material { density: Some(1000.0), fluid: Some(wlf), ..Material::default() }).unwrap();
    let run = |i: &CreepingInput, limits: Limits| solve_creeping_flow(&g.model, i, &limits).map(|r| r.iterations);
    run(&through(1.0), Limits::default()).unwrap();
    run(&CreepingInput { material: "Hot".into(), temperature: Some(500.0), ..through(1.0) }, Limits::default()).unwrap();
    let pressure = |set: &str| opening(set, OpeningCondition::Pressure(1.0));
    let velocity = |set: &str, velocity: [f64; 3]| vec![GivenVelocity { set: set.into(), velocity }];
    let bad = [
        CreepingInput { material: "none".into(), ..through(1.0) },
        CreepingInput { material: "Dry".into(), ..through(1.0) },
        CreepingInput { material: "Hot".into(), ..through(1.0) },
        CreepingInput { temperature: Some(-3.0), ..through(1.0) },
        CreepingInput { region: Some("none".into()), ..through(1.0) },
        CreepingInput { region: Some("every".into()), ..through(1.0) },
        CreepingInput { openings: Vec::new(), ..through(1.0) },
        CreepingInput { openings: vec![pressure("none")], ..through(1.0) },
        CreepingInput { openings: vec![pressure("every")], ..through(1.0) },
        CreepingInput { openings: vec![pressure("middle")], ..through(1.0) },
        CreepingInput { openings: vec![pressure("corner")], ..through(1.0) },
        CreepingInput { openings: vec![pressure("in"), pressure("in")], ..through(1.0) },
        CreepingInput { openings: vec![pressure("in"); MAX_BOUNDARIES + 1], ..through(1.0) },
        CreepingInput { openings: vec![opening("in", OpeningCondition::FlowRate(1.0))], ..through(1.0) },
        CreepingInput { openings: vec![opening("in", OpeningCondition::Pressure(f64::NAN))], ..through(1.0) },
        CreepingInput { velocities: velocity("high", [f64::INFINITY, 0.0, 0.0]), ..through(1.0) },
        CreepingInput { velocities: velocity("in", [1.0, 0.0, 0.0]), ..through(1.0) },
        CreepingInput { symmetry: vec!["out".into()], ..through(1.0) },
    ];
    for i in bad {
        assert!(run(&i, Limits::default()).is_err(), "{i:?}");
    }
    assert!(matches!(run(&through(1.0), Limits { max_dofs: 5, ..Limits::default() }), Err(Error::Limit(_))));
    assert!(matches!(run(&through(1.0), Limits { max_factor_entries: 5, ..Limits::default() }), Err(Error::Limit(_))));
    let linear = slit([2, 2, 1], ElementKind::Hex8, |p| p);
    let mut linear = linear.model;
    melt(&mut linear, Fluid::Newtonian { viscosity: 1.0 });
    assert!(solve_creeping_flow(&linear, &through(1.0), &Limits::default()).is_err());
}
