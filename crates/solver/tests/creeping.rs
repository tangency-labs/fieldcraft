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
//! - **A dragged film that heats itself**, its viscosity μ₀e^{−β(T−T₀)} and both walls at T₀. The stress
//!   τ is the same across it, so kT′ + τu is too, and with dT/du = −μ(u − V/2)/k the middle is at
//!   T₀ + ln(1 + Na/8)/β, Na = βμ₀V²/k, and τH = ∫μ du = (2k/βa) ln((a + V/2)/(a − V/2)),
//!   a² = V²/4 + 2k/(βμ₀) (R. Nahme, *Beiträge zur hydrodynamischen Theorie der Lagerreibung*,
//!   Ing.-Arch. 11:191–209, 1940).
//! - **A pipe's wall at another temperature** (L. Graetz, *Über die Wärmeleitungsfähigkeit von
//!   Flüssigkeiten*, Ann. Phys. 261(7):337–357, 1885): far down it the difference falls as
//!   e^{−λ²ζ}, ζ = kx/(ρc u_max R²), λ² = 7.3136 (a Nusselt number of λ²/2 = 3.657).
//! - **A solid wall behind the fluid** passes heat to its outside as a film coefficient of 1/Σ(S/k) does,
//!   S the thicknesses of its layers, and as 2πk/ln(R₂/R₁) per length and kelvin round a pipe.
//! - **The heat's balance**: what the flow carries out is what it makes and what is conducted in.

mod common;

use std::collections::BTreeMap;
use std::f64::consts::PI;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::creeping::{
    ConductingSolid, CreepingInput, CreepingResult, GivenTemperature, GivenVelocity, MAX_BOUNDARIES, Opening, OpeningCondition, solve_creeping_flow,
};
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
        temperatures: Vec::new(),
        solids: Vec::new(),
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
    long_pipe(LENGTH, n, kind, fluid)
}

/// The pipe at any length, its wall a set.
fn long_pipe(length: f64, n: [usize; 2], kind: ElementKind, fluid: Fluid) -> Model {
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
                let xyz = [RADIUS * *i as f64 / (2 * n[0]) as f64, length * *j as f64 / (2 * n[1]) as f64, 0.0];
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
    for (name, axis, at) in [("in", 1, 0.0), ("out", 1, length), ("wall", 0, RADIUS)] {
        let mut edges = Vec::new();
        for (l, e) in m.elements() {
            for (k, edge) in e.kind.edges().iter().enumerate() {
                if edge.iter().all(|a| (place[&e.nodes[*a]][axis] - at).abs() < 1e-12) {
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
    // One warped face, and faces bulged by their mid-side nodes: their mean normals agree.
    for bulge in [|y: f64, z: f64| y * z, |y: f64, z: f64| y * (1.0 - y) + z * (1.0 - z)] {
        let mut g = slit([1, 1, 1], ElementKind::Hex20, |[x, y, z]| [x * (1.0 + 0.2 * bulge(y, z)), y, z]);
        melt(&mut g.model, Fluid::Newtonian { viscosity: 1.0 });
        for i in [through(1.0), CreepingInput { openings: vec![pressure("in")], symmetry: vec!["out".into()], ..through(1.0) }] {
            let e = solve_creeping_flow(&g.model, &i, &Limits::default()).unwrap_err().to_string();
            assert!(e.contains("`out` is not flat"), "{e}");
        }
    }
    let linear = slit([2, 2, 1], ElementKind::Hex8, |p| p);
    let mut linear = linear.model;
    melt(&mut linear, Fluid::Newtonian { viscosity: 1.0 });
    assert!(solve_creeping_flow(&linear, &through(1.0), &Limits::default()).is_err());
}

fn held(set: &str, temperature: f64) -> GivenTemperature {
    GivenTemperature { set: set.into(), temperature, film: None }
}

/// The melt with a density of 1000 kg/m³.
fn warm(m: &mut Model, fluid: Fluid, conductivity: f64, specific_heat: f64) {
    let thermal = Thermal { conductivity: Some(Directional::Isotropic(conductivity)), specific_heat: Some(specific_heat), ..Thermal::default() };
    m.replace_material("Melt", Material { density: Some(1000.0), fluid: Some(fluid), thermal: Some(thermal), ..Material::default() }).unwrap();
}

fn temperature_at(g: &Grid, r: &CreepingResult, y: f64) -> f64 {
    let node = r.nodes.iter().position(|n| g.param[n][0] == 0.0 && g.param[n][2] == 0.0 && (g.param[n][1] - y).abs() < 1e-12).unwrap();
    r.heat.as_ref().unwrap().temperature[node]
}

#[test]
fn a_dragged_film_heats_and_thins_itself() {
    let (length, height, width, speed) = (0.002, 0.001, 0.003, 0.4);
    let (cold, viscosity, conductivity, beta) = (450.0, 1000.0, 0.2, 0.02);
    // Cross-WLF is e^{−β(T − D₂)} for A₂ far above any temperature, and does not thin below a stress
    // as far off.
    let a2 = 1e12;
    let fluid = Fluid::CrossWlf { d1: viscosity, d2: cold, a1: beta * a2, a2, critical_stress: 1e30, index: 0.5 };
    let mut g = slit([1, 8, 1], ElementKind::Hex20, |p| [length * p[0], height * p[1], width * p[2]]);
    melt(&mut g.model, fluid);
    // Hardly any heat capacity: the temperature does not change along the film.
    warm(&mut g.model, fluid, conductivity, 1e-3);
    let i = CreepingInput {
        velocities: vec![GivenVelocity { set: "high".into(), velocity: [speed, 0.0, 0.0] }],
        symmetry: vec!["left".into(), "right".into()],
        temperatures: vec![held("low", cold), held("high", cold)],
        ..through(0.0)
    };
    let r = solve(&g.model, &i);
    let nahme = beta * viscosity * speed * speed / conductivity;
    close(temperature_at(&g, &r, 0.5) - cold, (1.0 + nahme / 8.0).ln() / beta, 1e-2);
    let a = (speed * speed / 4.0 + 2.0 * conductivity / (beta * viscosity)).sqrt();
    let stress = 2.0 * conductivity / (beta * a) * ((a + speed / 2.0) / (a - speed / 2.0)).ln() / height;
    close(r.dissipation, stress * speed * length * width, 1e-2);
    // All of it leaves through the walls, half through each.
    let heat = r.heat.as_ref().unwrap();
    for taken in &heat.taken {
        close(*taken, -0.5 * r.dissipation, 1e-3);
    }
    assert_eq!(heat.open_inflow.as_deref(), Some("in"));
    assert!(r.warnings.iter().any(|w| w.contains("has no temperature")), "{:?}", r.warnings);
    assert!(r.iterations < 40, "{}", r.iterations);
}

/// A film of constant viscosity between a wall at a temperature and one behind a film coefficient h:
/// kT″ = −Φ, which the elements have exactly at their nodes.
#[test]
fn a_film_coefficient_cools_a_dragged_film() {
    let (length, height, width, speed) = (0.002, 0.001, 0.003, 0.1);
    let (low, sink, conductivity, film) = (450.0, 300.0, 0.2, 500.0);
    let fluid = Fluid::Newtonian { viscosity: 800.0 };
    for kind in [ElementKind::Hex20, ElementKind::Tet10] {
        let mut g = slit([1, 4, 1], kind, |p| [length * p[0], height * p[1], width * p[2]]);
        melt(&mut g.model, fluid);
        warm(&mut g.model, fluid, conductivity, 1e-3);
        let i = CreepingInput {
            velocities: vec![GivenVelocity { set: "high".into(), velocity: [speed, 0.0, 0.0] }],
            symmetry: vec!["left".into(), "right".into()],
            temperatures: vec![held("low", low), GivenTemperature { film: Some(film), ..held("high", sink) }],
            ..through(0.0)
        };
        let r = solve(&g.model, &i);
        let made = 800.0 * (speed / height).powi(2);
        let slope = (made * height - film * (low - sink) + film * made * height * height / (2.0 * conductivity)) / (conductivity + film * height);
        let want = |y: f64| low + slope * y - made * y * y / (2.0 * conductivity);
        for y in [0.25, 0.5, 1.0] {
            let got = temperature_at(&g, &r, y);
            assert!((got - want(height * y)).abs() < 1e-2 * (low - sink), "{kind:?} {y}: {got} vs {}", want(height * y));
        }
        let taken = &r.heat.as_ref().unwrap().taken;
        close(taken[1], film * (sink - want(height)) * length * width, 1e-2);
        close(taken[0] + taken[1], -r.dissipation, 1e-5);
    }
}

#[test]
fn a_pipes_heat_decays_as_graetz_says() {
    // u_max R/(k/ρc) = 100, over ζ = 0.3.
    let (peclet, zeta) = (100.0, 0.3);
    let (length, along) = (zeta * peclet * RADIUS, 48);
    let fluid = Fluid::Newtonian { viscosity: 1000.0 };
    let mut m = long_pipe(length, [8, along], ElementKind::Quad8, fluid);
    let drop = 1.0;
    let fastest = drop * RADIUS * RADIUS / (4.0 * 1000.0 * length);
    warm(&mut m, fluid, 1e6 * fastest * RADIUS / peclet, 1000.0);
    // The wall holds the corner it shares with the inlet.
    let i = CreepingInput { temperatures: vec![held("wall", 300.0), held("in", 400.0)], ..through(drop) };
    let r = solve(&m, &i);
    let heat = r.heat.as_ref().unwrap();
    let above = |part: f64| {
        let node = r.nodes.iter().position(|n| {
            let x = m.node(*n).unwrap().xyz;
            x[0] == 0.0 && (x[1] / length - part).abs() < 1e-9
        });
        heat.temperature[node.unwrap()] - 300.0
    };
    let decay = (above(0.625) / above(0.875)).ln() / (0.25 * zeta);
    close(decay, 7.3136, 3e-2);
    // It cools on its way, by what the wall takes.
    let mean = heat.openings[1].unwrap();
    assert!(mean > 300.0 && mean < 320.0, "{mean}");
    assert!(heat.taken[0] < 0.0 && r.warnings.is_empty(), "{:?} {:?}", heat.taken, r.warnings);
}

/// ρc Σ T Q out = the heat made + the heat conducted in, for a melt that thins with its rate and its
/// temperature.
#[test]
fn what_the_flow_carries_out_is_what_it_makes_and_takes_in() {
    let fluid = Fluid::CrossWlf { d1: 5e12, d2: 373.0, a1: 28.0, a2: 51.6, critical_stress: 3e4, index: 0.3 };
    let q = 2e-6;
    let rated = |temperatures: Vec<GivenTemperature>| CreepingInput {
        openings: vec![opening("in", OpeningCondition::FlowRate(q)), opening("out", OpeningCondition::Pressure(0.0))],
        temperatures,
        ..through(0.0)
    };
    let balanced = |r: &CreepingResult, what: &str| {
        let heat = r.heat.as_ref().unwrap();
        let carried: f64 = r.openings.iter().zip(&heat.openings).map(|(o, t)| -2e6 * o.flow_rate * t.unwrap()).sum();
        let given = r.dissipation + heat.taken.iter().sum::<f64>();
        let size = r.dissipation + heat.taken.iter().map(|t| t.abs()).sum::<f64>();
        assert!((carried - given).abs() < 1e-4 * size, "{what}: {carried} vs {given}");
        assert!(r.warnings.iter().all(|w| w.contains("Reynolds")), "{what}: {:?}", r.warnings);
    };
    for kind in [ElementKind::Quad8, ElementKind::Tri6] {
        let mut m = pipe([5, 8], kind, fluid);
        warm(&mut m, fluid, 0.2, 2000.0);
        let r = solve(&m, &rated(vec![held("in", 500.0)]));
        balanced(&r, "insulated");
        // Insulated, the pressure's work heats the melt: P/(ρc) on the mean, but for what is conducted
        // back to the inlet.
        let rise = r.heat.as_ref().unwrap().openings[1].unwrap() - 500.0;
        close(rise, (r.dissipation + r.heat.as_ref().unwrap().taken[0]) / (2e6 * q), 2e-2);
        close(r.dissipation, r.openings[0].pressure * q, 1e-5);

        let cooled = solve(&m, &rated(vec![held("in", 500.0), GivenTemperature { film: Some(500.0), ..held("wall", 430.0) }]));
        balanced(&cooled, "cooled");
        // A colder wall is a stiffer melt.
        assert!(cooled.openings[0].pressure > 1.02 * r.openings[0].pressure, "{:?} {:?}", cooled.openings, r.openings);
    }
    let mut g = slit([4, 3, 1], ElementKind::Tet10, |p| turned([0.02 * p[0], 0.002 * p[1], 0.004 * p[2]]));
    melt(&mut g.model, fluid);
    warm(&mut g.model, fluid, 0.2, 2000.0);
    let i = CreepingInput { symmetry: ["low", "left", "right"].map(String::from).to_vec(), ..rated(vec![held("in", 500.0), held("high", 460.0)]) };
    balanced(&solve(&g.model, &i), "slit");
}

/// A Newtonian viscosity's table is followed, at one temperature and at the flow's own.
#[test]
fn a_viscosity_table_is_followed() {
    let fluid = Fluid::Newtonian { viscosity: 1.0 };
    let mut m = pipe([3, 2], ElementKind::Quad8, fluid);
    warm(&mut m, fluid, 0.2, 2000.0);
    let viscosity = Some(TemperatureTable(vec![[300.0, 900.0], [400.0, 100.0]]));
    let tables = TemperatureDependent { viscosity, ..TemperatureDependent::default() };
    let with = Material { temperature_dependent: Some(tables), ..m.material("Melt").unwrap().clone() };
    m.replace_material("Melt", with).unwrap();
    let flow = |viscosity: f64| PI * RADIUS.powi(4) * 1e4 / (8.0 * viscosity * LENGTH);
    close(solve(&m, &through(1e4)).openings[0].flow_rate, flow(1.0), 1e-6);
    close(solve(&m, &CreepingInput { temperature: Some(350.0), ..through(1e4) }).openings[0].flow_rate, flow(500.0), 1e-6);
    // Held at one temperature all round, and heated by next to nothing.
    let around = |t: f64| CreepingInput { temperatures: vec![held("in", t), held("wall", t)], ..through(1e4) };
    let r = solve(&m, &around(350.0));
    close(r.openings[0].flow_rate, flow(500.0), 1e-3);
    assert!(r.heat.unwrap().table_ranges.is_empty());
    assert_eq!(solve(&m, &around(410.0)).heat.unwrap().table_ranges.len(), 1);
}

/// Nothing moves: a Newtonian fluid keeps its viscosity, and a power law has none there.
#[test]
fn a_fluid_at_rest_reports_its_viscosity() {
    let r = solve(&pipe([3, 2], ElementKind::Quad8, Fluid::Newtonian { viscosity: 800.0 }), &through(0.0));
    assert_eq!((r.viscosity, r.largest_rate, r.dissipation), ([800.0; 2], 0.0, 0.0));
    let thinning = Fluid::PowerLaw { consistency: 1e4, index: 0.4, reference_shear_rate: None };
    let r = solve(&pipe([3, 2], ElementKind::Quad8, thinning), &through(0.0));
    assert_eq!((r.viscosity, r.largest_rate), ([0.0; 2], 0.0));
}

/// One element along the pipe has every corner in an opening: their temperatures are all given, and the
/// heat the flow makes leaves through them.
#[test]
fn a_fluid_whose_every_corner_is_held_is_solved() {
    let fluid = Fluid::CrossWlf { d1: 5e12, d2: 373.0, a1: 28.0, a2: 51.6, critical_stress: 3e4, index: 0.3 };
    let mut m = pipe([3, 1], ElementKind::Quad8, fluid);
    warm(&mut m, fluid, 0.2, 2000.0);
    let r = solve(&m, &CreepingInput { temperatures: vec![held("in", 500.0), held("out", 500.0)], ..through(1e5) });
    let heat = r.heat.as_ref().unwrap();
    assert!(heat.temperature.iter().all(|t| *t == 500.0), "{:?}", heat.temperature);
    assert!(r.openings[0].flow_rate > 0.0 && heat.taken.iter().sum::<f64>() < 0.0 && heat.open_inflow.is_none(), "{heat:?}");
}

#[test]
fn heat_that_cannot_be_found_is_refused() {
    let fluid = Fluid::CrossWlf { d1: 5e12, d2: 373.0, a1: 28.0, a2: 51.6, critical_stress: 3e4, index: 0.3 };
    let mut m = pipe([3, 2], ElementKind::Quad8, fluid);
    let run = |m: &Model, temperatures: Vec<GivenTemperature>| {
        solve_creeping_flow(m, &CreepingInput { temperatures, ..through(1e5) }, &Limits::default()).map(|r| r.iterations)
    };
    // No conductivity and no specific heat.
    assert!(matches!(run(&m, vec![held("in", 500.0)]), Err(Error::Invalid(_))));
    warm(&mut m, fluid, 0.2, 2000.0);
    run(&m, vec![held("in", 500.0)]).unwrap();
    // The heat's matrix keeps to the limit on stores before it is made.
    let i = CreepingInput { temperatures: vec![held("in", 500.0)], ..through(1e5) };
    let e = solve_creeping_flow(&m, &i, &Limits { max_factor_entries: 5, ..Limits::default() }).unwrap_err();
    assert!(matches!(&e, Error::Limit(why) if why.contains("the heat's matrix")), "{e}");
    let film = |film: f64| GivenTemperature { film: Some(film), ..held("wall", 450.0) };
    let bad = [
        vec![held("none", 500.0)],
        vec![held("in", 0.0)],
        vec![held("in", f64::NAN)],
        vec![held("in", 500.0), held("in", 510.0)],
        vec![held("in", 500.0), film(0.0)],
        vec![held("in", 500.0), film(f64::INFINITY)],
        vec![held("in", 500.0); MAX_BOUNDARIES + 1],
        // Below D₂ − A₂ the melt is solid.
        vec![held("in", 500.0), held("wall", 250.0)],
    ];
    for rows in bad {
        assert!(run(&m, rows.clone()).is_err(), "{:?}", rows.first());
    }
    // And so it is where nothing moves it.
    let still = |wall: f64| CreepingInput { temperatures: vec![held("in", 500.0), held("wall", wall)], ..through(0.0) };
    let e = solve_creeping_flow(&m, &still(250.0), &Limits::default()).unwrap_err();
    assert!(matches!(&e, Error::Invalid(why) if why.contains("freezes")), "{e}");
    assert_eq!(solve(&m, &still(450.0)).largest_rate, 0.0);
    let both = CreepingInput { temperature: Some(500.0), temperatures: vec![held("in", 500.0)], ..through(1e5) };
    assert!(matches!(solve_creeping_flow(&m, &both, &Limits::default()), Err(Error::Invalid(_))));
    let latent = PhaseChange { latent_heat: 1e5, solidus: 390.0, liquidus: 400.0 };
    let with = Material { phase_change: Some(latent), ..m.material("Melt").unwrap().clone() };
    m.replace_material("Melt", with).unwrap();
    assert!(matches!(run(&m, vec![held("in", 500.0)]), Err(Error::NotSupported(_))));
}

fn conducts(m: &mut Model, name: &str, conductivity: f64) {
    let thermal = Thermal { conductivity: Some(Directional::Isotropic(conductivity)), ..Thermal::default() };
    m.add_material(name, Material { thermal: Some(thermal), ..Material::default() }).unwrap();
}

/// A set of the elements whose nodes are all where `within` says.
fn part(m: &mut Model, name: &str, within: impl Fn(u32, [f64; 3]) -> bool) {
    let inside = |e: &Element| e.nodes.iter().all(|n| within(*n, m.node(*n).unwrap().xyz));
    let elements: Vec<u32> = m.elements().iter().filter(|(_, e)| inside(e)).map(|(l, _)| *l).collect();
    assert!(!elements.is_empty(), "{name}");
    m.add_set(name, Set { elements, ..Set::default() }).unwrap();
}

fn solid(set: &str, material: &str) -> ConductingSolid {
    ConductingSolid { set: set.into(), material: material.into() }
}

/// The film between a moving wall at a temperature and a wall of two layers, held behind.
#[test]
fn a_layered_wall_cools_a_dragged_film() {
    // Half of the height is fluid, a quarter each layer.
    let (length, height, width, speed) = (0.002, 0.001, 0.003, 0.1);
    let (low, sink, conductivity, layers) = (450.0, 300.0, 0.2, [0.4, 0.1]);
    let fluid = Fluid::Newtonian { viscosity: 800.0 };
    for kind in [ElementKind::Hex20, ElementKind::Tet10] {
        let mut g = slit([1, 8, 1], kind, |p| [length * p[0], 2.0 * height * p[1], width * p[2]]);
        melt(&mut g.model, fluid);
        warm(&mut g.model, fluid, conductivity, 1e-3);
        let param = g.param.clone();
        for (name, [from, to], k) in [("inner", [0.5, 0.75], layers[0]), ("outer", [0.75, 1.0], layers[1])] {
            conducts(&mut g.model, name, k);
            part(&mut g.model, name, |n, _| (from..=to).contains(&param[&n][1]));
        }
        let i = CreepingInput {
            velocities: vec![GivenVelocity { set: "low".into(), velocity: [speed, 0.0, 0.0] }],
            symmetry: vec!["left".into(), "right".into()],
            temperatures: vec![held("low", low), held("high", sink)],
            solids: vec![solid("inner", "inner"), solid("outer", "outer")],
            ..through(0.0)
        };
        let r = solve(&g.model, &i);
        close(r.volume, length * height * width, 1e-9);
        let film = 1.0 / (0.5 * height / layers[0] + 0.5 * height / layers[1]);
        let made = 800.0 * (speed / height).powi(2);
        let slope = (made * height - film * (low - sink) + film * made * height * height / (2.0 * conductivity)) / (conductivity + film * height);
        let want = |y: f64| low + slope * y - made * y * y / (2.0 * conductivity);
        for part in [0.25, 0.5, 1.0] {
            let got = temperature_at(&g, &r, 0.5 * part);
            assert!((got - want(height * part)).abs() < 1e-2 * (low - sink), "{kind:?} {part}: {got} vs {}", want(height * part));
        }
        let heat = r.heat.as_ref().unwrap();
        let through = film * (want(height) - sink);
        close(heat.taken[1], -through * length * width, 1e-2);
        close(heat.taken[0] + heat.taken[1], -r.dissipation, 1e-5);
        // Between the layers, on both of them.
        let between = sink + through * 0.5 * height / layers[1];
        for s in &heat.solids {
            let at = s.nodes.iter().position(|n| (param[n][1] - 0.75).abs() < 1e-12).unwrap();
            assert!((s.temperature[at] - between).abs() < 1e-2 * (low - sink), "{kind:?}: {} vs {between}", s.temperature[at]);
        }
    }
}

/// A bore of half the radius in a steel pipe. Far from its ends all the heat the melt makes leaves
/// through the steel.
#[test]
fn a_pipes_wall_conducts_its_heat_away() {
    let (bore, conductivity, outside) = (0.5 * RADIUS, 2.0, 400.0);
    let steel = |m: &mut Model| {
        conducts(m, "Steel", conductivity);
        part(m, "Tube", |_, x| x[0] > 0.999 * bore);
    };
    let fluid = Fluid::Newtonian { viscosity: 1000.0 };
    for kind in [ElementKind::Quad8, ElementKind::Tri6] {
        let mut m = pipe([12, 2], kind, fluid);
        // Hardly any heat capacity: the temperature does not change along the pipe.
        warm(&mut m, fluid, 0.2, 1e-3);
        steel(&mut m);
        let drop = 1e6;
        let i = CreepingInput { temperatures: vec![held("wall", outside)], solids: vec![solid("Tube", "Steel")], ..through(drop) };
        let r = solve(&m, &i);
        close(r.openings[0].flow_rate, PI * bore.powi(4) * drop / (8.0 * 1000.0 * LENGTH), 1e-3);
        close(r.dissipation, drop * r.openings[0].flow_rate, 1e-5);
        let heat = r.heat.as_ref().unwrap();
        close(heat.taken[0], -r.dissipation, 1e-3);
        let tube = &heat.solids[0];
        // On the bore, half-way along: at the ends the triangles' linear temperatures are one-sided.
        let middle = tube.nodes.iter().position(|n| {
            let [x, y, _] = m.node(*n).unwrap().xyz;
            (x - bore).abs() < 1e-9 && (y - 0.5 * LENGTH).abs() < 1e-9
        });
        let there = tube.temperature[middle.unwrap()];
        close(there - outside, r.dissipation / LENGTH * 2.0f64.ln() / (2.0 * PI * conductivity), 3e-3);
    }

    // With heat carried along: the balance, whatever the solid and its film do.
    let thinning = Fluid::CrossWlf { d1: 5e12, d2: 373.0, a1: 28.0, a2: 51.6, critical_stress: 3e4, index: 0.3 };
    let mut m = pipe([8, 8], ElementKind::Quad8, thinning);
    warm(&mut m, thinning, 0.2, 2000.0);
    steel(&mut m);
    let q = 5e-7;
    // The inlet's set has the tube's end too.
    let i = CreepingInput {
        openings: vec![opening("in", OpeningCondition::FlowRate(q)), opening("out", OpeningCondition::Pressure(0.0))],
        temperatures: vec![held("in", 500.0), GivenTemperature { film: Some(500.0), ..held("wall", 430.0) }],
        solids: vec![solid("Tube", "Steel")],
        ..through(0.0)
    };
    let r = solve(&m, &i);
    let heat = r.heat.as_ref().unwrap();
    let carried: f64 = r.openings.iter().zip(&heat.openings).map(|(o, t)| -2e6 * o.flow_rate * t.unwrap()).sum();
    let given = r.dissipation + heat.taken.iter().sum::<f64>();
    let size = r.dissipation + heat.taken.iter().map(|t| t.abs()).sum::<f64>();
    assert!((carried - given).abs() < 1e-4 * size, "{carried} vs {given}");
    assert!(heat.taken[1] < 0.0 && heat.solids[0].temperature.iter().all(|t| (430.0..=500.1).contains(t)), "{heat:?}");
}

#[test]
fn solids_that_cannot_conduct_the_flows_heat_are_refused() {
    let fluid = Fluid::Newtonian { viscosity: 1000.0 };
    let mut m = pipe([4, 2], ElementKind::Quad8, fluid);
    warm(&mut m, fluid, 0.2, 2000.0);
    conducts(&mut m, "Steel", 40.0);
    m.add_material("Bare", Material { density: Some(7800.0), ..Material::default() }).unwrap();
    let ring = |from: f64, to: f64| move |_: u32, x: [f64; 3]| x[0] > (from - 1e-3) * RADIUS && x[0] < (to + 1e-3) * RADIUS;
    part(&mut m, "Melted", ring(0.0, 0.5));
    part(&mut m, "Tube", ring(0.5, 1.0));
    part(&mut m, "Skin", ring(0.75, 1.0));
    m.add_set("Nothing", Set { nodes: vec![1], ..Set::default() }).unwrap();
    // The bore's surface: the elements' edges at half the radius.
    let at = |n: &u32| (m.node(*n).unwrap().xyz[0] - 0.5 * RADIUS).abs() < 1e-9;
    let mut edges = Vec::new();
    for (l, e) in m.elements() {
        // The melt's side of it only: an edge listed from both sides is refused for being there twice.
        if e.nodes.iter().any(|n| m.node(*n).unwrap().xyz[0] > 0.6 * RADIUS) {
            continue;
        }
        for (k, edge) in e.kind.edges().iter().enumerate() {
            if edge.iter().all(|a| at(&e.nodes[*a])) {
                edges.push(ElementEdge { element: *l, edge: k as u8 + 1 });
            }
        }
    }
    m.add_set("bore", Set { edges, ..Set::default() }).unwrap();
    let good = CreepingInput {
        temperatures: vec![held("in", 500.0), held("wall", 450.0)],
        solids: vec![solid("Tube", "Steel")],
        region: Some("Melted".into()),
        ..through(1e5)
    };
    solve(&m, &good);
    // Two solids on each other and off the melt, the only one with a temperature given.
    part(&mut m, "Core", ring(0.0, 0.25));
    part(&mut m, "Sleeve", ring(0.5, 0.75));
    let at_mouth = |n: &u32| m.node(*n).is_some_and(|n| n.xyz[1] == 0.0 && n.xyz[0] < 0.26 * RADIUS);
    let mut edges = Vec::new();
    for (l, e) in m.elements() {
        for (k, edge) in e.kind.edges().iter().enumerate() {
            if edge.iter().all(|a| at_mouth(&e.nodes[*a])) {
                edges.push(ElementEdge { element: *l, edge: k as u8 + 1 });
            }
        }
    }
    m.add_set("mouth", Set { edges, ..Set::default() }).unwrap();
    let apart = CreepingInput {
        temperatures: vec![held("mouth", 500.0)],
        solids: vec![solid("Sleeve", "Steel"), solid("Skin", "Steel")],
        region: Some("Core".into()),
        ..through(1e5)
    };
    let e = solve_creeping_flow(&m, &apart, &Limits::default()).unwrap_err();
    assert!(matches!(&e, Error::Invalid(why) if why.contains("leaves its own open")), "{e}");
    let bad = [
        CreepingInput { solids: vec![solid("none", "Steel")], ..good.clone() },
        CreepingInput { solids: vec![solid("Nothing", "Steel")], ..good.clone() },
        CreepingInput { solids: vec![solid("Tube", "none")], ..good.clone() },
        CreepingInput { solids: vec![solid("Tube", "Bare")], ..good.clone() },
        CreepingInput { solids: vec![solid("Tube", "Steel"), solid("Skin", "Steel")], ..good.clone() },
        // Not against the melt.
        CreepingInput { solids: vec![solid("Skin", "Steel")], ..good.clone() },
        CreepingInput { solids: vec![solid("Tube", "Steel"); MAX_BOUNDARIES + 1], ..good.clone() },
        CreepingInput { region: Some("Tube".into()), ..good.clone() },
        CreepingInput { temperatures: Vec::new(), ..good.clone() },
    ];
    for i in bad {
        assert!(matches!(solve_creeping_flow(&m, &i, &Limits::default()), Err(Error::Invalid(_) | Error::Limit(_) | Error::Model(_))), "{i:?}");
    }
    // Between the two.
    let bore = vec![GivenVelocity { set: "bore".into(), velocity: [0.0, 0.1, 0.0] }];
    let between = [
        (CreepingInput { temperatures: vec![held("in", 500.0), held("bore", 450.0)], ..good.clone() }, "inside the fluid or against a solid"),
        (CreepingInput { velocities: bore, ..good.clone() }, "set `bore` has a side against a solid"),
    ];
    for (i, why) in between {
        let e = solve_creeping_flow(&m, &i, &Limits::default()).unwrap_err().to_string();
        assert!(e.contains(why), "{e}");
    }
}
