//! A structure and the fluid it touches ([`fieldcraft_solver::vibroacoustic`]) against closed
//! forms in one dimension.
//!
//! A wave along x in a layer of impedance Z = ρc and wave number k = ω/c carries the pressure and
//! the velocity over a distance d as (A. D. Pierce, *Acoustics*, 3rd ed., Springer 2019, ch. 3)
//! p' = p cos kd − iZ v sin kd, v' = v cos kd − (i/Z) p sin kd. An elastic wall whose section
//! cannot spread (its transverse motion held, no Poisson effect) is such a layer too, its
//! pressure −σ and c² = E(1 + iη)/ρ. Pressure and velocity pass from layer to layer, so the layers'
//! matrices multiply, and a matched end closes the last one with p = Z v.

mod common;

use std::f64::consts::TAU;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::vibroacoustic::{VibroacousticInput, VibroacousticResult, solve_vibroacoustic};
use fieldcraft_solver::{Error, Limits, Lining, MovingWall};
use num_complex::Complex64;

/// Water, and a wall of a light metal.
const C: f64 = 1482.0;
const RHO: f64 = 998.0;
const YOUNG: f64 = 70e9;
const WALL_DENSITY: f64 = 2700.0;
const LOSS: f64 = 0.05;
/// The length of the three equal layers together, and the side of the square section.
const L: f64 = 0.75;
const SIDE: f64 = 0.05;
const V: f64 = 0.01;

const I: Complex64 = Complex64::new(0.0, 1.0);

/// A layer: its impedance and its wave number.
type Layer = (Complex64, Complex64);

fn water(hz: f64) -> Layer {
    ((RHO * C).into(), (TAU * hz / C).into())
}

fn wall(hz: f64) -> Layer {
    let c = (Complex64::new(YOUNG, YOUNG * LOSS) / WALL_DENSITY).sqrt();
    (WALL_DENSITY * c, TAU * hz / c)
}

/// The pressure and velocity `d` further on.
fn carry((z, k): Layer, d: f64, [p, v]: [Complex64; 2]) -> [Complex64; 2] {
    let (s, c) = ((k * d).sin(), (k * d).cos());
    [p * c - I * z * v * s, v * c - I / z * p * s]
}

/// The impedance p/v at the near side of `layers` that end in a matched water column.
fn seen(layers: &[(Layer, f64)]) -> Complex64 {
    let mut far = [Complex64::from(RHO * C), Complex64::from(1.0)];
    for (layer, d) in layers.iter().rev() {
        far = carry(*layer, -d, far);
    }
    far[0] / far[1]
}

/// `cells` along the tube, the elements whose middle has x (as a share of the length) in `solid`
/// being the wall, held across the tube; the rest is water.
fn tube(cells: usize, kind: ElementKind, solid: std::ops::Range<f64>, hz: f64) -> Grid {
    let mut g = grid([cells, 1, 1], kind, |p| [L * p[0], SIDE * p[1], SIDE * p[2]]);
    let elements = g
        .model
        .elements()
        .iter()
        .filter(|(_, e)| solid.contains(&(e.nodes.iter().map(|n| g.param[n][0]).sum::<f64>() / e.nodes.len() as f64)))
        .map(|(l, _)| *l)
        .collect();
    g.model.add_set("wall", Set { elements, ..Set::default() }).unwrap();
    g.model.add_material("Metal", Material { elastic: Some(iso(YOUNG, 0.0)), density: Some(WALL_DENSITY), ..Material::default() }).unwrap();
    g.model.add_section("wall", section("wall", SectionKind::Solid {})).unwrap();
    step(&mut g, hz, LOSS);
    g.node_set("every", |_| true);
    let across = [None, Some(0.0), Some(0.0), None, None, None];
    // The water's nodes are in the set too, and are left out of it.
    g.bc("guide", BoundaryCondition::Displacement { target: Target::Set("every".into()), values: across });
    g.face_set("near", |p| p[0] == 0.0);
    g.face_set("far", |p| p[0] == 1.0);
    g
}

fn section(set: &str, kind: SectionKind) -> Section {
    Section { set: set.into(), material: "Metal".into(), kind, formulation: Formulation::default(), reference_point: None }
}

fn step(g: &mut Grid, hz: f64, structural: f64) {
    let harmonic = Harmonic { damping: Damping { structural, ..Damping::default() }, ..Harmonic::new(hz, hz, 1) };
    g.model.add_step(Step::new("Step", Procedure::Harmonic(harmonic)), None).unwrap();
}

fn input() -> VibroacousticInput {
    VibroacousticInput {
        sound_speed: C,
        density: RHO,
        region: None,
        open: Vec::new(),
        moving: Vec::new(),
        linings: vec![Lining { set: "far".into(), resistance: 1.0, reactance: 0.0 }],
        nodes: Vec::new(),
    }
}

fn solve(g: &Grid, i: &VibroacousticInput) -> VibroacousticResult {
    let nodes = g.model.nodes().keys().copied().collect();
    solve_vibroacoustic(&g.model, None, &VibroacousticInput { nodes, ..i.clone() }, &Limits::default()).unwrap()
}

/// Every node's pressure and motion along the tube within `tolerance` of `exact`, the pressure and
/// velocity at x, as shares of the largest; and the power that goes in is what is taken.
fn check(g: &Grid, r: &VibroacousticResult, hz: f64, tolerance: f64, exact: impl Fn(f64) -> [Complex64; 2]) {
    let f = &r.frames[0];
    let (mut worst, mut largest, mut counted) = ([0.0f64; 2], [0.0f64; 2], [0; 2]);
    assert_eq!(f.nodes.len(), g.model.nodes().len(), "one response per node");
    for (node, got) in g.model.nodes().values().zip(&f.nodes) {
        let [p, v] = exact(node.xyz[0]);
        let of = |x: [f64; 2]| Complex64::new(x[0], x[1]);
        let pairs = [got.pressure.map(|x| (of(x), p)), got.displacement.map(|u| (of(u[0]), v / (I * TAU * hz)))];
        for (k, (x, want)) in pairs.into_iter().enumerate().filter_map(|(k, pair)| Some((k, pair?))) {
            let err = (x - want).norm();
            assert!(err.is_finite(), "non-finite response {x} at node {}", node.xyz[0]);
            worst[k] = worst[k].max(err);
            largest[k] = largest[k].max(want.norm());
            counted[k] += 1;
        }
    }
    assert!(counted[0] > 0 && counted[1] > 0, "{counted:?}");
    for (worst, largest) in worst.iter().zip(&largest) {
        assert!(*worst < tolerance * largest, "at {hz} Hz: {worst} of {largest}");
    }
    let taken = f.damped + f.absorbed.iter().sum::<f64>();
    assert!((f.power - taken).abs() < 1e-8 * f.power, "{} in, {taken} taken", f.power);
}

/// Water, a wall, water: what a piston sends through the wall.
#[test]
fn a_wall_between_two_columns_lets_some_sound_through() {
    let third = L / 3.0;
    for (kind, cells) in [(ElementKind::Hex20, 12), (ElementKind::Tet10, 12)] {
        for hz in [400.0, 1700.0] {
            let g = tube(cells, kind, 1.0 / 3.0..2.0 / 3.0, hz);
            let r = solve(&g, &VibroacousticInput { moving: vec![MovingWall { set: "near".into(), velocity: V }], ..input() });
            let near = seen(&[(water(hz), third), (wall(hz), third)]);
            let v0 = Complex64::from(V);
            check(&g, &r, hz, 5e-3, |x| {
                let start = [near * v0, v0];
                if x <= third {
                    return carry(water(hz), x, start);
                }
                let at_wall = carry(water(hz), third, start);
                if x < 2.0 * third {
                    return carry(wall(hz), x - third, at_wall);
                }
                carry(water(hz), x - 2.0 * third, carry(wall(hz), third, at_wall))
            });
            assert!((r.wetted_area - 2.0 * SIDE * SIDE).abs() < 1e-12, "{}", r.wetted_area);
            assert!((r.volume - 2.0 * third * SIDE * SIDE).abs() < 1e-12, "{}", r.volume);
            assert!(r.warnings.iter().all(|w| !w.contains("nothing")), "{:?}", r.warnings);
        }
    }
}

/// A shaken wall radiates into the water in front of it, and the water loads the wall.
#[test]
fn a_pushed_wall_radiates() {
    let (third, push) = (L / 3.0, 1000.0);
    for hz in [300.0, 1500.0] {
        let mut g = tube(12, ElementKind::Hex20, 0.0..1.0 / 3.0, hz);
        g.load("push", Load::Pressure { set: "near".into(), magnitude: push });
        let r = solve(&g, &input());
        let p0 = Complex64::from(push);
        let v0 = p0 / seen(&[(wall(hz), third)]);
        check(
            &g,
            &r,
            hz,
            5e-3,
            |x| {
                if x < third { carry(wall(hz), x, [p0, v0]) } else { carry(water(hz), x - third, carry(wall(hz), third, [p0, v0])) }
            },
        );
    }
}

/// A plate that moves whole is a mass on the matched column: v (iωm + ρc) = m g, per area.
#[test]
fn a_shell_is_a_mass_on_the_water() {
    let (hz, thickness, gravity) = (900.0, 0.01, 3.0);
    let mut g = grid([60, 1, 1], ElementKind::Hex8, |p| [L * p[0], SIDE * p[1], SIDE * p[2]]);
    g.face_set("near", |p| p[0] == 0.0);
    g.face_set("far", |p| p[0] == 1.0);
    let face = g.faces_where(|p| p[0] == 0.0)[0];
    let nodes = g.model.face_nodes(face).unwrap();
    let plate = nodes[0];
    g.model.set_element(1000, ElementKind::Quad4, nodes).unwrap();
    g.model.add_set("plate", Set { elements: vec![1000], ..Set::default() }).unwrap();
    g.model.add_material("Metal", Material { elastic: Some(iso(YOUNG, 0.3)), density: Some(WALL_DENSITY), ..Material::default() }).unwrap();
    g.model.add_section("plate", section("plate", SectionKind::Shell { thickness, offset: 0.0, points: 5 })).unwrap();
    step(&mut g, hz, 0.0);
    let values = [None, Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0)];
    g.bc("guide", BoundaryCondition::Displacement { target: Target::Set("plate".into()), values });
    g.load("shake", Load::Gravity { acceleration: [gravity, 0.0, 0.0], set: None });
    let r = solve_vibroacoustic(&g.model, None, &VibroacousticInput { nodes: vec![plate], ..input() }, &Limits::default()).unwrap();
    let mass = WALL_DENSITY * thickness;
    let v = mass * gravity / (I * TAU * hz * mass + RHO * C);
    let u = v / (I * TAU * hz);
    let node = r.frames[0].nodes[0];
    let (got, pressure) = (node.displacement.unwrap()[0], node.pressure.unwrap());
    assert!((Complex64::new(got[0], got[1]) - u).norm() < 2e-3 * u.norm(), "{got:?} vs {u}");
    let p = RHO * C * v;
    assert!((Complex64::new(pressure[0], pressure[1]) - p).norm() < 2e-3 * p.norm(), "{pressure:?} vs {p}");
    assert!((r.frames[0].displacement.1 - u.norm()).abs() < 2e-3 * u.norm());
}

/// A piston that can only move whole strains nothing, so its stiffness is zero but for rounding: it is solved by its
/// inertia and the water, as the mass on the matched column that it is, v (iωm + ρc) = F/A.
#[test]
fn a_piston_that_strains_nothing_is_a_mass_on_the_water() {
    let (hz, thickness, push) = (900.0, 0.01, 2.0);
    let mut g = grid([60, 1, 1], ElementKind::Hex8, |p| [L * p[0], SIDE * p[1], SIDE * p[2]]);
    g.face_set("far", |p| p[0] == 1.0);
    let face = g.faces_where(|p| p[0] == 0.0)[0];
    let nodes = g.model.face_nodes(face).unwrap();
    let plate = nodes[0];
    g.model.set_element(1000, ElementKind::Quad4, nodes).unwrap();
    g.model.add_set("plate", Set { elements: vec![1000], ..Set::default() }).unwrap();
    g.model.add_material("Metal", Material { elastic: Some(iso(YOUNG, 0.3)), density: Some(WALL_DENSITY), ..Material::default() }).unwrap();
    g.model.add_section("plate", section("plate", SectionKind::Shell { thickness, offset: 0.0, points: 5 })).unwrap();
    step(&mut g, hz, 0.0);
    // Every node follows the reference point, which moves along the tube alone.
    g.couple("piston", [0.0, 0.5 * SIDE, 0.5 * SIDE], CouplingKind::Kinematic, &[1, 2, 3, 4, 5, 6], |p| p[0] == 0.0);
    let point = || Target::ReferencePoint("piston".into());
    let values = [None, Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0)];
    g.bc("guide", BoundaryCondition::Displacement { target: point(), values });
    g.load("push", Load::Force { target: point(), vector: [push, 0.0, 0.0], distribution: Distribution::Total });
    let r = solve_vibroacoustic(&g.model, None, &VibroacousticInput { nodes: vec![plate], ..input() }, &Limits::default()).unwrap();
    let u = push / (SIDE * SIDE) / (I * TAU * hz * WALL_DENSITY * thickness + RHO * C) / (I * TAU * hz);
    let got = r.frames[0].nodes[0].displacement.unwrap()[0];
    assert!((Complex64::new(got[0], got[1]) - u).norm() < 2e-3 * u.norm(), "{got:?} vs {u}");
}

#[test]
fn what_cannot_be_solved_is_refused() {
    let hz = 300.0;
    let mut g = tube(6, ElementKind::Hex8, 0.0..1.0 / 3.0, hz);
    g.load("push", Load::Pressure { set: "near".into(), magnitude: 1.0 });
    // The wall's side alone: the water's face has the same nodes, and both would be a duplicate.
    let faces = g.faces_where(|p| p[0] == 1.0 / 3.0).into_iter().filter(|f| f.element <= 2).collect();
    g.model.add_set("wet", Set { faces, ..Set::default() }).unwrap();
    let water: Vec<u32> = g.model.elements().keys().copied().filter(|l| *l > 2).collect();
    g.model.add_set("water", Set { elements: water, ..Set::default() }).unwrap();
    let run = |g: &Grid, i: &VibroacousticInput, limits: Limits| solve_vibroacoustic(&g.model, None, i, &limits).map(|r| r.frames.len());
    let good = input();
    assert_eq!(run(&g, &good, Limits::default()).unwrap(), 1);
    assert_eq!(run(&g, &VibroacousticInput { region: Some("water".into()), ..good.clone() }, Limits::default()).unwrap(), 1);

    let lining = |set: &str, resistance: f64| vec![Lining { set: set.into(), resistance, reactance: 0.0 }];
    let bad = [
        VibroacousticInput { sound_speed: 0.0, ..good.clone() },
        VibroacousticInput { density: f64::NAN, ..good.clone() },
        // The wall is in a section.
        VibroacousticInput { region: Some("wall".into()), ..good.clone() },
        VibroacousticInput { region: Some("none".into()), ..good.clone() },
        VibroacousticInput { linings: lining("wet", 1.0), ..good.clone() },
        VibroacousticInput { linings: lining("far", -1.0), ..good.clone() },
        VibroacousticInput { moving: vec![MovingWall { set: "wet".into(), velocity: 1.0 }], ..good.clone() },
        VibroacousticInput { nodes: vec![9999], ..good.clone() },
    ];
    for i in &bad {
        assert!(run(&g, i, Limits::default()).is_err(), "{i:?}");
    }
    // The structure's own face: the refusal names it, not a duplicate face.
    for i in [
        VibroacousticInput { linings: lining("wet", 1.0), ..good.clone() },
        VibroacousticInput { moving: vec![MovingWall { set: "wet".into(), velocity: 1.0 }], ..good.clone() },
    ] {
        let e = run(&g, &i, Limits::default()).unwrap_err().to_string();
        assert!(e.contains("is on the structure"), "{e}");
    }
    assert!(matches!(run(&g, &good, Limits { max_dofs: 20, ..Limits::default() }), Err(Error::Limit(_))));
    assert!(matches!(run(&g, &good, Limits { max_factor_entries: 10, ..Limits::default() }), Err(Error::Limit(_))));
    // A node on the wetted wall has six values of its motion and two of its pressure, and the lining one.
    let shared = g.model.sets()["wet"].faces[0];
    let one = VibroacousticInput { nodes: vec![g.model.face_nodes(shared).unwrap()[0]], ..good.clone() };
    assert!(matches!(run(&g, &one, Limits { max_result_values: 8, ..Limits::default() }), Err(Error::Limit(_))));
    assert_eq!(run(&g, &one, Limits { max_result_values: 9, ..Limits::default() }).unwrap(), 1);

    // The water's side of the wall names nodes that the wall has too: a condition on nodes holds them, but a load by
    // the water's elements has nothing of the wall.
    let faces = g.faces_where(|p| p[0] == 1.0 / 3.0).into_iter().filter(|f| f.element > 2).collect();
    g.model.add_set("waterside", Set { faces, ..Set::default() }).unwrap();
    let across = [None, Some(0.0), Some(0.0), None, None, None];
    g.bc("waterside", BoundaryCondition::Displacement { target: Target::Set("waterside".into()), values: across });
    assert_eq!(run(&g, &good, Limits::default()).unwrap(), 1);
    g.load("drag", Load::BodyForce { set: "water".into(), vector: [1.0, 0.0, 0.0] });
    assert!(run(&g, &good, Limits::default()).unwrap_err().to_string().contains("`water`"));
    g.model.set_load_active("Step", "drag", false).unwrap();

    // Nothing shakes it.
    g.model.set_load_active("Step", "push", false).unwrap();
    assert!(run(&g, &good, Limits::default()).unwrap_err().to_string().contains("nothing shakes"));
    // A load on the water's own face.
    g.model.set_load_active("Step", "push", true).unwrap();
    g.load("lost", Load::Pressure { set: "far".into(), magnitude: 1.0 });
    assert!(run(&g, &good, Limits::default()).unwrap_err().to_string().contains("`far`"));
}

/// A shell in the middle of the water would need two pressures at its nodes; one apart from it
/// does not touch it.
#[test]
fn a_shell_inside_the_water_is_refused() {
    let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| p);
    let face = g.faces_where(|p| p[0] == 0.5)[0];
    let nodes = g.model.face_nodes(face).unwrap();
    g.face_set("far", |p| p[0] == 1.0);
    g.model.set_element(1000, ElementKind::Quad4, nodes).unwrap();
    g.model.add_set("plate", Set { elements: vec![1000], ..Set::default() }).unwrap();
    g.model.add_material("Metal", Material { elastic: Some(iso(YOUNG, 0.3)), density: Some(WALL_DENSITY), ..Material::default() }).unwrap();
    g.model.add_section("plate", section("plate", SectionKind::Shell { thickness: 0.01, offset: 0.0, points: 5 })).unwrap();
    step(&mut g, 10.0, 0.0);
    g.load("shake", Load::Gravity { acceleration: [1.0, 0.0, 0.0], set: None });
    let e = solve_vibroacoustic(&g.model, None, &input(), &Limits::default()).unwrap_err();
    assert!(e.to_string().contains("both sides"), "{e}");
}
