//! Brittle fracture with a damage field ([`fieldcraft_solver::phase_field`]).
//!
//! - **An even bar** in uniaxial stress: with the energy H = ½λ(1 − 2ν)²ε² + μ ε² that the strain ε
//!   stores in tension, the damage is d = 2H/(Gc/l + 2H) and the stress (1 − d)² E ε. For ν = 0 its
//!   peak is (9/16) √(E Gc/(3 l)) (M. J. Borden et al., "A phase-field description of dynamic
//!   brittle fracture", *Comput. Methods Appl. Mech. Engrg* 217–220:77–95, 2012).
//! - **A given crack** across a bar: the damage falls off as exp(−|x|/l) and takes the energy Gc per
//!   area (Miehe, Hofacker & Welschinger 2010).
//! - **A long strip** between clamped edges with a crack along its middle: when the edges are pulled
//!   apart by u the crack releases ½ E′(u/h)² h per area whatever its length, E′ the stiffness with
//!   no lateral strain, so it runs at u = √(2 Gc h/E′) (J. R. Rice, "A path independent integral",
//!   *J. Appl. Mech.* 35:379–386, 1968). On elements of size s the crack takes Gc (1 + s/(2l))
//!   (B. Bourdin, G. A. Francfort, J.-J. Marigo, "The variational approach to fracture",
//!   *J. Elasticity* 91:5–148, 2008).

mod common;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Error, FractureInput, FractureRegion, FractureResult, Limits, solve_fracture};

const YOUNG: f64 = 210e9;
const TOUGHNESS: f64 = 2700.0;

fn input(length: f64, increments: usize) -> FractureInput {
    let regions = vec![FractureRegion { set: "all".into(), toughness: TOUGHNESS }];
    FractureInput { regions, length, crack: None, watch: Some("end".into()), increments, max_passes: 2000 }
}

fn solve(m: &Model, input: &FractureInput) -> FractureResult {
    solve_fracture(m, Some("Step"), input, &Limits::default()).unwrap()
}

fn close(got: f64, want: f64, tolerance: f64) {
    assert!((got / want - 1.0).abs() < tolerance, "{got} against {want}");
}

/// The strain at which an even bar of ν = 0 is strongest.
fn strongest(length: f64) -> f64 {
    (TOUGHNESS / (3.0 * length * YOUNG)).sqrt()
}

/// A block free to contract, drawn along X by `pull`.
fn drawn(n: [usize; 3], kind: ElementKind, size: [f64; 3], poisson: f64, pull: f64) -> Grid {
    let mut g = grid(n, kind, |p| [0, 1, 2].map(|k| size[k] * p[k]));
    g.define(iso(YOUNG, poisson), None, full(), Procedure::Static {});
    g.symmetry("x", Symmetry::X, |p| near(p[0], 0.0));
    g.symmetry("y", Symmetry::Y, |p| near(p[1], 0.0));
    g.symmetry("z", Symmetry::Z, |p| near(p[2], 0.0));
    g.node_set("end", |p| near(p[0], 1.0));
    g.bc("pull", BoundaryCondition::Displacement { target: Target::Set("end".into()), values: [Some(pull), None, None, None, None, None] });
    g
}

/// Every increment against the closed form of an even bar of cross-section `area`.
fn check_even(r: &FractureResult, length: f64, poisson: f64, strain: f64, area: f64) {
    let (lambda, mu) = (YOUNG * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson)), YOUNG / (2.0 * (1.0 + poisson)));
    assert!(r.increments.len() > 10, "{} increments", r.increments.len());
    for i in &r.increments {
        let e = i.factor * strain;
        let drive = 0.5 * lambda * ((1.0 - 2.0 * poisson) * e).powi(2) + mu * e * e;
        let damage = 2.0 * drive / (TOUGHNESS / length + 2.0 * drive);
        assert!((i.damage - damage).abs() < 2e-3, "{} against {damage} at {}", i.damage, i.factor);
        let force = (1.0 - damage).powi(2) * YOUNG * e * area;
        assert!((i.reaction[0] - force).abs() < 0.01 * YOUNG * strongest(length) * area, "{} against {force} at {}", i.reaction[0], i.factor);
        assert!(i.settled);
    }
}

#[test]
fn an_even_bar_softens_as_its_closed_form() {
    let (length, size) = (1e-4, [2e-3, 1e-3, 1.5e-3]);
    let strain = 2.0 * strongest(length);
    for kind in [ElementKind::Hex8, ElementKind::Tet4, ElementKind::Hex20] {
        for poisson in [0.0, 0.2] {
            println!("{kind:?}, ν = {poisson}");
            let g = drawn([2, 1, 1], kind, size, poisson, strain * size[0]);
            let r = solve(&g.model, &input(length, 20));
            check_even(&r, length, poisson, strain, size[1] * size[2]);
            if poisson == 0.0 {
                let peak = r.increments.iter().map(|i| i.reaction[0]).fold(0.0, f64::max);
                close(peak / (size[1] * size[2]), 9.0 / 16.0 * (YOUNG * TOUGHNESS / (3.0 * length)).sqrt(), 5e-3);
            }
        }
    }
}

/// Plane stress: the sheet thins, which the tensile energy has to know.
#[test]
fn an_even_sheet_softens_as_its_closed_form() {
    let (length, width, thickness, poisson) = (1e-4, 2e-3, 5e-4, 0.2);
    let strain = 2.0 * strongest(length);
    let mut m = Model::default();
    for (label, x, y) in [(1, 0.0, 0.0), (2, width, 0.0), (3, width, width), (4, 0.0, width)] {
        m.set_node(label, [x, y, 0.0]).unwrap();
    }
    m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
    m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    m.add_material("Mat", Material { elastic: Some(iso(YOUNG, poisson)), ..Material::default() }).unwrap();
    let kind = SectionKind::PlaneStress { thickness };
    m.add_section("sheet", Section { set: "all".into(), material: "Mat".into(), kind, formulation: incompatible(), reference_point: None }).unwrap();
    m.add_step(Step::new("Step", Procedure::Static {}), None).unwrap();
    for (name, nodes) in [("x", vec![1, 4]), ("y", vec![1, 2]), ("end", vec![2, 3])] {
        m.add_set(name, Set { nodes, ..Set::default() }).unwrap();
    }
    let held = |set: &str, plane| BoundaryCondition::Symmetry { target: Target::Set(set.into()), plane };
    let values = [Some(strain * width), None, None, None, None, None];
    for (name, bc) in [
        ("x", held("x", Symmetry::X)),
        ("y", held("y", Symmetry::Y)),
        ("pull", BoundaryCondition::Displacement { target: Target::Set("end".into()), values }),
    ] {
        m.add_boundary_condition(name, bc).unwrap();
        m.set_boundary_condition_active("Step", name, true).unwrap();
    }
    let r = solve(&m, &input(length, 20));
    check_even(&r, length, poisson, strain, width * thickness);
    // The section asks for incompatible modes, which a cracking element does not have.
    assert!(r.warnings.iter().any(|w| w.contains("fully integrated")), "{:?}", r.warnings);
}

/// Under a load instead of a displacement the bar breaks once the load passes its strength, of
/// elements with one integration point too: the part that came off moves far, with energies to match.
#[test]
fn a_loaded_bar_comes_apart_past_its_strength() {
    let (length, size) = (1e-4, [2e-3, 1e-3, 1e-3]);
    let strength = 9.0 / 16.0 * YOUNG * strongest(length);
    for kind in [ElementKind::Hex8, ElementKind::Tet4] {
        let mut g = grid([2, 1, 1], kind, |p| [0, 1, 2].map(|k| size[k] * p[k]));
        g.define(iso(YOUNG, 0.0), None, full(), Procedure::Static {});
        g.symmetry("x", Symmetry::X, |p| near(p[0], 0.0));
        g.symmetry("y", Symmetry::Y, |p| near(p[1], 0.0));
        g.symmetry("z", Symmetry::Z, |p| near(p[2], 0.0));
        g.node_set("end", |p| near(p[0], 0.0));
        g.face_set("faces", |p| near(p[0], 1.0));
        g.load("pull", Load::Traction { set: "faces".into(), vector: [1.5 * strength, 0.0, 0.0] });
        // 0.3, 0.6, 0.9 and 1.2 times the strength.
        let r = solve(&g.model, &input(length, 5));
        assert!(r.apart);
        assert_eq!(r.increments.len(), 4);
        assert!(r.increments[2].damage < 0.25, "{:?}", r.increments[2]);
        assert!(r.increments[3].damage > 0.99, "{:?}", r.increments[3]);
        close(r.increments[2].reaction[0], -0.9 * strength * size[1] * size[2], 1e-6);
    }
}

/// A bar cut across its middle: the crack has Griffith's energy, and carries a push but no pull.
#[test]
fn a_given_crack_takes_its_toughness_and_shuts_under_pressure() {
    let (length, size) = (1e-3, [1e-2, 1e-3, 1e-3]);
    let strain = 1e-6;
    let mut forces = Vec::new();
    for pull in [strain, -strain] {
        let mut g = drawn([50, 1, 1], ElementKind::Hex8, size, 0.0, pull * size[0]);
        g.node_set("cut", |p| near(p[0], 0.5));
        let r = solve(&g.model, &FractureInput { crack: Some("cut".into()), ..input(length, 1) });
        close(r.increments[0].crack, TOUGHNESS * size[1] * size[2], 5e-3);
        for (n, d) in r.nodes.iter().zip(&r.damage) {
            let x = (g.param[n][0] - 0.5).abs() * size[0];
            assert!((d.unwrap() - (-x / length).exp()).abs() < 0.01, "{d:?} at {x}");
        }
        forces.push(r.increments[0].reaction[0]);
    }
    let whole = YOUNG * strain * size[1] * size[2];
    assert!(forces[0] > 0.0 && forces[0] < 0.3 * whole, "{forces:?} against {whole}");
    close(forces[1], -whole, 1e-6);
}

/// The strip's height, and E′.
const HEIGHT: f64 = 1e-2;
const POISSON: f64 = 0.3;

fn griffith() -> f64 {
    let constrained = YOUNG * (1.0 - POISSON) / ((1.0 + POISSON) * (1.0 - 2.0 * POISSON));
    (2.0 * TOUGHNESS * HEIGHT / constrained).sqrt()
}

/// A strip in plane strain through the nodes `x` and `y`, cracked along y = 0 up to `crack`, its
/// clamped edges drawn apart by `pull`.
fn strip(x: &[f64], y: &[f64], crack: f64, pull: f64, ends: bool) -> Grid {
    let n = [x.len() - 1, y.len() - 1, 1];
    let at = |list: &[f64], p: f64| list[(p * (list.len() - 1) as f64).round() as usize];
    let mut g = grid(n, ElementKind::Hex8, |p| [at(x, p[0]), at(y, p[1]), 1e-3 * p[2]]);
    g.define(iso(YOUNG, POISSON), None, full(), Procedure::Static {});
    g.symmetry("flat", Symmetry::Z, |_| true);
    for (name, side, move_y) in [("end", 1.0, 0.5 * pull), ("base", 0.0, -0.5 * pull)] {
        g.node_set(name, |p| near(p[1], side));
        let values = [Some(0.0), Some(move_y), None, None, None, None];
        g.bc(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values });
    }
    if ends {
        g.symmetry("ends", Symmetry::X, |p| (near(p[0], 0.0) || near(p[0], 1.0)) && !near(p[1], 0.0) && !near(p[1], 1.0));
    }
    let nodes: Vec<u32> = g.model.nodes().iter().filter(|(_, n)| n.xyz[1].abs() < 1e-9 && n.xyz[0] <= crack + 1e-9).map(|(l, _)| *l).collect();
    g.model.add_set("slit", Set { nodes, ..Set::default() }).unwrap();
    g
}

fn even(from: f64, to: f64, cells: usize) -> Vec<f64> {
    (0..=cells).map(|i| from + (to - from) * i as f64 / cells as f64).collect()
}

/// The crack of a short strip runs straight across it, and the strip lets go.
#[test]
fn a_crack_runs_across_a_strip() {
    let length = HEIGHT / 6.0;
    let g = strip(&even(0.0, 1.5 * HEIGHT, 18), &even(-0.5 * HEIGHT, 0.5 * HEIGHT, 12), 0.5 * HEIGHT, 2.5 * griffith(), false);
    let r = solve(&g.model, &FractureInput { crack: Some("slit".into()), ..input(length, 10) });
    for pair in r.increments.windows(2) {
        assert!(pair[1].crack >= pair[0].crack * (1.0 - 1e-6), "{pair:?}");
    }
    let strongest = r.increments.iter().max_by(|a, b| a.reaction[1].total_cmp(&b.reaction[1])).unwrap();
    assert!((0.25..0.55).contains(&strongest.factor), "{strongest:?}");
    let last = r.increments.last().unwrap();
    assert!(last.settled && last.reaction[1] < 0.05 * strongest.reaction[1], "{last:?}");
    for (n, d) in r.nodes.iter().zip(&r.damage) {
        let y = g.model.node(*n).unwrap().xyz[1];
        let d = d.unwrap();
        if y.abs() < 1e-9 {
            assert!(d > 0.95, "node {n}: {d}");
        } else if y.abs() > 0.3 * HEIGHT {
            assert!(d < 0.8, "node {n}: {d}");
        }
    }
    let displacement = r.displacement.iter().zip(&r.nodes).find(|(_, n)| near(g.param[n][1], 1.0)).unwrap().0;
    close(displacement[1], 0.5 * 2.5 * griffith() * last.factor, 1e-9);
}

/// Griffith's load, with a length small enough that the strip does not soften first.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn a_long_strip_cracks_at_griffiths_load() {
    let length = HEIGHT / 40.0;
    let s = 0.5 * length;
    let mut half: Vec<f64> = (0..=6).map(|i| f64::from(i) * s).collect();
    let mut step = s;
    while 0.5 * HEIGHT - half[half.len() - 1] > 2.0 * step {
        step *= 1.5;
        half.push(half[half.len() - 1] + step);
    }
    half.push(0.5 * HEIGHT);
    let y: Vec<f64> = half.iter().skip(1).rev().map(|v| -v).chain(half.iter().copied()).collect();
    let x = even(0.0, 1.6 * HEIGHT, 128);
    let top = 1.4;
    let g = strip(&x, &y, 0.75 * HEIGHT, top * griffith(), true);
    let r = solve(&g.model, &FractureInput { crack: Some("slit".into()), ..input(length, 8) });
    assert!(r.apart, "{:?}", r.increments);
    assert!(r.increments.iter().all(|i| i.settled));
    let broke = r.increments.last().unwrap().factor * top;
    let expected = (1.0 + s / (2.0 * length)).sqrt();
    // The load goes up by 0.175 of Griffith's at a time.
    assert!(broke > expected && broke < expected + 0.175, "broke at {broke}, expected {expected}");
}

#[test]
fn what_it_cannot_do_is_an_error() {
    let g = drawn([2, 1, 1], ElementKind::Hex8, [2e-3, 1e-3, 1e-3], 0.2, 1e-7);
    let good = input(1e-3, 1);
    solve(&g.model, &good);
    let region = |set: &str, toughness: f64| FractureRegion { set: set.into(), toughness };
    for bad in [
        FractureInput { regions: Vec::new(), ..good.clone() },
        FractureInput { regions: vec![region("absent", 1.0)], ..good.clone() },
        FractureInput { regions: vec![region("end", 1.0)], ..good.clone() },
        FractureInput { regions: vec![region("all", 0.0)], ..good.clone() },
        FractureInput { regions: vec![region("all", f64::NAN)], ..good.clone() },
        FractureInput { regions: vec![region("all", 1.0), region("all", 2.0)], ..good.clone() },
        FractureInput { length: 0.0, ..good.clone() },
        FractureInput { length: f64::INFINITY, ..good.clone() },
        FractureInput { crack: Some("absent".into()), ..good.clone() },
        FractureInput { crack: Some("all".into()), ..good.clone() },
        FractureInput { watch: Some("absent".into()), ..good.clone() },
        FractureInput { increments: 0, ..good.clone() },
        FractureInput { increments: usize::MAX, ..good.clone() },
        FractureInput { max_passes: 0, ..good.clone() },
    ] {
        assert!(solve_fracture(&g.model, None, &bad, &Limits::default()).is_err(), "{bad:?}");
    }
    let small = Limits { max_dofs: 5, ..Limits::default() };
    assert!(matches!(solve_fracture(&g.model, None, &good, &small), Err(Error::Limit(_) | Error::Model(_))));
    // A turn that is not enough is told, not hidden.
    let g = drawn([2, 1, 1], ElementKind::Hex8, [2e-3, 1e-3, 1e-3], 0.2, 2e-3 * strongest(1e-3));
    let r = solve(&g.model, &FractureInput { max_passes: 1, ..good });
    assert!(!r.increments[0].settled && r.warnings.iter().any(|w| w.contains("not settled")), "{:?}", r.warnings);
}
