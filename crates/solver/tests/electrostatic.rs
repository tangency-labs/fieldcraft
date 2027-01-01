//! Electrostatics ([`fieldcraft_solver::electrostatic`]) against closed forms (D. J. Griffiths,
//! *Introduction to Electrodynamics*, 4th ed., Pearson 2013, §2.5.4 and §4.4).
//!
//! - **Parallel plates** with two layers of dielectric: C = ε₀A/(d₁/ε₁ + d₂/ε₂), exact on any mesh.
//! - **Concentric cylinders**, C = 2πεL/ln(b/a), as a plane section, an axisymmetric one and a solid.
//! - **Concentric spheres**, C = 4πε ab/(b − a), as an axisymmetric section.
//! - **A floating shell** between two spheres, its charge given.

use std::f64::consts::PI;

use fieldcraft_model::*;
use fieldcraft_solver::electrostatic::*;
use fieldcraft_solver::{Error, Limits};

const E0: f64 = VACUUM_PERMITTIVITY;

/// A grid of n₁ × n₂ `quad8` cells over [0, 1]², mapped; or of `hex8`, one deep, over their corners.
/// Sets `low`, `middle` and `high` are its nodes at s = 0, ½ and 1, and `inner` and `outer` its elements
/// below and above s = ½.
fn grid(n: [usize; 2], depth: Option<f64>, map: impl Fn([f64; 2]) -> [f64; 2]) -> Model {
    let mut m = Model::default();
    let label = |i: usize, j: usize, k: usize| (1 + i + (2 * n[0] + 1) * (j + (2 * n[1] + 1) * k)) as u32;
    let mut sets: [Vec<u32>; 3] = Default::default();
    let mut add = |m: &mut Model, i: usize, j: usize, k: usize| {
        let [x, y] = map([i as f64 / (2 * n[0]) as f64, j as f64 / (2 * n[1]) as f64]);
        let l = label(i, j, k);
        m.set_node(l, [x, y, k as f64 * depth.unwrap_or(0.0)]).unwrap();
        if let Some(s) = [0, n[0], 2 * n[0]].iter().position(|at| *at == i) {
            sets[s].push(l);
        }
        l
    };
    let mut halves: [Vec<u32>; 2] = Default::default();
    let mut next = 1;
    for j in 0..n[1] {
        for i in 0..n[0] {
            let (a, b) = (2 * i, 2 * j);
            let corners = [[a, b], [a + 2, b], [a + 2, b + 2], [a, b + 2]];
            let sides = [[a + 1, b], [a + 2, b + 1], [a + 1, b + 2], [a, b + 1]];
            let (kind, nodes): (_, Vec<u32>) = match depth {
                None => (ElementKind::Quad8, corners.iter().chain(&sides).map(|[i, j]| add(&mut m, *i, *j, 0)).collect()),
                Some(_) => {
                    (ElementKind::Hex8, [0, 1].iter().flat_map(|k| corners.map(|[i, j]| (i, j, *k))).map(|(i, j, k)| add(&mut m, i, j, k)).collect())
                }
            };
            m.set_element(next, kind, nodes).unwrap();
            halves[usize::from(2 * i >= n[0])].push(next);
            next += 1;
        }
    }
    for (name, mut nodes) in ["low", "middle", "high"].into_iter().zip(sets).filter(|s| !s.1.is_empty()) {
        nodes.sort_unstable();
        nodes.dedup();
        m.add_set(name, Set { nodes, ..Set::default() }).unwrap();
    }
    for (name, elements) in ["inner", "outer"].into_iter().zip(halves).filter(|s| !s.1.is_empty()) {
        m.add_set(name, Set { elements, ..Set::default() }).unwrap();
    }
    for (name, permittivity) in [("Two", 2.0), ("Five", 5.0)] {
        let electromagnetic = Some(Electromagnetic { permittivity, ..Electromagnetic::default() });
        m.add_material(name, Material { electromagnetic, ..Material::default() }).unwrap();
    }
    m.add_material("Plain", Material { density: Some(1000.0), ..Material::default() }).unwrap();
    m
}

fn at(set: &str, volts: f64) -> Conductor {
    Conductor { set: set.into(), held: Held::Potential(volts) }
}

fn charged(set: &str, coulombs: f64) -> Conductor {
    Conductor { set: set.into(), held: Held::Charge(coulombs) }
}

fn filled(set: &str, material: &str) -> Dielectric {
    Dielectric { set: set.into(), material: material.into() }
}

fn between(conductors: Vec<Conductor>, section: Option<Extent>) -> ElectrostaticInput {
    ElectrostaticInput { conductors, dielectrics: Vec::new(), section, region: None }
}

fn solve(m: &Model, i: &ElectrostaticInput) -> ElectrostaticResult {
    let r = solve_electrostatic(m, i, &Limits::default()).unwrap();
    // The media hold the field's energy, which is the charges' ½ Σ V Q.
    let stored: f64 = r.dielectrics.iter().flatten().chain(&r.vacuum).map(|d| d.energy).sum();
    close(stored, r.energy, 1e-9);
    close(r.conductors.iter().map(|c| 0.5 * c.potential * c.charge).sum(), r.energy, 1e-6);
    for (row, a) in r.capacitance.iter().enumerate() {
        for (column, c) in a.iter().enumerate() {
            assert_eq!(*c, r.capacitance[column][row]);
            assert!(if row == column { *c > 0.0 } else { *c < 1e-9 * a[row] }, "{:?}", r.capacitance);
        }
    }
    r
}

fn close(got: f64, want: f64, tolerance: f64) {
    assert!((got / want - 1.0).abs() < tolerance, "{got} vs {want}");
}

/// Radii from a to b, by equal ratios.
fn radius(a: f64, b: f64, s: f64) -> f64 {
    a * (b / a).powf(s)
}

#[test]
fn plates_with_two_dielectrics_are_exact() {
    let (d, height, depth) = (0.002, 0.01, 0.03);
    // A mesh that is not regular, its middle straight.
    let map = |[s, t]: [f64; 2]| [d * s, height * (t + 0.1 * (2.0 * PI * s).sin() * t * (1.0 - t))];
    for (m, section) in [(grid([4, 3], None, map), Some(Extent::Thickness(depth))), (grid([4, 3], Some(depth), map), None)] {
        let i = ElectrostaticInput {
            dielectrics: vec![filled("inner", "Two"), filled("outer", "Five")],
            ..between(vec![at("low", 100.0), at("high", 0.0)], section)
        };
        let r = solve(&m, &i);
        let c = E0 * height * depth / (0.5 * d / 2.0 + 0.5 * d / 5.0);
        close(r.capacitance[0][0], c, 1e-9);
        close(r.capacitance[0][1], -c, 1e-9);
        close(r.conductors[0].charge, 100.0 * c, 1e-9);
        close(r.conductors[1].charge, -100.0 * c, 1e-9);
        close(r.energy, 0.5 * c * 1e4, 1e-9);
        // D is the same in both, so E is 5 to 2.
        let e = 100.0 * c / (E0 * height * depth);
        for (state, permittivity) in r.dielectrics.iter().zip([2.0, 5.0]) {
            close(state.unwrap().largest_field, e / permittivity, 1e-8);
        }
        assert_eq!(r.vacuum, None);
        let corner = r.nodes.binary_search(&1).unwrap();
        close(r.field[corner][0], e / 2.0, 1e-8);
        assert_eq!(r.potential[corner], 100.0);
    }
}

#[test]
fn a_coaxial_line_has_its_capacitance() {
    let (a, b, length) = (0.001, 0.004, 0.05);
    let quarter = |[s, t]: [f64; 2]| {
        let (r, angle) = (radius(a, b, s), 0.5 * PI * t);
        [r * angle.cos(), r * angle.sin()]
    };
    let c = 2.0 * PI * E0 * length / (b / a).ln();
    let ends = || vec![at("low", 1.0), at("high", 0.0)];
    let plane = solve(&grid([8, 6], None, quarter), &between(ends(), Some(Extent::Thickness(length))));
    close(4.0 * plane.capacitance[0][0], c, 1e-4);
    // The field at the inner conductor.
    let e = plane.field[plane.nodes.binary_search(&1).unwrap()];
    close(e[0], 1.0 / (a * (b / a).ln()), 0.02);
    let revolved = solve(&grid([8, 2], None, |[s, t]| [radius(a, b, s), length * t]), &between(ends(), Some(Extent::Revolved)));
    close(revolved.capacitance[0][0], c, 1e-4);
    let solid = solve(&grid([24, 24], Some(length), quarter), &between(ends(), None));
    close(4.0 * solid.capacitance[0][0], c, 5e-3);
}

#[test]
fn spheres_have_their_capacitance_and_a_shell_floats() {
    let (a, b) = (0.01, 0.03);
    // Half of the section, from the equator to the pole; the pole's nodes are on the axis.
    let m = grid([8, 8], None, |[s, t]| {
        let (r, angle) = (radius(a, b, s), 0.5 * PI * t);
        [if t == 1.0 { 0.0 } else { r * angle.cos() }, r * angle.sin()]
    });
    let shell = |from: f64, to: f64| 4.0 * PI * E0 * from * to / (to - from);
    let r = solve(&m, &between(vec![at("low", 10.0), at("high", 0.0)], Some(Extent::Revolved)));
    close(2.0 * r.capacitance[0][0], shell(a, b), 1e-4);
    close(r.vacuum.unwrap().energy, 0.25 * shell(a, b) * 100.0, 1e-4);

    // A shell between them, with a charge of its own or none.
    let middle = radius(a, b, 0.5);
    let (inside, outside) = (2.0 * shell(a, middle), shell(middle, b));
    let inputs = |q: f64| ElectrostaticInput {
        dielectrics: vec![filled("inner", "Two")],
        ..between(vec![at("low", 10.0), charged("middle", 0.5 * q), at("high", 0.0)], Some(Extent::Revolved))
    };
    for q in [0.0, 3e-11, -2e-11] {
        let r = solve(&m, &inputs(q));
        let v = (q + inside * 10.0) / (inside + outside);
        close(r.conductors[1].potential, v, 1e-4);
        close(2.0 * r.conductors[0].charge, inside * (10.0 - v), 1e-3);
        // Every line ends: with no other boundary the charges add up to nothing.
        let total: f64 = r.conductors.iter().map(|c| c.charge).sum();
        assert!(total.abs() < 1e-9 * r.conductors[0].charge.abs(), "{total}");
        assert_eq!(2.0 * r.conductors[1].charge, q);
        // One potential throughout.
        let on = m.resolve_set("middle").unwrap().nodes;
        assert!(on.iter().all(|n| (r.potential[r.nodes.binary_search(n).unwrap()] / v - 1.0).abs() < 1e-3));
    }
}

/// Two capacitors apart, one 10¹⁴ times the other: the small one's plate still floats to its charge's potential,
/// and without a known potential beside it, it has none.
#[test]
fn a_small_capacitor_floats_beside_a_large_one() {
    let mut m = Model::default();
    let element = |m: &mut Model, label: u32, x: f64, gap: f64, width: f64| {
        for (k, at) in [[x, 0.0], [x + width, 0.0], [x + width, gap], [x, gap]].into_iter().enumerate() {
            m.set_node(10 * label + k as u32, [at[0], at[1], 0.0]).unwrap();
        }
        m.set_element(label, ElementKind::Quad4, (0..4).map(|k| 10 * label + k).collect()).unwrap();
        for (name, nodes) in [("bottom", [0, 1]), ("top", [2, 3])] {
            let nodes = nodes.map(|k| 10 * label + k).to_vec();
            m.add_set(&format!("{name}{label}"), Set { nodes, ..Set::default() }).unwrap();
        }
    };
    // The small one's charges sum terms (gap/width)² times their own, so its gap is only 100 widths and the large one's
    // filling makes much of the ratio.
    element(&mut m, 1, 0.0, 1e-2, 1e-4);
    element(&mut m, 2, 1.0, 1e-6, 1e-2);
    m.add_set("large", Set { elements: vec![2], ..Set::default() }).unwrap();
    let electromagnetic = Some(Electromagnetic { permittivity: 1e8, ..Electromagnetic::default() });
    m.add_material("Dense", Material { electromagnetic, ..Material::default() }).unwrap();
    let depth = 0.01;
    let plates = |first| ElectrostaticInput {
        dielectrics: vec![filled("large", "Dense")],
        ..between(vec![first, charged("top1", 1e-2 * E0 * depth), at("bottom2", 0.0), at("top2", 1.0)], Some(Extent::Thickness(depth)))
    };
    // C = ε₀ · 1e-4 · depth/1e-2, so this charge is at 1 V.
    let r = solve_electrostatic(&m, &plates(at("bottom1", 0.0)), &Limits::default()).unwrap();
    close(r.conductors[1].potential, 1.0, 1e-9);
    let e = solve_electrostatic(&m, &plates(charged("bottom1", 0.0)), &Limits::default()).unwrap_err();
    assert!(matches!(&e, Error::Singular(why) if why.contains("`bottom1`")), "{e}");
}

/// A mesh whose every node is on a conductor has nothing to solve, and an answer.
#[test]
fn a_single_element_between_plates_is_solved() {
    let m = grid([1, 1], Some(0.01), |[s, t]| [0.001 * s, 0.01 * t]);
    let r = solve(&m, &between(vec![at("low", 1.0), at("high", 0.0)], None));
    close(r.capacitance[0][0], E0 * 0.01 * 0.01 / 0.001, 1e-9);
    assert_eq!(r.stats.equations, 0);
}

#[test]
fn what_cannot_be_solved_is_refused() {
    let m = grid([2, 2], None, |[s, t]| [s, t]);
    let plane = Some(Extent::Thickness(1.0));
    let good = between(vec![at("low", 1.0), at("high", 0.0)], plane);
    let refused = |i: ElectrostaticInput| solve_electrostatic(&m, &i, &Limits::default()).unwrap_err();
    let with = |conductors| between(conductors, plane);
    for i in [
        with(Vec::new()),
        with(vec![charged("low", 1.0), charged("high", 0.0)]),
        with(vec![at("low", f64::NAN)]),
        with(vec![at("low", 1.0), at("low", 0.0)]),
        with(vec![at("none", 1.0)]),
        ElectrostaticInput { section: None, ..good.clone() },
        ElectrostaticInput { section: Some(Extent::Thickness(0.0)), ..good.clone() },
        ElectrostaticInput { region: Some("low".into()), ..good.clone() },
        ElectrostaticInput { dielectrics: vec![filled("low", "Two")], ..good.clone() },
        ElectrostaticInput { dielectrics: vec![filled("inner", "Plain")], ..good.clone() },
        ElectrostaticInput { dielectrics: vec![filled("inner", "Glass")], ..good.clone() },
        ElectrostaticInput { dielectrics: vec![filled("inner", "Two"), filled("inner", "Five")], ..good.clone() },
    ] {
        let e = refused(i.clone());
        assert!(!matches!(e, Error::Internal(_)), "{i:?}: {e}");
    }
    assert!(matches!(refused(with((0..=MAX_CONDUCTORS).map(|_| at("low", 0.0)).collect())), Error::Limit(_)));
    // Beyond the axis.
    let left = grid([2, 2], None, |[s, t]| [s - 0.5, t]);
    assert!(solve_electrostatic(&left, &ElectrostaticInput { section: Some(Extent::Revolved), ..good.clone() }, &Limits::default()).is_err());
    for limits in [
        Limits { max_dofs: 3, ..Limits::default() },
        Limits { max_factor_entries: 3, ..Limits::default() },
        Limits { max_result_values: 3, ..Limits::default() },
    ] {
        assert!(matches!(solve_electrostatic(&m, &good, &limits), Err(Error::Limit(_))));
    }
    // A part that touches no conductor.
    let mut apart = m.clone();
    for (l, xyz) in [(900, [5.0, 0.0, 0.0]), (901, [6.0, 0.0, 0.0]), (902, [5.0, 1.0, 0.0])] {
        apart.set_node(l, xyz).unwrap();
    }
    apart.set_element(900, ElementKind::Tri3, vec![900, 901, 902]).unwrap();
    assert!(matches!(solve_electrostatic(&apart, &good, &Limits::default()), Err(Error::Singular(_))));
}
