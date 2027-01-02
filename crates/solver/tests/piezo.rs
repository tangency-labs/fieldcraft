//! Piezoelectric statics ([`fieldcraft_solver::piezo`]) against closed forms of the constitutive
//! law of ANSI/IEEE Std 176-1987, for a ceramic whose stiffness is isotropic.
//!
//! - **Free blocks and discs**: in a uniform field E the strains are d E, and an electrode of area
//!   A at the voltage V across the thickness t holds εᵀ A V/t.
//! - **A squeezed block**: under the pressure p it gives the charge d₃₃ p A to a short circuit, or
//!   the voltage d₃₃ p t/εᵀ₃₃ to an open one, and is stiffer when open.
//! - **A series bimorph in plane strain**, two layers of opposite poling and total thickness h with
//!   V across both. The displacement field 𝔻 is the same through the thickness, and the axial force
//!   and the moment vanish, so with Y′ = Y/(1 − ν²), d′ = d₃₁(1 + ν), ε′ = εᵀ₃₃ − Y d₃₁² and
//!   k² = d′² Y′/ε′ the curvature is (3 d′V/h²)/(1 + k²/(4(1 − k²))): bending charges the layers,
//!   which softens the bending.

mod common;

use std::f64::consts::PI;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Electrode, ElectrodeCondition, Error, Limits, PiezoInput, PiezoRegion, PiezoResult, solve_piezoelectric};

const YOUNG: f64 = 60e9;
const POISSON: f64 = 0.3;
const D31: f64 = -170e-12;
const D33: f64 = 370e-12;
const D15: f64 = 580e-12;
const ACROSS: f64 = 1700.0;
const ALONG: f64 = 1800.0;
const VACUUM: f64 = 8.854_187_812_8e-12;

fn region(set: &str, poling: [f64; 3]) -> PiezoRegion {
    PiezoRegion { set: set.into(), poling, d31: D31, d33: D33, d15: D15, permittivity: [ACROSS, ALONG] }
}

fn volts(set: &str, v: f64) -> Electrode {
    Electrode { set: set.into(), condition: ElectrodeCondition::Voltage(v) }
}

fn charge(set: &str, q: f64) -> Electrode {
    Electrode { set: set.into(), condition: ElectrodeCondition::Charge(q) }
}

fn solve(m: &Model, regions: Vec<PiezoRegion>, electrodes: Vec<Electrode>) -> PiezoResult {
    let r = solve_piezoelectric(m, Some("Step"), &PiezoInput { regions, electrodes }, &Limits::default()).unwrap();
    // Every node of the mesh answers, so that comparisons node by node leave none out.
    let meshed: std::collections::BTreeSet<u32> = m.elements().values().flat_map(|e| e.nodes.iter().copied()).collect();
    assert!(meshed.iter().all(|n| r.nodes.contains(n)), "{} of {} nodes", r.nodes.len(), meshed.len());
    assert_eq!([r.displacement.len(), r.potential.len()], [r.nodes.len(); 2]);
    r
}

fn close(got: f64, want: f64, tolerance: f64) {
    assert!((got / want - 1.0).abs() < tolerance, "{got} against {want}");
}

const SIZE: [f64; 3] = [0.01, 0.006, 0.002];

fn block(kind: ElementKind, formulation: Formulation) -> Grid {
    divided([2, 2, 2], kind, formulation)
}

fn divided(n: [usize; 3], kind: ElementKind, formulation: Formulation) -> Grid {
    let mut g = grid(n, kind, |p| [0, 1, 2].map(|k| SIZE[k] * p[k]));
    g.define(iso(YOUNG, POISSON), None, formulation, Procedure::Static {});
    g.face_set("bottom", |p| near(p[2], 0.0));
    g.face_set("top", |p| near(p[2], 1.0));
    g
}

/// Free to strain evenly from the origin.
fn free_block(kind: ElementKind, formulation: Formulation) -> Grid {
    let mut g = block(kind, formulation);
    g.symmetry("x", Symmetry::X, |p| near(p[0], 0.0));
    g.symmetry("y", Symmetry::Y, |p| near(p[1], 0.0));
    g.symmetry("z", Symmetry::Z, |p| near(p[2], 0.0));
    g
}

/// Every node moves by `strain` times its place, plus `shear` z along X.
fn check_motion(m: &Model, r: &PiezoResult, strain: [f64; 3], shear: f64) {
    let largest = strain.iter().fold(shear.abs(), |a, s| a.max(s.abs())) * 0.01;
    for (n, u) in r.nodes.iter().zip(&r.displacement) {
        let x = m.node(*n).unwrap().xyz;
        for c in 0..3 {
            let want = strain[c] * x[c] + if c == 0 { shear * x[2] } else { 0.0 };
            assert!((u[c] - want).abs() < 1e-7 * largest, "node {n} component {c}: {} against {want}", u[c]);
        }
    }
}

#[test]
fn a_voltage_strains_a_free_block_and_shears_one_poled_across() {
    let (v, area) = (200.0, SIZE[0] * SIZE[1]);
    let field = -v / SIZE[2];
    // The others are refused: `formulations_without_their_coupling_are_refused`.
    for (kind, formulation, name) in variants().into_iter().filter(|(_, f, _)| *f == full()) {
        println!("{name}");
        let g = free_block(kind, formulation);
        let r = solve(&g.model, vec![region("all", [0.0, 0.0, 1.0])], vec![volts("bottom", 0.0), volts("top", v)]);
        check_motion(&g.model, &r, [D31 * field, D31 * field, D33 * field], 0.0);
        let q = ALONG * VACUUM * area * v / SIZE[2];
        close(r.electrodes[1].charge, q, 1e-7);
        close(r.electrodes[0].charge, -q, 1e-7);
        close(r.max_field.1, v / SIZE[2], 1e-7);
        for (n, p) in r.nodes.iter().zip(&r.potential) {
            assert!((p.unwrap() - v * g.param[n][2]).abs() < 1e-7 * v, "{name} node {n}: {p:?}");
        }
        // The same charge on the electrode asks for the same voltage.
        let back = solve(&g.model, vec![region("all", [0.0, 0.0, 1.0])], vec![volts("bottom", 0.0), charge("top", q)]);
        close(back.electrodes[1].voltage, v, 1e-7);
        assert_eq!(back.electrodes[1].charge, q);

        let mut g = block(kind, formulation);
        g.fixed("held", |p| near(p[2], 0.0));
        let r = solve(&g.model, vec![region("all", [3.0, 0.0, 0.0])], vec![volts("bottom", 0.0), volts("top", v)]);
        check_motion(&g.model, &r, [0.0; 3], D15 * field);
        close(r.electrodes[1].charge, ACROSS * VACUUM * area * v / SIZE[2], 1e-7);
    }
}

/// The electric coupling is not condensed with the incompatible modes, nor integrated at a reduced stiffness's points,
/// which a field that is not even would show: refused, not answered wrongly.
#[test]
fn formulations_without_their_coupling_are_refused() {
    let input = PiezoInput { regions: vec![region("all", [0.0, 0.0, 1.0])], electrodes: vec![volts("bottom", 0.0), volts("top", 200.0)] };
    for (kind, formulation, name) in [(ElementKind::Hex8, incompatible(), "IncompatibleModes"), (ElementKind::Hex20, reduced(), "Reduced")] {
        let g = free_block(kind, formulation);
        let refused = solve_piezoelectric(&g.model, Some("Step"), &input, &Limits::default()).unwrap_err();
        assert!(format!("{refused:?}").contains(&format!("piezoelectricity in the {name} formulation")), "{refused:?}");
    }
}

/// A set whose labels a remesh has given to other elements names no region and no electrode until it is defined again.
#[test]
fn stale_sets_are_refused() {
    for stale in ["ceramic", "top"] {
        let mut g = free_block(ElementKind::Hex8, full());
        // The section needs its own set: a stale one that it used would be refused before this.
        let elements = g.model.set("all").unwrap().elements.clone();
        g.model.add_set("ceramic", Set { elements, ..Set::default() }).unwrap();
        g.model.mark_sets_stale(&[stale.to_string()], "the mesh was replaced");
        let input = PiezoInput { regions: vec![region("ceramic", [0.0, 0.0, 1.0])], electrodes: vec![volts("bottom", 0.0), volts("top", 200.0)] };
        let refused = solve_piezoelectric(&g.model, Some("Step"), &input, &Limits::default()).unwrap_err().to_string();
        assert!(refused.contains(stale) && refused.contains("define it again"), "{refused}");
    }
}

#[test]
fn a_squeezed_block_gives_a_charge_or_a_voltage() {
    let p = 3e6;
    for kind in [ElementKind::Hex8, ElementKind::Hex20, ElementKind::Tet10] {
        let mut g = free_block(kind, full());
        g.load("squeeze", Load::Pressure { set: "top".into(), magnitude: p });
        let short = solve(&g.model, vec![region("all", [0.0, 0.0, 1.0])], vec![volts("bottom", 0.0), volts("top", 0.0)]);
        close(short.electrodes[1].charge, D33 * p * SIZE[0] * SIZE[1], 1e-7);
        check_motion(&g.model, &short, [POISSON * p / YOUNG, POISSON * p / YOUNG, -p / YOUNG], 0.0);

        let open = solve(&g.model, vec![region("all", [0.0, 0.0, 1.0])], vec![volts("bottom", 0.0), charge("top", 0.0)]);
        let field = D33 * p / (ALONG * VACUUM);
        close(open.electrodes[1].voltage, -field * SIZE[2], 1e-7);
        let across = POISSON * p / YOUNG + D31 * field;
        check_motion(&g.model, &open, [across, across, -p / YOUNG + D33 * field], 0.0);
        // A bare face reads the same voltage as an open electrode here, where the field is even.
        let bare = solve(&g.model, vec![region("all", [0.0, 0.0, 1.0])], vec![volts("bottom", 0.0)]);
        let top = g.nodes_where(|p| near(p[2], 1.0))[0];
        let at = bare.nodes.iter().position(|n| *n == top).unwrap();
        close(bare.potential[at].unwrap(), open.electrodes[1].voltage, 1e-7);
    }
}

/// Held at every node a ceramic strains nowhere, and is a capacitor of the clamped permittivity
/// εˢ₃₃ = εᵀ₃₃ − (2 d₃₁ e₃₁ + d₃₃ e₃₃), with e = d c. Without a displacement to solve for, the potentials
/// inside are; in one layer between two voltages not even those, and the charges still come out.
#[test]
fn a_block_held_everywhere_is_a_clamped_capacitor() {
    let c = YOUNG / ((1.0 + POISSON) * (1.0 - 2.0 * POISSON));
    let (c13, c33) = (POISSON * c, (1.0 - POISSON) * c);
    // c₁₁ + c₁₂ = c.
    let (e31, e33) = (c * D31 + c13 * D33, 2.0 * c13 * D31 + c33 * D33);
    let clamped = ALONG * VACUUM - (2.0 * D31 * e31 + D33 * e33);
    let v = 200.0;
    let q = clamped * SIZE[0] * SIZE[1] * v / SIZE[2];
    for (n, kind) in [([2, 2, 2], ElementKind::Hex8), ([2, 2, 2], ElementKind::Hex20), ([1, 1, 1], ElementKind::Hex8)] {
        let mut g = divided(n, kind, full());
        g.fixed("held", |_| true);
        for top in [volts("top", v), charge("top", q)] {
            let r = solve(&g.model, vec![region("all", [0.0, 0.0, 1.0])], vec![volts("bottom", 0.0), top]);
            close(r.electrodes[1].voltage, v, 1e-9);
            close(r.electrodes[1].charge, q, 1e-9);
            close(r.electrodes[0].charge, -q, 1e-9);
            close(r.max_field.1, v / SIZE[2], 1e-9);
            assert!(r.displacement.iter().flatten().all(|u| *u == 0.0));
            for (n, p) in r.nodes.iter().zip(&r.potential) {
                assert!((p.unwrap() - v * g.param[n][2]).abs() < 1e-9 * v, "node {n}: {p:?}");
            }
        }
    }
}

/// Two layers of opposite poling around a driven electrode both lengthen, by d₃₃ V each, however
/// thick they are.
#[test]
fn a_stack_adds_its_layers() {
    let v = 150.0;
    let mut g = free_block(ElementKind::Hex20, full());
    for (name, low, high) in [("lower", 0.0, 0.5), ("upper", 0.5, 1.0)] {
        let inside = |n: &u32| g.param[n][2] >= low - 1e-9 && g.param[n][2] <= high + 1e-9;
        let elements = g.model.elements().iter().filter(|(_, e)| e.nodes.iter().all(inside)).map(|(l, _)| *l).collect();
        g.model.add_set(name, Set { elements, ..Set::default() }).unwrap();
    }
    g.node_set("middle", |p| near(p[2], 0.5));
    let regions = vec![region("lower", [0.0, 0.0, -1.0]), region("upper", [0.0, 0.0, 1.0])];
    let r = solve(&g.model, regions.clone(), vec![volts("bottom", 0.0), volts("middle", v), volts("top", 0.0)]);
    let field = v / (0.5 * SIZE[2]);
    check_motion(&g.model, &r, [D31 * field, D31 * field, D33 * field], 0.0);
    let q = 2.0 * ALONG * VACUUM * SIZE[0] * SIZE[1] * field;
    close(r.electrodes[1].charge, q, 1e-7);
    let back = solve(&g.model, regions, vec![volts("bottom", 0.0), charge("middle", q), volts("top", 0.0)]);
    close(back.electrodes[1].voltage, v, 1e-7);
}

/// A 2D grid of `n` cells on `size`, with sets `bottom` and `top` of edges, `all`, and `lower` and
/// `upper` halves.
fn sheet(n: [usize; 2], kind: ElementKind, size: [f64; 2], section: SectionKind) -> Model {
    let mut m = Model::default();
    let label = |i: [usize; 2]| (1 + i[0] + (2 * n[0] + 1) * i[1]) as u32;
    let mut halves: [Vec<u32>; 2] = Default::default();
    let mut next = 1;
    for y in 0..n[1] {
        for x in 0..n[0] {
            let at = |d: [usize; 2]| [2 * x + d[0], 2 * y + d[1]];
            let polygons: Vec<Vec<[usize; 2]>> = match kind {
                ElementKind::Quad4 | ElementKind::Quad8 => vec![vec![[0, 0], [2, 0], [2, 2], [0, 2]]],
                _ => vec![vec![[0, 0], [2, 0], [2, 2]], vec![[0, 0], [2, 2], [0, 2]]],
            };
            for corners in polygons {
                let mut places: Vec<[usize; 2]> = corners.iter().map(|c| at(*c)).collect();
                if kind.is_quadratic() {
                    for e in kind.edges() {
                        let (a, b) = (corners[e[0]], corners[e[1]]);
                        places.push(at([(a[0] + b[0]) / 2, (a[1] + b[1]) / 2]));
                    }
                }
                for i in &places {
                    let xyz = [size[0] * i[0] as f64 / (2 * n[0]) as f64, size[1] * i[1] as f64 / (2 * n[1]) as f64, 0.0];
                    m.set_node(label(*i), xyz).unwrap();
                }
                m.set_element(next, kind, places.iter().map(|i| label(*i)).collect()).unwrap();
                halves[usize::from(2 * y >= n[1])].push(next);
                next += 1;
            }
        }
    }
    let edges = |m: &Model, y: f64| {
        let on = |n: &u32| (m.node(*n).unwrap().xyz[1] - y).abs() < 1e-9 * size[1];
        let mut out = Vec::new();
        for (l, e) in m.elements() {
            for (i, edge) in e.kind.edges().iter().enumerate() {
                if edge.iter().all(|k| on(&e.nodes[*k])) {
                    out.push(ElementEdge { element: *l, edge: i as u8 + 1 });
                }
            }
        }
        out
    };
    let (bottom, top) = (edges(&m, 0.0), edges(&m, size[1]));
    m.add_set("bottom", Set { edges: bottom, ..Set::default() }).unwrap();
    m.add_set("top", Set { edges: top, ..Set::default() }).unwrap();
    m.add_set("all", Set { elements: (1..next).collect(), ..Set::default() }).unwrap();
    let [lower, upper] = halves;
    m.add_set("lower", Set { elements: lower, ..Set::default() }).unwrap();
    m.add_set("upper", Set { elements: upper, ..Set::default() }).unwrap();
    m.add_material("Mat", Material { elastic: Some(iso(YOUNG, POISSON)), ..Material::default() }).unwrap();
    let section = Section { set: "all".into(), material: "Mat".into(), kind: section, formulation: full(), reference_point: None };
    m.add_section("section", section).unwrap();
    m.add_step(Step::new("Step", Procedure::Static {}), None).unwrap();
    m
}

fn hold(m: &mut Model, name: &str, plane: Symmetry, f: impl Fn([f64; 3]) -> bool) {
    let nodes = m.nodes().iter().filter(|(_, n)| f(n.xyz)).map(|(l, _)| *l).collect();
    m.add_set(name, Set { nodes, ..Set::default() }).unwrap();
    m.add_boundary_condition(name, BoundaryCondition::Symmetry { target: Target::Set(name.into()), plane }).unwrap();
    m.set_boundary_condition_active("Step", name, true).unwrap();
}

#[test]
fn a_disc_strains_and_charges() {
    let (radius, thickness, v) = (0.01, 0.002, 100.0);
    for kind in [ElementKind::Quad4, ElementKind::Quad8, ElementKind::Tri6] {
        let mut m = sheet([4, 2], kind, [radius, thickness], SectionKind::Axisymmetric { twist: false });
        hold(&mut m, "axis", Symmetry::X, |x| x[0] == 0.0);
        hold(&mut m, "base", Symmetry::Y, |x| x[1] == 0.0);
        let r = solve(&m, vec![region("all", [0.0, 1.0, 0.0])], vec![volts("bottom", 0.0), volts("top", v)]);
        let field = -v / thickness;
        check_motion(&m, &r, [D31 * field, D33 * field, 0.0], 0.0);
        close(r.electrodes[1].charge, ALONG * VACUUM * PI * radius * radius * v / thickness, 1e-7);
    }
}

#[test]
fn a_series_bimorph_bends() {
    let (length, h, v) = (0.02, 0.001, 100.0);
    let mut m = sheet([20, 4], ElementKind::Quad8, [length, h], SectionKind::PlaneStrain { thickness: 0.005 });
    hold(&mut m, "root", Symmetry::X, |x| x[0] == 0.0);
    hold(&mut m, "pin", Symmetry::Y, |x| x[0] == 0.0 && x[1] == 0.0);
    let regions = vec![region("lower", [0.0, -1.0, 0.0]), region("upper", [0.0, 1.0, 0.0])];
    let r = solve(&m, regions, vec![volts("bottom", v), volts("top", 0.0)]);
    let deflection = |x: f64| {
        let i = r.nodes.iter().position(|n| {
            let at = m.node(*n).unwrap().xyz;
            at[1] == 0.0 && (at[0] - x).abs() < 1e-9
        });
        r.displacement[i.unwrap()][1]
    };
    // Away from the free end, whose tractions vanish only on average in the closed form.
    let got = 2.0 * (deflection(0.015) - deflection(0.005)) / (0.015f64.powi(2) - 0.005f64.powi(2));
    let (young, d) = (YOUNG / (1.0 - POISSON * POISSON), D31 * (1.0 + POISSON));
    let k2 = d * d * young / (ALONG * VACUUM - YOUNG * D31 * D31);
    // The field points up; the upper layer, poled along it, shortens and the strip curls up.
    close(got, -3.0 * d * v / (h * h) / (1.0 + k2 / (4.0 * (1.0 - k2))), 1e-6);
}

#[test]
fn only_the_driven_step_loses_its_warning_of_no_load() {
    let g = free_block(ElementKind::Hex8, full());
    // The electrodes drive the solved step only: another step without loads is still warned about.
    let mut two = g.model.clone();
    two.add_step(Step { name: "Idle".into(), ..two.step("Step").unwrap().clone() }, None).unwrap();
    let input = PiezoInput { regions: vec![region("all", [0.0, 0.0, 1.0])], electrodes: vec![volts("bottom", 0.0), volts("top", 200.0)] };
    let r = solve_piezoelectric(&two, Some("Step"), &input, &Limits::default()).unwrap();
    let told: Vec<&String> = r.warnings.iter().filter(|w| w.contains("nothing loads the model")).collect();
    assert!(told.len() == 1 && told[0].contains("step `Idle`"), "{told:?}");
}

#[test]
fn what_has_no_answer_is_refused() {
    let g = free_block(ElementKind::Hex8, full());
    let refused = |regions: Vec<PiezoRegion>, electrodes: Vec<Electrode>, what: &str| {
        let e = solve_piezoelectric(&g.model, Some("Step"), &PiezoInput { regions, electrodes }, &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::Invalid(_)) && e.to_string().contains(what), "{e} should say {what}");
    };
    let good = || vec![region("all", [0.0, 0.0, 1.0])];
    refused(Vec::new(), vec![volts("top", 0.0)], "name the regions");
    refused(good(), Vec::new(), "gives a voltage");
    refused(good(), vec![charge("top", 0.0)], "gives a voltage");
    refused(good(), vec![volts("top", f64::NAN)], "finite");
    refused(good(), vec![volts("top", 0.0), volts("top", 1.0)], "touch");
    refused(good(), vec![volts("all", 0.0)], "a set of elements");
    refused(vec![region("top", [0.0, 0.0, 1.0])], vec![volts("top", 0.0)], "no elements");
    refused([good(), good()].concat(), vec![volts("top", 0.0)], "both piezoelectric regions");
    refused(vec![region("all", [0.0; 3])], vec![volts("top", 0.0)], "poling axis");
    refused(vec![PiezoRegion { d33: 1.0, ..region("all", [0.0, 0.0, 1.0]) }], vec![volts("top", 0.0)], "more energy");
}
