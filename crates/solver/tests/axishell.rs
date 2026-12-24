//! The axisymmetric shell (two- and three-node meridians) against closed forms: membrane states of
//! a closed cylinder and a sphere under pressure, the bending boundary layer of a long cylinder
//! under an edge moment and an edge shear (Timoshenko & Woinowsky-Krieger 1959, §114), and the
//! breathing frequency of a cylinder; and the three-node one against NAFEMS LE7. Run with
//! `--nocapture` to see the errors.

use std::f64::consts::PI;

use fieldcraft_model::{
    BoundaryCondition, Distribution, Elastic, ElementEdge, ElementKind, Formulation, Load, Material, Model, Procedure, Section, SectionKind, Set,
    Step, Symmetry, Target,
};
use fieldcraft_solver::{FrequencyOptions, Limits, StaticResult, solve_frequency, solve_static};

const YOUNG: f64 = 2.0e11;
const POISSON: f64 = 0.3;
const DENSITY: f64 = 7800.0;

/// A meridian of beam2 elements through `points`: [`meridian_of`] order 1.
fn meridian(points: &[[f64; 2]], t: f64, procedure: Procedure) -> Model {
    meridian_of(1, points, t, procedure)
}

/// A meridian of beam2 (`order` 1) or beam3 (2, every other point a middle node) elements through
/// `points` (x = r, y = axial), nodes 1, 2, … in order, one axisymmetric shell section of
/// thickness `t`, the sets `all`, `skin` (every element's edge) and a node set per end, `first`
/// and `last`, and one step.
fn meridian_of(order: u32, points: &[[f64; 2]], t: f64, procedure: Procedure) -> Model {
    let mut m = Model::default();
    for (i, p) in points.iter().enumerate() {
        m.set_node(i as u32 + 1, [p[0], p[1], 0.0]).unwrap();
    }
    let last = points.len() as u32;
    let n = (last - 1) / order;
    assert_eq!(n * order, last - 1, "whole elements");
    for e in 1..=n {
        if order == 1 {
            m.set_element(e, ElementKind::Beam2, vec![e, e + 1]).unwrap();
        } else {
            m.set_element(e, ElementKind::Beam3, vec![2 * e - 1, 2 * e + 1, 2 * e]).unwrap();
        }
    }
    m.add_set("all", Set { elements: (1..=n).collect(), ..Set::default() }).unwrap();
    m.add_set("skin", Set { edges: (1..=n).map(|e| ElementEdge { element: e, edge: 1 }).collect(), ..Set::default() }).unwrap();
    m.add_set("first", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_set("last", Set { nodes: vec![last], ..Set::default() }).unwrap();
    let elastic = Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON });
    m.add_material("Steel", Material { elastic, density: Some(DENSITY), ..Material::default() }).unwrap();
    let kind = SectionKind::AxisymmetricShell { thickness: t };
    m.add_section("wall", Section { set: "all".into(), material: "Steel".into(), kind, formulation: Formulation::default(), reference_point: None })
        .unwrap();
    m.add_step(Step::new("Step", procedure), None).unwrap();
    m
}

fn bc(m: &mut Model, name: &str, bc: BoundaryCondition) {
    m.add_boundary_condition(name, bc).unwrap();
    m.set_boundary_condition_active("Step", name, true).unwrap();
}

fn load(m: &mut Model, name: &str, l: Load) {
    m.add_load(name, l).unwrap();
    m.set_load_active("Step", name, true).unwrap();
}

/// Hold the degrees of freedom `dofs` (1 = Ux, 2 = Uy, 6 = Rz) of a node set.
fn hold(m: &mut Model, name: &str, set: &str, dofs: &[usize]) {
    let mut values = [None; 6];
    for d in dofs {
        values[d - 1] = Some(0.0);
    }
    bc(m, name, BoundaryCondition::Displacement { target: Target::Set(set.into()), values });
}

fn static_step() -> Procedure {
    Procedure::Static {}
}

fn solve(m: &Model) -> StaticResult {
    solve_static(m, Some("Step"), &Limits::default()).unwrap()
}

fn node(r: &StaticResult, label: u32) -> usize {
    r.nodes.binary_search(&label).unwrap()
}

/// A closed cylinder (R, t, length L) under internal pressure p, the end caps' pull p π R² on the
/// top edge and the bottom held axially: the membrane state σ_θ = p R/t, σ_z = p R/(2t),
/// u_r = p R² (1 − ν/2)/(E t), with no bending, reproduced exactly by any mesh.
#[test]
fn a_closed_cylinder_under_pressure_is_the_membrane_state() {
    let (radius, t, length, p) = (0.8, 0.01, 1.5, 2.0e6);
    for (order, n) in [(1, 1usize), (1, 7), (2, 1), (2, 5)] {
        let ends = |i: usize| length * (i as f64 / n as f64).powf(1.3);
        let points: Vec<[f64; 2]> = if order == 1 {
            (0..=n).map(|i| [radius, ends(i)]).collect()
        } else {
            (0..=2 * n).map(|i| [radius, (ends(i / 2) + ends(i.div_ceil(2))) / 2.0]).collect()
        };
        let mut m = meridian_of(order, &points, t, static_step());
        // The meridian goes up: its normal points out, so the internal pressure pushes along it.
        load(&mut m, "inside", Load::Pressure { set: "skin".into(), magnitude: -p });
        load(
            &mut m,
            "cap",
            Load::Force { target: Target::Set("last".into()), vector: [0.0, p * PI * radius * radius, 0.0], distribution: Distribution::Total },
        );
        hold(&mut m, "bottom", "first", &[2]);
        let r = solve(&m);
        let hoop = p * radius / t;
        let ur = p * radius * radius * (1.0 - POISSON / 2.0) / (YOUNG * t);
        for (i, label) in r.nodes.iter().enumerate() {
            let u = r.displacement[i];
            assert!((u[0] / ur - 1.0).abs() < 1e-9 && r.rotation[i][2].abs() < 1e-9 * ur / length, "{n}: node {label}: {u:?}");
            let s = r.stress[i];
            assert!((s[2] / hoop - 1.0).abs() < 1e-9 && (s[1] / (hoop / 2.0) - 1.0).abs() < 1e-9 && s[0].abs() < 1e-9 * hoop, "{n}: {s:?}");
        }
        for shell in &r.shells {
            for f in &shell.stress.forces {
                assert!(f[3].abs() < 1e-9 * p * t * t && f[6].abs() < 1e-9 * p * t, "{n}: bending {f:?}");
            }
        }
        // The pressure on the wall totals nothing axially; the reaction takes the caps' pull.
        assert!((r.reaction_total[1] + p * PI * radius * radius).abs() < 1e-9 * p * radius * radius);
    }
}

/// A sphere (R, t) under internal pressure p, a quarter meridian from the equator (held
/// axially) to the pole (held radially), both held against rotation: the membrane stress
/// p R/(2t) and radial displacement p R² (1 − ν)/(2 E t). The frustums are chords of the circle,
/// so the error falls as the square of the element angle.
#[test]
fn a_sphere_under_pressure_converges_to_the_membrane_state() {
    let (radius, t, p) = (1.0, 0.01, 1.0e6);
    let stress = p * radius / (2.0 * t);
    let ur = p * radius * radius * (1.0 - POISSON) / (2.0 * YOUNG * t);
    let mut errors = Vec::new();
    for n in [16usize, 32, 64] {
        let points: Vec<[f64; 2]> = (0..=n)
            .map(|i| {
                let phi = PI / 2.0 * i as f64 / n as f64;
                [if i == n { 0.0 } else { radius * phi.cos() }, radius * phi.sin()]
            })
            .collect();
        let mut m = meridian(&points, t, static_step());
        load(&mut m, "inside", Load::Pressure { set: "skin".into(), magnitude: -p });
        bc(&mut m, "equator", BoundaryCondition::Symmetry { target: Target::Set("first".into()), plane: Symmetry::Y });
        bc(&mut m, "pole", BoundaryCondition::Symmetry { target: Target::Set("last".into()), plane: Symmetry::X });
        let r = solve(&m);
        let equator = node(&r, 1);
        let middle = node(&r, n as u32 / 2 + 1);
        let e_u = r.displacement[equator][0] / ur - 1.0;
        let e_hoop = r.stress[middle][2] / stress - 1.0;
        let e_meridian = r.stress[equator][1] / stress - 1.0;
        eprintln!("sphere n = {n}: u_r {e_u:.3e}, hoop {e_hoop:.3e}, meridional {e_meridian:.3e}");
        errors.push(e_u.abs().max(e_hoop.abs()).max(e_meridian.abs()));
    }
    for w in errors.windows(2) {
        let order = (w[0] / w[1]).log2();
        assert!(order > 1.8, "order {order}: {errors:?}");
    }
    assert!(errors[2] < 2e-3, "{errors:?}");
}

/// The sphere of [`a_sphere_under_pressure_converges_to_the_membrane_state`] with three-node
/// elements, whose parabolas follow the circle: 8 elements are closer than 64 frustums, and the
/// error falls as the fourth power of the element angle.
#[test]
fn a_sphere_of_three_node_elements_converges_at_fourth_order() {
    let (radius, t, p) = (1.0, 0.01, 1.0e6);
    let stress = p * radius / (2.0 * t);
    let ur = p * radius * radius * (1.0 - POISSON) / (2.0 * YOUNG * t);
    let mut errors = Vec::new();
    for n in [8usize, 16, 32] {
        let points: Vec<[f64; 2]> = (0..=2 * n)
            .map(|i| {
                let phi = PI / 4.0 * i as f64 / n as f64;
                [if i == 2 * n { 0.0 } else { radius * phi.cos() }, radius * phi.sin()]
            })
            .collect();
        let mut m = meridian_of(2, &points, t, static_step());
        load(&mut m, "inside", Load::Pressure { set: "skin".into(), magnitude: -p });
        bc(&mut m, "equator", BoundaryCondition::Symmetry { target: Target::Set("first".into()), plane: Symmetry::Y });
        bc(&mut m, "pole", BoundaryCondition::Symmetry { target: Target::Set("last".into()), plane: Symmetry::X });
        let r = solve(&m);
        let (equator, middle) = (node(&r, 1), node(&r, n as u32 + 1));
        let e_u = r.displacement[equator][0] / ur - 1.0;
        let e_hoop = r.stress[middle][2] / stress - 1.0;
        let e_meridian = r.stress[equator][1] / stress - 1.0;
        eprintln!("sphere, beam3, n = {n}: u_r {e_u:.3e}, hoop {e_hoop:.3e}, meridional {e_meridian:.3e}");
        errors.push(e_u.abs());
        assert!(e_hoop.abs() < 2e-3 && e_meridian.abs() < 2e-3, "{n}: {e_hoop:e} {e_meridian:e}");
    }
    for w in errors.windows(2) {
        let order = (w[0] / w[1]).log2();
        assert!(order > 3.8, "order {order}: {errors:?}");
    }
    assert!(errors[0] < 1e-4, "{errors:?}");
}

/// The edge of a long cylinder under a moment M₀ or a shear Q₀ per unit length of the
/// circumference. Thin-shell theory (Timoshenko & Woinowsky-Krieger 1959, §114): with
/// β⁴ = 3 (1 − ν²)/(R² t²) and D = E t³/(12 (1 − ν²)), the edge deflection and rotation are
/// M₀/(2 β² D) and M₀/(β D), or Q₀/(2 β³ D) and Q₀/(2 β² D), and a shear's deflection decays as
/// e^(−βx) cos βx. Shear deformation adds about (β t)²/(5 (1 − ν)) relative, 5·10⁻⁴ here.
#[test]
fn a_cylinder_edge_load_decays_as_the_bending_boundary_layer() {
    let (radius, t) = (1.0f64, 0.001f64);
    let beta = (3.0 * (1.0 - POISSON * POISSON)).powf(0.25) / (radius * t).sqrt();
    let d = YOUNG * t.powi(3) / (12.0 * (1.0 - POISSON * POISSON));
    let length = 12.0 / beta;
    let ring = 2.0 * PI * radius;
    // Two three-node elements per 1/β do what forty two-node ones do.
    for (order, per_decay) in [(1, 20usize), (1, 40), (2, 2), (2, 4)] {
        let n = 12 * per_decay * order as usize;
        let points: Vec<[f64; 2]> = (0..=n).map(|i| [radius, length * i as f64 / n as f64]).collect();
        let edge = |vector: [f64; 3], moment: bool| {
            let mut m = meridian_of(order, &points, t, static_step());
            hold(&mut m, "far", "last", &[2]);
            let target = Target::Set("first".into());
            let l = if moment {
                Load::Moment { target, vector, distribution: Distribution::Total }
            } else {
                Load::Force { target, vector, distribution: Distribution::Total }
            };
            load(&mut m, "edge", l);
            solve(&m)
        };
        let (m0, q0) = (1.0, 1.0);
        let r = edge([0.0, 0.0, m0 * ring], true);
        let i = node(&r, 1);
        let (w, theta) = (r.displacement[i][0], r.rotation[i][2]);
        let (ew, et) = (w.abs() / (m0 / (2.0 * beta * beta * d)) - 1.0, theta.abs() / (m0 / (beta * d)) - 1.0);
        let r = edge([q0 * ring, 0.0, 0.0], false);
        let w0 = r.displacement[i][0];
        let (sw, st) = (w0 / (q0 / (2.0 * beta.powi(3) * d)) - 1.0, r.rotation[i][2].abs() / (q0 / (2.0 * beta * beta * d)) - 1.0);
        // The decay of the shear's deflection along the first two wavelengths.
        let mut profile = 0.0f64;
        for (k, label) in r.nodes.iter().enumerate() {
            let x = points[*label as usize - 1][1];
            if beta * x < 4.0 * PI {
                profile = profile.max((r.displacement[k][0] / w0 - (-beta * x).exp() * (beta * x).cos()).abs());
            }
        }
        eprintln!(
            "cylinder edge, order {order}, {per_decay} per 1/β: moment w {ew:.3e} θ {et:.3e}; shear w {sw:.3e} θ {st:.3e}; profile {profile:.3e}"
        );
        assert!(w0 > 0.0, "an outward edge force moves the edge out");
        for e in [ew, et, sw, st, profile] {
            assert!(e.abs() < 2e-3, "{per_decay}: {e:e}");
        }
    }
}

/// A cylinder held axially and against rotation at every node breathes uniformly in its first
/// mode, at ω² = E/(ρ R² (1 − ν²)): a mode the frustums represent exactly. (With the rotations
/// free the generators tilt, u_r linear and θ uniform, which the rotary inertia lowers below the
/// ring frequency by about t²/(2 L²).)
#[test]
fn a_cylinder_breathes_at_the_ring_frequency() {
    let (radius, t, length) = (0.5, 0.02, 0.4);
    let n = 8;
    let points: Vec<[f64; 2]> = (0..=n).map(|i| [radius, length * i as f64 / n as f64]).collect();
    for order in [1, 2] {
        let mut m = meridian_of(order, &points, t, Procedure::Frequency { modes: 1, min_hz: None, max_hz: None });
        m.add_set("nodes", Set { nodes: (1..=n as u32 + 1).collect(), ..Set::default() }).unwrap();
        hold(&mut m, "axial", "nodes", &[2, 6]);
        let f = solve_frequency(&m, None, &FrequencyOptions::default(), &Limits::default()).unwrap();
        let mass = DENSITY * t * 2.0 * PI * radius * length;
        assert!((f.total_mass - mass).abs() < 1e-12 * mass, "{} vs {mass}", f.total_mass);
        let exact = (YOUNG / (DENSITY * radius * radius * (1.0 - POISSON * POISSON))).sqrt() / (2.0 * PI);
        let error = f.modes[0].frequency / exact - 1.0;
        eprintln!("breathing frequency {} (exact {exact}), error {error:.3e}", f.modes[0].frequency);
        assert!(error.abs() < 1e-9, "order {order}: {error:e}");
    }
}

/// NAFEMS LE7 (The Standard NAFEMS Benchmarks, TNSB Rev. 3, 1990) with three-node meridians: the
/// vessel of `tests/oracle/nafems-le7-axisymmetric-shell`, a cylinder closed by a hemispherical
/// cap under an internal pressure of 1 MPa, whose axial stress on the outer surface at D
/// (y = 1.4034) is 25.86 MPa by thin-shell theory. Far from the junction the wall is in its
/// membrane state, p R/(2t) = 20 MPa.
#[test]
fn nafems_le7_with_three_node_elements() {
    let (radius, t, p, per_metre) = (1.0f64, 0.025f64, 1.0e6, 40.0f64);
    let mut points: Vec<[f64; 2]> = Vec::new();
    let mut d = 0;
    for (from, to) in [(0.0, 1.1136), (1.1136, 1.4034), (1.4034, 1.5)] {
        let n = 2 * (((to - from) * per_metre).round() as usize).max(1);
        if from == 1.4034 {
            d = points.len() as u32 + 1;
        }
        points.extend((0..n).map(|i| [radius, from + (to - from) * i as f64 / n as f64]));
    }
    let n = 2 * (PI / 2.0 * per_metre).round() as usize;
    points.extend((0..=n).map(|i| {
        let phi = PI / 2.0 * i as f64 / n as f64;
        [if i == n { 0.0 } else { radius * phi.cos() }, 1.5 + radius * phi.sin()]
    }));
    // The test's steel is 200 GPa for the benchmark's 210: the stresses do not depend on it.
    let mut m = meridian_of(2, &points, t, static_step());
    load(&mut m, "inside", Load::Pressure { set: "skin".into(), magnitude: -p });
    bc(&mut m, "F", BoundaryCondition::Symmetry { target: Target::Set("first".into()), plane: Symmetry::Y });
    bc(&mut m, "A", BoundaryCondition::Symmetry { target: Target::Set("last".into()), plane: Symmetry::X });
    let r = solve(&m);
    let (at_d, at_f) = (r.stress[node(&r, d)][1], r.stress[node(&r, 1)][1]);
    eprintln!("LE7, beam3, {per_metre} per metre: σ_yy at D {at_d:.5e} ({:.3e}), at F {at_f:.5e}", at_d / 25.86e6 - 1.0);
    assert!((at_d / 25.86e6 - 1.0).abs() < 0.01, "{at_d:e}");
    assert!((at_f / 20.0e6 - 1.0).abs() < 1e-4, "{at_f:e}");
}

/// Buckling and nonlinear steps refuse axisymmetric shells by name.
#[test]
fn axisymmetric_shells_are_refused_where_they_have_no_formulation() {
    let points = [[1.0, 0.0], [1.0, 0.5], [1.0, 1.0]];
    for (procedure, refused, what) in [
        (Procedure::Buckle { modes: 1, shift: None }, "axisymmetric shells", "buckling"),
        (Procedure::NonlinearStatic(fieldcraft_model::NonlinearStatic::default()), "shells and beams", "large rotations"),
    ] {
        let mut m = meridian(&points, 0.01, procedure.clone());
        hold(&mut m, "bottom", "first", &[1, 2, 6]);
        load(&mut m, "pull", Load::Force { target: Target::Set("last".into()), vector: [0.0, -1.0, 0.0], distribution: Distribution::Total });
        let e = match procedure {
            Procedure::Buckle { .. } => fieldcraft_solver::solve_buckle(&m, Some("Step"), &Limits::default()).map(|_| ()),
            _ => fieldcraft_solver::solve_nonlinear(&m, Some("Step"), &Limits::default()).map(|_| ()),
        };
        let message = e.unwrap_err().to_string();
        assert!(message.contains(refused) && message.contains(what), "{message}");
    }
}
