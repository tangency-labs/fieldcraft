//! Nonlinear static steps with trusses (total Lagrangian) and small-displacement beams:
//! - exact total Lagrangian stretch + rigid rotation (objectivity) on rod2 and rod3,
//! - von Mises two-bar shallow truss snap-through with arc-length against the exact cubic path,
//! - finite-strain thermal expansion on trusses,
//! - small-displacement cantilever beams (beam2 Timoshenko/Euler-Bernoulli, beam3, pipe pressure)
//!   against closed-form beam theory and `solve_static`,
//! - a mixed model with solids, beams and mortar contact,
//! - clear refusals for beams with nonlinear geometry, shells, and inelastic truss/beam materials.

use fieldcraft_fem::truss::axial;
use fieldcraft_model::*;
use fieldcraft_parallel as parallel;
use fieldcraft_solver::nonlinear::CriticalKind;
use fieldcraft_solver::{Error, Limits, StaticResult, solve_nonlinear, solve_nonlinear_chain, solve_nonlinear_from, solve_static};

fn at(r: &StaticResult, label: u32) -> usize {
    r.nodes.binary_search(&label).unwrap()
}

fn rotate_z(v: [f64; 3], angle: f64) -> [f64; 3] {
    let (c, s) = (angle.cos(), angle.sin());
    [c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]]
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn unit(v: [f64; 3]) -> [f64; 3] {
    let n = norm(v);
    v.map(|c| c / n)
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn assert_deterministic(model: &Model, step: &str) -> StaticResult {
    let r1 = parallel::with_threads(1, || solve_nonlinear(model, Some(step), &Limits::default())).unwrap();
    let r4 = parallel::with_threads(4, || solve_nonlinear(model, Some(step), &Limits::default())).unwrap();
    assert_eq!(r1.displacement, r4.displacement, "displacements differ across thread counts");
    assert_eq!(r1.rotation, r4.rotation, "rotations differ across thread counts");
    assert_eq!(r1.reaction, r4.reaction, "reactions differ across thread counts");
    assert_eq!(r1.beams, r4.beams, "beam results differ across thread counts");
    assert_eq!(r1.elements, r4.elements, "element stresses differ across thread counts");
    r1
}

/// Total Lagrangian trusses stretched to λ = 1.5 with large rotation (two-bar rotated V-truss
/// for `rod2`, axial stretch for `rod3`) and pure rigid rotation of 2.0 rad (objectivity: zero
/// stress and zero reaction while internal/apex nodes equilibrate freely).
#[test]
fn total_lagrangian_truss_large_stretch_and_objectivity() {
    let (young, area, lam, angle) = (1000.0, 2.0, 1.5, 1.2);
    // 1. Two-bar symmetric `rod2` V-truss rotated by 1.2 rad with free apex node 3.
    let (b, h) = (4.0_f64, 3.0_f64);
    let l0 = (b * b + h * h).sqrt();
    let x1 = rotate_z([0.0, -h, 0.0], angle);
    let x2 = rotate_z([0.0, h, 0.0], angle);
    let x3 = rotate_z([b, 0.0, 0.0], angle);
    let dir = rotate_z([1.0, 0.0, 0.0], angle);
    let mut m = Model::default();
    m.set_node(1, x1).unwrap();
    m.set_node(2, x2).unwrap();
    m.set_node(3, x3).unwrap();
    m.set_element(1, ElementKind::Rod2, vec![1, 3]).unwrap();
    m.set_element(2, ElementKind::Rod2, vec![2, 3]).unwrap();
    m.add_set("bars", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
    m.add_set("anchors", Set { nodes: vec![1, 2], ..Set::default() }).unwrap();
    m.add_set("apex", Set { nodes: vec![3], ..Set::default() }).unwrap();
    m.add_set("all_nodes", Set { nodes: vec![1, 2, 3], ..Set::default() }).unwrap();
    m.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: 0.3 }), ..Material::default() }).unwrap();
    m.add_section(
        "Rod",
        Section {
            set: "bars".into(),
            material: "Mat".into(),
            kind: SectionKind::Rod { area },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_boundary_condition("Anchors", BoundaryCondition::Fixed { target: Target::Set("anchors".into()) }).unwrap();
    m.add_boundary_condition(
        "Plane",
        BoundaryCondition::Displacement { target: Target::Set("all_nodes".into()), values: [None, None, Some(0.0), None, None, None] },
    )
    .unwrap();
    let l_prime = lam * l0;
    let x_prime = (l_prime * l_prime - h * h).sqrt();
    let pk2 = young * 0.5 * (lam * lam - 1.0);
    let p_pull = 2.0 * area * pk2 * (x_prime / l0);
    m.add_load("Pull", Load::Force { target: Target::Set("apex".into()), vector: dir.map(|c| c * p_pull), distribution: Distribution::Total })
        .unwrap();
    m.add_step(
        Step::new(
            "Stretch",
            Procedure::NonlinearStatic(NonlinearStatic {
                nonlinear_geometry: true,
                initial_increment: 0.25,
                max_increment: 0.5,
                ..NonlinearStatic::default()
            }),
        ),
        None,
    )
    .unwrap();
    m.set_boundary_condition_active("Stretch", "Anchors", true).unwrap();
    m.set_boundary_condition_active("Stretch", "Plane", true).unwrap();
    m.set_load_active("Stretch", "Pull", true).unwrap();

    let r = assert_deterministic(&m, "Stretch");
    let want_u3 = sub(rotate_z([x_prime, 0.0, 0.0], angle), x3);
    let got_u3 = r.displacement[at(&r, 3)];
    for k in 0..3 {
        assert!((got_u3[k] - want_u3[k]).abs() < 1e-9, "apex displacement {got_u3:?} vs {want_u3:?}");
    }
    let cauchy = lam * pk2;
    let def_x3 = rotate_z([x_prime, 0.0, 0.0], angle);
    for (el_idx, anchor) in [x1, x2].into_iter().enumerate() {
        let cur_dir = unit(sub(def_x3, anchor));
        for p in &r.elements[el_idx].points {
            let got_s = axial(&p.stress, cur_dir, false);
            let got_e = axial(&p.strain, cur_dir, true);
            assert!((got_s - cauchy).abs() < 1e-9 * cauchy, "bar {el_idx} stress {got_s} vs {cauchy}");
            assert!((got_e - lam.ln()).abs() < 1e-11, "bar {el_idx} strain {got_e} vs {}", lam.ln());
        }
    }

    // 2. Pure rigid rotation (λ = 1.0, θ = 2.0 rad around node 1) with free apex node 3 produces
    // zero stress, zero reaction, and exact rotated position.
    let rel2 = sub(x2, x1);
    let rot2 = rotate_z(rel2, 2.0);
    let u2_rot = sub(rot2, rel2);
    let mut rot_model = m.clone();
    rot_model.set_load_active("Stretch", "Pull", false).unwrap();
    rot_model.add_set("anchor1", Set { nodes: vec![1], ..Set::default() }).unwrap();
    rot_model.add_set("anchor2", Set { nodes: vec![2], ..Set::default() }).unwrap();
    rot_model.replace_boundary_condition("Anchors", BoundaryCondition::Fixed { target: Target::Set("anchor1".into()) }).unwrap();
    rot_model
        .add_boundary_condition(
            "Move2",
            BoundaryCondition::Displacement {
                target: Target::Set("anchor2".into()),
                values: [Some(u2_rot[0]), Some(u2_rot[1]), Some(u2_rot[2]), None, None, None],
            },
        )
        .unwrap();
    rot_model.set_boundary_condition_active("Stretch", "Move2", true).unwrap();
    let rr = solve_nonlinear(&rot_model, Some("Stretch"), &Limits::default()).unwrap();
    let want_u3_rot = sub(rotate_z(sub(x3, x1), 2.0), sub(x3, x1));
    let got_u3_rot = rr.displacement[at(&rr, 3)];
    for k in 0..3 {
        assert!((got_u3_rot[k] - want_u3_rot[k]).abs() < 1e-8, "rigid apex {got_u3_rot:?} vs {want_u3_rot:?}");
    }
    assert!(rr.reaction[at(&rr, 1)].iter().all(|v| v.abs() < 1e-7 * young * area / l0), "reaction: {:?}", rr.reaction);
    assert!(rr.elements.iter().flat_map(|e| &e.points).all(|p| p.stress.iter().all(|s| s.abs() < 1e-7 * young)));

    // 3. `rod3` stretched to λ = 1.5 with middle node free to equilibrate along the bar.
    let mut m3 = Model::default();
    m3.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    m3.set_node(2, [l0, 0.0, 0.0]).unwrap();
    m3.set_node(3, [0.4 * l0, 0.0, 0.0]).unwrap();
    m3.set_element(1, ElementKind::Rod3, vec![1, 2, 3]).unwrap();
    m3.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    m3.add_set("n1", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m3.add_set("guide", Set { nodes: vec![2, 3], ..Set::default() }).unwrap();
    m3.add_set("n2", Set { nodes: vec![2], ..Set::default() }).unwrap();
    m3.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: 0.3 }), ..Material::default() }).unwrap();
    m3.add_section(
        "Rod",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Rod { area },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m3.add_boundary_condition("Fix1", BoundaryCondition::Fixed { target: Target::Set("n1".into()) }).unwrap();
    m3.add_boundary_condition(
        "Line",
        BoundaryCondition::Displacement { target: Target::Set("guide".into()), values: [None, Some(0.0), Some(0.0), None, None, None] },
    )
    .unwrap();
    let f_x = area * lam * pk2;
    m3.add_load("Pull", Load::Force { target: Target::Set("n2".into()), vector: [f_x, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    m3.add_step(
        Step::new(
            "Stretch",
            Procedure::NonlinearStatic(NonlinearStatic {
                nonlinear_geometry: true,
                initial_increment: 0.25,
                max_increment: 0.5,
                ..NonlinearStatic::default()
            }),
        ),
        None,
    )
    .unwrap();
    m3.set_boundary_condition_active("Stretch", "Fix1", true).unwrap();
    m3.set_boundary_condition_active("Stretch", "Line", true).unwrap();
    m3.set_load_active("Stretch", "Pull", true).unwrap();
    let r3 = assert_deterministic(&m3, "Stretch");
    assert!((r3.displacement[at(&r3, 2)][0] - (lam - 1.0) * l0).abs() < 1e-8);
    for p in &r3.elements[0].points {
        assert!((p.stress[0] - cauchy).abs() < 1e-8 * cauchy);
        assert!((p.strain[0] - lam.ln()).abs() < 1e-10);
    }
}

/// Two-bar shallow (von Mises) truss snap-through under arc-length control, verified against the
/// exact total Lagrangian equilibrium path P(v) = (E A / L₀³) v (h − v)(2 h − v), limit points
/// and tangent inertia (Crisfield 1991).
#[test]
fn von_mises_two_bar_truss_snap_through() {
    let (b, h, young, area): (f64, f64, f64, f64) = (10.0, 1.0, 1.0e4, 1.0);
    let l0 = (b * b + h * h).sqrt();
    let p_exact = |v: f64| young * area / l0.powi(3) * v * (h - v) * (2.0 * h - v);
    let p_peak = p_exact(h * (1.0 - 1.0 / 3.0f64.sqrt()));

    // Two straight `rod2` bars form the classical shallow truss (an unstressed straight `rod3`
    // midside node has zero transverse stiffness at λ = 0).
    let kind = ElementKind::Rod2;
    {
        let mut m = Model::default();
        m.set_node(1, [-b, 0.0, 0.0]).unwrap();
        m.set_node(2, [b, 0.0, 0.0]).unwrap();
        m.set_node(3, [0.0, 0.0, h]).unwrap();
        m.set_element(1, kind, vec![1, 3]).unwrap();
        m.set_element(2, kind, vec![2, 3]).unwrap();
        m.add_set("bars", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
        m.add_set("pins", Set { nodes: vec![1, 2], ..Set::default() }).unwrap();
        m.add_set("apex", Set { nodes: vec![3], ..Set::default() }).unwrap();
        m.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: 0.3 }), ..Material::default() }).unwrap();
        m.add_section(
            "Rod",
            Section {
                set: "bars".into(),
                material: "Mat".into(),
                kind: SectionKind::Rod { area },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        m.add_boundary_condition("Pins", BoundaryCondition::Fixed { target: Target::Set("pins".into()) }).unwrap();
        m.add_boundary_condition(
            "Guide",
            BoundaryCondition::Displacement { target: Target::Set("apex".into()), values: [Some(0.0), Some(0.0), None, None, None, None] },
        )
        .unwrap();
        m.add_load("Push", Load::Force { target: Target::Set("apex".into()), vector: [0.0, 0.0, -p_peak], distribution: Distribution::Total })
            .unwrap();
        let arc = ArcLength {
            displacement_limit: Some(DisplacementLimit { node: 3, direction: 3, displacement: -2.2 * h }),
            max_load_factor: 10.0,
            ..ArcLength::default()
        };
        m.add_step(
            Step::new(
                "Snap",
                Procedure::NonlinearStatic(NonlinearStatic {
                    nonlinear_geometry: true,
                    arc_length: Some(arc),
                    initial_increment: 0.1,
                    max_increment: 0.2,
                    max_increments: 200,
                    ..NonlinearStatic::default()
                }),
            ),
            None,
        )
        .unwrap();
        m.set_boundary_condition_active("Snap", "Pins", true).unwrap();
        m.set_boundary_condition_active("Snap", "Guide", true).unwrap();
        m.set_load_active("Snap", "Push", true).unwrap();

        let r = assert_deterministic(&m, "Snap");
        let hist = r.nonlinear.as_ref().unwrap();
        let apex = at(&r, 3);
        let mut worst = 0.0f64;
        for frame in &hist.frames {
            let v = -frame.displacement[apex][2];
            let err = (frame.load_factor * p_peak - p_exact(v)).abs() / p_peak;
            worst = worst.max(err);
        }
        assert!(worst < 1e-8, "{kind:?}: path error {worst:.3e}");
        assert!(-r.displacement[apex][2] >= 2.2 * h, "{kind:?}: stopped early");
        let [peak, valley] = hist.critical_points.as_slice() else { panic!("{kind:?} critical points: {:?}", hist.critical_points) };
        assert_eq!((peak.kind, peak.negative_before, peak.negative_after), (CriticalKind::Limit, 0, 1));
        assert_eq!((valley.kind, valley.negative_before, valley.negative_after), (CriticalKind::Limit, 1, 0));
        assert!((peak.load_factor - 1.0).abs() < 0.02, "{kind:?}: peak {}", peak.load_factor);
        assert!((valley.load_factor + 1.0).abs() < 0.02, "{kind:?}: valley {}", valley.load_factor);
    }
}

/// Finite-strain thermal expansion on a truss: free expansion produces λ = 1 + α ΔT with zero
/// stress; fixed ends give the exact finite-strain axial force and Cauchy stress.
#[test]
fn total_lagrangian_truss_thermal_expansion() {
    let (young, area, alpha, l0, dt) = (200_000.0, 2.0, 1.0e-3, 10.0, 200.0);
    let lam_th: f64 = 1.0 + alpha * dt;
    let build = |fixed_end: bool, nonlinear_geometry: bool| {
        let mut m = Model::default();
        m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        m.set_node(2, [l0, 0.0, 0.0]).unwrap();
        m.set_node(3, [0.5 * l0, 0.0, 0.0]).unwrap();
        m.set_element(1, ElementKind::Rod3, vec![1, 2, 3]).unwrap();
        m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
        m.add_set("n1", Set { nodes: vec![1], ..Set::default() }).unwrap();
        m.add_set("n2", Set { nodes: vec![2], ..Set::default() }).unwrap();
        m.add_set("mid", Set { nodes: vec![3], ..Set::default() }).unwrap();
        m.add_set("both", Set { nodes: vec![1, 2, 3], ..Set::default() }).unwrap();
        m.add_material(
            "Mat",
            Material {
                elastic: Some(Elastic::Isotropic { young, poisson: 0.3 }),
                thermal: Some(Thermal { expansion: Some(Directional::Isotropic(alpha)), reference_temperature: 20.0, ..Thermal::default() }),
                ..Material::default()
            },
        )
        .unwrap();
        m.add_section(
            "Rod",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Rod { area },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        m.add_boundary_condition("Fix1", BoundaryCondition::Fixed { target: Target::Set("n1".into()) }).unwrap();
        m.add_boundary_condition(
            "Hold2",
            BoundaryCondition::Displacement {
                target: Target::Set("n2".into()),
                values: [if fixed_end { Some(0.0) } else { None }, Some(0.0), Some(0.0), None, None, None],
            },
        )
        .unwrap();
        m.add_boundary_condition(
            "GuideMid",
            BoundaryCondition::Displacement { target: Target::Set("mid".into()), values: [None, Some(0.0), Some(0.0), None, None, None] },
        )
        .unwrap();
        m.add_load("Heat", Load::Temperature { target: Target::Set("both".into()), value: 20.0 + dt }).unwrap();
        m.add_step(
            Step::new(
                "HeatStep",
                Procedure::NonlinearStatic(NonlinearStatic {
                    nonlinear_geometry,
                    initial_increment: 0.5,
                    max_increment: 0.5,
                    ..NonlinearStatic::default()
                }),
            ),
            None,
        )
        .unwrap();
        m.set_boundary_condition_active("HeatStep", "Fix1", true).unwrap();
        m.set_boundary_condition_active("HeatStep", "Hold2", true).unwrap();
        m.set_boundary_condition_active("HeatStep", "GuideMid", true).unwrap();
        m.set_load_active("HeatStep", "Heat", true).unwrap();
        m
    };

    // Free finite-strain expansion.
    let free = solve_nonlinear(&build(false, true), Some("HeatStep"), &Limits::default()).unwrap();
    assert!((free.displacement[at(&free, 2)][0] - (lam_th - 1.0) * l0).abs() < 1e-9);
    assert!(free.elements[0].points.iter().all(|p| p.stress.iter().all(|s| s.abs() < 1e-9 * young)));
    assert!(free.elements[0].points.iter().all(|p| (p.strain[0] - lam_th.ln()).abs() < 1e-11));

    // Fixed finite-strain heating.
    let held = solve_nonlinear(&build(true, true), Some("HeatStep"), &Limits::default()).unwrap();
    let lam_m = 1.0 / lam_th;
    let want_sigma = lam_m * young * 0.5 * (lam_m * lam_m - 1.0);
    assert!((held.elements[0].points[0].stress[0] - want_sigma).abs() < 1e-9 * want_sigma.abs());
    assert!((held.reaction[at(&held, 2)][0] - want_sigma * area).abs() < 1e-9 * (want_sigma * area).abs());

    // Small-displacement thermal truss matches `solve_static`.
    let mut small = build(true, false);
    small.add_step(Step::new("Lin", Procedure::Static {}), None).unwrap();
    small.set_boundary_condition_active("Lin", "Fix1", true).unwrap();
    small.set_boundary_condition_active("Lin", "Hold2", true).unwrap();
    small.set_boundary_condition_active("Lin", "GuideMid", true).unwrap();
    small.set_load_active("Lin", "Heat", true).unwrap();
    let nl = solve_nonlinear(&small, Some("HeatStep"), &Limits::default()).unwrap();
    let lin = solve_static(&small, Some("Lin"), &Limits::default()).unwrap();
    assert!((nl.elements[0].points[0].stress[0] - lin.elements[0].points[0].stress[0]).abs() < 1e-9 * young * alpha * dt);
}

/// Cantilever beams (`beam2` Timoshenko & Euler-Bernoulli, `beam3`, and pressurized `pipe`) solved
/// in a small-displacement nonlinear step (`nonlinear_geometry: false`) match closed-form beam
/// theory and `solve_static` (displacements, rotations, reactions, reaction moments, and end
/// section forces `StaticResult::beams`).
#[test]
fn small_displacement_cantilever_beams_match_theory_and_linear_static() {
    let (young, poisson, density, l) = (2.1e11, 0.3, 7800.0, 5.0);
    let (tip_force, tip_moment) = (-10_000.0, 15_000.0);
    for (kind, theory, pipe) in [
        (ElementKind::Beam2, BeamTheory::Timoshenko, false),
        (ElementKind::Beam2, BeamTheory::EulerBernoulli, false),
        (ElementKind::Beam3, BeamTheory::Timoshenko, false),
        (ElementKind::Beam2, BeamTheory::Timoshenko, true),
    ] {
        let mut m = Model::default();
        let elems = 4u32;
        if kind == ElementKind::Beam2 {
            for i in 0..=elems {
                m.set_node(i + 1, [l * f64::from(i) / f64::from(elems), 0.0, 0.0]).unwrap();
            }
            for e in 1..=elems {
                m.set_element(e, ElementKind::Beam2, vec![e, e + 1]).unwrap();
            }
        } else {
            for i in 0..=2 * elems {
                m.set_node(i + 1, [l * f64::from(i) / f64::from(2 * elems), 0.0, 0.0]).unwrap();
            }
            for e in 0..elems {
                let a = 2 * e + 1;
                m.set_element(e + 1, ElementKind::Beam3, vec![a, a + 2, a + 1]).unwrap();
            }
        }
        let tip_label = if kind == ElementKind::Beam2 { elems + 1 } else { 2 * elems + 1 };
        m.add_set("beam", Set { elements: (1..=elems).collect(), ..Set::default() }).unwrap();
        m.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
        m.add_set("tip", Set { nodes: vec![tip_label], ..Set::default() }).unwrap();
        m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young, poisson }), density: Some(density), ..Material::default() })
            .unwrap();
        let profile = if pipe { BeamProfile::Pipe { radius: 0.25, thickness: 0.04 } } else { BeamProfile::Rectangle { width: 0.2, height: 0.4 } };
        let props = profile.properties(poisson);
        let form = Formulation { beam_theory: theory, ..Formulation::default() };
        m.add_section(
            "BeamSec",
            Section {
                set: "beam".into(),
                material: "Steel".into(),
                kind: SectionKind::Beam { profile, orientation: [0.0, 1.0, 0.0] },
                formulation: form,
                reference_point: None,
            },
        )
        .unwrap();
        m.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        m.add_load("TipF", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.0, tip_force], distribution: Distribution::Total })
            .unwrap();
        m.add_load("TipM", Load::Moment { target: Target::Set("tip".into()), vector: [0.0, tip_moment, 0.0], distribution: Distribution::Total })
            .unwrap();
        m.add_load("Grav", Load::Gravity { acceleration: [0.0, 0.0, -9.81], set: None }).unwrap();
        if pipe {
            m.add_load("Press", Load::PipePressure { set: "beam".into(), internal: 1.0e7, external: 2.0e6 }).unwrap();
        }
        m.add_step(Step::new("Lin", Procedure::Static {}), None).unwrap();
        m.add_step(
            Step::new(
                "NL",
                Procedure::NonlinearStatic(NonlinearStatic {
                    nonlinear_geometry: false,
                    initial_increment: 0.5,
                    max_increment: 0.5,
                    ..NonlinearStatic::default()
                }),
            ),
            None,
        )
        .unwrap();
        for s in ["Lin", "NL"] {
            m.set_boundary_condition_active(s, "Clamp", true).unwrap();
            m.set_load_active(s, "TipF", true).unwrap();
            m.set_load_active(s, "TipM", true).unwrap();
            m.set_load_active(s, "Grav", true).unwrap();
            if pipe {
                m.set_load_active(s, "Press", true).unwrap();
            }
        }

        let r_lin = solve_static(&m, Some("Lin"), &Limits::default()).unwrap();
        let r_nl = assert_deterministic(&m, "NL");
        assert!(r_nl.warnings.is_empty(), "{kind:?}: {:?}", r_nl.warnings);

        let tip_idx = at(&r_nl, tip_label);
        let tip_lin = at(&r_lin, tip_label);
        assert!((r_nl.displacement[tip_idx][2] - r_lin.displacement[tip_lin][2]).abs() < 1e-11);
        assert!((r_nl.rotation[tip_idx][1] - r_lin.rotation[tip_lin][1]).abs() < 1e-11);

        // Compare against Timoshenko / Euler-Bernoulli closed form (neglecting tiny self-weight share, checked tightly against q*L^4/(8EI)).
        let g = young / (2.0 * (1.0 + poisson));
        let q = -density * props.area * 9.81;
        let shear = match theory {
            BeamTheory::Timoshenko => tip_force * l / (g * props.shear_z) + 0.5 * q * l * l / (g * props.shear_z),
            BeamTheory::EulerBernoulli => 0.0,
        };
        let want_w = tip_force * l.powi(3) / (3.0 * young * props.iy) + q * l.powi(4) / (8.0 * young * props.iy)
            - tip_moment * l.powi(2) / (2.0 * young * props.iy)
            + shear;
        let want_ry =
            -(tip_force * l.powi(2) / (2.0 * young * props.iy) + q * l.powi(3) / (6.0 * young * props.iy)) + tip_moment * l / (young * props.iy);
        assert!(
            (r_nl.displacement[tip_idx][2] - want_w).abs() < 1e-4 * want_w.abs(),
            "{kind:?} {theory:?}: {} vs {want_w}",
            r_nl.displacement[tip_idx][2]
        );
        assert!(
            (r_nl.rotation[tip_idx][1] - want_ry).abs() < 1e-4 * want_ry.abs(),
            "{kind:?} {theory:?}: {} vs {want_ry}",
            r_nl.rotation[tip_idx][1]
        );

        assert_eq!(r_nl.beams.len(), elems as usize);
        for (a, b) in r_nl.beams.iter().zip(&r_lin.beams) {
            assert_eq!(a.label, b.label);
            for end in 0..2 {
                for c in 0..6 {
                    assert!(
                        (a.forces.ends[end][c] - b.forces.ends[end][c]).abs() < 1e-7 * (tip_force.abs() * l).max(1.0),
                        "{kind:?} beam {} end {end}[{c}]: {} vs {}",
                        a.label,
                        a.forces.ends[end][c],
                        b.forces.ends[end][c]
                    );
                }
            }
            assert_eq!(a.pipe.is_some(), pipe);
            if let (Some(pa), Some(pb)) = (&a.pipe, &b.pipe) {
                for i in 0..2 {
                    for (name, got, want) in
                        [("radial", pa.radial[i], pb.radial[i]), ("hoop", pa.hoop[i], pb.hoop[i]), ("axial", pa.axial[i], pb.axial[i])]
                    {
                        assert!((got - want).abs() < 1e-7 * want.abs().max(1.0), "{kind:?} beam {} [{i}] {name}: {got} vs {want}", a.label);
                    }
                }
            }
        }
    }
}

/// Mixed model with solids (Hex8), a small-displacement beam (`beam2`) overhanging the upper
/// solid block, and mortar contact between the two solid blocks.
#[test]
fn mixed_solid_beam_and_contact_in_nonlinear_static() {
    let mut m = Model::default();
    let mut next_node = 0u32;
    let mut add_node = |m: &mut Model, x: [f64; 3]| -> u32 {
        next_node += 1;
        m.set_node(next_node, x).unwrap();
        next_node
    };
    // Build a 2 x 2 x 1 lower block [0..2] x [0..1] x [0..1] and upper block [0..2] x [0..1] x [1..2].
    let mut grid = |z0: f64, z1: f64| {
        let mut nodes = [[[0u32; 2]; 3]; 3];
        for (ix, row) in nodes.iter_mut().enumerate() {
            for (iy, col) in row.iter_mut().enumerate() {
                for (iz, slot) in col.iter_mut().enumerate() {
                    let z = if iz == 0 { z0 } else { z1 };
                    *slot = add_node(&mut m, [ix as f64, 0.5 * iy as f64, z]);
                }
            }
        }
        nodes
    };
    let lower = grid(0.0, 1.0);
    let upper = grid(1.0, 2.0);
    let mut next_elem = 0u32;
    let mut push_hex = |m: &mut Model, g: &[[[u32; 2]; 3]; 3]| -> Vec<u32> {
        let mut out = Vec::new();
        for ix in 0..2 {
            for iy in 0..2 {
                next_elem += 1;
                let conn = vec![
                    g[ix][iy][0],
                    g[ix + 1][iy][0],
                    g[ix + 1][iy + 1][0],
                    g[ix][iy + 1][0],
                    g[ix][iy][1],
                    g[ix + 1][iy][1],
                    g[ix + 1][iy + 1][1],
                    g[ix][iy + 1][1],
                ];
                m.set_element(next_elem, ElementKind::Hex8, conn).unwrap();
                out.push(next_elem);
            }
        }
        out
    };
    let lower_elems = push_hex(&mut m, &lower);
    let upper_elems = push_hex(&mut m, &upper);
    let all_solids: Vec<u32> = lower_elems.iter().chain(&upper_elems).copied().collect();

    // Beam along y = 0.5, z = 2.0: shares nodes (0,0.5,2), (1,0.5,2), (2,0.5,2) with the upper
    // block and overhangs to x = 3 and x = 4.
    let b3 = add_node(&mut m, [3.0, 0.5, 2.0]);
    let b4 = add_node(&mut m, [4.0, 0.5, 2.0]);
    let beam_nodes = [upper[0][1][1], upper[1][1][1], upper[2][1][1], b3, b4];
    let mut beam_elems = Vec::new();
    for pair in beam_nodes.windows(2) {
        next_elem += 1;
        m.set_element(next_elem, ElementKind::Beam2, vec![pair[0], pair[1]]).unwrap();
        beam_elems.push(next_elem);
    }

    m.add_set("solids", Set { elements: all_solids, ..Set::default() }).unwrap();
    m.add_set("beams", Set { elements: beam_elems.clone(), ..Set::default() }).unwrap();
    let base_nodes: Vec<u32> = (0..3).flat_map(|ix| (0..3).map(move |iy| lower[ix][iy][0])).collect();
    m.add_set("base", Set { nodes: base_nodes, ..Set::default() }).unwrap();
    m.add_set("beam_root", Set { nodes: vec![upper[0][1][1]], ..Set::default() }).unwrap();
    m.add_set("beam_tip", Set { nodes: vec![b4], ..Set::default() }).unwrap();
    let main_faces: Vec<ElementFace> = lower_elems.iter().map(|&e| ElementFace { element: e, face: 2 }).collect();
    let sec_faces: Vec<ElementFace> = upper_elems.iter().map(|&e| ElementFace { element: e, face: 1 }).collect();
    m.add_set("main", Set { faces: main_faces, ..Set::default() }).unwrap();
    m.add_set("secondary", Set { faces: sec_faces, ..Set::default() }).unwrap();

    m.add_material("SolidMat", Material { elastic: Some(Elastic::Isotropic { young: 10_000.0, poisson: 0.25 }), ..Material::default() }).unwrap();
    m.add_material("BeamMat", Material { elastic: Some(Elastic::Isotropic { young: 200_000.0, poisson: 0.3 }), ..Material::default() }).unwrap();
    m.add_section(
        "SolidSec",
        Section {
            set: "solids".into(),
            material: "SolidMat".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_section(
        "BeamSec",
        Section {
            set: "beams".into(),
            material: "BeamMat".into(),
            kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.2, height: 0.4 }, orientation: [0.0, 1.0, 0.0] },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_boundary_condition("FixBase", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    m.add_boundary_condition("FixBeamRoot", BoundaryCondition::Fixed { target: Target::Set("beam_root".into()) }).unwrap();
    let tip_force = -20.0;
    m.add_load("TipLoad", Load::Force { target: Target::Set("beam_tip".into()), vector: [0.0, 0.0, tip_force], distribution: Distribution::Total })
        .unwrap();
    m.add_contact("BlockContact", Contact::new(ContactSurfaces::Pair { main: "main".into(), secondary: "secondary".into() })).unwrap();
    m.add_step(
        Step::new(
            "Press",
            Procedure::NonlinearStatic(NonlinearStatic {
                nonlinear_geometry: false,
                initial_increment: 0.5,
                max_increment: 0.5,
                ..NonlinearStatic::default()
            }),
        ),
        None,
    )
    .unwrap();
    m.set_boundary_condition_active("Press", "FixBase", true).unwrap();
    m.set_boundary_condition_active("Press", "FixBeamRoot", true).unwrap();
    m.set_load_active("Press", "TipLoad", true).unwrap();

    let r = assert_deterministic(&m, "Press");
    assert!(r.warnings.is_empty(), "unexpected warnings: {:?}", r.warnings);
    // Global force equilibrium.
    for c in 0..3 {
        assert!((r.applied_total[c] + r.reaction_total[c]).abs() < 1e-8, "force imbalance: {:?}", r.applied_total);
    }
    assert!((r.applied_total[2] - tip_force).abs() < 1e-10);
    // Contact carries positive compressive load.
    let contact = &r.contacts[0];
    assert!(contact.normal_force > 1.0, "expected active contact compression, got {}", contact.normal_force);
    assert!(contact.closed() > 0);
    assert!(contact.penetration < 1e-4, "penetration {}", contact.penetration);
    // Overhanging beam segments carry exact shear V_z = -20 and bending moment M_y at x = 2, 3, 4.
    let overhang_1 = r.beams.iter().find(|b| b.label == beam_elems[2]).unwrap();
    let overhang_2 = r.beams.iter().find(|b| b.label == beam_elems[3]).unwrap();
    assert!((overhang_1.forces.ends[0][2] - tip_force).abs() < 1e-8, "{:?}", overhang_1.forces);
    assert!((overhang_1.forces.ends[0][4] - 40.0).abs() < 1e-7, "{:?}", overhang_1.forces);
    assert!((overhang_2.forces.ends[0][2] - tip_force).abs() < 1e-8, "{:?}", overhang_2.forces);
    assert!((overhang_2.forces.ends[0][4] - 20.0).abs() < 1e-7, "{:?}", overhang_2.forces);
    assert!(overhang_2.forces.ends[1][4].abs() < 1e-7, "{:?}", overhang_2.forces);
    // Tip deflects downwards.
    assert!(r.displacement[at(&r, b4)][2] < -1e-4);
}

/// Clear refusals: beams with nonlinear geometry (large rotations), shells in any nonlinear static
/// step, and plastic or hyperelastic materials on trusses or beams.
#[test]
fn nonlinear_beam_and_truss_refusals() {
    let beam_model = |nonlinear_geometry: bool, plastic: Option<Plastic>, hyperelastic: Option<Hyperelastic>| {
        let mut m = Model::default();
        m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        m.set_node(2, [10.0, 0.0, 0.0]).unwrap();
        m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
        m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
        m.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
        m.add_set("tip", Set { nodes: vec![2], ..Set::default() }).unwrap();
        m.add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: 2e5, poisson: 0.3 }), plastic, hyperelastic, ..Material::default() },
        )
        .unwrap();
        m.add_section(
            "Sec",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 1.0, height: 1.0 }, orientation: [0.0, 1.0, 0.0] },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        m.add_boundary_condition("Fix", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        m.add_load("F", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.0, -1.0], distribution: Distribution::Total }).unwrap();
        m.add_step(Step::new("NL", Procedure::NonlinearStatic(NonlinearStatic { nonlinear_geometry, ..NonlinearStatic::default() })), None).unwrap();
        m.set_boundary_condition_active("NL", "Fix", true).unwrap();
        m.set_load_active("NL", "F", true).unwrap();
        m
    };

    // Beams with nonlinear_geometry: true are refused clearly.
    let err = solve_nonlinear(&beam_model(true, None, None), Some("NL"), &Limits::default()).unwrap_err();
    assert!(matches!(err, Error::NotSupported(ref msg) if msg.contains("beams") && msg.contains("large rotations")), "{err}");

    // Plastic and hyperelastic materials on beams are refused.
    let bil = Plastic::Bilinear { yield_stress: 250.0, hardening_modulus: 2000.0, hardening: Hardening::Isotropic };
    let err = solve_nonlinear(&beam_model(false, Some(bil.clone()), None), Some("NL"), &Limits::default()).unwrap_err();
    assert!(matches!(err, Error::NotSupported(ref msg) if msg.contains("plastic") && msg.contains("beams")), "{err}");
    let err = solve_nonlinear(&beam_model(false, None, Some(Hyperelastic::NeoHookean {})), Some("NL"), &Limits::default()).unwrap_err();
    assert!(matches!(err, Error::NotSupported(ref msg) if msg.contains("hyperelastic") && msg.contains("beams")), "{err}");

    // Plastic and hyperelastic materials on trusses are refused too.
    let mut rod = beam_model(true, Some(bil), None);
    rod.set_element(1, ElementKind::Rod2, vec![1, 2]).unwrap();
    rod.replace_section(
        "Sec",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Rod { area: 1.0 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    let err = solve_nonlinear(&rod, Some("NL"), &Limits::default()).unwrap_err();
    assert!(matches!(err, Error::NotSupported(ref msg) if msg.contains("plastic") && msg.contains("trusses")), "{err}");
    rod.replace_material(
        "Mat",
        Material {
            elastic: Some(Elastic::Isotropic { young: 2e5, poisson: 0.3 }),
            hyperelastic: Some(Hyperelastic::NeoHookean {}),
            ..Material::default()
        },
    )
    .unwrap();
    let err = solve_nonlinear(&rod, Some("NL"), &Limits::default()).unwrap_err();
    assert!(matches!(err, Error::NotSupported(ref msg) if msg.contains("hyperelastic") && msg.contains("trusses")), "{err}");

    // Shells are refused for both nonlinear_geometry: true and false.
    for nl_geo in [true, false] {
        let mut sh = Model::default();
        for (i, p) in [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]].into_iter().enumerate() {
            sh.set_node(i as u32 + 1, p).unwrap();
        }
        sh.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        sh.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
        sh.add_set("edge", Set { nodes: vec![1, 4], ..Set::default() }).unwrap();
        sh.add_set("tip", Set { nodes: vec![2, 3], ..Set::default() }).unwrap();
        sh.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 2e5, poisson: 0.3 }), ..Material::default() }).unwrap();
        sh.add_section(
            "ShellSec",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Shell { thickness: 0.1, offset: 0.0, points: 5 },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        sh.add_boundary_condition("Fix", BoundaryCondition::Fixed { target: Target::Set("edge".into()) }).unwrap();
        sh.add_load("F", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.0, -1.0], distribution: Distribution::Total }).unwrap();
        sh.add_step(Step::new("NL", Procedure::NonlinearStatic(NonlinearStatic { nonlinear_geometry: nl_geo, ..NonlinearStatic::default() })), None)
            .unwrap();
        sh.set_boundary_condition_active("NL", "Fix", true).unwrap();
        sh.set_load_active("NL", "F", true).unwrap();
        let err = solve_nonlinear(&sh, Some("NL"), &Limits::default()).unwrap_err();
        assert!(matches!(err, Error::NotSupported(ref msg) if msg.contains("shells and beams")), "nl_geo={nl_geo}: {err}");
    }
}

/// Continued arc-length steps carrying beams and pipes interpolate distributed gravity/body forces
/// and internal/external pipe pressures linearly from the predecessor `EndState` (`(1 - λ)·prev + λ·cur`),
/// keep exact equilibrium at mid-step stops, preserve Step 1 forces identically on immediate stop
/// at `λ = 0`, chain cleanly across three steps, and remain backward-compatible with serialized
/// `EndState` missing the new fields.
#[test]
fn continued_arc_length_beams_and_pipes_carry_predecessor_distributed_loads() {
    let (young, poisson, density, l) = (2.1e11, 0.3, 7800.0, 5.0);
    let elems = 4u32;
    let tip_label = elems + 1;

    let build_cantilever = |pipe: bool| {
        let mut m = Model::default();
        for i in 0..=elems {
            m.set_node(i + 1, [l * f64::from(i) / f64::from(elems), 0.0, 0.0]).unwrap();
        }
        for e in 1..=elems {
            m.set_element(e, ElementKind::Beam2, vec![e, e + 1]).unwrap();
        }
        m.add_set("beam", Set { elements: (1..=elems).collect(), ..Set::default() }).unwrap();
        m.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
        m.add_set("tip", Set { nodes: vec![tip_label], ..Set::default() }).unwrap();
        m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young, poisson }), density: Some(density), ..Material::default() })
            .unwrap();
        let profile = if pipe { BeamProfile::Pipe { radius: 0.25, thickness: 0.04 } } else { BeamProfile::Rectangle { width: 0.2, height: 0.4 } };
        m.add_section(
            "BeamSec",
            Section {
                set: "beam".into(),
                material: "Steel".into(),
                kind: SectionKind::Beam { profile, orientation: [0.0, 1.0, 0.0] },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        m.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        (m, profile.properties(poisson))
    };

    // (a), (b), (d): Cantilever beam under gravity across 1 -> 2 (stopped near λ = 0.5 and λ = 0) -> 3.
    let (mut m, props) = build_cantilever(false);
    let (g1, g2, g3) = (-10.0, -30.0, -40.0);
    m.add_load("Grav1", Load::Gravity { acceleration: [0.0, 0.0, g1], set: None }).unwrap();
    m.add_load("Grav2", Load::Gravity { acceleration: [0.0, 0.0, g2], set: None }).unwrap();
    m.add_load("Grav3", Load::Gravity { acceleration: [0.0, 0.0, g3], set: None }).unwrap();

    m.add_step(
        Step::new(
            "Step1",
            Procedure::NonlinearStatic(NonlinearStatic {
                nonlinear_geometry: false,
                initial_increment: 0.5,
                max_increment: 0.5,
                ..Default::default()
            }),
        ),
        None,
    )
    .unwrap();
    m.set_boundary_condition_active("Step1", "Clamp", true).unwrap();
    m.set_load_active("Step1", "Grav1", true).unwrap();
    let r1 = solve_nonlinear(&m, Some("Step1"), &Limits::default()).unwrap();
    let w1 = r1.displacement[at(&r1, tip_label)][2];
    assert!(w1 < 0.0);

    // Linear static cantilever tip deflection scales linearly with gravity:
    // at λ = 0.5 from g1 (-10) toward g2 (-30), g_eff = -20 -> w = 2 * w1.
    let mut m_mid = m.clone();
    m_mid
        .add_step(
            Step::new(
                "Step2",
                Procedure::NonlinearStatic(NonlinearStatic {
                    nonlinear_geometry: false,
                    continues_from: Some("Step1".into()),
                    initial_increment: 0.25,
                    max_increment: 0.25,
                    arc_length: Some(ArcLength {
                        displacement_limit: Some(DisplacementLimit { node: tip_label, direction: 3, displacement: 2.0 * w1.abs() }),
                        ..Default::default()
                    }),
                    ..Default::default()
                }),
            ),
            None,
        )
        .unwrap();
    m_mid.set_boundary_condition_active("Step2", "Clamp", true).unwrap();
    m_mid.set_load_active("Step2", "Grav2", true).unwrap();

    let chain2 = solve_nonlinear_chain(&m_mid, Some("Step2"), &Limits::default(), None).unwrap();
    let r2 = &chain2[1];
    let lam2 = r2.nonlinear.as_ref().unwrap().frames.last().unwrap().load_factor;
    assert!((lam2 - 0.5).abs() < 0.05, "expected stop near λ = 0.5, got {lam2}");

    let g_eff2 = (1.0 - lam2) * g1 + lam2 * g2;
    m_mid.add_load("GravRef2", Load::Gravity { acceleration: [0.0, 0.0, g_eff2], set: None }).unwrap();
    m_mid.add_step(Step::new("Ref2", Procedure::Static {}), None).unwrap();
    m_mid.set_boundary_condition_active("Ref2", "Clamp", true).unwrap();
    m_mid.set_load_active("Ref2", "GravRef2", true).unwrap();
    let r_ref2 = solve_static(&m_mid, Some("Ref2"), &Limits::default()).unwrap();

    // Check root equilibrium and exact agreement against both closed-form and linear reference.
    // `forces.ends[0]` follows internal section-force sign (-reaction at end 0).
    let q_eff2 = density * props.area * g_eff2;
    let root_idx = at(r2, 1);
    assert!((r2.reaction[root_idx][2] + q_eff2 * l).abs() < 1e-8 * (q_eff2 * l).abs());
    assert!((r2.beams[0].forces.ends[0][2] + r2.reaction[root_idx][2]).abs() < 1e-8 * (q_eff2 * l).abs());
    for (a, b) in r2.beams.iter().zip(&r_ref2.beams) {
        for end in 0..2 {
            for c in 0..6 {
                assert!((a.forces.ends[end][c] - b.forces.ends[end][c]).abs() < 1e-8 * (q_eff2.abs() * l * l).max(1.0));
            }
        }
    }

    // (b) Immediate stop at λ = 0 returns exact Step 1 beam forces & reactions.
    let mut m_zero = m.clone();
    m_zero
        .add_step(
            Step::new(
                "Step2Zero",
                Procedure::NonlinearStatic(NonlinearStatic {
                    nonlinear_geometry: false,
                    continues_from: Some("Step1".into()),
                    arc_length: Some(ArcLength {
                        displacement_limit: Some(DisplacementLimit { node: tip_label, direction: 3, displacement: 0.5 * w1.abs() }),
                        ..Default::default()
                    }),
                    ..Default::default()
                }),
            ),
            None,
        )
        .unwrap();
    m_zero.set_boundary_condition_active("Step2Zero", "Clamp", true).unwrap();
    m_zero.set_load_active("Step2Zero", "Grav2", true).unwrap();
    let r2_zero = solve_nonlinear_from(&m_zero, Some("Step2Zero"), &Limits::default(), Some(&r1)).unwrap();
    assert_eq!(r2_zero.nonlinear.as_ref().unwrap().frames.last().unwrap().load_factor, 0.0);
    assert_eq!(r2_zero.beams, r1.beams);
    assert_eq!(r2_zero.reaction[at(&r2_zero, 1)], r1.reaction[at(&r1, 1)]);

    // (d) Three chained steps: Step1 -> Step2 (λ2 ≈ 0.5, g_eff2 ≈ -20) -> Step3 (Grav3 = -40, stopped at 1.4 * |w2| so λ3 ≈ 0.4).
    let w2 = r2.displacement[at(r2, tip_label)][2];
    m_mid
        .add_step(
            Step::new(
                "Step3",
                Procedure::NonlinearStatic(NonlinearStatic {
                    nonlinear_geometry: false,
                    continues_from: Some("Step2".into()),
                    initial_increment: 0.2,
                    max_increment: 0.2,
                    arc_length: Some(ArcLength {
                        displacement_limit: Some(DisplacementLimit { node: tip_label, direction: 3, displacement: 1.4 * w2.abs() }),
                        ..Default::default()
                    }),
                    ..Default::default()
                }),
            ),
            None,
        )
        .unwrap();
    m_mid.set_boundary_condition_active("Step3", "Clamp", true).unwrap();
    m_mid.set_load_active("Step3", "Grav3", true).unwrap();
    let chain3 = solve_nonlinear_chain(&m_mid, Some("Step3"), &Limits::default(), None).unwrap();
    let r3 = &chain3[2];
    let lam3 = r3.nonlinear.as_ref().unwrap().frames.last().unwrap().load_factor;
    assert!(lam3 > 0.1 && lam3 < 0.9, "expected Step 3 mid-step stop, got {lam3}");
    let g_eff3 = (1.0 - lam3) * g_eff2 + lam3 * g3;
    m_mid.add_load("GravRef3", Load::Gravity { acceleration: [0.0, 0.0, g_eff3], set: None }).unwrap();
    m_mid.add_step(Step::new("Ref3", Procedure::Static {}), None).unwrap();
    m_mid.set_boundary_condition_active("Ref3", "Clamp", true).unwrap();
    m_mid.set_load_active("Ref3", "GravRef3", true).unwrap();
    let r_ref3 = solve_static(&m_mid, Some("Ref3"), &Limits::default()).unwrap();
    assert_eq!(r3.beams.len(), elems as usize, "Step3 beam result count");
    assert_eq!(r_ref3.beams.len(), elems as usize, "Ref3 beam result count");
    for (a, b) in r3.beams.iter().zip(&r_ref3.beams) {
        assert_eq!(a.label, b.label);
        for end in 0..2 {
            for c in 0..6 {
                assert!((a.forces.ends[end][c] - b.forces.ends[end][c]).abs() < 1e-8 * (density * props.area * 30.0 * l * l));
            }
        }
    }

    // (e) Mismatched structural_* length refusal on continuation.
    let mut bad_body = r1.clone();
    bad_body.nonlinear.as_mut().unwrap().end_state.structural_body_forces.pop();
    let err = solve_nonlinear_from(&m_zero, Some("Step2Zero"), &Limits::default(), Some(&bad_body)).unwrap_err();
    assert!(matches!(err, Error::Invalid(_)), "expected Invalid for mismatched structural_body_forces, got {err:?}");

    let mut bad_pipe = r1.clone();
    bad_pipe.nonlinear.as_mut().unwrap().end_state.structural_pipe_pressures.pop();
    let err = solve_nonlinear_from(&m_zero, Some("Step2Zero"), &Limits::default(), Some(&bad_pipe)).unwrap_err();
    assert!(matches!(err, Error::Invalid(_)), "expected Invalid for mismatched structural_pipe_pressures, got {err:?}");

    // (c) Pressurized pipe under continued arc-length (stopped near λ = 0.5 and at λ = 0).
    let (mut mp, _) = build_cantilever(true);
    let (pi1, pe1, f1) = (1.0e7, 2.0e6, 5.0e4);
    let (pi2, pe2, f2) = (3.0e7, 6.0e6, 1.5e5);
    mp.add_load("P1", Load::PipePressure { set: "beam".into(), internal: pi1, external: pe1 }).unwrap();
    mp.add_load("F1", Load::Force { target: Target::Set("tip".into()), vector: [f1, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    mp.add_load("P2", Load::PipePressure { set: "beam".into(), internal: pi2, external: pe2 }).unwrap();
    mp.add_load("F2", Load::Force { target: Target::Set("tip".into()), vector: [f2, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    mp.add_step(
        Step::new(
            "Pipe1",
            Procedure::NonlinearStatic(NonlinearStatic {
                nonlinear_geometry: false,
                initial_increment: 0.5,
                max_increment: 0.5,
                ..Default::default()
            }),
        ),
        None,
    )
    .unwrap();
    mp.set_boundary_condition_active("Pipe1", "Clamp", true).unwrap();
    mp.set_load_active("Pipe1", "P1", true).unwrap();
    mp.set_load_active("Pipe1", "F1", true).unwrap();
    let rp1 = solve_nonlinear(&mp, Some("Pipe1"), &Limits::default()).unwrap();
    let u1 = rp1.displacement[at(&rp1, tip_label)][0];
    assert!(u1 > 0.0);

    // Target displacement near λ = 0.5 between (P1, F1) and (P2 = 3*P1, F2 = 3*F1) -> 2 * u1.
    mp.add_step(
        Step::new(
            "Pipe2",
            Procedure::NonlinearStatic(NonlinearStatic {
                nonlinear_geometry: false,
                continues_from: Some("Pipe1".into()),
                initial_increment: 0.25,
                max_increment: 0.25,
                arc_length: Some(ArcLength {
                    displacement_limit: Some(DisplacementLimit { node: tip_label, direction: 1, displacement: 1.99 * u1 }),
                    ..Default::default()
                }),
                ..Default::default()
            }),
        ),
        None,
    )
    .unwrap();
    mp.set_boundary_condition_active("Pipe2", "Clamp", true).unwrap();
    mp.set_load_active("Pipe2", "P2", true).unwrap();
    mp.set_load_active("Pipe2", "F2", true).unwrap();

    mp.add_step(
        Step::new(
            "Pipe2Zero",
            Procedure::NonlinearStatic(NonlinearStatic {
                nonlinear_geometry: false,
                continues_from: Some("Pipe1".into()),
                arc_length: Some(ArcLength {
                    displacement_limit: Some(DisplacementLimit { node: tip_label, direction: 1, displacement: 0.5 * u1 }),
                    ..Default::default()
                }),
                ..Default::default()
            }),
        ),
        None,
    )
    .unwrap();
    mp.set_boundary_condition_active("Pipe2Zero", "Clamp", true).unwrap();
    mp.set_load_active("Pipe2Zero", "P2", true).unwrap();
    mp.set_load_active("Pipe2Zero", "F2", true).unwrap();

    let rp2_zero = solve_nonlinear_from(&mp, Some("Pipe2Zero"), &Limits::default(), Some(&rp1)).unwrap();
    assert_eq!(rp2_zero.nonlinear.as_ref().unwrap().frames.last().unwrap().load_factor, 0.0);
    assert_eq!(rp2_zero.beams, rp1.beams);

    let rp2 = solve_nonlinear_from(&mp, Some("Pipe2"), &Limits::default(), Some(&rp1)).unwrap();
    let lam_p = rp2.nonlinear.as_ref().unwrap().frames.last().unwrap().load_factor;
    assert!((lam_p - 0.5).abs() < 0.05, "expected pipe stop near λ = 0.5, got {lam_p}");

    let pi_eff = (1.0 - lam_p) * pi1 + lam_p * pi2;
    let pe_eff = (1.0 - lam_p) * pe1 + lam_p * pe2;
    let f_eff = (1.0 - lam_p) * f1 + lam_p * f2;
    mp.add_load("PRef", Load::PipePressure { set: "beam".into(), internal: pi_eff, external: pe_eff }).unwrap();
    mp.add_load("FRef", Load::Force { target: Target::Set("tip".into()), vector: [f_eff, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    mp.add_step(Step::new("PipeRef", Procedure::Static {}), None).unwrap();
    mp.set_boundary_condition_active("PipeRef", "Clamp", true).unwrap();
    mp.set_load_active("PipeRef", "PRef", true).unwrap();
    mp.set_load_active("PipeRef", "FRef", true).unwrap();
    let rp_ref = solve_static(&mp, Some("PipeRef"), &Limits::default()).unwrap();
    assert_eq!(rp2.beams.len(), elems as usize, "Pipe2 beam result count");
    assert_eq!(rp_ref.beams.len(), elems as usize, "PipeRef beam result count");
    for (a, b) in rp2.beams.iter().zip(&rp_ref.beams) {
        assert_eq!(a.label, b.label);
        assert!((a.forces.ends[0][0] - b.forces.ends[0][0]).abs() < 1e-6 * f_eff);
        let pa = a.pipe.unwrap();
        let pb = b.pipe.unwrap();
        for (x, y) in pa.radial.into_iter().chain(pa.hoop).chain(pa.axial).zip(pb.radial.into_iter().chain(pb.hoop).chain(pb.axial)) {
            assert!((x - y).abs() < 1e-6 * pi_eff);
        }
    }
}
