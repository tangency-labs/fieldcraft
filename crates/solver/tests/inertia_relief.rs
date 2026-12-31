//! Inertia relief verification against closed-form analytical solutions and edge cases:
//!
//! - Free bar pushed at `x = 0` by a force `F`: `a = F / (ρ A L)`, `σ(x) = −(F / A)(1 − x / L)`
//!   (both 1D `Rod2` and 3D `Hex8` bars).
//! - Free Euler–Bernoulli beam with transverse force `P` at `x = 0`: bending moment
//!   `M(x) = P x (1 − x / L)²`, peaking at `x = L / 3` with `M_max = 4 P L / 27` (3 elements and
//!   12 elements, including skewed 3D orientation).
//! - Free fall under uniform gravity: `a = g`, zero displacement and zero stress.
//! - Partially supported models (symmetry plane, inclined symmetry, pinned corner): only the
//!   remaining rigid-body motions accelerate, and the user's supports react the rest.
//! - Already supported models: zero rigid-body acceleration and a warning.
//! - Refusals: free body without `inertia_relief`, disconnected parts, missing density, internal
//!   mechanisms.
//! - Thread determinism across `1` and `3` threads, and 2D plane stress inertia relief.
//!
//! Reference: M. Géradin, D. J. Rixen, *Mechanical Vibrations: Theory and Application to Structural
//! Dynamics*, 3rd ed., Wiley, 2015.

#![allow(clippy::needless_range_loop)]

use fieldcraft_model::{
    BeamProfile, BeamTheory, BoundaryCondition, Distribution, Elastic, ElementKind, Formulation, Load, Material, Model, Procedure, Section,
    SectionKind, Set, Step, Symmetry, Target,
};
use fieldcraft_parallel as parallel;
use fieldcraft_solver::{Limits, StaticResult, solve_static};

fn hex8_bar(nx: usize, len: f64, width: f64, height: f64, elastic: Elastic, density: Option<f64>, inertia_relief: bool) -> Model {
    let mut m = Model::default();
    let label = |i: usize, j: usize, k: usize| 1 + (i + (nx + 1) * (j + 2 * k)) as u32;
    for k in 0..2 {
        for j in 0..2 {
            for i in 0..=nx {
                m.set_node(label(i, j, k), [len * i as f64 / nx as f64, width * j as f64, height * k as f64]).unwrap();
            }
        }
    }
    let mut elems = Vec::new();
    for i in 0..nx {
        let nodes = vec![
            label(i, 0, 0),
            label(i + 1, 0, 0),
            label(i + 1, 1, 0),
            label(i, 1, 0),
            label(i, 0, 1),
            label(i + 1, 0, 1),
            label(i + 1, 1, 1),
            label(i, 1, 1),
        ];
        let e = i as u32 + 1;
        m.set_element(e, ElementKind::Hex8, nodes).unwrap();
        elems.push(e);
    }
    m.add_set("all", Set { elements: elems, ..Set::default() }).unwrap();
    let x0_nodes = vec![label(0, 0, 0), label(0, 1, 0), label(0, 1, 1), label(0, 0, 1)];
    m.add_set("x0_nodes", Set { nodes: x0_nodes, ..Set::default() }).unwrap();
    m.add_material("Mat", Material { elastic: Some(elastic), density, ..Material::default() }).unwrap();
    m.add_section(
        "solid",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_step(Step::new("Step", Procedure::Static { inertia_relief }), None).unwrap();
    m
}

fn free_bar_rod(n: usize, len: f64, area: f64, young: f64, rho: f64, force: f64, inertia_relief: bool) -> Model {
    let mut m = Model::default();
    for i in 0..=n {
        m.set_node(i as u32 + 1, [len * i as f64 / n as f64, 0.0, 0.0]).unwrap();
    }
    let elems: Vec<u32> = (1..=n as u32).inspect(|&i| m.set_element(i, ElementKind::Rod2, vec![i, i + 1]).unwrap()).collect();
    m.add_set("rod", Set { elements: elems, ..Set::default() }).unwrap();
    m.add_set("all_nodes", Set { nodes: (1..=n as u32 + 1).collect(), ..Set::default() }).unwrap();
    m.add_set("left", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: 0.3 }), density: Some(rho), ..Material::default() }).unwrap();
    m.add_section(
        "rod",
        Section {
            set: "rod".into(),
            material: "Mat".into(),
            kind: SectionKind::Rod { area },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_boundary_condition(
        "axial_only",
        BoundaryCondition::Displacement { target: Target::Set("all_nodes".into()), values: [None, Some(0.0), Some(0.0), None, None, None] },
    )
    .unwrap();
    m.add_load("push", Load::Force { target: Target::Set("left".into()), vector: [force, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    let mut step = Step::new("Step", Procedure::Static { inertia_relief });
    step.boundary_conditions.insert("axial_only".into());
    step.loads.insert("push".into());
    m.add_step(step, None).unwrap();
    m
}

/// Free bar pushed at x = 0 by F: a = F / (ρ A L), σ(x) = −(F/A)(1 − x/L).
#[test]
fn free_bar_pushed_at_end_matches_closed_form() {
    let (len, area, young, rho, force) = (2.0, 0.05, 2.0e11, 7850.0, 1000.0);
    // Without inertia relief, the free bar is refused as singular.
    let without = free_bar_rod(10, len, area, young, rho, force, false);
    assert!(solve_static(&without, None, &Limits::default()).is_err());

    // 1D Rod2 bar (10 elements).
    let n = 10;
    let rod = free_bar_rod(n, len, area, young, rho, force, true);
    let r = solve_static(&rod, None, &Limits::default()).unwrap();
    let ir = r.inertia_relief.expect("inertia_relief result");
    let want_a = force / (rho * area * len);
    assert!((ir.linear[0] - want_a).abs() < 1e-12 * want_a, "{:?} vs {want_a}", ir.linear);
    assert!(ir.linear[1].abs() < 1e-12 && ir.linear[2].abs() < 1e-12, "{:?}", ir.linear);
    assert!(ir.angular.iter().all(|v| v.abs() < 1e-12), "{:?}", ir.angular);
    assert!((ir.center_of_mass[0] - len / 2.0).abs() < 1e-12, "{:?}", ir.center_of_mass);
    assert!(r.reaction_total.iter().all(|v| *v == 0.0));
    assert!(r.warnings.is_empty(), "{:?}", r.warnings);
    for (i, e) in r.elements.iter().enumerate() {
        let x_mid = (i as f64 + 0.5) * len / n as f64;
        let want_sigma = -(force / area) * (1.0 - x_mid / len);
        let got_sigma = e.points[0].stress[0];
        assert!((got_sigma - want_sigma).abs() < 1e-9 * (force / area), "elem {i}: {got_sigma} vs {want_sigma}");
    }

    // 3D solid Hex8 bar (10 × 1 × 1 elements, zero boundary conditions, nu = 0 for exact 1D stress).
    let (w, h) = (0.2, 0.25);
    let area3d = w * h;
    let mut bar3d = hex8_bar(10, len, w, h, Elastic::Isotropic { young, poisson: 0.0 }, Some(rho), true);
    bar3d
        .add_load("push", Load::Force { target: Target::Set("x0_nodes".into()), vector: [force, 0.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    let mut step = bar3d.steps()[0].clone();
    step.loads.insert("push".into());
    bar3d.replace_step(step).unwrap();
    let r3 = solve_static(&bar3d, None, &Limits::default()).unwrap();
    let ir3 = r3.inertia_relief.expect("3d inertia_relief");
    let want_a3 = force / (rho * area3d * len);
    assert!((ir3.linear[0] - want_a3).abs() < 1e-12 * want_a3, "{:?} vs {want_a3}", ir3.linear);
    assert!(ir3.linear[1].abs() < 1e-12 * want_a3 && ir3.linear[2].abs() < 1e-12 * want_a3);
    assert!(ir3.angular.iter().all(|v| v.abs() < 1e-12 * want_a3), "{:?}", ir3.angular);
    assert!(r3.warnings.is_empty(), "{:?}", r3.warnings);
    for e in &r3.elements {
        // Average integration-point stress xx at the element centre x = (i + 0.5) * dx.
        let i = usize::try_from(e.label - 1).unwrap();
        let x_mid = (i as f64 + 0.5) * len / 10.0;
        let want_sigma = -(force / area3d) * (1.0 - x_mid / len);
        let mean_xx: f64 = e.points.iter().map(|p| p.stress[0]).sum::<f64>() / e.points.len() as f64;
        assert!((mean_xx - want_sigma).abs() < 1e-9 * (force / area3d), "elem {i}: {mean_xx} vs {want_sigma}");
    }
}

fn free_beam(n: usize, len: f64, dir: [f64; 3], orient: [f64; 3], load_dir: [f64; 3], load: f64, inertia_relief: bool) -> (Model, f64, f64) {
    let profile = BeamProfile::Rectangle { width: 0.05, height: 0.1 };
    let rho = 7850.0;
    let young = 2.1e11;
    let props = profile.properties(0.3);
    let mut m = Model::default();
    for i in 0..=n {
        let s = len * i as f64 / n as f64;
        m.set_node(i as u32 + 1, dir.map(|c| c * s)).unwrap();
    }
    let elems: Vec<u32> = (1..=n as u32).inspect(|&i| m.set_element(i, ElementKind::Beam2, vec![i, i + 1]).unwrap()).collect();
    m.add_set("beam", Set { elements: elems, ..Set::default() }).unwrap();
    m.add_set("left", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: 0.3 }), density: Some(rho), ..Material::default() }).unwrap();
    let formulation = Formulation { beam_theory: BeamTheory::EulerBernoulli, ..Formulation::default() };
    m.add_section(
        "beam",
        Section {
            set: "beam".into(),
            material: "Mat".into(),
            kind: SectionKind::Beam { profile, orientation: orient },
            formulation,
            reference_point: None,
        },
    )
    .unwrap();
    m.add_load("tip", Load::Force { target: Target::Set("left".into()), vector: load_dir.map(|c| load * c), distribution: Distribution::Total })
        .unwrap();
    let mut step = Step::new("Step", Procedure::Static { inertia_relief });
    step.loads.insert("tip".into());
    m.add_step(step, None).unwrap();
    (m, props.area, rho)
}

/// Free beam with transverse force P at x = 0: bending moment M(x) = P x (1 − x/L)², peaking at
/// x = L/3 with M_max = 4 P L / 27.
#[test]
fn free_beam_transverse_force_bending_moment_peaks_at_third_span() {
    let (len, p) = (3.0, 1200.0);
    // Without inertia relief, the free beam is refused.
    let (without, _, _) = free_beam(3, len, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], p, false);
    assert!(solve_static(&without, None, &Limits::default()).is_err());

    // Both 3 elements (exact nodes at 0, L/3, 2L/3, L) and 12 elements, plus a skewed 3D beam!
    for (n, dir, orient, load_dir) in [
        (3, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
        (12, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
        (6, [0.6, 0.8, 0.0], [-0.8, 0.6, 0.0], [0.0, 0.0, 1.0]),
    ] {
        let (model, area, rho) = free_beam(n, len, dir, orient, load_dir, p, true);
        let r = solve_static(&model, None, &Limits::default()).unwrap();
        let ir = r.inertia_relief.expect("inertia_relief");
        let want_a = p / (rho * area * len);
        for c in 0..3 {
            assert!((ir.linear[c] - want_a * load_dir[c]).abs() < 1e-10 * want_a, "{:?}", ir.linear);
        }
        // Torque about CM = (−L/2 dir) × (P load_dir), inertia = (1/12) ρ A L³.
        let want_alpha_mag = 6.0 * p / (rho * area * len * len);
        let alpha_mag = (ir.angular[0].powi(2) + ir.angular[1].powi(2) + ir.angular[2].powi(2)).sqrt();
        assert!((alpha_mag - want_alpha_mag).abs() < 1e-10 * want_alpha_mag, "{alpha_mag} vs {want_alpha_mag}");
        assert!(r.reaction_total.iter().all(|v| *v == 0.0));
        assert!(r.warnings.is_empty(), "{:?}", r.warnings);

        let scale = p * len;
        let mut peak = 0.0f64;
        for (i, beam) in r.beams.iter().enumerate() {
            let x0 = len * i as f64 / n as f64;
            let x1 = len * (i + 1) as f64 / n as f64;
            let want_m0 = p * x0 * (1.0 - x0 / len).powi(2);
            let want_m1 = p * x1 * (1.0 - x1 / len).powi(2);
            let m0 = beam.forces.ends[0][4].abs();
            let m1 = beam.forces.ends[1][4].abs();
            assert!((m0 - want_m0).abs() < 1e-9 * scale, "n={n} elem={i} x0={x0}: {m0} vs {want_m0}");
            assert!((m1 - want_m1).abs() < 1e-9 * scale, "n={n} elem={i} x1={x1}: {m1} vs {want_m1}");
            peak = peak.max(m0).max(m1);
        }
        let want_peak = 4.0 * p * len / 27.0;
        assert!((peak - want_peak).abs() < 1e-9 * scale, "n={n}: peak {peak} vs {want_peak}");
        // Free ends carry zero moment and (at x = L) zero shear.
        assert!(r.beams[0].forces.ends[0][4].abs() < 1e-9 * scale);
        assert!(r.beams[n - 1].forces.ends[1][2].abs() < 1e-9 * p);
        assert!(r.beams[n - 1].forces.ends[1][4].abs() < 1e-9 * scale);
    }
}

/// Free fall under uniform gravity: a = g, zero displacement, zero stress.
#[test]
fn free_fall_under_gravity_is_stress_free() {
    let mut m = hex8_bar(4, 2.0, 0.5, 0.5, Elastic::Isotropic { young: 1.0e10, poisson: 0.3 }, Some(2700.0), true);
    m.add_load("g", Load::Gravity { acceleration: [0.0, 0.0, -9.81], set: None }).unwrap();
    let mut step = m.steps()[0].clone();
    step.loads.insert("g".into());
    m.replace_step(step).unwrap();
    let r = solve_static(&m, None, &Limits::default()).unwrap();
    let ir = r.inertia_relief.expect("inertia_relief");
    assert!((ir.linear[2] + 9.81).abs() < 1e-12, "{:?}", ir.linear);
    assert!(ir.linear[0].abs() < 1e-12 && ir.linear[1].abs() < 1e-12);
    assert!(ir.angular.iter().all(|v| v.abs() < 1e-12));
    assert!(r.displacement.iter().flatten().all(|v| v.abs() < 1e-12));
    assert!(r.von_mises.iter().all(|v| v.abs() < 1e-6));
    assert!(r.warnings.is_empty(), "{:?}", r.warnings);
}

/// Partially supported models retain only the remaining rigid-body motions.
#[test]
fn partially_supported_models_accelerate_along_free_directions_only() {
    let (len, w, h, rho, f_in, f_out) = (2.0, 1.0, 1.0, 1000.0, 400.0, 300.0);
    let mass = rho * len * w * h;
    // Symmetry on z = 0 along Z (`Symmetry::Z`), leaving X and Y translation plus Z rotation free.
    let mut m = hex8_bar(2, len, w, h, Elastic::Isotropic { young: 1.0e9, poisson: 0.3 }, Some(rho), true);
    let z0_nodes: Vec<u32> = m.nodes().iter().filter(|(_, n)| n.xyz[2] == 0.0).map(|(l, _)| *l).collect();
    m.add_set("z0", Set { nodes: z0_nodes, ..Set::default() }).unwrap();
    m.add_boundary_condition("sym_z", BoundaryCondition::Symmetry { target: Target::Set("z0".into()), plane: Symmetry::Z }).unwrap();
    // Apply force on x0_nodes along X and Z: Z is reacted by symmetry, X accelerates with inertia relief.
    m.add_load("push", Load::Force { target: Target::Set("x0_nodes".into()), vector: [f_in, 0.0, f_out], distribution: Distribution::Total })
        .unwrap();
    let mut step = m.steps()[0].clone();
    step.boundary_conditions.insert("sym_z".into());
    step.loads.insert("push".into());
    m.replace_step(step).unwrap();
    let r = solve_static(&m, None, &Limits::default()).unwrap();
    let ir = r.inertia_relief.expect("inertia_relief");
    assert!((ir.linear[0] - f_in / mass).abs() < 1e-11, "{:?}", ir.linear);
    assert!(ir.linear[1].abs() < 1e-11 && ir.linear[2].abs() < 1e-11, "{:?}", ir.linear);
    assert!(ir.angular.iter().all(|v| v.abs() < 1e-11), "{:?}", ir.angular);
    assert!((r.reaction_total[2] + f_out).abs() < 1e-9, "{:?}", r.reaction_total);
    assert!(r.reaction_total[0].abs() < 1e-9 && r.reaction_total[1].abs() < 1e-9);
    assert!(r.warnings.is_empty(), "{:?}", r.warnings);

    // Pinned at one point (1, [0, 0, 0]): translations of node 1 are fixed, rotations about it
    // remain free!
    let mut pinned = hex8_bar(2, len, w, h, Elastic::Isotropic { young: 1.0e9, poisson: 0.3 }, Some(rho), true);
    pinned.add_set("pin", Set { nodes: vec![1], ..Set::default() }).unwrap();
    pinned.add_boundary_condition("pin", BoundaryCondition::Fixed { target: Target::Set("pin".into()) }).unwrap();
    pinned
        .add_load("push", Load::Force { target: Target::Set("x0_nodes".into()), vector: [0.0, 0.0, f_out], distribution: Distribution::Total })
        .unwrap();
    let mut step = pinned.steps()[0].clone();
    step.boundary_conditions.insert("pin".into());
    step.loads.insert("push".into());
    pinned.replace_step(step).unwrap();
    let rp = solve_static(&pinned, None, &Limits::default()).unwrap();
    let irp = rp.inertia_relief.expect("pinned inertia_relief");
    // Rigid rotation about node 1 [0,0,0]: linear acceleration at CM satisfies a_cm = α × (x_cm − 0).
    let [ax, ay, az] = irp.angular;
    let [cx, cy, cz] = irp.center_of_mass;
    let cross_cm = [ay * cz - az * cy, az * cx - ax * cz, ax * cy - ay * cx];
    for c in 0..3 {
        assert!((irp.linear[c] - cross_cm[c]).abs() < 1e-10, "c={c}: {:?} vs {cross_cm:?}", irp.linear);
    }
    assert!(rp.warnings.is_empty(), "{:?}", rp.warnings);
}

/// Already supported models solve normally with zero rigid acceleration and a clear warning.
#[test]
fn already_supported_model_reports_zero_acceleration_and_warns() {
    let mut m = hex8_bar(2, 2.0, 1.0, 1.0, Elastic::Isotropic { young: 1.0e9, poisson: 0.3 }, Some(1000.0), true);
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("x0_nodes".into()) }).unwrap();
    let right_nodes: Vec<u32> = m.nodes().iter().filter(|(_, n)| (n.xyz[0] - 2.0).abs() < 1e-12).map(|(l, _)| *l).collect();
    m.add_set("right", Set { nodes: right_nodes, ..Set::default() }).unwrap();
    m.add_load("pull", Load::Force { target: Target::Set("right".into()), vector: [100.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    let mut step = m.steps()[0].clone();
    step.boundary_conditions.insert("clamp".into());
    step.loads.insert("pull".into());
    m.replace_step(step).unwrap();
    let r = solve_static(&m, None, &Limits::default()).unwrap();
    let ir = r.inertia_relief.expect("inertia_relief");
    assert_eq!(ir.linear, [0.0; 3]);
    assert_eq!(ir.angular, [0.0; 3]);
    assert!((r.reaction_total[0] + 100.0).abs() < 1e-9);
    assert!(r.warnings.iter().any(|w| w.contains("already supported")), "{:?}", r.warnings);
}

/// Disconnected parts, missing densities, and internal mechanisms are refused clearly.
#[test]
fn disconnected_parts_missing_density_and_mechanisms_are_refused() {
    // Disconnected parts: two free bars in one model.
    let mut two = hex8_bar(1, 1.0, 1.0, 1.0, Elastic::Isotropic { young: 1.0e9, poisson: 0.3 }, Some(1000.0), true);
    let base = 100u32;
    for k in 0..2 {
        for j in 0..2 {
            for i in 0..2 {
                two.set_node(base + i + 2 * (j + 2 * k), [5.0 + f64::from(i), f64::from(j), f64::from(k)]).unwrap();
            }
        }
    }
    two.set_element(2, ElementKind::Hex8, vec![100, 101, 103, 102, 104, 105, 107, 106]).unwrap();
    two.add_set("second", Set { elements: vec![2], ..Set::default() }).unwrap();
    two.add_section(
        "solid2",
        Section {
            set: "second".into(),
            material: "Mat".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    two.add_load("push", Load::Force { target: Target::Set("x0_nodes".into()), vector: [10.0, 0.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    let mut step = two.steps()[0].clone();
    step.loads.insert("push".into());
    two.replace_step(step).unwrap();
    let err = solve_static(&two, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("disconnected parts"), "{err}");

    // If the second part is completely fixed, only the free part remains in K_ff and it solves!
    two.add_set("second_nodes", Set { nodes: (100..108).collect(), ..Set::default() }).unwrap();
    two.add_boundary_condition("fix_second", BoundaryCondition::Fixed { target: Target::Set("second_nodes".into()) }).unwrap();
    let mut step = two.steps()[0].clone();
    step.boundary_conditions.insert("fix_second".into());
    two.replace_step(step).unwrap();
    assert!(solve_static(&two, None, &Limits::default()).is_ok());

    // Missing density is refused.
    let no_density = hex8_bar(1, 1.0, 1.0, 1.0, Elastic::Isotropic { young: 1.0e9, poisson: 0.3 }, None, true);
    let err = solve_static(&no_density, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("density"), "{err}");

    // 3D Rod2 bar without transverse restraint has zero-stiffness transverse mechanisms: refused.
    let mut mech = free_bar_rod(2, 1.0, 0.1, 2e11, 7850.0, 10.0, true);
    let mut step = mech.steps()[0].clone();
    step.boundary_conditions.clear();
    mech.replace_step(step).unwrap();
    let res = solve_static(&mech, None, &Limits::default());
    assert!(matches!(res, Err(fieldcraft_solver::Error::Singular(_))), "{res:?}");
}

/// Thread determinism and 2D plane stress inertia relief.
#[test]
fn inertia_relief_is_deterministic_and_works_in_2d() {
    let mut m = Model::default();
    let nx = 6usize;
    let (len, h, t, rho, p) = (3.0, 0.2, 0.05, 7850.0, 500.0);
    for j in 0..2 {
        for i in 0..=nx {
            m.set_node(1 + (i + (nx + 1) * j) as u32, [len * i as f64 / nx as f64, h * j as f64, 0.0]).unwrap();
        }
    }
    let mut elems = Vec::new();
    for i in 0..nx {
        let a = 1 + i as u32;
        let b = a + 1;
        let c = b + (nx as u32 + 1);
        let d = a + (nx as u32 + 1);
        let label = i as u32 + 1;
        m.set_element(label, ElementKind::Quad4, vec![a, b, c, d]).unwrap();
        elems.push(label);
    }
    m.add_set("all", Set { elements: elems, ..Set::default() }).unwrap();
    m.add_set("left", Set { nodes: vec![1, 1 + (nx as u32 + 1)], ..Set::default() }).unwrap();
    m.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), density: Some(rho), ..Material::default() })
        .unwrap();
    m.add_section(
        "plane",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::PlaneStress { thickness: t },
            formulation: Formulation { incompatible_modes: true, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    m.add_load("push", Load::Force { target: Target::Set("left".into()), vector: [0.0, p, 0.0], distribution: Distribution::Total }).unwrap();
    let mut step = Step::new("Step", Procedure::Static { inertia_relief: true });
    step.loads.insert("push".into());
    m.add_step(step, None).unwrap();

    let r1: StaticResult = parallel::with_threads(1, || solve_static(&m, None, &Limits::default()).unwrap());
    let r3: StaticResult = parallel::with_threads(3, || solve_static(&m, None, &Limits::default()).unwrap());
    assert_eq!(r1, r3);
    let ir = r1.inertia_relief.expect("2d inertia_relief");
    let mass = rho * len * h * t;
    assert!((ir.linear[1] - p / mass).abs() < 1e-11 * (p / mass), "{:?}", ir.linear);
    assert_eq!(ir.linear[2], 0.0);
    assert_eq!(ir.angular[0], 0.0);
    assert_eq!(ir.angular[1], 0.0);
    let i_zz = mass * (len * len + h * h) / 12.0;
    let want_az = (-len / 2.0) * p / i_zz;
    assert!((ir.angular[2] - want_az).abs() < 1e-9 * want_az.abs(), "{:?} vs {want_az}", ir.angular);
    assert!(r1.warnings.is_empty(), "{:?}", r1.warnings);
}

/// Dimensional invariance across length scales: a free 2 µm cube (`I / m = a² / 6 = 6.7e-13 < 1e-12`
/// in SI) and a free 2 km cube both keep all six rigid-body modes and recover exact linear and
/// angular accelerations, and a 2 µm free beam with mixed translation/rotation DOFs recovers the
/// exact peak bending moment `4 P L / 27`.
#[test]
fn inertia_relief_is_scale_invariant_from_micrometres_to_kilometres() {
    let (young, rho) = (2.1e11, 7850.0);
    for (a, force) in [(2.0e-6, 1.0e-6), (2.0e3, 1.0e6)] {
        let mut cube = hex8_bar(1, a, a, a, Elastic::Isotropic { young, poisson: 0.3 }, Some(rho), true);
        // Eccentric force on one corner [0, 0, 0] excites translation along X and rotation about Y and Z.
        cube.add_set("corner", Set { nodes: vec![1], ..Set::default() }).unwrap();
        cube.add_load("push", Load::Force { target: Target::Set("corner".into()), vector: [force, 0.0, 0.0], distribution: Distribution::Total })
            .unwrap();
        let mut step = cube.steps()[0].clone();
        step.loads.insert("push".into());
        cube.replace_step(step).unwrap();

        let r = solve_static(&cube, None, &Limits::default()).unwrap();
        let ir = r.inertia_relief.expect("scale-invariant inertia_relief");
        let mass = rho * a * a * a;
        let inertia = mass * a * a / 6.0;
        let want_ax = force / mass;
        // r = [−a/2, −a/2, −a/2], F = [force, 0, 0] => τ = r × F = [0, −(a/2) F, +(a/2) F].
        let want_ay = -(0.5 * a * force) / inertia;
        let want_az = (0.5 * a * force) / inertia;
        assert!((ir.linear[0] - want_ax).abs() < 1e-10 * want_ax, "a={a:e}: {:?} vs {want_ax}", ir.linear);
        assert!(ir.linear[1].abs() < 1e-10 * want_ax && ir.linear[2].abs() < 1e-10 * want_ax, "a={a:e}: {:?}", ir.linear);
        assert!(ir.angular[0].abs() < 1e-10 * want_az, "a={a:e}: {:?}", ir.angular);
        assert!((ir.angular[1] - want_ay).abs() < 1e-10 * want_ay.abs(), "a={a:e}: {:?} vs {want_ay}", ir.angular);
        assert!((ir.angular[2] - want_az).abs() < 1e-10 * want_az.abs(), "a={a:e}: {:?} vs {want_az}", ir.angular);
        assert!(r.warnings.is_empty(), "a={a:e}: {:?}", r.warnings);
    }

    // Micrometre Euler–Bernoulli beam (mixed translation/rotation stiffness rows differing by ~L²):
    // verifies that RIGID_NULLSPACE_TOL and ZERO_MASS_MODE stay scale-invariant together.
    let (len, p) = (2.0e-6, 1.0e-6);
    let profile = BeamProfile::Rectangle { width: 1.0e-7, height: 2.0e-7 };
    let props = profile.properties(0.3);
    let mut beam = Model::default();
    let n = 6usize;
    for i in 0..=n {
        beam.set_node(i as u32 + 1, [len * i as f64 / n as f64, 0.0, 0.0]).unwrap();
    }
    let elems: Vec<u32> = (1..=n as u32).inspect(|&i| beam.set_element(i, ElementKind::Beam2, vec![i, i + 1]).unwrap()).collect();
    beam.add_set("beam", Set { elements: elems, ..Set::default() }).unwrap();
    beam.add_set("left", Set { nodes: vec![1], ..Set::default() }).unwrap();
    beam.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: 0.3 }), density: Some(rho), ..Material::default() })
        .unwrap();
    beam.add_section(
        "beam",
        Section {
            set: "beam".into(),
            material: "Mat".into(),
            kind: SectionKind::Beam { profile, orientation: [0.0, 1.0, 0.0] },
            formulation: Formulation { beam_theory: BeamTheory::EulerBernoulli, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    beam.add_load("tip", Load::Force { target: Target::Set("left".into()), vector: [0.0, 0.0, p], distribution: Distribution::Total }).unwrap();
    let mut step = Step::new("Step", Procedure::Static { inertia_relief: true });
    step.loads.insert("tip".into());
    beam.add_step(step, None).unwrap();

    let rb = solve_static(&beam, None, &Limits::default()).unwrap();
    let irb = rb.inertia_relief.expect("micro beam inertia_relief");
    let want_az = p / (rho * props.area * len);
    let want_ry = 6.0 * p / (rho * props.area * len * len);
    assert!((irb.linear[2] - want_az).abs() < 1e-10 * want_az, "{:?} vs {want_az}", irb.linear);
    assert!((irb.angular[1] - want_ry).abs() < 1e-10 * want_ry, "{:?} vs {want_ry}", irb.angular);
    let peak = rb.beams.iter().flat_map(|b| [b.forces.ends[0][4].abs(), b.forces.ends[1][4].abs()]).fold(0.0f64, f64::max);
    let want_peak = 4.0 * p * len / 27.0;
    assert!((peak - want_peak).abs() < 1e-9 * p * len, "peak {peak} vs {want_peak}");
    assert!(rb.warnings.is_empty(), "{:?}", rb.warnings);
}

#[test]
fn prescribed_middle_node_and_bushing_stiffness_edge_cases_solve_cleanly() {
    use fieldcraft_model::{Connector, ConnectorKind, ReferencePoint};

    // 1. Two collinear Rod2 elements (1-2-3) with transverse DOFs held and node 2 held in X:
    //    kff splits into two 1-DOF blocks across the clamped node, yet the structure is connected
    //    and fully supported (r == 0).
    let mut rod = Model::default();
    rod.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    rod.set_node(2, [1.0, 0.0, 0.0]).unwrap();
    rod.set_node(3, [2.0, 0.0, 0.0]).unwrap();
    rod.set_element(1, ElementKind::Rod2, vec![1, 2]).unwrap();
    rod.set_element(2, ElementKind::Rod2, vec![2, 3]).unwrap();
    rod.add_material(
        "Mat",
        Material { elastic: Some(Elastic::Isotropic { young: 1000.0, poisson: 0.3 }), density: Some(1.0), ..Material::default() },
    )
    .unwrap();
    rod.add_set("all", Set { nodes: vec![1, 2, 3], elements: vec![1, 2], ..Set::default() }).unwrap();
    rod.add_set("mid", Set { nodes: vec![2], ..Set::default() }).unwrap();
    rod.add_set("end", Set { nodes: vec![3], ..Set::default() }).unwrap();
    rod.add_section(
        "s",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Rod { area: 1.0 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    rod.add_boundary_condition(
        "trans",
        BoundaryCondition::Displacement { target: Target::Set("all".into()), values: [None, Some(0.0), Some(0.0), None, None, None] },
    )
    .unwrap();
    rod.add_boundary_condition(
        "midx",
        BoundaryCondition::Displacement { target: Target::Set("mid".into()), values: [Some(0.0), None, None, None, None, None] },
    )
    .unwrap();
    rod.add_load("pull", Load::Force { target: Target::Set("end".into()), vector: [10.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    let mut step = Step::new("Run", Procedure::Static { inertia_relief: true });
    step.boundary_conditions.insert("trans".into());
    step.boundary_conditions.insert("midx".into());
    step.loads.insert("pull".into());
    rod.add_step(step, None).unwrap();
    let res = solve_static(&rod, None, &Limits::default()).unwrap();
    assert_eq!(res.inertia_relief.unwrap().linear, [0.0; 3]);

    // 2. Grounded Bushing on one RP with zero Y stiffness (must select Y as a temporary support)
    //    and with large contrast [1e12, 1000, ...] (must treat Y as elastically supported, r == 0).
    let rp_model = |stiffness: [f64; 6]| -> Model {
        let mut m = Model::default();
        m.add_reference_point("RP", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        m.add_mass(
            "M",
            fieldcraft_model::PointMass {
                target: Target::ReferencePoint("RP".into()),
                mass: Some(fieldcraft_model::Mass::Isotropic(1.0)),
                inertia: Some([1.0, 1.0, 1.0, 0.0, 0.0, 0.0]),
            },
        )
        .unwrap();
        m.add_connector("Bush", Connector::bushing(Target::ReferencePoint("RP".into()), None, stiffness, None)).unwrap();
        m.add_load("Fy", Load::Force { target: Target::ReferencePoint("RP".into()), vector: [0.0, 1.0, 0.0], distribution: Distribution::Total })
            .unwrap();
        let mut st = Step::new("Run", Procedure::Static { inertia_relief: true });
        st.loads.insert("Fy".into());
        m.add_step(st, None).unwrap();
        m
    };

    let free_y = solve_static(&rp_model([1000.0, 0.0, 1000.0, 1000.0, 1000.0, 1000.0]), None, &Limits::default()).unwrap();
    let ir_free = free_y.inertia_relief.unwrap();
    assert!((ir_free.linear[1] - 1.0).abs() < 1e-12, "{:?}", ir_free.linear);

    let stiff_contrast = solve_static(&rp_model([1.0e12, 1000.0, 1.0e12, 1.0e12, 1.0e12, 1.0e12]), None, &Limits::default()).unwrap();
    let ir_stiff = stiff_contrast.inertia_relief.unwrap();
    assert_eq!(ir_stiff.linear, [0.0; 3]);
    assert!((stiff_contrast.reference_points[0].displacement[1] - 1.0e-3).abs() < 1e-12);

    // 3. Rotated bushing with stiffness [1, 0, 1e16, 1e16, 1e16, 1e16] and axes [1,1,0]/[-1,1,0]:
    //    equilibrating H_k before Jacobi resolves the small coupled XY block and balances [-1,1,0].
    let mut rot_bush = Model::default();
    rot_bush.add_reference_point("RP", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    rot_bush
        .add_mass(
            "M",
            fieldcraft_model::PointMass {
                target: Target::ReferencePoint("RP".into()),
                mass: Some(fieldcraft_model::Mass::Isotropic(1.0)),
                inertia: Some([1.0, 1.0, 1.0, 0.0, 0.0, 0.0]),
            },
        )
        .unwrap();
    rot_bush
        .add_connector(
            "Bush",
            Connector {
                kind: ConnectorKind::Bushing,
                first: Target::ReferencePoint("RP".into()),
                second: None,
                axis: Some([1.0, 1.0, 0.0]),
                axis2: Some([-1.0, 1.0, 0.0]),
                stiffness: Some([1.0, 0.0, 1.0e16, 1.0e16, 1.0e16, 1.0e16]),
                damping: None,
            },
        )
        .unwrap();
    rot_bush
        .add_load("F", Load::Force { target: Target::ReferencePoint("RP".into()), vector: [-1.0, 1.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    let mut st_rb = Step::new("Run", Procedure::Static { inertia_relief: true });
    st_rb.loads.insert("F".into());
    rot_bush.add_step(st_rb, None).unwrap();
    let res_rb = solve_static(&rot_bush, None, &Limits::default()).unwrap();
    let ir_rb = res_rb.inertia_relief.unwrap();
    assert!((ir_rb.linear[0] + 1.0).abs() < 1e-10 && (ir_rb.linear[1] - 1.0).abs() < 1e-10, "{:?}", ir_rb.linear);

    // 4. Internal mechanism: coincident RPs A (hinged about X) and B (hinged about Y) joined by
    //    a prescribed-DOF translational bushing must be refused (not one global rigid motion).
    let mut mech = Model::default();
    mech.add_reference_point("A", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    mech.add_reference_point("B", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 2 }).unwrap();
    for (mname, rp) in [("MA", "A"), ("MB", "B")] {
        mech.add_mass(
            mname,
            fieldcraft_model::PointMass {
                target: Target::ReferencePoint(rp.into()),
                mass: Some(fieldcraft_model::Mass::Isotropic(1.0)),
                inertia: Some([1.0, 1.0, 1.0, 0.0, 0.0, 0.0]),
            },
        )
        .unwrap();
    }
    mech.add_connector(
        "HA",
        Connector {
            kind: ConnectorKind::Hinge,
            first: Target::ReferencePoint("A".into()),
            second: None,
            axis: Some([1.0, 0.0, 0.0]),
            axis2: None,
            stiffness: None,
            damping: None,
        },
    )
    .unwrap();
    mech.add_connector(
        "HB",
        Connector {
            kind: ConnectorKind::Hinge,
            first: Target::ReferencePoint("B".into()),
            second: None,
            axis: Some([0.0, 1.0, 0.0]),
            axis2: None,
            stiffness: None,
            damping: None,
        },
    )
    .unwrap();
    mech.add_connector(
        "Link",
        Connector::bushing(Target::ReferencePoint("A".into()), Some(Target::ReferencePoint("B".into())), [1000.0, 0.0, 0.0, 0.0, 0.0, 0.0], None),
    )
    .unwrap();
    mech.add_load("Mx", Load::Moment { target: Target::ReferencePoint("A".into()), vector: [1.0, 0.0, 0.0], distribution: Default::default() })
        .unwrap();
    let mut st_mech = Step::new("Run", Procedure::Static { inertia_relief: true });
    st_mech.loads.insert("Mx".into());
    mech.add_step(st_mech, None).unwrap();
    let err_mech = solve_static(&mech, None, &Limits::default()).unwrap_err();
    assert!(err_mech.to_string().contains("internal mechanism"), "{err_mech}");

    // 5. Inclined Slider along [1, 1, 0] with force [1, 1, 0]: summary recovers both X and Y
    //    acceleration components [1, 1, 0] after constraint expansion.
    let mut slider = Model::default();
    slider.add_reference_point("RP", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    slider
        .add_mass(
            "M",
            fieldcraft_model::PointMass {
                target: Target::ReferencePoint("RP".into()),
                mass: Some(fieldcraft_model::Mass::Isotropic(1.0)),
                inertia: Some([1.0, 1.0, 1.0, 0.0, 0.0, 0.0]),
            },
        )
        .unwrap();
    slider
        .add_connector(
            "Slide",
            Connector {
                kind: ConnectorKind::Slider,
                first: Target::ReferencePoint("RP".into()),
                second: None,
                axis: Some([1.0, 1.0, 0.0]),
                axis2: None,
                stiffness: None,
                damping: None,
            },
        )
        .unwrap();
    slider
        .add_load("F", Load::Force { target: Target::ReferencePoint("RP".into()), vector: [1.0, 1.0, 0.0], distribution: Distribution::Total })
        .unwrap();
    let mut st_sl = Step::new("Run", Procedure::Static { inertia_relief: true });
    st_sl.loads.insert("F".into());
    slider.add_step(st_sl, None).unwrap();
    let res_sl = solve_static(&slider, None, &Limits::default()).unwrap();
    let ir_sl = res_sl.inertia_relief.unwrap();
    assert!((ir_sl.linear[0] - 1.0).abs() < 1e-12 && (ir_sl.linear[1] - 1.0).abs() < 1e-12 && ir_sl.linear[2].abs() < 1e-12, "{:?}", ir_sl.linear);

    // 6. Soft grounded spring (`k = 1` vs `Rod2` `E = 1e9`, ratio 1e-9 > Cholesky `PIVOT_TOLERANCE`):
    //    solves as already supported with `a_x == 0` and `Ux == [1, 1]`, not as a free body.
    let mut soft = free_bar_rod(1, 1.0, 1.0, 1.0e9, 1.0, 1.0, true);
    soft.add_connector("SoftGround", Connector::bushing(Target::Set("left".into()), None, [1.0, 0.0, 0.0, 0.0, 0.0, 0.0], None)).unwrap();
    let res_soft = solve_static(&soft, None, &Limits::default()).unwrap();
    let ir_soft = res_soft.inertia_relief.unwrap();
    assert_eq!(ir_soft.linear, [0.0; 3]);
    assert_eq!(ir_soft.angular, [0.0; 3]);
    assert!(res_soft.warnings.iter().any(|w| w.contains("already supported")), "{:?}", res_soft.warnings);
    for (idx, disp) in res_soft.displacement.iter().enumerate() {
        assert!((disp[0] - 1.0).abs() < 1e-6, "node {idx} Ux = {}", disp[0]);
    }
}
