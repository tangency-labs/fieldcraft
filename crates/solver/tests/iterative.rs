//! End-to-end verification of the opt-in iterative PCG solver (`solver: "iterative"`,
//! nodal `BlockJacobi` preconditioner) on linear static, coupled temperature–displacement,
//! and steady/transient heat transfer analyses.

mod common;

use std::f64::consts::FRAC_PI_2;

use common::*;
use fieldcraft_model::{
    BoundaryCondition, CouplingKind, Directional, Distribution, ElementKind, Load, Material, Procedure, Symmetry, Target, Thermal, Transient,
};
use fieldcraft_parallel as parallel;
use fieldcraft_solver::{
    Error, HeatOptions, IterativeOptions, Limits, LinearSolver, PreconditionerKind, StaticOptions, StaticResult, pcg, solve_heat, solve_heat_with,
    solve_static, solve_static_with,
};

fn iter_static_opts() -> StaticOptions {
    StaticOptions { solver: LinearSolver::Iterative, iterative: IterativeOptions::default() }
}

fn iter_heat_opts() -> HeatOptions {
    HeatOptions { solver: LinearSolver::Iterative, iterative: IterativeOptions::default() }
}

fn max_vec3_diff(a: &[[f64; 3]], b: &[[f64; 3]]) -> (f64, f64) {
    let diff = a.iter().zip(b).flat_map(|(u, v)| (0..3).map(move |k| (u[k] - v[k]).abs())).fold(0.0_f64, f64::max);
    let scale = b.iter().flat_map(|v| v.iter().map(|c| c.abs())).fold(0.0_f64, f64::max);
    (diff, scale)
}

fn max_vec6_diff(a: &[[f64; 6]], b: &[[f64; 6]]) -> (f64, f64) {
    let diff = a.iter().zip(b).flat_map(|(u, v)| (0..6).map(move |k| (u[k] - v[k]).abs())).fold(0.0_f64, f64::max);
    let scale = b.iter().flat_map(|v| v.iter().map(|c| c.abs())).fold(0.0_f64, f64::max);
    (diff, scale)
}

fn assert_matches_direct_static(label: &str, direct: &StaticResult, iter_res: &StaticResult, rel_tol: f64) {
    assert_eq!(iter_res.stats.factor_entries, 0, "{label}: iterative solve should not build a Cholesky factor");
    assert_eq!(iter_res.stats.dofs, direct.stats.dofs, "{label}");
    assert_eq!(iter_res.stats.equations, direct.stats.equations, "{label}");
    let stats = iter_res.iterative.expect("iterative stats present");
    assert_eq!(stats.preconditioner, PreconditionerKind::BlockJacobi, "{label}");
    assert!(stats.residual <= pcg::DEFAULT_TOLERANCE, "{label}: residual={:.3e}", stats.residual);
    assert!(stats.preconditioner_entries > 0, "{label}");

    let (du, su) = max_vec3_diff(&iter_res.displacement, &direct.displacement);
    assert!(du <= rel_tol * su.max(1.0), "{label}: displacement diff {du:.3e} vs scale {su:.3e}");
    let (dr, sr) = max_vec3_diff(&iter_res.reaction, &direct.reaction);
    assert!(dr <= rel_tol * sr.max(1.0), "{label}: reaction diff {dr:.3e} vs scale {sr:.3e}");
    let (ds, ss) = max_vec6_diff(&iter_res.stress, &direct.stress);
    assert!(ds <= rel_tol * ss.max(1.0), "{label}: stress diff {ds:.3e} vs scale {ss:.3e}");
}

#[test]
fn patch_test_solid_elements_match_direct_and_exact() {
    let (young, nu, p) = (1000.0, 0.25, 10.0);
    for (kind, name) in [(ElementKind::Tet4, "tet4"), (ElementKind::Hex8, "hex8"), (ElementKind::Tet10, "tet10"), (ElementKind::Hex20, "hex20")] {
        let mut g = grid([2, 2, 2], kind, |q| [2.0 * q[0], q[1], q[2]]);
        g.define(iso(young, nu), None, full(), Procedure::Static {});
        g.symmetry("x0", Symmetry::X, |q| near(q[0], 0.0));
        g.symmetry("y0", Symmetry::Y, |q| near(q[1], 0.0));
        g.symmetry("z0", Symmetry::Z, |q| near(q[2], 0.0));
        g.face_set("end", |q| near(q[0], 1.0));
        g.load("pull", Load::Pressure { set: "end".into(), magnitude: -p });

        let direct = solve_static(&g.model, None, &Limits::default()).unwrap();
        let iter_res = solve_static_with(&g.model, None, &iter_static_opts(), &Limits::default()).unwrap();
        assert_matches_direct_static(name, &direct, &iter_res, 1e-8);

        // Exact uniaxial elasticity solution: u = (p/E) [x, -nu*y, -nu*z], sigma_xx = p.
        for (label, u) in iter_res.nodes.iter().zip(&iter_res.displacement) {
            let x = g.model.node(*label).unwrap().xyz;
            let want = [p * x[0] / young, -nu * p * x[1] / young, -nu * p * x[2] / young];
            for k in 0..3 {
                assert!((u[k] - want[k]).abs() <= 1e-8 * (p / young), "{name} node {label} dir {k}: {} vs {}", u[k], want[k]);
            }
        }
        for s in &iter_res.stress {
            assert!((s[0] - p).abs() <= 1e-7 * p, "{name}: sigma_xx={}", s[0]);
            for (k, &val) in s.iter().enumerate().skip(1) {
                assert!(val.abs() <= 1e-7 * p, "{name}: sigma[{k}]={val}");
            }
        }
    }
}

#[test]
fn cantilever_hex20_and_tet10_match_timoshenko_and_direct() {
    // 10 x 1 x 1 cantilever, E = 1000, nu = 0, clamped at x = 0, total tip force -1 in Z.
    // Timoshenko closed form: PL^3/(3EI) + PL/(kappa*G*A) = 4.0 + 0.024 = 4.024.
    let timoshenko = -4.024;
    for (kind, divs, name) in [(ElementKind::Hex20, [12, 2, 2], "hex20"), (ElementKind::Tet10, [8, 1, 1], "tet10")] {
        let mut g = grid(divs, kind, |q| [10.0 * q[0], q[1], q[2]]);
        g.define(iso(1000.0, 0.0), None, full(), Procedure::Static {});
        g.fixed("root", |q| near(q[0], 0.0));
        g.face_set("tip", |q| near(q[0], 1.0));
        g.load("P", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.0, -1.0], distribution: Distribution::default() });

        let direct = solve_static(&g.model, None, &Limits::default()).unwrap();
        let iter_res = solve_static_with(&g.model, None, &iter_static_opts(), &Limits::default()).unwrap();
        assert_matches_direct_static(name, &direct, &iter_res, 1e-7);

        let tip_nodes = g.nodes_where(|q| near(q[0], 1.0) && near(q[1], 0.5) && near(q[2], 0.5));
        let tip_label = *tip_nodes.first().unwrap();
        let idx = iter_res.nodes.binary_search(&tip_label).unwrap();
        let uz = iter_res.displacement[idx][2];
        assert!((uz - timoshenko).abs() <= 0.005 * timoshenko.abs(), "{name}: uz={uz} vs {timoshenko}");
        assert!((iter_res.reaction_total[2] - 1.0).abs() <= 1e-8, "{name}: reaction_z={}", iter_res.reaction_total[2]);
    }
}

#[test]
fn lame_thick_cylinder_matches_direct_and_theory() {
    // 3D quarter thick cylinder under internal pressure (plane strain, a = 1, b = 2, E = 1000, nu = 0.3, p = 10).
    let (a, b, young, nu, p) = (1.0, 2.0, 1000.0, 0.3, 10.0);
    let mut g = grid([6, 8, 1], ElementKind::Hex20, |q| {
        let r = a + (b - a) * q[0];
        let theta = FRAC_PI_2 * q[1];
        [r * libm::cos(theta), r * libm::sin(theta), q[2]]
    });
    g.define(iso(young, nu), None, full(), Procedure::Static {});
    g.symmetry("x0", Symmetry::X, |q| near(q[1], 1.0));
    g.symmetry("y0", Symmetry::Y, |q| near(q[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |q| near(q[2], 0.0));
    g.symmetry("z1", Symmetry::Z, |q| near(q[2], 1.0));
    g.face_set("bore", |q| near(q[0], 0.0));
    g.load("press", Load::Pressure { set: "bore".into(), magnitude: p });

    let direct = solve_static(&g.model, None, &Limits::default()).unwrap();
    let iter_res = solve_static_with(&g.model, None, &iter_static_opts(), &Limits::default()).unwrap();
    assert_matches_direct_static("lame-cylinder", &direct, &iter_res, 1e-7);

    // Closed-form plane-strain Lamé radial displacement at inner radius r = a.
    let ur_exact = (1.0 + nu) * p * a * a / (young * (b * b - a * a)) * ((1.0 - 2.0 * nu) * a + b * b / a);
    for label in g.nodes_where(|q| near(q[0], 0.0)) {
        let x = g.model.node(label).unwrap().xyz;
        let idx = iter_res.nodes.binary_search(&label).unwrap();
        let u = iter_res.displacement[idx];
        let r = (x[0] * x[0] + x[1] * x[1]).sqrt();
        let ur = (u[0] * x[0] + u[1] * x[1]) / r;
        assert!((ur - ur_exact).abs() <= 0.001 * ur_exact, "node {label}: ur={ur} vs {ur_exact}");
    }
}

#[test]
fn constrained_models_couplings_and_inclined_symmetry_match_direct() {
    // 1. Kinematic & distributing couplings through a reference point.
    for coupling in [CouplingKind::Kinematic, CouplingKind::Distributing] {
        let mut g = grid([4, 2, 2], ElementKind::Hex20, |q| [4.0 * q[0], q[1], q[2]]);
        g.define(iso(1000.0, 0.3), None, full(), Procedure::Static {});
        g.fixed("root", |q| near(q[0], 0.0));
        g.couple_faces("Tip", [4.0, 0.5, 0.5], coupling, &[1, 2, 3, 4, 5, 6], |q| near(q[0], 1.0));
        g.load("pull", Load::Force { target: Target::ReferencePoint("Tip".into()), vector: [5.0, 0.0, -1.0], distribution: Distribution::default() });
        let direct = solve_static(&g.model, None, &Limits::default()).unwrap();
        let iter_res = solve_static_with(&g.model, None, &iter_static_opts(), &Limits::default()).unwrap();
        assert_matches_direct_static(&format!("coupling-{coupling:?}"), &direct, &iter_res, 1e-7);
        assert_eq!(iter_res.reference_points.len(), 1);
        for k in 0..6 {
            let diff = (iter_res.reference_points[0].displacement[k] - direct.reference_points[0].displacement[k]).abs();
            assert!(diff <= 1e-7, "coupling {coupling:?} RP dof {k}: diff={diff:.3e}");
        }
    }

    // 2. Inclined symmetry plane (rotated 45 deg about Z).
    let s = libm::sin(0.5);
    let c = libm::cos(0.5);
    let rot = |v: [f64; 3]| [c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]];
    let mut g = grid([4, 2, 2], ElementKind::Hex8, |q| rot([4.0 * q[0], q[1], q[2]]));
    g.define(iso(1000.0, 0.3), None, full(), Procedure::Static {});
    g.fixed("root", |q| near(q[0], 0.0));
    g.symmetry("sym", Symmetry::from_normal(rot([0.0, 1.0, 0.0])).unwrap(), |q| near(q[1], 0.0));
    g.face_set("tip", |q| near(q[0], 1.0));
    g.load("shear", Load::Traction { set: "tip".into(), vector: rot([0.0, 0.0, -2.0]) });

    let direct = solve_static(&g.model, None, &Limits::default()).unwrap();
    let iter_res = solve_static_with(&g.model, None, &iter_static_opts(), &Limits::default()).unwrap();
    assert_matches_direct_static("inclined-symmetry", &direct, &iter_res, 1e-7);
}

#[test]
fn heat_steady_transient_and_coupled_thermoelastic_match_direct() {
    let k_cond = 45.0;

    // 1. Steady conduction slab: T linear from 20 to 100 along x in [0, 4].
    let mut g = grid([6, 2, 2], ElementKind::Hex20, |q| [4.0 * q[0], q[1], q[2]]);
    g.define(iso(1000.0, 0.3), None, full(), Procedure::HeatTransfer { transient: None });
    g.model
        .replace_material(
            "Mat",
            Material {
                elastic: Some(iso(1000.0, 0.3)),
                thermal: Some(Thermal { conductivity: Some(Directional::Isotropic(k_cond)), ..Thermal::default() }),
                ..Material::default()
            },
        )
        .unwrap();
    g.node_set("cold", |q| near(q[0], 0.0));
    g.bc("cold", BoundaryCondition::Temperature { target: Target::Set("cold".into()), value: 20.0 });
    g.node_set("hot", |q| near(q[0], 1.0));
    g.bc("hot", BoundaryCondition::Temperature { target: Target::Set("hot".into()), value: 100.0 });

    let h_dir = solve_heat(&g.model, None, &Limits::default()).unwrap();
    let h_it = solve_heat_with(&g.model, None, &iter_heat_opts(), &Limits::default()).unwrap();
    assert_eq!(h_it.stats.factor_entries, 0);
    let stats = h_it.iterative.expect("iterative heat stats");
    assert_eq!(stats.preconditioner, PreconditionerKind::BlockJacobi);
    assert!(stats.residual <= pcg::DEFAULT_TOLERANCE);
    for (a, b) in h_it.temperature().iter().zip(h_dir.temperature()) {
        assert!((a - b).abs() <= 1e-8, "steady T diff: {a} vs {b}");
    }

    // 2. Transient heat conduction (20 increments, cached BlockJacobi preconditioner across steps).
    let (rho, cp) = (7.8, 0.46);
    let mut gt = grid([8, 2, 2], ElementKind::Hex8, |q| [4.0 * q[0], q[1], q[2]]);
    let tr = Transient { end_time: 1.0, increment: 0.05, theta: 0.5, initial_temperature: 20.0 };
    gt.define(iso(1000.0, 0.3), Some(rho), full(), Procedure::HeatTransfer { transient: Some(tr) });
    gt.model
        .replace_material(
            "Mat",
            Material {
                elastic: Some(iso(1000.0, 0.3)),
                density: Some(rho),
                thermal: Some(Thermal { conductivity: Some(Directional::Isotropic(k_cond)), specific_heat: Some(cp), ..Thermal::default() }),
                ..Material::default()
            },
        )
        .unwrap();
    gt.node_set("hot", |q| near(q[0], 0.0));
    gt.bc("hot", BoundaryCondition::Temperature { target: Target::Set("hot".into()), value: 100.0 });

    let t_dir = solve_heat(&gt.model, None, &Limits::default()).unwrap();
    let t_it = solve_heat_with(&gt.model, None, &iter_heat_opts(), &Limits::default()).unwrap();
    assert_eq!(t_it.stats.factor_entries, 0);
    let t_stats = t_it.iterative.expect("transient iterative stats");
    assert!(t_stats.iterations >= 20, "expected summed iterations across 20 increments, got {}", t_stats.iterations);
    assert!(t_stats.residual <= pcg::DEFAULT_TOLERANCE);
    assert_eq!(t_it.frames.len(), t_dir.frames.len());
    for (fi, (f_it, f_dir)) in t_it.frames.iter().zip(&t_dir.frames).enumerate() {
        for (a, b) in f_it.iter().zip(f_dir) {
            assert!((a - b).abs() <= 1e-7, "frame {fi} T diff: {a} vs {b}");
        }
    }

    // 3. Coupled temperature-displacement step (thermal + mechanical both solved iteratively).
    let mut gc = grid([4, 2, 2], ElementKind::Hex8, |q| [4.0 * q[0], q[1], q[2]]);
    gc.define(iso(1000.0, 0.3), None, full(), Procedure::CoupledTemperatureDisplacement {});
    gc.model
        .replace_material(
            "Mat",
            Material {
                elastic: Some(iso(1000.0, 0.3)),
                thermal: Some(Thermal {
                    conductivity: Some(Directional::Isotropic(k_cond)),
                    expansion: Some(Directional::Isotropic(1.2e-5)),
                    reference_temperature: 20.0,
                    ..Thermal::default()
                }),
                ..Material::default()
            },
        )
        .unwrap();
    gc.symmetry("x0", Symmetry::X, |q| near(q[0], 0.0));
    gc.symmetry("y0", Symmetry::Y, |q| near(q[1], 0.0));
    gc.symmetry("z0", Symmetry::Z, |q| near(q[2], 0.0));
    gc.node_set("cold", |q| near(q[0], 0.0));
    gc.bc("cold", BoundaryCondition::Temperature { target: Target::Set("cold".into()), value: 20.0 });
    gc.node_set("hot", |q| near(q[0], 1.0));
    gc.bc("hot", BoundaryCondition::Temperature { target: Target::Set("hot".into()), value: 120.0 });

    let c_dir = solve_static(&gc.model, None, &Limits::default()).unwrap();
    let c_it = solve_static_with(&gc.model, None, &iter_static_opts(), &Limits::default()).unwrap();
    assert_matches_direct_static("coupled-thermoelastic", &c_dir, &c_it, 1e-7);
    let (tc_it, tc_dir) = (c_it.temperature.as_ref().unwrap(), c_dir.temperature.as_ref().unwrap());
    for (a, b) in tc_it.iter().zip(tc_dir) {
        assert!((a - b).abs() <= 1e-8, "coupled T diff: {a} vs {b}");
    }
}

#[test]
fn thread_determinism_bit_identical_on_1_2_7_threads() {
    let mut g = grid([6, 3, 3], ElementKind::Hex20, |q| [6.0 * q[0], q[1], q[2]]);
    g.define(iso(1000.0, 0.3), None, full(), Procedure::Static {});
    g.fixed("root", |q| near(q[0], 0.0));
    g.face_set("tip", |q| near(q[0], 1.0));
    g.load("P", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.0, -1.0], distribution: Distribution::default() });

    let opts = iter_static_opts();
    let r1 = parallel::with_threads(1, || solve_static_with(&g.model, None, &opts, &Limits::default()).unwrap());
    for threads in [2, 7] {
        let rt = parallel::with_threads(threads, || solve_static_with(&g.model, None, &opts, &Limits::default()).unwrap());
        assert_eq!(rt.iterative.map(|s| s.iterations), r1.iterative.map(|s| s.iterations), "threads={threads}");
        assert_eq!(rt.iterative.map(|s| s.residual.to_bits()), r1.iterative.map(|s| s.residual.to_bits()), "threads={threads}");
        assert!(
            r1.displacement.iter().flatten().zip(rt.displacement.iter().flatten()).all(|(a, b)| a.to_bits() == b.to_bits()),
            "displacements differ on {threads} threads"
        );
        assert!(
            r1.reaction.iter().flatten().zip(rt.reaction.iter().flatten()).all(|(a, b)| a.to_bits() == b.to_bits()),
            "reactions differ on {threads} threads"
        );
        assert!(
            r1.stress.iter().flatten().zip(rt.stress.iter().flatten()).all(|(a, b)| a.to_bits() == b.to_bits()),
            "stresses differ on {threads} threads"
        );
    }
}

#[test]
fn refusals_and_error_modes_for_static_and_heat() {
    // Simple well-posed static model.
    let mut gs = grid([4, 2, 2], ElementKind::Hex8, |q| [4.0 * q[0], q[1], q[2]]);
    gs.define(iso(1000.0, 0.3), None, full(), Procedure::Static {});
    gs.fixed("root", |q| near(q[0], 0.0));
    gs.face_set("tip", |q| near(q[0], 1.0));
    gs.load("P", Load::Traction { set: "tip".into(), vector: [0.0, 0.0, -1.0] });

    // Simple well-posed heat model.
    let mut gh = grid([4, 2, 2], ElementKind::Hex8, |q| [4.0 * q[0], q[1], q[2]]);
    gh.define(iso(1000.0, 0.3), None, full(), Procedure::HeatTransfer { transient: None });
    gh.model
        .replace_material(
            "Mat",
            Material {
                elastic: Some(iso(1000.0, 0.3)),
                thermal: Some(Thermal { conductivity: Some(Directional::Isotropic(45.0)), ..Thermal::default() }),
                ..Material::default()
            },
        )
        .unwrap();
    gh.node_set("cold", |q| near(q[0], 0.0));
    gh.bc("cold", BoundaryCondition::Temperature { target: Target::Set("cold".into()), value: 20.0 });
    gh.load("src", Load::HeatSource { set: "all".into(), power: 10.0 });

    // 1. Deferred solver: "auto" refused cleanly by name.
    let auto_s = StaticOptions { solver: LinearSolver::Auto, ..StaticOptions::default() };
    assert!(matches!(solve_static_with(&gs.model, None, &auto_s, &Limits::default()), Err(Error::NotSupported(m)) if m.contains("auto")));
    let auto_h = HeatOptions { solver: LinearSolver::Auto, ..HeatOptions::default() };
    assert!(matches!(solve_heat_with(&gh.model, None, &auto_h, &Limits::default()), Err(Error::NotSupported(m)) if m.contains("auto")));

    // 2. Deferred preconditioner: "amg" refused cleanly by name.
    let amg_iter = IterativeOptions { preconditioner: PreconditionerKind::Amg, ..IterativeOptions::default() };
    let amg_s = StaticOptions { solver: LinearSolver::Iterative, iterative: amg_iter };
    assert!(matches!(solve_static_with(&gs.model, None, &amg_s, &Limits::default()), Err(Error::NotSupported(m)) if m.contains("amg")));
    let amg_h = HeatOptions { solver: LinearSolver::Iterative, iterative: amg_iter };
    assert!(matches!(solve_heat_with(&gh.model, None, &amg_h, &Limits::default()), Err(Error::NotSupported(m)) if m.contains("amg")));

    // 3. Invalid tolerance refused.
    for bad_tol in [0.0, f64::NAN, 0.5] {
        let bad_iter = IterativeOptions { tolerance: bad_tol, ..IterativeOptions::default() };
        let bad_s = StaticOptions { solver: LinearSolver::Iterative, iterative: bad_iter };
        assert!(matches!(solve_static_with(&gs.model, None, &bad_s, &Limits::default()), Err(Error::Invalid(_))));
        let bad_h = HeatOptions { solver: LinearSolver::Iterative, iterative: bad_iter };
        assert!(matches!(solve_heat_with(&gh.model, None, &bad_h, &Limits::default()), Err(Error::Invalid(_))));
    }

    // 4. Tiny iteration cap -> NotConverged.
    let tight_iter = IterativeOptions { max_iterations: 2, ..IterativeOptions::default() };
    let tight_s = StaticOptions { solver: LinearSolver::Iterative, iterative: tight_iter };
    assert!(matches!(solve_static_with(&gs.model, None, &tight_s, &Limits::default()), Err(Error::NotConverged(_))));
    let tight_h = HeatOptions { solver: LinearSolver::Iterative, iterative: tight_iter };
    assert!(matches!(solve_heat_with(&gh.model, None, &tight_h, &Limits::default()), Err(Error::NotConverged(_))));

    // 5. Unconstrained free solid body -> Singular.
    let mut free_s = grid([2, 2, 2], ElementKind::Hex8, |q| q);
    free_s.define(iso(1000.0, 0.3), None, full(), Procedure::Static {});
    free_s.face_set("tip", |q| near(q[0], 1.0));
    free_s.load("P", Load::Traction { set: "tip".into(), vector: [1.0, 0.0, 0.0] });
    assert!(matches!(solve_static_with(&free_s.model, None, &iter_static_opts(), &Limits::default()), Err(Error::Singular(_))));

    // 6. Unconstrained floating heat body -> Singular.
    let mut free_h = grid([2, 2, 2], ElementKind::Hex8, |q| q);
    free_h.define(iso(1000.0, 0.3), None, full(), Procedure::HeatTransfer { transient: None });
    free_h
        .model
        .replace_material(
            "Mat",
            Material {
                elastic: Some(iso(1000.0, 0.3)),
                thermal: Some(Thermal { conductivity: Some(Directional::Isotropic(45.0)), ..Thermal::default() }),
                ..Material::default()
            },
        )
        .unwrap();
    free_h.load("src", Load::HeatSource { set: "all".into(), power: 10.0 });
    assert!(matches!(solve_heat_with(&free_h.model, None, &iter_heat_opts(), &Limits::default()), Err(Error::Singular(_))));

    // 7. Cooperative cancellation -> Cancelled.
    let p_s = fieldcraft_model::progress::Progress::new();
    p_s.cancel();
    let res_s = fieldcraft_model::progress::scoped(Some(p_s), || solve_static_with(&gs.model, None, &iter_static_opts(), &Limits::default()));
    assert_eq!(res_s, Err(Error::Model(fieldcraft_model::Error::Cancelled)));

    let p_h = fieldcraft_model::progress::Progress::new();
    p_h.cancel();
    let res_h = fieldcraft_model::progress::scoped(Some(p_h), || solve_heat_with(&gh.model, None, &iter_heat_opts(), &Limits::default()));
    assert_eq!(res_h, Err(Error::Model(fieldcraft_model::Error::Cancelled)));
}

#[test]
fn singular_balanced_free_body_refused() {
    let mut g = grid([2, 2, 2], ElementKind::Hex8, |q| [2.0 * q[0], q[1], q[2]]);
    g.define(iso(1000.0, 0.3), None, full(), Procedure::Static {});
    g.face_set("left", |q| near(q[0], 0.0));
    g.face_set("right", |q| near(q[0], 1.0));
    g.load("pull_left", Load::Traction { set: "left".into(), vector: [-10.0, 0.0, 0.0] });
    g.load("pull_right", Load::Traction { set: "right".into(), vector: [10.0, 0.0, 0.0] });

    let dir = solve_static(&g.model, None, &Limits::default());
    assert!(matches!(&dir, Err(Error::Singular(m)) if m.contains("node ")), "direct got {dir:?}");
    let it = solve_static_with(&g.model, None, &iter_static_opts(), &Limits::default());
    assert!(matches!(&it, Err(Error::Singular(m)) if m.contains("node ")), "iterative got {it:?}");
}

#[test]
fn singular_detached_unrestrained_part_refused() {
    use fieldcraft_model::{Coupling, CouplingKind, Dofs, ElementFace, Formulation, Model, ReferencePoint, Section, SectionKind, Set, Step};

    let mut m = Model::default();
    // Held part (nodes 1..=8, element 1) at x in [0, 1].
    let corners =
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
    for (i, c) in corners.iter().enumerate() {
        m.set_node(i as u32 + 1, *c).unwrap();
    }
    m.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();

    // Detached unrestrained part (nodes 101..=108, element 2) at x in [5, 6].
    for (i, c) in corners.iter().enumerate() {
        m.set_node(101 + i as u32, [c[0] + 5.0, c[1], c[2]]).unwrap();
    }
    m.set_element(2, ElementKind::Hex8, (101..=108).collect()).unwrap();

    m.add_set("all", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
    m.add_set("root", Set { nodes: vec![1, 4, 5, 8], ..Set::default() }).unwrap();
    m.add_set("tip", Set { faces: vec![ElementFace { element: 1, face: 4 }], ..Set::default() }).unwrap();
    m.add_material("Mat", Material { elastic: Some(iso(1000.0, 0.3)), ..Material::default() }).unwrap();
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
    m.add_step(Step::new("Step", Procedure::Static {}), None).unwrap();
    m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.set_boundary_condition_active("Step", "fix", true).unwrap();
    m.add_load("pull", Load::Traction { set: "tip".into(), vector: [10.0, 0.0, 0.0] }).unwrap();
    m.set_load_active("Step", "pull", true).unwrap();

    let dir = solve_static(&m, None, &Limits::default());
    assert!(matches!(&dir, Err(Error::Singular(msg)) if msg.contains("node 10")), "direct got {dir:?}");
    let it = solve_static_with(&m, None, &iter_static_opts(), &Limits::default());
    assert!(matches!(&it, Err(Error::Singular(msg)) if msg.contains("node 10")), "iterative got {it:?}");

    // Also when the detached part is coupled to an unrestrained reference point (`LooseRP`):
    // Kinematic coupling eliminates child DOFs onto `LooseRP`, so `LooseRP` carries the detached
    // rigid-body mode in `kff` and must still be flagged by name.
    let mut m_rp = m.clone();
    m_rp.add_set("detached_end", Set { nodes: vec![101, 104, 105, 108], ..Set::default() }).unwrap();
    m_rp.add_reference_point("LooseRP", ReferencePoint { xyz: [5.0, 0.5, 0.5], label: 0 }).unwrap();
    m_rp.add_coupling(
        "c_loose",
        Coupling {
            reference_point: "LooseRP".into(),
            set: "detached_end".into(),
            kind: CouplingKind::Kinematic,
            dofs: Dofs::try_from(vec![1, 2, 3]).unwrap(),
        },
    )
    .unwrap();
    let dir_rp = solve_static(&m_rp, None, &Limits::default());
    assert!(matches!(&dir_rp, Err(Error::Singular(msg)) if msg.contains("node 10") || msg.contains("`LooseRP`")), "direct RP got {dir_rp:?}");
    let it_rp = solve_static_with(&m_rp, None, &iter_static_opts(), &Limits::default());
    assert!(matches!(&it_rp, Err(Error::Singular(msg)) if msg.contains("node 10") || msg.contains("`LooseRP`")), "iterative RP got {it_rp:?}");

    // Detached part with only an inclined symmetry plane (`u_x + u_y = 0` on x=5) stays free to slide
    // along the plane and rotate about its normal -> both direct and iterative must refuse it.
    let mut m_sym = m.clone();
    m_sym.add_set("detached_end", Set { nodes: vec![101, 104, 105, 108], ..Set::default() }).unwrap();
    m_sym
        .add_boundary_condition(
            "inclined_free",
            BoundaryCondition::Symmetry { target: Target::Set("detached_end".into()), plane: Symmetry::from_normal([1.0, 1.0, 0.0]).unwrap() },
        )
        .unwrap();
    m_sym.set_boundary_condition_active("Step", "inclined_free", true).unwrap();
    let dir_sym = solve_static(&m_sym, None, &Limits::default());
    assert!(matches!(&dir_sym, Err(Error::Singular(msg)) if msg.contains("node 10")), "direct inclined got {dir_sym:?}");
    let it_sym = solve_static_with(&m_sym, None, &iter_static_opts(), &Limits::default());
    assert!(matches!(&it_sym, Err(Error::Singular(msg)) if msg.contains("node 10")), "iterative inclined got {it_sym:?}");

    // Detached part coupled via distributing coupling (translations only) to a fixed RP retains
    // 3 free rigid rotations around the coupling centroid -> both direct and iterative must refuse it.
    let mut m_dist = m;
    m_dist.add_set("detached_end", Set { nodes: vec![101, 104, 105, 108], ..Set::default() }).unwrap();
    m_dist.add_reference_point("PinRP", ReferencePoint { xyz: [5.0, 0.5, 0.5], label: 0 }).unwrap();
    m_dist
        .add_coupling(
            "c_dist_pin",
            Coupling {
                reference_point: "PinRP".into(),
                set: "detached_end".into(),
                kind: CouplingKind::Distributing,
                dofs: Dofs::try_from(vec![1, 2, 3]).unwrap(),
            },
        )
        .unwrap();
    m_dist.add_boundary_condition("pin_rp", BoundaryCondition::Fixed { target: Target::ReferencePoint("PinRP".into()) }).unwrap();
    m_dist.set_boundary_condition_active("Step", "pin_rp", true).unwrap();
    let dir_dist = solve_static(&m_dist, None, &Limits::default());
    assert!(matches!(&dir_dist, Err(Error::Singular(msg)) if msg.contains("node 10")), "direct dist got {dir_dist:?}");
    let it_dist = solve_static_with(&m_dist, None, &iter_static_opts(), &Limits::default());
    assert!(matches!(&it_dist, Err(Error::Singular(msg)) if msg.contains("node 10")), "iterative dist got {it_dist:?}");
}

#[test]
fn singular_balanced_insulated_heat_body_refused() {
    let mut gh = grid([4, 2, 2], ElementKind::Hex8, |q| [4.0 * q[0], q[1], q[2]]);
    gh.define(iso(1000.0, 0.3), None, full(), Procedure::HeatTransfer { transient: None });
    gh.model
        .replace_material(
            "Mat",
            Material {
                elastic: Some(iso(1000.0, 0.3)),
                thermal: Some(Thermal { conductivity: Some(Directional::Isotropic(45.0)), ..Thermal::default() }),
                ..Material::default()
            },
        )
        .unwrap();
    gh.face_set("left", |q| near(q[0], 0.0));
    gh.face_set("right", |q| near(q[0], 1.0));
    gh.load("heat_in", Load::SurfaceFlux { set: "left".into(), flux: 100.0 });
    gh.load("heat_out", Load::SurfaceFlux { set: "right".into(), flux: -100.0 });

    let dir = solve_heat(&gh.model, None, &Limits::default());
    assert!(matches!(&dir, Err(Error::Singular(m)) if m.contains("node ")), "direct got {dir:?}");
    let it = solve_heat_with(&gh.model, None, &iter_heat_opts(), &Limits::default());
    assert!(matches!(&it, Err(Error::Singular(m)) if m.contains("node ")), "iterative got {it:?}");
}

#[test]
fn internal_hinge_mechanism_excited_refused_and_balanced_limit_verified() {
    use fieldcraft_model::{Formulation, Model, Section, SectionKind, Set, Step};

    let build_hinge = |load_vec: [f64; 3], tip_nodes: Vec<u32>| -> Model {
        let mut m = Model::default();
        // Elem 1: [0,1]x[0,1]x[0,1], fixed at x=0.
        let c1 =
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
        for (i, c) in c1.iter().enumerate() {
            m.set_node(i as u32 + 1, *c).unwrap();
        }
        m.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();
        // Elem 2 shares ONLY bottom hinge edge (nodes 2, 6 at x=1, y=0, z=0/1); upper inner face offset to x=1.2.
        m.set_node(9, [2.0, 0.0, 0.0]).unwrap();
        m.set_node(10, [2.0, 1.0, 0.0]).unwrap();
        m.set_node(11, [1.2, 1.0, 0.0]).unwrap();
        m.set_node(12, [2.0, 0.0, 1.0]).unwrap();
        m.set_node(13, [2.0, 1.0, 1.0]).unwrap();
        m.set_node(14, [1.2, 1.0, 1.0]).unwrap();
        m.set_element(2, ElementKind::Hex8, vec![2, 9, 10, 11, 6, 12, 13, 14]).unwrap();

        m.add_set("all", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
        m.add_set("root", Set { nodes: vec![1, 4, 5, 8], ..Set::default() }).unwrap();
        m.add_set("tip", Set { nodes: tip_nodes, ..Set::default() }).unwrap();
        m.add_material("Mat", Material { elastic: Some(iso(1000.0, 0.3)), ..Material::default() }).unwrap();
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
        m.add_step(Step::new("Step", Procedure::Static {}), None).unwrap();
        m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        m.set_boundary_condition_active("Step", "fix", true).unwrap();
        m.add_load("load", Load::Force { target: Target::Set("tip".into()), vector: load_vec, distribution: Distribution::default() }).unwrap();
        m.set_load_active("Step", "load", true).unwrap();
        m
    };

    // Single connected component (rigid-body modes eliminated by `root`), but Elem 2 can hinge about edge (2, 6):
    // 1. A load exciting the hinge rotation hits singular curvature during PCG -> Error::Singular.
    let excited = build_hinge([0.0, 1.0, 0.0], vec![9, 10, 12, 13]);
    assert!(matches!(solve_static(&excited, None, &Limits::default()), Err(Error::Singular(_))));
    assert!(matches!(solve_static_with(&excited, None, &iter_static_opts(), &Limits::default()), Err(Error::Singular(_))));

    // 2. Documented limitation: a load strictly orthogonal to the internal hinge mode (pure axial pull
    // along the hinge line) is refused by direct Cholesky, while PCG stays in the orthogonal subspace
    // and emits a warning stating that unexcited internal mechanisms require `solver: "direct"`.
    let balanced = build_hinge([1.0, 0.0, 0.0], vec![9, 12]);
    assert!(matches!(solve_static(&balanced, None, &Limits::default()), Err(Error::Singular(_))));
    let balanced_res = solve_static_with(&balanced, None, &iter_static_opts(), &Limits::default()).unwrap();
    assert!(
        balanced_res.warnings.iter().any(|w| w.contains("internal mechanism") && w.contains("direct")),
        "expected unexcited-mechanism warning, got {:?}",
        balanced_res.warnings
    );
}

#[test]
fn cantilever_beam_2000_elements_matches_direct() {
    use fieldcraft_model::{BeamProfile, Formulation, Model, Section, SectionKind, Set, Step};

    // N = 2000 clamped Beam2 elements: rigid rotation about the clamp gives
    // λ_min(Qᵀ K Q, Qᵀ D Q) ≈ 1 / (2 N³) = 6.25e-11, below PIVOT_TOLERANCE (1e-10)
    // but well above NULLSPACE_RAYLEIGH_TOL (64 * ROUND_OFF ≈ 2.27e-13).
    let n = 2000u32;
    let mut m = Model::default();
    for i in 0..=n {
        m.set_node(i + 1, [i as f64, 0.0, 0.0]).unwrap();
    }
    let elems: Vec<u32> = (1..=n).collect();
    for e in 1..=n {
        m.set_element(e, ElementKind::Beam2, vec![e, e + 1]).unwrap();
    }
    m.add_set("beam", Set { elements: elems, ..Set::default() }).unwrap();
    m.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_set("tip", Set { nodes: vec![n + 1], ..Set::default() }).unwrap();
    m.add_material("Mat", Material { elastic: Some(iso(1000.0, 0.0)), ..Material::default() }).unwrap();
    m.add_section(
        "beam",
        Section {
            set: "beam".into(),
            material: "Mat".into(),
            kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 1.0, height: 1.0 }, orientation: [0.0, 0.0, 1.0] },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_step(Step::new("Step", Procedure::Static {}), None).unwrap();
    m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.set_boundary_condition_active("Step", "fix", true).unwrap();
    m.add_load("pull", Load::Force { target: Target::Set("tip".into()), vector: [1.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    m.set_load_active("Step", "pull", true).unwrap();

    let direct = solve_static(&m, None, &Limits::default()).unwrap();
    let tol = 1e-8;
    let opts = StaticOptions {
        solver: LinearSolver::Iterative,
        iterative: IterativeOptions { preconditioner: PreconditionerKind::BlockJacobi, tolerance: tol, max_iterations: 20_000 },
    };
    let iter_res = solve_static_with(&m, None, &opts, &Limits::default()).unwrap();
    assert_eq!(iter_res.stats.factor_entries, 0);
    let stats = iter_res.iterative.expect("iterative stats present");
    assert_eq!(stats.preconditioner, PreconditionerKind::BlockJacobi);
    assert!(stats.residual <= tol, "residual={:.3e} > {tol:.3e}", stats.residual);
    let (du, su) = max_vec3_diff(&iter_res.displacement, &direct.displacement);
    assert!(du <= 1e-5 * su.max(1.0), "displacement diff {du:.3e} vs scale {su:.3e}");
    let (dr, sr) = max_vec3_diff(&iter_res.reaction, &direct.reaction);
    assert!(dr <= 1e-5 * sr.max(1.0), "reaction diff {dr:.3e} vs scale {sr:.3e}");
}
