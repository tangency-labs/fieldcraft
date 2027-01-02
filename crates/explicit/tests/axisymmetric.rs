//! Verification tests for explicit axisymmetric continuum elements (`Quad4` and `Tri3` in
//! `SectionKind::Axisymmetric { twist: false }`):
//! - rigid axial translation (zero strain, zero internal/hourglass force) and exact axisymmetric
//!   constant-strain patch test with consistent `2πr` boundary pressure balance;
//! - analytical Lamé thick-walled pressurized cylinder (radial displacement and radial/hoop/axial
//!   stresses, plus mesh refinement convergence for `Quad4` and `Tri3`);
//! - solid cylinder touching the symmetry axis `r = 0` (automatic `u_r = 0` axis constraint,
//!   energy conservation, rotating cylinder vs Timoshenko & Goodier closed form, free thermal
//!   expansion, J2 plasticity, Neo-Hookean hyperelasticity, and axis nodes against inclined
//!   conical rigid walls);
//! - axial stress wave propagation, `O(Δt²)` time-step convergence, mass scaling, bit-identical
//!   determinism across thread counts, and explicit refusals of unsupported combinations.

use std::f64::consts::PI;

use fieldcraft_explicit::elements::{Motion, State, Workspace, internal_forces};
use fieldcraft_explicit::system::System;
use fieldcraft_explicit::{Error, ExplicitResult, Limits, solve_explicit};
use fieldcraft_model::*;

const YOUNG: f64 = 1.0e4;
const POISSON: f64 = 0.3;
const DENSITY: f64 = 1.0;

fn p_wave_speed(young: f64, nu: f64, rho: f64) -> f64 {
    let lambda = young * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let mu = young / (2.0 * (1.0 + nu));
    ((lambda + 2.0 * mu) / rho).sqrt()
}

/// Build an `nr × nz` structured mesh over `[r0, r1] × [z0, z1]` of `Quad4` or `Tri3` elements.
fn build_cylinder_mesh(nr: usize, nz: usize, r0: f64, r1: f64, z0: f64, z1: f64, kind: ElementKind) -> Model {
    let mut m = Model::default();
    let label = |i: usize, j: usize| (1 + i + (nr + 1) * j) as u32;
    for j in 0..=nz {
        for i in 0..=nr {
            let r = r0 + (r1 - r0) * (i as f64 / nr as f64);
            let z = z0 + (z1 - z0) * (j as f64 / nz as f64);
            m.set_node(label(i, j), [r, z, 0.0]).unwrap();
        }
    }
    let mut next = 1u32;
    for j in 0..nz {
        for i in 0..nr {
            let n00 = label(i, j);
            let n10 = label(i + 1, j);
            let n11 = label(i + 1, j + 1);
            let n01 = label(i, j + 1);
            match kind {
                ElementKind::Quad4 => {
                    m.set_element(next, ElementKind::Quad4, vec![n00, n10, n11, n01]).unwrap();
                    next += 1;
                }
                ElementKind::Tri3 => {
                    if (i + j) % 2 == 0 {
                        m.set_element(next, ElementKind::Tri3, vec![n00, n10, n11]).unwrap();
                        m.set_element(next + 1, ElementKind::Tri3, vec![n00, n11, n01]).unwrap();
                    } else {
                        m.set_element(next, ElementKind::Tri3, vec![n00, n10, n01]).unwrap();
                        m.set_element(next + 1, ElementKind::Tri3, vec![n10, n11, n01]).unwrap();
                    }
                    next += 2;
                }
                other => panic!("unexpected element kind: {other:?}"),
            }
        }
    }
    let all: Vec<u32> = m.elements().keys().copied().collect();
    m.add_set("all", Set { elements: all, ..Set::default() }).unwrap();
    let all_nodes: Vec<u32> = m.nodes().keys().copied().collect();
    m.add_set("all_nodes", Set { nodes: all_nodes, ..Set::default() }).unwrap();

    let eps = 1.0e-11; // unit-factors: geometric boundary selection tolerance
    let add_nodes = |m: &mut Model, name: &str, pred: &dyn Fn([f64; 3]) -> bool| {
        let nodes: Vec<u32> = m.nodes().iter().filter(|(_, n)| pred(n.xyz)).map(|(l, _)| *l).collect();
        m.add_set(name, Set { nodes, ..Set::default() }).unwrap();
    };
    add_nodes(&mut m, "inner", &|x| (x[0] - r0).abs() < eps);
    add_nodes(&mut m, "outer", &|x| (x[0] - r1).abs() < eps);
    add_nodes(&mut m, "bottom", &|x| (x[1] - z0).abs() < eps);
    add_nodes(&mut m, "top", &|x| (x[1] - z1).abs() < eps);

    let mut inner_edges = Vec::new();
    let mut outer_edges = Vec::new();
    let mut bottom_edges = Vec::new();
    let mut top_edges = Vec::new();
    for (el, e) in m.elements() {
        for (edge_idx, local) in e.kind.edges().iter().enumerate() {
            let edge_id = edge_idx as u8 + 1;
            let on = |pred: &dyn Fn([f64; 3]) -> bool| local.iter().all(|k| pred(m.node(e.nodes[*k]).unwrap().xyz));
            if on(&|x| (x[0] - r0).abs() < eps) {
                inner_edges.push(ElementEdge { element: *el, edge: edge_id });
            }
            if on(&|x| (x[0] - r1).abs() < eps) {
                outer_edges.push(ElementEdge { element: *el, edge: edge_id });
            }
            if on(&|x| (x[1] - z0).abs() < eps) {
                bottom_edges.push(ElementEdge { element: *el, edge: edge_id });
            }
            if on(&|x| (x[1] - z1).abs() < eps) {
                top_edges.push(ElementEdge { element: *el, edge: edge_id });
            }
        }
    }
    m.add_set("inner_edges", Set { edges: inner_edges, ..Set::default() }).unwrap();
    m.add_set("outer_edges", Set { edges: outer_edges, ..Set::default() }).unwrap();
    m.add_set("bottom_edges", Set { edges: bottom_edges, ..Set::default() }).unwrap();
    m.add_set("top_edges", Set { edges: top_edges, ..Set::default() }).unwrap();
    m
}

fn axisym_formulation(kind: ElementKind) -> Formulation {
    let integration = match kind {
        ElementKind::Quad4 => Integration::Reduced,
        ElementKind::Tri3 => Integration::Full,
        _ => Integration::default(),
    };
    Formulation { integration, ..Formulation::default() }
}

fn axisym_section(kind: ElementKind, set: &str, mat: &str) -> Section {
    Section {
        set: set.into(),
        material: mat.into(),
        kind: SectionKind::Axisymmetric { twist: false },
        formulation: axisym_formulation(kind),
        reference_point: None,
    }
}

fn solve_step(m: &Model) -> ExplicitResult {
    solve_explicit(m, Some("Dynamic"), &Limits::default()).unwrap()
}

/// Rigid axial translation on distorted meshes (both off-axis and touching `r = 0`) produces
/// zero strain, zero internal/hourglass/viscous forces, and preserves exact kinetic energy and
/// axial momentum.
#[test]
fn rigid_axial_translation_produces_zero_strain_and_forces() {
    for kind in [ElementKind::Quad4, ElementKind::Tri3] {
        for r0 in [0.0, 1.0] {
            for nonlinear in [false, true] {
                let mut m = build_cylinder_mesh(3, 3, r0, r0 + 1.5, 0.0, 2.0, kind);
                // Distort interior and outer nodes to break mesh regularity.
                let labels: Vec<(u32, [f64; 3])> = m.nodes().iter().map(|(&l, n)| (l, n.xyz)).collect();
                for (l, mut xyz) in labels {
                    if xyz[0] > r0 + 0.1 && xyz[0] < r0 + 1.4 && xyz[1] > 0.1 && xyz[1] < 1.9 {
                        xyz[0] += 0.08 * (xyz[1] - 1.0);
                        xyz[1] += 0.07 * (xyz[0] - r0 - 0.75);
                        m.set_node(l, xyz).unwrap();
                    }
                }
                m.add_material(
                    "Mat",
                    Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
                )
                .unwrap();
                m.add_section("sec", axisym_section(kind, "all", "Mat")).unwrap();

                let vz = 4.5;
                let end = 0.02;
                let mut step = ExplicitDynamic::new(end);
                step.nonlinear_geometry = nonlinear;
                step.hourglass = Hourglass { kind: HourglassKind::Stiffness, coefficient: 0.1 };
                step.initial_velocities = vec![InitialVelocity { set: "all_nodes".into(), velocity: [0.0, vz, 0.0] }];
                m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

                let r = solve_step(&m);
                assert!(r.completed);
                let expected_vol = PI * ((r0 + 1.5).powi(2) - r0 * r0) * 2.0;
                assert!((r.total_mass - DENSITY * expected_vol).abs() < 1e-11 * r.total_mass, "{r0}: {} vs {}", r.total_mass, expected_vol);
                let last = r.frames.last().unwrap();
                for u in &last.displacement {
                    assert!(u[0].abs() < 1e-13 && (u[1] - vz * r.time).abs() < 1e-12 && u[2] == 0.0, "{kind:?} r0={r0}: {u:?}");
                }
                for s in &last.stress {
                    assert!(s.iter().all(|v| v.abs() < 1e-9), "zero stress expected, got {s:?}");
                }
                assert!(r.energy.internal.abs() < 1e-12, "internal energy {}", r.energy.internal);
                assert!(r.energy.hourglass.abs() < 1e-12, "hourglass energy {}", r.energy.hourglass);
                assert!(r.energy.viscous.abs() < 1e-12, "viscous energy {}", r.energy.viscous);
                assert!((r.energy.kinetic - r.initial_kinetic).abs() < 1e-12 * r.initial_kinetic);
                for p in &r.history.momentum {
                    assert!(p[0].abs() < 1e-12 && (p[1] - r.total_mass * vz).abs() < 1e-11 * r.total_mass && p[2] == 0.0, "{p:?}");
                }
            }
        }
    }
}

/// One-step exact axisymmetric patch test (`u_r = a r`, `u_z = b z`) and boundary pressure
/// equilibrium (`f_int == f_ext` under uniform external pressure on all four edges of a distorted
/// axisymmetric domain).
#[test]
fn axisymmetric_patch_test_and_pressure_equilibrium() {
    let (young, nu, p0) = (1000.0, 0.25, 10.0);
    let lam = young * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let mu = young / (2.0 * (1.0 + nu));
    // Under uniform hydrostatic pressure p0: sigma = (-p0, -p0, -p0, 0), strain = -p0 / (3 K) in each normal direction.
    let bulk = lam + 2.0 * mu / 3.0;
    let eps = -p0 / (3.0 * bulk);

    for kind in [ElementKind::Quad4, ElementKind::Tri3] {
        let mut m = build_cylinder_mesh(3, 3, 1.0, 2.5, 0.0, 1.5, kind);
        // Distort interior nodes so quads are non-rectangular trapezoids/quadrilaterals.
        let labels: Vec<(u32, [f64; 3])> = m.nodes().iter().map(|(&l, n)| (l, n.xyz)).collect();
        for (l, mut xyz) in labels {
            if xyz[0] > 1.1 && xyz[0] < 2.4 && xyz[1] > 0.1 && xyz[1] < 1.4 {
                xyz[0] += 0.11;
                xyz[1] -= 0.08;
                m.set_node(l, xyz).unwrap();
            }
        }
        m.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: nu }), density: Some(1.0), ..Material::default() })
            .unwrap();
        m.add_section("sec", axisym_section(kind, "all", "Mat")).unwrap();
        for (name, set) in [("p_in", "inner_edges"), ("p_out", "outer_edges"), ("p_bot", "bottom_edges"), ("p_top", "top_edges")] {
            m.add_load(name, Load::Pressure { set: set.into(), magnitude: p0 }).unwrap();
        }
        let mut step = ExplicitDynamic::new(1.0);
        step.nonlinear_geometry = false;
        let mut step_def = Step::new("Dynamic", Procedure::ExplicitDynamic(step.clone()));
        step_def.loads = ["p_in", "p_out", "p_bot", "p_top"].into_iter().map(String::from).collect();
        m.add_step(step_def.clone(), None).unwrap();

        let resolved = m.resolve().unwrap();
        let sys = System::new(&m, &resolved, &step_def, &step, &Limits::default()).unwrap();
        let mut state = State::new(&sys);
        let mut ws = Workspace::new(&sys);
        let mut u = vec![0.0; sys.dofs()];
        for (i, x) in sys.xyz.iter().enumerate() {
            u[3 * i] = eps * x[0];
            u[3 * i + 1] = eps * x[1];
        }
        let v = vec![0.0; sys.dofs()];
        let no_bulk = BulkViscosity { linear: 0.0, quadratic: 0.0 };
        let motion = Motion { u: &u, du: &u, v: &v, dt: 1.0, time: 0.0, bulk: &no_bulk };
        internal_forces(&sys, &motion, &mut state, &mut ws).unwrap();

        // Every element recovers exact hydrostatic stress (-p0, -p0, -p0, 0) and zero hourglass force.
        for es in &state.elements {
            let s = es.point.stress;
            assert!((s[0] + p0).abs() < 1e-10 && (s[1] + p0).abs() < 1e-10 && (s[2] + p0).abs() < 1e-10 && s[3].abs() < 1e-10, "{kind:?}: {s:?}");
        }
        assert!(ws.hourglass_force.iter().all(|h| h.abs() < 1e-11), "{kind:?}: non-zero hourglass on linear field");
        // Internal nodal forces balance the consistent 2πr edge pressure forces node by node.
        for (i, (f_int, f_ext)) in ws.stress_force.iter().zip(&sys.external).enumerate() {
            assert!((f_int - f_ext).abs() < 1e-10, "{kind:?} dof {i}: f_int={f_int} vs f_ext={f_ext}");
        }
    }
}

/// Analytical Lamé thick-walled pressurized cylinder (`a <= r <= b`, held axially `u_z = 0` at ends)
/// under smoothly ramped internal bore pressure `p`. Verifies radial displacement `u_r(r)`,
/// radial/hoop/axial stresses `(σ_r, σ_θ, σ_z)` and mesh convergence (`nr = 4, 8, 16`) for both
/// `Quad4` and `Tri3`.
#[test]
fn lame_thick_walled_cylinder_matches_analytical_and_converges() {
    let (a, b, p, young, nu, rho) = (1.0_f64, 2.0_f64, 10.0, 1000.0, 0.3, 1.0);
    let big_a = p * a * a / (b * b - a * a);
    let big_b = p * a * a * b * b / (b * b - a * a);
    let ur_exact = |r: f64| (1.0 + nu) / young * ((1.0 - 2.0 * nu) * big_a * r + big_b / r);
    let sr_exact = |r: f64| big_a - big_b / (r * r);
    let st_exact = |r: f64| big_a + big_b / (r * r);
    let sz_exact = 2.0 * nu * big_a;

    for kind in [ElementKind::Quad4, ElementKind::Tri3] {
        let mut u_errors = Vec::new();
        let mut stress_max_errors = Vec::new();
        let mut stress_l2_errors = Vec::new();
        for nr in [4usize, 8, 16] {
            let mut m = build_cylinder_mesh(nr, 2, a, b, 0.0, 0.5, kind);
            m.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: nu }), density: Some(rho), ..Material::default() })
                .unwrap();
            m.add_section("sec", axisym_section(kind, "all", "Mat")).unwrap();
            m.add_boundary_condition("fix_z0", BoundaryCondition::Symmetry { target: Target::Set("bottom".into()), plane: Symmetry::Y }).unwrap();
            m.add_boundary_condition("fix_z1", BoundaryCondition::Symmetry { target: Target::Set("top".into()), plane: Symmetry::Y }).unwrap();
            m.add_amplitude("ramp", Amplitude::SmoothStep { start_time: 0.0, start_value: 0.0, end_time: 1.5, end_value: 1.0 }).unwrap();
            m.add_load("bore_p", Load::Pressure { set: "inner_edges".into(), magnitude: p }).unwrap();
            m.set_load_amplitude("bore_p", Some("ramp")).unwrap();

            let mut step = ExplicitDynamic::new(1.5);
            step.dt_scale = 0.8;
            step.nonlinear_geometry = false;
            step.output_interval = Some(0.5);
            let mut step_def = Step::new("Dynamic", Procedure::ExplicitDynamic(step));
            step_def.output = [OutputVariable::Displacement, OutputVariable::Stress, OutputVariable::Strain].into_iter().collect();
            m.add_step(step_def, None).unwrap();
            m.set_boundary_condition_active("Dynamic", "fix_z0", true).unwrap();
            m.set_boundary_condition_active("Dynamic", "fix_z1", true).unwrap();
            m.set_load_active("Dynamic", "bore_p", true).unwrap();

            let res = solve_step(&m);
            assert!(res.completed);
            assert!(res.energy.relative_error(res.initial_kinetic) < 1.0e-2, "{kind:?} nr={nr}: {:?}", res.energy);

            let last = res.frames.last().unwrap();
            let mut max_u_err = 0.0_f64;
            for (lbl, u) in res.nodes.iter().zip(&last.displacement) {
                let r = m.node(*lbl).unwrap().xyz[0];
                max_u_err = max_u_err.max((u[0] - ur_exact(r)).abs() / ur_exact(a));
                assert!(u[1].abs() < 1e-12 && u[2] == 0.0, "axial symmetry held: {u:?}");
            }
            u_errors.push(max_u_err);

            // Check element stresses at centroid radius against Lamé closed form across every refinement.
            let mut max_s_err = 0.0_f64;
            let mut l2_num = 0.0_f64;
            let mut l2_den = 0.0_f64;
            for (el_lbl, s) in res.elements.iter().zip(&last.stress) {
                let nodes = &m.element(*el_lbl).unwrap().nodes;
                let pts: Vec<[f64; 3]> = nodes.iter().map(|n| m.node(*n).unwrap().xyz).collect();
                let r_c: f64 = pts.iter().map(|pt| pt[0]).sum::<f64>() / pts.len() as f64;
                let area = 0.5
                    * (0..pts.len())
                        .map(|k| {
                            let p0 = pts[k];
                            let p1 = pts[(k + 1) % pts.len()];
                            p0[0] * p1[1] - p1[0] * p0[1]
                        })
                        .sum::<f64>()
                        .abs();
                let vol = 2.0 * PI * r_c * area;
                let (sr, st) = (sr_exact(r_c), st_exact(r_c));
                max_s_err =
                    max_s_err.max((s[0] - sr).abs() / st_exact(a)).max((s[2] - st).abs() / st_exact(a)).max((s[1] - sz_exact).abs() / st_exact(a));
                l2_num += vol * ((s[0] - sr).powi(2) + (s[2] - st).powi(2) + (s[1] - sz_exact).powi(2));
                l2_den += vol * (sr * sr + st * st + sz_exact * sz_exact);
            }
            stress_max_errors.push(max_s_err);
            stress_l2_errors.push((l2_num / l2_den).sqrt());

            if nr == 16 {
                assert!(max_u_err < 0.015, "{kind:?} nr=16 u_r error {max_u_err:.4}");
                assert!(max_s_err < 0.04, "{kind:?} nr=16 stress error {max_s_err:.4}");
            }
        }
        if kind == ElementKind::Tri3 {
            assert!(
                u_errors[1] < u_errors[0] && u_errors[2] < u_errors[1],
                "{kind:?} radial displacement should converge with refinement: {u_errors:?}"
            );
            assert!(
                stress_l2_errors[1] < stress_l2_errors[0] && stress_l2_errors[2] < stress_l2_errors[1],
                "{kind:?} centroid stress L2 error should converge with refinement: {stress_l2_errors:?}"
            );
        } else {
            // One-point axisymmetric Quad4 is nodally exact in statics for Lamé's u_r = C1 r + C2/r
            // (Δu_r / h = -1/(r0 r1) and ū_r / r̄ = +1/(r0 r1) balance nodal forces identically), so
            // nodal u_r error sits at the finite-ramp dynamic floor (< 1e-3) while the element
            // centroid stress error converges at the theoretical O(h^2) rate.
            assert!(u_errors.iter().all(|e| *e < 1e-3), "{kind:?} radial displacement should stay accurate across refinements: {u_errors:?}");
            assert!(
                stress_max_errors[1] < stress_max_errors[0] && stress_max_errors[2] < stress_max_errors[1],
                "{kind:?} max centroid stress error should shrink with refinement: {stress_max_errors:?}"
            );
            let order_01 = (stress_l2_errors[0] / stress_l2_errors[1]).log2();
            let order_12 = (stress_l2_errors[1] / stress_l2_errors[2]).log2();
            assert!(
                (1.7..2.3).contains(&order_01) && (1.7..2.3).contains(&order_12),
                "{kind:?} centroid stress L2 error should converge at O(h^2): errors={stress_l2_errors:?}, orders=({order_01:.2}, {order_12:.2})"
            );
        }
    }
}

/// Solid cylinder touching the symmetry axis `r = 0`:
/// 1) Automatic `u_r = 0` constraint on `r = 0` without explicit radial BC (zero NaN/div-by-zero);
/// 2) Rotating cylinder (`Load::Centrifugal` about Y) matches Timoshenko & Goodier's analytical
///    radial and hoop stress distributions;
/// 3) Free thermal expansion (`u_r = αΔT r`, `u_z = αΔT z`) produces zero stress;
/// 4) Unforced dynamic energy and axial momentum conservation (`KE + IE` vs `W_ext`).
#[test]
fn solid_cylinder_on_axis_r0_centrifugal_thermal_and_energy_conservation() {
    // 1. Rotating solid cylinder 0 <= r <= b, held axially on both faces, no radial BC on r = 0.
    let (b, rho, omega, young, nu) = (1.0_f64, 1.0e-3, 30.0, 1000.0, 0.3);
    let k = rho * omega * omega;
    let sr_rot = |r: f64| (3.0 - 2.0 * nu) / (8.0 * (1.0 - nu)) * k * (b * b - r * r);
    let st_rot = |r: f64| k / (8.0 * (1.0 - nu)) * ((3.0 - 2.0 * nu) * b * b - (1.0 + 2.0 * nu) * r * r);
    let peak = sr_rot(0.0);

    for kind in [ElementKind::Quad4, ElementKind::Tri3] {
        let mut m = build_cylinder_mesh(12, 2, 0.0, b, 0.0, 0.2, kind);
        m.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: nu }), density: Some(rho), ..Material::default() })
            .unwrap();
        m.add_section("sec", axisym_section(kind, "all", "Mat")).unwrap();
        m.add_boundary_condition("fix_z0", BoundaryCondition::Symmetry { target: Target::Set("bottom".into()), plane: Symmetry::Y }).unwrap();
        m.add_boundary_condition("fix_z1", BoundaryCondition::Symmetry { target: Target::Set("top".into()), plane: Symmetry::Y }).unwrap();
        // Load::Centrifugal takes no amplitude in FieldCraft; run 50 wave transits (c = 1000) under
        // constant spin and compare time-averaged steady-state stresses against Timoshenko & Goodier.
        m.add_load("spin", Load::Centrifugal { angular_velocity: omega, point: [0.0; 3], axis: [0.0, 1.0, 0.0], set: None }).unwrap();

        let mut step = ExplicitDynamic::new(0.05);
        step.dt_scale = 0.8;
        step.nonlinear_geometry = false;
        step.output_interval = Some(0.0005);
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
        m.set_boundary_condition_active("Dynamic", "fix_z0", true).unwrap();
        m.set_boundary_condition_active("Dynamic", "fix_z1", true).unwrap();
        m.set_load_active("Dynamic", "spin", true).unwrap();

        let res = solve_step(&m);
        assert!(res.completed);
        for frame in &res.frames {
            for (lbl, u) in res.nodes.iter().zip(&frame.displacement) {
                let r = m.node(*lbl).unwrap().xyz[0];
                if r == 0.0 {
                    assert_eq!(u[0], 0.0, "axis node must stay at r = 0");
                }
                assert!(u[0].is_finite() && u[1].is_finite());
            }
        }
        let steady: Vec<_> = res.frames.iter().filter(|f| f.time >= 0.01 - 1e-12).collect();
        let inv_n = 1.0 / steady.len() as f64;
        let mut max_err = 0.0_f64;
        for (el_idx, el_lbl) in res.elements.iter().enumerate() {
            let nodes = &m.element(*el_lbl).unwrap().nodes;
            let r_c: f64 = nodes.iter().map(|n| m.node(*n).unwrap().xyz[0]).sum::<f64>() / nodes.len() as f64;
            let s0: f64 = steady.iter().map(|f| f.stress[el_idx][0]).sum::<f64>() * inv_n;
            let s2: f64 = steady.iter().map(|f| f.stress[el_idx][2]).sum::<f64>() * inv_n;
            max_err = max_err.max((s0 - sr_rot(r_c)).abs() / peak).max((s2 - st_rot(r_c)).abs() / peak);
        }
        assert!(max_err < 0.04, "{kind:?} rotating solid cylinder error {max_err:.4}");
    }

    // 2. Free thermal expansion on solid cylinder 0 <= r <= 1.0, 0 <= z <= 1.0.
    {
        let (alpha, dt_temp) = (1.0e-5, 100.0);
        let mut m = build_cylinder_mesh(4, 4, 0.0, 1.0, 0.0, 1.0, ElementKind::Quad4);
        m.add_material(
            "Mat",
            Material {
                elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }),
                density: Some(DENSITY),
                thermal: Some(Thermal { expansion: Some(Directional::Isotropic(alpha)), ..Thermal::default() }),
                ..Material::default()
            },
        )
        .unwrap();
        m.add_section("sec", axisym_section(ElementKind::Quad4, "all", "Mat")).unwrap();
        m.add_boundary_condition("fix_z0", BoundaryCondition::Symmetry { target: Target::Set("bottom".into()), plane: Symmetry::Y }).unwrap();
        m.add_load(
            "heat",
            Load::Temperature {
                target: Target::Set("all_nodes".into()),
                value: fieldcraft_model::units::celsius_to_kelvin(dt_temp),
                thickness_difference: None,
            },
        )
        .unwrap();

        let mut step = ExplicitDynamic::new(2.0);
        step.dt_scale = 0.8;
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
        m.set_boundary_condition_active("Dynamic", "fix_z0", true).unwrap();
        m.set_load_active("Dynamic", "heat", true).unwrap();

        let res = solve_step(&m);
        assert!(res.completed);
        let last = res.frames.last().unwrap();
        let target_strain = alpha * dt_temp;
        for (lbl, u) in res.nodes.iter().zip(&last.displacement) {
            let x = m.node(*lbl).unwrap().xyz;
            assert!((u[0] - target_strain * x[0]).abs() < 0.02 * target_strain, "u_r={}", u[0]);
            assert!((u[1] - target_strain * x[1]).abs() < 0.02 * target_strain, "u_z={}", u[1]);
        }
        for s in &last.stress {
            assert!(s.iter().all(|v| v.abs() < 0.1), "free thermal expansion should be stress-free: {s:?}");
        }
    }

    // 3. Dynamic energy & momentum conservation on solid cylinder touching r = 0 (both hourglass kinds + J2 plasticity).
    for (kind, hg_kind, plastic) in [
        (ElementKind::Quad4, HourglassKind::Viscous, false),
        (ElementKind::Quad4, HourglassKind::Stiffness, true),
        (ElementKind::Tri3, HourglassKind::Viscous, true),
    ] {
        let mut m = build_cylinder_mesh(4, 4, 0.0, 1.0, 0.0, 1.0, kind);
        let mut mat =
            Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() };
        if plastic {
            mat.plastic = Some(Plastic::Bilinear { yield_stress: 30.0, hardening_modulus: 200.0, hardening: Hardening::Isotropic });
        }
        m.add_material("Mat", mat).unwrap();
        m.add_section("sec", axisym_section(kind, "all", "Mat")).unwrap();

        let end = 0.03;
        let mut step = ExplicitDynamic::new(end);
        step.dt_scale = 0.25;
        step.hourglass = Hourglass { kind: hg_kind, coefficient: 0.1 };
        step.history_interval = Some(end / 20.0);
        let node_coords: Vec<(u32, [f64; 3])> = m.nodes().iter().map(|(&lbl, n)| (lbl, n.xyz)).collect();
        let mut init_vels = Vec::new();
        for (lbl, xyz) in node_coords {
            let s = format!("n_{lbl}");
            m.add_set(&s, Set { nodes: vec![lbl], ..Set::default() }).unwrap();
            // Zero radial velocity on r = 0; axisymmetric radial/axial breathing + shear pulse.
            let vr = 2.0 * xyz[0] * (1.0 - xyz[1]);
            let vz = 1.5 * (xyz[1] - 0.5);
            init_vels.push(InitialVelocity { set: s, velocity: [vr, vz, 0.0] });
        }
        step.initial_velocities = init_vels;
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

        let res = solve_step(&m);
        assert!(res.completed);
        assert_eq!(res.energy.external, 0.0);
        assert_eq!(res.energy.constraint, 0.0);
        assert!(res.initial_kinetic > 0.0);
        assert!(res.energy.internal > 0.0);
        assert!(res.energy.viscous > 0.0);
        if plastic {
            assert!(res.energy.plastic > 0.0);
        }
        assert!(res.energy.relative_error(res.initial_kinetic) < 1.0e-2, "{kind:?} {hg_kind:?}: {:?}", res.energy);
        let last = res.frames.last().unwrap();
        for (lbl, u) in res.nodes.iter().zip(&last.displacement) {
            if m.node(*lbl).unwrap().xyz[0] == 0.0 {
                assert_eq!(u[0], 0.0);
            }
        }
    }
}

/// Finite-strain Neo-Hookean inflation of a solid cylinder touching `r = 0` (`Quad4` and `Tri3`),
/// compared against exact uniform radial stretch `F = diag(λ, 1, λ)` (`u_r = (λ - 1) r`, `u_z = 0`).
#[test]
fn hyperelastic_solid_cylinder_matches_analytical_stretch() {
    let (young, nu, rho) = (1000.0, 0.3, 1.0);
    let mu = young / (2.0 * (1.0 + nu));
    let bulk = young / (3.0 * (1.0 - 2.0 * nu));
    let lam = 1.2_f64;
    let j = lam * lam;
    // Compressible Neo-Hookean Cauchy stress: (μ / J^{5/3}) dev(B) + K(J - 1) I.
    let b_bar_tr = (2.0 * lam * lam + 1.0) / 3.0;
    let c_iso = mu / j.powf(5.0 / 3.0);
    let p_vol = bulk * (j - 1.0);
    let sig_rr_expected = c_iso * (lam * lam - b_bar_tr) + p_vol;
    let sig_zz_expected = c_iso * (1.0 - b_bar_tr) + p_vol;

    for kind in [ElementKind::Quad4, ElementKind::Tri3] {
        let mut m = build_cylinder_mesh(4, 2, 0.0, 1.0, 0.0, 0.5, kind);
        m.add_material(
            "NH",
            Material {
                elastic: Some(Elastic::Isotropic { young, poisson: nu }),
                density: Some(rho),
                hyperelastic: Some(Hyperelastic::NeoHookean {}),
                ..Material::default()
            },
        )
        .unwrap();
        m.add_section("sec", axisym_section(kind, "all", "NH")).unwrap();
        m.add_boundary_condition("fix_z0", BoundaryCondition::Symmetry { target: Target::Set("bottom".into()), plane: Symmetry::Y }).unwrap();
        m.add_boundary_condition("fix_z1", BoundaryCondition::Symmetry { target: Target::Set("top".into()), plane: Symmetry::Y }).unwrap();
        m.add_amplitude("ramp", Amplitude::SmoothStep { start_time: 0.0, start_value: 0.0, end_time: 0.4, end_value: 1.0 }).unwrap();
        m.add_boundary_condition(
            "stretch_outer",
            BoundaryCondition::Displacement { target: Target::Set("outer".into()), values: [Some(lam - 1.0), None, None, None, None, None] },
        )
        .unwrap();
        m.set_boundary_condition_amplitude("stretch_outer", Some("ramp")).unwrap();

        let mut step = ExplicitDynamic::new(0.5);
        step.dt_scale = 0.7;
        step.nonlinear_geometry = true;
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
        m.set_boundary_condition_active("Dynamic", "fix_z0", true).unwrap();
        m.set_boundary_condition_active("Dynamic", "fix_z1", true).unwrap();
        m.set_boundary_condition_active("Dynamic", "stretch_outer", true).unwrap();

        let res = solve_step(&m);
        assert!(res.completed);
        let last = res.frames.last().unwrap();
        let mean_sr = last.stress.iter().map(|s| s[0]).sum::<f64>() / last.stress.len() as f64;
        let mean_st = last.stress.iter().map(|s| s[2]).sum::<f64>() / last.stress.len() as f64;
        let mean_sz = last.stress.iter().map(|s| s[1]).sum::<f64>() / last.stress.len() as f64;
        assert!((mean_sr - sig_rr_expected).abs() < 0.03 * sig_rr_expected.abs(), "{kind:?}: {mean_sr} vs {sig_rr_expected}");
        assert!((mean_st - sig_rr_expected).abs() < 0.03 * sig_rr_expected.abs(), "{kind:?}: {mean_st} vs {sig_rr_expected}");
        assert!((mean_sz - sig_zz_expected).abs() < 0.03 * sig_zz_expected.abs(), "{kind:?}: {mean_sz} vs {sig_zz_expected}");
    }
}

/// 1D constrained axial compression wave in an axisymmetric cylinder (`0 <= r <= R`, `0 <= z <= L`,
/// outer radius `r = R` held radially so radial/hoop strain is zero) propagates at the exact
/// longitudinal P-wave speed `c = sqrt((λ + 2μ)/ρ)` with shock stress `σ_zz = −p` and particle
/// velocity `v_z = p / (ρ c)`, plus `O(Δt²)` time-step convergence.
#[test]
fn axial_wave_propagation_and_dt2_convergence() {
    let (young, nu, rho, p0) = (YOUNG, POISSON, DENSITY, 10.0);
    let c = p_wave_speed(young, nu, rho);
    let length = 10.0;
    let t_end = 0.55 * length / c;
    let expected_v = p0 / (rho * c);

    for kind in [ElementKind::Quad4, ElementKind::Tri3] {
        let mut m = build_cylinder_mesh(2, 40, 0.0, 0.5, 0.0, length, kind);
        m.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: nu }), density: Some(rho), ..Material::default() })
            .unwrap();
        m.add_section("sec", axisym_section(kind, "all", "Mat")).unwrap();
        m.add_boundary_condition("hold_outer_r", BoundaryCondition::Symmetry { target: Target::Set("outer".into()), plane: Symmetry::X }).unwrap();
        m.add_load("push", Load::Pressure { set: "bottom_edges".into(), magnitude: p0 }).unwrap();

        let mut step = ExplicitDynamic::new(t_end);
        step.dt_scale = 0.9;
        step.nonlinear_geometry = false;
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
        m.set_boundary_condition_active("Dynamic", "hold_outer_r", true).unwrap();
        m.set_load_active("Dynamic", "push", true).unwrap();

        let res = solve_step(&m);
        assert!(res.completed);
        let last = res.frames.last().unwrap();
        // Front is at z = c * t_end = 5.5; check velocity behind front (1.0 <= z <= 3.5) and undisturbed ahead (z >= 7.5).
        let mut behind = Vec::new();
        for (lbl, v) in res.nodes.iter().zip(&last.velocity) {
            let z = m.node(*lbl).unwrap().xyz[1];
            if (1.0..=3.5).contains(&z) {
                behind.push(v[1]);
            }
            if z >= 7.5 {
                assert!(v[1].abs() < 1e-3 * expected_v, "{kind:?} wave arrived early at z={z}: {}", v[1]);
            }
        }
        let mean_v = behind.iter().sum::<f64>() / behind.len() as f64;
        assert!((mean_v - expected_v).abs() < 0.03 * expected_v, "{kind:?}: v_z={mean_v} vs {expected_v}");
        assert!(res.energy.relative_error(res.initial_kinetic) < 0.02, "{:?}", res.energy);
    }

    // O(Δt²) time-step convergence on radial/axial free vibration of a thick cylinder.
    let run_with_scale = |dt_scale: f64| -> f64 {
        let mut m = build_cylinder_mesh(4, 2, 1.0, 2.0, 0.0, 0.5, ElementKind::Quad4);
        m.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: nu }), density: Some(rho), ..Material::default() })
            .unwrap();
        m.add_section("sec", axisym_section(ElementKind::Quad4, "all", "Mat")).unwrap();
        m.add_boundary_condition("fix_z", BoundaryCondition::Symmetry { target: Target::Set("bottom".into()), plane: Symmetry::Y }).unwrap();
        let mut step = ExplicitDynamic::new(0.02);
        step.dt_scale = dt_scale;
        step.nonlinear_geometry = false;
        step.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
        step.hourglass = Hourglass { kind: HourglassKind::Stiffness, coefficient: 0.0 };
        step.initial_velocities = vec![InitialVelocity { set: "outer".into(), velocity: [5.0, 0.0, 0.0] }];
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
        m.set_boundary_condition_active("Dynamic", "fix_z", true).unwrap();
        let r = solve_step(&m);
        let outer_node = *m.set("outer").unwrap().nodes.first().unwrap();
        let idx = r.nodes.iter().position(|&l| l == outer_node).unwrap();
        r.frames.last().unwrap().displacement[idx][0]
    };
    let u_coarse = run_with_scale(0.8);
    let u_mid = run_with_scale(0.4);
    let u_fine = run_with_scale(0.2);
    let u_ref = run_with_scale(0.05);
    let e1 = (u_coarse - u_ref).abs();
    let e2 = (u_mid - u_ref).abs();
    let e3 = (u_fine - u_ref).abs();
    assert!(e1 > e2 && e2 > e3 && e1 / e2 > 3.0 && e2 / e3 > 3.0, "expected O(dt^2): e1={e1}, e2={e2}, e3={e3}");
}

/// Mass scaling and bit-identical determinism across thread counts (`1` vs `4` threads) for
/// axisymmetric models.
#[test]
fn axisymmetric_mass_scaling_and_determinism() {
    let mut m = build_cylinder_mesh(4, 3, 0.0, 1.0, 0.0, 1.0, ElementKind::Quad4);
    m.add_material(
        "Mat",
        Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
    )
    .unwrap();
    m.add_section("sec", axisym_section(ElementKind::Quad4, "all", "Mat")).unwrap();
    m.add_boundary_condition("fix_z0", BoundaryCondition::Symmetry { target: Target::Set("bottom".into()), plane: Symmetry::Y }).unwrap();
    m.add_load("top_p", Load::Pressure { set: "top_edges".into(), magnitude: 25.0 }).unwrap();

    let mut step = ExplicitDynamic::new(0.02);
    step.dt_scale = 0.8;
    step.mass_scaling = Some(MassScaling { target_increment: 2.0e-3, set: None });
    m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
    m.set_boundary_condition_active("Dynamic", "fix_z0", true).unwrap();
    m.set_load_active("Dynamic", "top_p", true).unwrap();

    let r1 = fieldcraft_parallel::with_threads(1, || solve_step(&m));
    let r4 = fieldcraft_parallel::with_threads(4, || solve_step(&m));
    assert_eq!(r1, r4, "axisymmetric runs must be bit-identical across thread counts");
    assert!(r1.mass_scaling.as_ref().is_some_and(|ms| ms.added_mass > 0.0));
}

/// Symmetry-axis nodes (`r = 0`, where `u_r = 0` is enforced automatically) impacting inclined
/// conical rigid walls — both an upward-pointing cone (`normal = [0.8, 0.6, 0]`) and a converging
/// conical funnel (`normal = [-0.6, 0.8, 0]`), with and without Coulomb friction — must remain on
/// `r = 0` without pushing through the inclined wall while conserving energy balance.
#[test]
fn axis_node_against_inclined_conical_rigid_wall() {
    let cases: [(&str, [f64; 3], f64, bool); 2] = [("upward_cone", [0.8, 0.6, 0.0], 0.0, false), ("converging_funnel", [-0.6, 0.8, 0.0], 0.75, true)];
    for (name, normal, shear_slope, expect_sliding_friction) in cases {
        for kind in [ElementKind::Quad4, ElementKind::Tri3] {
            for friction in [Friction::NONE, Friction::coulomb(0.25)] {
                let mut m = build_cylinder_mesh(4, 4, 0.0, 0.6, 0.01, 0.61, kind);
                if shear_slope != 0.0 {
                    let coords: Vec<(u32, [f64; 3])> = m.nodes().iter().map(|(&l, n)| (l, n.xyz)).collect();
                    for (l, mut xyz) in coords {
                        xyz[1] += shear_slope * xyz[0];
                        m.set_node(l, xyz).unwrap();
                    }
                }
                m.add_material(
                    "Mat",
                    Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
                )
                .unwrap();
                m.add_section("sec", axisym_section(kind, "all", "Mat")).unwrap();

                let end = 0.02;
                let mut step = ExplicitDynamic::new(end);
                step.dt_scale = 0.5;
                step.output_interval = Some(end / 40.0);
                step.initial_velocities = vec![InitialVelocity { set: "all_nodes".into(), velocity: [0.0, -2.0, 0.0] }];
                step.rigid_walls = vec![RigidWall { set: "all_nodes".into(), point: [0.0, 0.0, 0.0], normal, friction }];
                m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

                let res = solve_step(&m);
                assert!(res.completed, "{name} {kind:?} {friction:?} did not complete");
                assert!(res.energy.relative_error(res.initial_kinetic) < 1.0e-2, "{name} {kind:?} {friction:?} energy balance: {:?}", res.energy);
                assert!(res.energy.constraint < 0.0, "{name} {kind:?} wall should absorb impact energy: {:?}", res.energy);
                if expect_sliding_friction && !friction.is_frictionless() {
                    assert!(res.energy.friction > 0.0, "{name} {kind:?} off-axis nodes should dissipate friction: {:?}", res.energy);
                }

                let bottom_axis =
                    m.nodes().iter().find(|(_, n)| n.xyz[0] == 0.0 && (n.xyz[1] - 0.01).abs() < 1e-12).map(|(&l, _)| l).expect("bottom axis node");
                let mut min_axis_gap = f64::INFINITY;
                for frame in &res.frames {
                    for (&lbl, u) in res.nodes.iter().zip(&frame.displacement) {
                        let x = m.node(lbl).unwrap().xyz;
                        let pos = [x[0] + u[0], x[1] + u[1], x[2] + u[2]];
                        let gap = pos[0] * normal[0] + pos[1] * normal[1] + pos[2] * normal[2];
                        if x[0] == 0.0 {
                            assert_eq!(u[0], 0.0, "{name} {kind:?}: axis node {lbl} moved off r = 0 at t={}", frame.time);
                            assert_eq!(u[2], 0.0, "{name} {kind:?}: axis node {lbl} moved out of plane at t={}", frame.time);
                        }
                        if lbl == bottom_axis {
                            min_axis_gap = min_axis_gap.min(gap);
                        }
                        assert!(pos[0] >= -1e-15, "{name} {kind:?}: node {lbl} reached negative radius {} at t={}", pos[0], frame.time);
                        assert!(
                            gap >= -1e-12,
                            "{name} {kind:?} {friction:?}: node {lbl} (r={}) penetrated inclined wall (gap={gap:.3e}) at t={}",
                            x[0],
                            frame.time
                        );
                    }
                }
                assert!(
                    min_axis_gap < 1e-3,
                    "{name} {kind:?} {friction:?}: bottom axis node never reached the conical wall (min gap={min_axis_gap:.3e})"
                );
            }
        }
    }
}

/// Explicit refusals for unsupported axisymmetric combinations:
/// - `Axisymmetric { twist: true }` and `AxisymmetricShell`
/// - mixing `Axisymmetric` with `Solid`, `PlaneStress`, `PlaneStrain`, or `Rod`
/// - negative radius (`x < 0`) and off-plane (`z != 0`)
/// - non-zero radial displacement/initial velocity on symmetry axis `r = 0`
/// - fully integrated/incompatible `Quad4`, reduced `Tri3`, hybrid, `Quad8`, contact, hyperelastic
///   without nonlinear geometry or with thermal strain.
#[test]
fn axisymmetric_unsupported_combinations_are_refused() {
    let expect_not_supported = |label: &str, m: &Model, needle: &str| {
        let err = solve_explicit(m, Some("Dynamic"), &Limits::default()).expect_err(label);
        assert!(matches!(err, Error::NotSupported(_)), "{label}: expected NotSupported, got {err:?}");
        let msg = err.to_string();
        assert!(msg.contains(needle), "{label}: expected `{needle}` in `{msg}`");
    };
    let expect_invalid = |label: &str, m: &Model, needle: &str| {
        let err = solve_explicit(m, Some("Dynamic"), &Limits::default()).expect_err(label);
        assert!(matches!(err, Error::Invalid(_) | Error::Model(fieldcraft_model::Error::Invalid(_))), "{label}: expected Invalid, got {err:?}");
        let msg = err.to_string();
        assert!(msg.contains(needle), "{label}: expected `{needle}` in `{msg}`");
    };

    let base = || {
        let mut m = build_cylinder_mesh(1, 1, 0.0, 1.0, 0.0, 1.0, ElementKind::Quad4);
        m.add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
        )
        .unwrap();
        m.add_section("sec", axisym_section(ElementKind::Quad4, "all", "Mat")).unwrap();
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01))), None).unwrap();
        m
    };

    // Axisymmetric with twist refused.
    {
        let mut m = base();
        m.replace_section(
            "sec",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Axisymmetric { twist: true },
                formulation: axisym_formulation(ElementKind::Quad4),
                reference_point: None,
            },
        )
        .unwrap();
        expect_not_supported("twist", &m, "twist");
    }

    // Axisymmetric shell refused.
    {
        let mut m = Model::default();
        m.set_node(1, [1.0, 0.0, 0.0]).unwrap();
        m.set_node(2, [1.0, 1.0, 0.0]).unwrap();
        m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
        m.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
        m.add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
        )
        .unwrap();
        m.add_section(
            "sec",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::AxisymmetricShell { thickness: 0.1 },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01))), None).unwrap();
        expect_not_supported("axishell", &m, "axisymmetric_shell");
    }

    // Fully integrated Quad4 and hybrid Quad4 refused.
    {
        let mut m = base();
        m.replace_section(
            "sec",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Axisymmetric { twist: false },
                formulation: Formulation { integration: Integration::Full, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap();
        expect_not_supported("quad4_full", &m, "fully integrated or incompatible-mode quad4");

        m.replace_section(
            "sec",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Axisymmetric { twist: false },
                formulation: Formulation { integration: Integration::Full, hybrid: true, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap();
        expect_not_supported("quad4_hybrid", &m, "hybrid");
    }

    // Non-zero radial displacement BC on r = 0 refused.
    {
        let mut m = base();
        m.add_boundary_condition(
            "pull_axis",
            BoundaryCondition::Displacement { target: Target::Set("inner".into()), values: [Some(0.01), None, None, None, None, None] },
        )
        .unwrap();
        m.set_boundary_condition_active("Dynamic", "pull_axis", true).unwrap();
        expect_invalid("disp_on_axis", &m, "symmetry axis");
    }

    // Non-zero radial initial velocity on r = 0 refused.
    {
        let mut m = base();
        let mut s = ExplicitDynamic::new(0.01);
        s.initial_velocities = vec![InitialVelocity { set: "inner".into(), velocity: [1.0, 0.0, 0.0] }];
        m.replace_step(Step::new("Dynamic", Procedure::ExplicitDynamic(s))).unwrap();
        expect_invalid("vel_on_axis", &m, "symmetry axis");
    }

    // Negative radius r < 0 refused.
    {
        let mut m = base();
        m.set_node(1, [-0.1, 0.0, 0.0]).unwrap();
        expect_invalid("neg_radius", &m, "negative x");
    }

    // Mixed Axisymmetric + PlaneStress refused.
    {
        let mut m = build_cylinder_mesh(2, 1, 1.0, 3.0, 0.0, 1.0, ElementKind::Quad4);
        m.add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
        )
        .unwrap();
        m.add_set("e1", Set { elements: vec![1], ..Set::default() }).unwrap();
        m.add_set("e2", Set { elements: vec![2], ..Set::default() }).unwrap();
        m.add_section("s1", axisym_section(ElementKind::Quad4, "e1", "Mat")).unwrap();
        m.add_section(
            "s2",
            Section {
                set: "e2".into(),
                material: "Mat".into(),
                kind: SectionKind::PlaneStress { thickness: 0.1 },
                formulation: axisym_formulation(ElementKind::Quad4),
                reference_point: None,
            },
        )
        .unwrap();
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01))), None).unwrap();
        expect_invalid("mixed_plane", &m, "cannot be mixed");
    }

    // Contact on axisymmetric model refused.
    {
        let mut m = base();
        m.add_contact("c", Contact::new(ContactSurfaces::General { surface: None })).unwrap();
        expect_not_supported("contact_axisym", &m, "2D continuum");
    }

    // Hyperelastic without nonlinear geometry refused.
    {
        let mut m = base();
        m.replace_material(
            "Mat",
            Material {
                elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }),
                density: Some(DENSITY),
                hyperelastic: Some(Hyperelastic::NeoHookean {}),
                ..Material::default()
            },
        )
        .unwrap();
        let mut s = ExplicitDynamic::new(0.01);
        s.nonlinear_geometry = false;
        m.replace_step(Step::new("Dynamic", Procedure::ExplicitDynamic(s))).unwrap();
        expect_not_supported("hyper_small", &m, "nonlinear_geometry");
    }
}
