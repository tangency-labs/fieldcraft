//! Verification and benchmark tests for explicit structural shell elements (`Tri3` and `Quad4`,
//! 6 DOFs/node with Belytschko–Lin–Tsay / MITC3 kinematics and finite-rotation SO(3) updates):
//! - rigid-body translation and finite 3D SO(3) rotation objectivity (flat & warped quads, tri3);
//! - membrane tension/shear and constant-curvature bending patch tests (with thickness offset
//!   and multi-point Gauss–Legendre thickness integration);
//! - analytical Navier simply-supported square plate static deflection & fundamental natural
//!   frequency for both `Quad4` and `Tri3`;
//! - Scordelis–Lo cylindrical roof benchmark [benchmark: MacNeal & Harder 1985];
//! - point moments, gravity, rotational springs/dashpots/rotary inertia, thickness & mass scaling,
//!   solid+shell mixed meshes, viscous & stiffness hourglass energy conservation, thread-count
//!   determinism, and explicit refusals/warnings for unsupported shell options.

use fieldcraft_explicit::elements::{Motion, State, Workspace, internal_forces, update_rotational_triads};
use fieldcraft_explicit::system::System;
use fieldcraft_explicit::{Error, Limits, solve_explicit};
use fieldcraft_fem::rotation::{IDENTITY, apply, exp_so3};
use fieldcraft_model::*;

const YOUNG: f64 = 2.0e5;
const POISSON: f64 = 0.3;
const DENSITY: f64 = 1.0;

fn shell_formulation(kind: ElementKind) -> Formulation {
    let integration = match kind {
        ElementKind::Quad4 => Integration::Reduced,
        ElementKind::Tri3 => Integration::Full,
        _ => Integration::default(),
    };
    Formulation { integration, ..Formulation::default() }
}

fn build_plate(nx: usize, ny: usize, lx: f64, ly: f64, kind: ElementKind) -> Model {
    let mut m = Model::default();
    let label = |i: usize, j: usize| (1 + i + (nx + 1) * j) as u32;
    for j in 0..=ny {
        for i in 0..=nx {
            m.set_node(label(i, j), [i as f64 * lx / nx as f64, j as f64 * ly / ny as f64, 0.0]).unwrap();
        }
    }
    let mut next = 1u32;
    let mut top_faces = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            let (n00, n10, n11, n01) = (label(i, j), label(i + 1, j), label(i + 1, j + 1), label(i, j + 1));
            match kind {
                ElementKind::Quad4 => {
                    m.set_element(next, ElementKind::Quad4, vec![n00, n10, n11, n01]).unwrap();
                    top_faces.push(ElementFace { element: next, face: 1 });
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
                    top_faces.push(ElementFace { element: next, face: 1 });
                    top_faces.push(ElementFace { element: next + 1, face: 1 });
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
    m.add_set("top", Set { faces: top_faces, ..Set::default() }).unwrap();

    let eps = 1.0e-11; // unit-factors: geometric node selection tolerance
    for (name, pred) in [
        ("x0", &(|x: [f64; 3]| x[0].abs() < eps) as &dyn Fn([f64; 3]) -> bool),
        ("x1", &(|x: [f64; 3]| (x[0] - lx).abs() < eps)),
        ("y0", &(|x: [f64; 3]| x[1].abs() < eps)),
        ("y1", &(|x: [f64; 3]| (x[1] - ly).abs() < eps)),
    ] {
        let nodes: Vec<u32> = m.nodes().iter().filter(|(_, n)| pred(n.xyz)).map(|(l, _)| *l).collect();
        m.add_set(name, Set { nodes, ..Set::default() }).unwrap();
    }
    m
}

fn add_disp_bc(m: &mut Model, step: &str, name: &str, set: &str, values: [Option<f64>; 6]) {
    m.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(set.into()), values }).unwrap();
    m.set_boundary_condition_active(step, name, true).unwrap();
}

/// Flexural rigidity `D = E t^3 / (12 (1 - nu^2))` and Mindlin–Reissner Navier static center
/// deflection of a simply-supported square plate of side `l` under uniform pressure `q`.
fn mindlin_navier_deflection(l: f64, t: f64, young: f64, nu: f64, q: f64) -> (f64, f64) {
    let d = young * t.powi(3) / (12.0 * (1.0 - nu * nu));
    let g = young / (2.0 * (1.0 + nu));
    let ks_gt = (5.0 / 6.0) * g * t;
    let pi = std::f64::consts::PI;
    let mut w = 0.0;
    for m in (1usize..=49).step_by(2) {
        for n in (1usize..=49).step_by(2) {
            let a = (m as f64 * pi / l).powi(2) + (n as f64 * pi / l).powi(2);
            let q_mn = 16.0 * q / (pi * pi * (m as f64) * (n as f64));
            let w_mn = q_mn * (1.0 + d * a / ks_gt) / (d * a * a);
            let sign = if ((m + n) / 2) % 2 == 0 { -1.0 } else { 1.0 };
            w += sign * w_mn;
        }
    }
    (d, w)
}

#[test]
fn rigid_motion_and_finite_3d_rotation_objectivity() {
    for (label, kind, coords) in [
        ("quad4_flat", ElementKind::Quad4, vec![[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 2.0, 0.0], [0.0, 2.0, 0.0]]),
        ("quad4_warped", ElementKind::Quad4, vec![[0.0, 0.0, 0.0], [2.0, 0.0, 0.04], [2.0, 2.0, 0.0], [0.0, 2.0, 0.04]]),
        ("tri3_flat", ElementKind::Tri3, vec![[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.5, 2.0, 0.0], [0.0, 0.0, 0.0]]),
    ] {
        let nc = if kind == ElementKind::Tri3 { 3 } else { 4 };
        let mut m = Model::default();
        for (i, &coord) in coords.iter().enumerate().take(nc) {
            m.set_node(i as u32 + 1, coord).unwrap();
        }
        m.set_element(1, kind, (1..=nc as u32).collect()).unwrap();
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
                kind: SectionKind::Shell { thickness: 0.1, offset: 0.2, points: 3 },
                formulation: shell_formulation(kind),
                reference_point: None,
            },
        )
        .unwrap();
        let mut step = ExplicitDynamic::new(1.0);
        step.hourglass = Hourglass { kind: HourglassKind::Viscous, coefficient: 0.1 };
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

        let resolved = m.resolve().unwrap();
        let step_ref = m.step("Dynamic").unwrap();
        let Procedure::ExplicitDynamic(settings) = &step_ref.procedure else { unreachable!() };
        let sys = System::new(&m, &resolved, step_ref, settings, &Limits::default()).unwrap();
        let mut state = State::new(&sys);
        let mut ws = Workspace::new(&sys);
        let bulk = BulkViscosity { linear: 0.0, quadratic: 0.0 };

        // 1. Rigid translation in 3D: zero strain, zero stress, zero internal/hourglass forces.
        let dofs = sys.dofs();
        let mut u = vec![0.0; dofs];
        for i in 0..nc {
            let off = sys.trans_offset(i);
            u[off] = 3.0;
            u[off + 1] = -2.0;
            u[off + 2] = 5.0;
        }
        let du = u.clone();
        let v = vec![0.0; dofs];
        update_rotational_triads(&sys, &du, &mut state).unwrap();
        internal_forces(&sys, &Motion { u: &u, du: &du, v: &v, dt: 1.0e-4, time: 1.0e-4, bulk: &bulk }, &mut state, &mut ws).unwrap();
        assert!(ws.stress_force.iter().all(|f| f.abs() < 1.0e-9), "{label} translation f_int: {:?}", ws.stress_force);
        assert!(ws.hourglass_force.iter().all(|f| f.abs() < 1.0e-9), "{label} translation f_hg: {:?}", ws.hourglass_force);

        // 2. Finite 3D SO(3) rotation by 135 degrees about an arbitrary skewed axis in 30 increments,
        //    plus uniform rigid velocity and angular velocity matching the spin rate.
        let mut state = State::new(&sys);
        let mut ws = Workspace::new(&sys);
        let axis: [f64; 3] = [1.0, 2.0, -1.5];
        let axis_norm = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
        let n_axis = axis.map(|c| c / axis_norm);
        let total_angle = 3.0 * std::f64::consts::FRAC_PI_4;
        let steps = 30usize;
        let dt = 1.0e-4;
        let d_angle = total_angle / steps as f64;
        let omega = n_axis.map(|c| c * (d_angle / dt));
        let dtheta = omega.map(|w| w * dt);
        let shift = [0.25, -0.4, 0.15];

        let mut u = vec![0.0; dofs];
        let mut r_prev = IDENTITY;
        for step_k in 1..=steps {
            let angle = step_k as f64 * d_angle;
            let r_now = exp_so3(n_axis.map(|c| c * angle));
            let mut du = vec![0.0; dofs];
            let mut v = vec![0.0; dofs];
            for i in 0..nc {
                let x0 = sys.xyz[i];
                let x_prev = apply(&r_prev, &x0);
                let x_now = apply(&r_now, &x0);
                let off = sys.trans_offset(i);
                let roff = sys.rot_offset(i).unwrap();
                for d in 0..3 {
                    let s = shift[d] * (step_k as f64 / steps as f64);
                    let u_new = x_now[d] + s - x0[d];
                    let u_old = x_prev[d] + shift[d] * ((step_k - 1) as f64 / steps as f64) - x0[d];
                    u[off + d] = u_new;
                    du[off + d] = u_new - u_old;
                    du[roff + d] = dtheta[d];
                    v[roff + d] = omega[d];
                }
                // Tangential rigid velocity: omega x x_now + shift_dot.
                let wx =
                    [omega[1] * x_now[2] - omega[2] * x_now[1], omega[2] * x_now[0] - omega[0] * x_now[2], omega[0] * x_now[1] - omega[1] * x_now[0]];
                for d in 0..3 {
                    v[off + d] = wx[d] + shift[d] / (steps as f64 * dt);
                }
            }
            update_rotational_triads(&sys, &du, &mut state).unwrap();
            internal_forces(&sys, &Motion { u: &u, du: &du, v: &v, dt, time: step_k as f64 * dt, bulk: &bulk }, &mut state, &mut ws).unwrap();
            let triads_after = state.triads.clone();
            // Calling internal_forces again at the same configuration must not double-update triads.
            internal_forces(&sys, &Motion { u: &u, du: &du, v: &v, dt, time: step_k as f64 * dt, bulk: &bulk }, &mut state, &mut ws).unwrap();
            assert_eq!(state.triads, triads_after, "{label} internal_forces must not mutate rotational triads");
            r_prev = r_now;
        }
        let max_f = ws.stress_force.iter().fold(0.0f64, |a, f| a.max(f.abs()));
        let max_hg = ws.hourglass_force.iter().fold(0.0f64, |a, f| a.max(f.abs()));
        assert!(max_f < 1.0e-5, "{label} 135-deg rotation residual internal force = {max_f:e}");
        assert!(max_hg < 1.0e-5, "{label} 135-deg rotation residual hourglass force = {max_hg:e}");
        for f_vec in &state.shells[0].forces {
            for val in f_vec {
                assert!(val.abs() < 1.0e-5, "{label} 135-deg rotation shell force = {val:e}");
            }
        }
    }
}

#[test]
fn membrane_and_bending_patch_tests() {
    // 4-element irregular Quad4 patch over [0, 2] x [0, 2] and 8-element Tri3 patch over [0, 2] x [0, 2].
    let mut quad_m = Model::default();
    let pts = [
        (1, [0.0, 0.0, 0.0]),
        (2, [1.0, 0.0, 0.0]),
        (3, [2.0, 0.0, 0.0]),
        (4, [0.0, 1.0, 0.0]),
        (5, [0.9, 1.15, 0.0]), // distorted interior node
        (6, [2.0, 1.0, 0.0]),
        (7, [0.0, 2.0, 0.0]),
        (8, [1.0, 2.0, 0.0]),
        (9, [2.0, 2.0, 0.0]),
    ];
    for (lbl, x) in pts {
        quad_m.set_node(lbl, x).unwrap();
    }
    for (eid, conn) in [(1, vec![1, 2, 5, 4]), (2, vec![2, 3, 6, 5]), (3, vec![4, 5, 8, 7]), (4, vec![5, 6, 9, 8])] {
        quad_m.set_element(eid, ElementKind::Quad4, conn).unwrap();
    }
    quad_m.add_set("all", Set { elements: vec![1, 2, 3, 4], ..Set::default() }).unwrap();

    let tri_m = build_plate(2, 2, 2.0, 2.0, ElementKind::Tri3);

    // Skewed parallelogram Quad4 patch for quadratic-w bending: 1-point Belytschko–Lin–Tsay
    // transverse shear g_xz = sum(bx_i * w_i) + 0.25 * sum(theta_yi) is exact for quadratic w on
    // any parallelogram (distorted non-parallelograms carry an O(xi*eta) centroid difference).
    let mut quad_para = Model::default();
    for j in 0..=2usize {
        for i in 0..=2usize {
            let lbl = (1 + i + 3 * j) as u32;
            quad_para.set_node(lbl, [i as f64 + 0.25 * j as f64, j as f64, 0.0]).unwrap();
        }
    }
    for (eid, conn) in [(1, vec![1, 2, 5, 4]), (2, vec![2, 3, 6, 5]), (3, vec![4, 5, 8, 7]), (4, vec![5, 6, 9, 8])] {
        quad_para.set_element(eid, ElementKind::Quad4, conn).unwrap();
    }
    quad_para.add_set("all", Set { elements: vec![1, 2, 3, 4], ..Set::default() }).unwrap();

    let thickness = 0.08;
    let c_ps = YOUNG / (1.0 - POISSON * POISSON);
    let q_mat = [[c_ps, c_ps * POISSON, 0.0], [c_ps * POISSON, c_ps, 0.0], [0.0, 0.0, c_ps * (1.0 - POISSON) * 0.5]];

    let rot_voigt = |shells: &[fieldcraft_explicit::system::ShellElement], idx: usize, voigt: [f64; 3]| -> [f64; 3] {
        let ax = shells[idx].shell.shell().axes();
        let (c, s) = (ax[0][0], ax[0][1]);
        [
            c * c * voigt[0] + s * s * voigt[1] + c * s * voigt[2],
            s * s * voigt[0] + c * c * voigt[1] - c * s * voigt[2],
            2.0 * c * s * (voigt[1] - voigt[0]) + (c * c - s * s) * voigt[2],
        ]
    };

    let build_sys = |base: &Model, kind: ElementKind, offset: f64, points: u32, nonlinear: bool| -> System {
        let mut m = base.clone();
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
                kind: SectionKind::Shell { thickness, offset, points },
                formulation: shell_formulation(kind),
                reference_point: None,
            },
        )
        .unwrap();
        let mut step = ExplicitDynamic::new(0.01);
        step.nonlinear_geometry = nonlinear;
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

        let resolved = m.resolve().unwrap();
        let step_ref = m.step("Dynamic").unwrap();
        let Procedure::ExplicitDynamic(settings) = &step_ref.procedure else { unreachable!() };
        System::new(&m, &resolved, step_ref, settings, &Limits::default()).unwrap()
    };

    for (name, mem_base, bend_base, kind, center_label) in
        [("quad4", &quad_m, &quad_para, ElementKind::Quad4, 5u32), ("tri3", &tri_m, &tri_m, ElementKind::Tri3, 5u32)]
    {
        for &(offset, points, nonlinear) in &[(0.0, 3u32, false), (0.0, 5u32, true), (0.25, 2u32, false), (0.25, 9u32, false)] {
            let ecc = -offset * thickness;
            let a_fac = thickness;
            let b_fac = thickness * ecc;
            let d_fac = thickness.powi(3) / 12.0 + thickness * ecc * ecc;
            let bulk = BulkViscosity { linear: 0.0, quadratic: 0.0 };

            // A. Constant membrane strain on irregular/distorted mesh: eps = (1e-4, -0.5e-4, 0.6e-4)
            let sys_mem = build_sys(mem_base, kind, offset, points, nonlinear);
            let center_idx = sys_mem.labels.iter().position(|&l| l == center_label).unwrap();
            let coff = sys_mem.trans_offset(center_idx);
            let (ex, ey, gxy) = (1.0e-4, -0.5e-4, 0.6e-4);
            let mut state = State::new(&sys_mem);
            let mut ws = Workspace::new(&sys_mem);
            let mut u = vec![0.0; sys_mem.dofs()];
            for (i, x0) in sys_mem.xyz.iter().enumerate() {
                let off = sys_mem.trans_offset(i);
                u[off] = ex * x0[0] + 0.5 * gxy * x0[1];
                u[off + 1] = ey * x0[1] + 0.5 * gxy * x0[0];
            }
            let du = u.clone();
            let v = vec![0.0; sys_mem.dofs()];
            update_rotational_triads(&sys_mem, &du, &mut state).unwrap();
            internal_forces(&sys_mem, &Motion { u: &u, du: &du, v: &v, dt: 1.0e-5, time: 1.0e-5, bulk: &bulk }, &mut state, &mut ws).unwrap();
            let force_tol = if nonlinear { 1.0e-4 } else { 1.0e-6 };
            for k in 0..6 {
                assert!(
                    ws.stress_force[coff + k].abs() < force_tol,
                    "{name} off={offset} pts={points} nl={nonlinear} membrane interior force[{k}] = {}",
                    ws.stress_force[coff + k]
                );
            }
            assert!(ws.hourglass_force.iter().all(|f| f.abs() < 1.0e-8), "{name} membrane hourglass != 0");
            let n_tol = if nonlinear { 1.0e-3 * YOUNG * thickness * 1e-4 } else { 1.0e-5 * YOUNG * thickness * 1e-4 };
            let m_tol = if nonlinear { 1.0e-4 } else { 1.0e-6 };
            for (idx, es) in state.shells.iter().enumerate() {
                let eps = rot_voigt(&sys_mem.shells, idx, [ex, ey, gxy]);
                for (a, q_row) in q_mat.iter().enumerate() {
                    let s_mid: f64 = (0..3).map(|b| q_row[b] * eps[b]).sum();
                    let n_exp = a_fac * s_mid;
                    let m_exp = b_fac * s_mid;
                    assert!((es.forces[0][a] - n_exp).abs() < n_tol, "{name} N[{a}]={} vs {n_exp}", es.forces[0][a]);
                    assert!((es.forces[0][3 + a] - m_exp).abs() < m_tol, "{name} M[{a}]={} vs {m_exp}", es.forces[0][3 + a]);
                }
            }

            // B. Constant bending curvature: kappa = (k0, 0, 0) via theta_y = k0 * x, w = -0.5 * k0 * x^2
            //    (keeps transverse shear gamma = w,x + theta_y = 0 everywhere).
            let sys_bend = build_sys(bend_base, kind, offset, points, nonlinear);
            let center_idx = sys_bend.labels.iter().position(|&l| l == center_label).unwrap();
            let coff = sys_bend.trans_offset(center_idx);
            let k0 = 1.0e-4;
            let mut state = State::new(&sys_bend);
            let mut ws = Workspace::new(&sys_bend);
            let mut u = vec![0.0; sys_bend.dofs()];
            for (i, x0) in sys_bend.xyz.iter().enumerate() {
                let off = sys_bend.trans_offset(i);
                let roff = sys_bend.rot_offset(i).unwrap();
                u[off + 2] = -0.5 * k0 * x0[0] * x0[0];
                u[roff + 1] = k0 * x0[0];
            }
            let du = u.clone();
            let v = vec![0.0; sys_bend.dofs()];
            update_rotational_triads(&sys_bend, &du, &mut state).unwrap();
            internal_forces(&sys_bend, &Motion { u: &u, du: &du, v: &v, dt: 1.0e-5, time: 1.0e-5, bulk: &bulk }, &mut state, &mut ws).unwrap();
            let bend_tol = if nonlinear { 1.0e-3 } else { 1.0e-6 };
            for k in 0..6 {
                assert!(
                    ws.stress_force[coff + k].abs() < bend_tol,
                    "{name} off={offset} pts={points} nl={nonlinear} bending interior force[{k}] = {}",
                    ws.stress_force[coff + k]
                );
            }
            assert!(ws.hourglass_force.iter().all(|f| f.abs() < 1.0e-8), "{name} bending hourglass != 0");
            for (idx, es) in state.shells.iter().enumerate() {
                let k_loc = rot_voigt(&sys_bend.shells, idx, [k0, 0.0, 0.0]);
                let s_x: f64 = (0..3).map(|b| q_mat[0][b] * k_loc[b]).sum();
                let s_y: f64 = (0..3).map(|b| q_mat[1][b] * k_loc[b]).sum();
                let n_exp_x = b_fac * s_x;
                let m_exp_x = d_fac * s_x;
                let m_exp_y = d_fac * s_y;
                assert!((es.forces[0][0] - n_exp_x).abs() < bend_tol, "{name} bend N_x={} vs {n_exp_x}", es.forces[0][0]);
                assert!((es.forces[0][3] - m_exp_x).abs() < bend_tol, "{name} bend M_x={} vs {m_exp_x}", es.forces[0][3]);
                assert!((es.forces[0][4] - m_exp_y).abs() < bend_tol, "{name} bend M_y={} vs {m_exp_y}", es.forces[0][4]);
                assert!(es.forces[0][6].abs() < bend_tol && es.forces[0][7].abs() < bend_tol, "{name} bend spurious Q = {:?}", &es.forces[0][6..8]);
            }
        }
    }
}

#[test]
fn navier_simply_supported_square_plate_static_and_frequency() {
    // Full plate side L = 1.0, thickness t = 0.05 (L/t = 20), solved on a 6x6 symmetric quarter
    // [0, 0.5] x [0, 0.5] (12x12 full-plate equivalent) under uniform top pressure q = 100.
    let l = 1.0;
    let t = 0.05;
    let q = 100.0;
    let (d, w_navier) = mindlin_navier_deflection(l, t, YOUNG, POISSON, q);
    let pi = std::f64::consts::PI;
    let omega_analytical = 2.0 * pi * pi * (d / (DENSITY * t * l.powi(4))).sqrt();
    let period_analytical = 2.0 * pi / omega_analytical;

    for (name, kind) in [("quad4", ElementKind::Quad4), ("tri3", ElementKind::Tri3)] {
        let mut m = build_plate(6, 6, 0.5 * l, 0.5 * l, kind);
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
                kind: SectionKind::Shell { thickness: t, offset: 0.0, points: 5 },
                formulation: shell_formulation(kind),
                reference_point: None,
            },
        )
        .unwrap();

        // 1. Undamped step pressure over 1.6 periods: center deflection oscillates 0..2*w_static
        //    with period T_1 = 2*pi / omega_1.
        let end = 1.6 * period_analytical;
        let center_lbl = 1u32; // corner (0, 0) of the quarter mesh
        m.add_set("center", Set { nodes: vec![center_lbl], ..Set::default() }).unwrap();
        let mut step = ExplicitDynamic::new(end);
        step.nonlinear_geometry = false;
        step.dt_scale = 0.8;
        step.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
        step.hourglass = Hourglass { kind: HourglassKind::Stiffness, coefficient: 0.05 };
        step.history_interval = Some(end / 400.0);
        step.history_nodes = Some("center".into());
        m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

        // Symmetry at x = 0 and y = 0; hard simply-supported SS2 at x = L/2 and y = L/2.
        m.add_boundary_condition("sym_x", BoundaryCondition::Symmetry { target: Target::Set("x0".into()), plane: Symmetry::X }).unwrap();
        m.add_boundary_condition("sym_y", BoundaryCondition::Symmetry { target: Target::Set("y0".into()), plane: Symmetry::Y }).unwrap();
        m.set_boundary_condition_active("Dynamic", "sym_x", true).unwrap();
        m.set_boundary_condition_active("Dynamic", "sym_y", true).unwrap();
        add_disp_bc(&mut m, "Dynamic", "ss_x1", "x1", [None, None, Some(0.0), Some(0.0), None, None]);
        add_disp_bc(&mut m, "Dynamic", "ss_y1", "y1", [None, None, Some(0.0), None, Some(0.0), None]);
        m.add_load("press", Load::Pressure { set: "top".into(), magnitude: q }).unwrap();
        m.set_load_active("Dynamic", "press", true).unwrap();

        let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
        assert!(r.completed, "{name}");
        assert!(r.energy.relative_error(r.initial_kinetic) < 0.01, "{name} energy: {:?}", r.energy);

        let w_hist: Vec<(f64, f64)> = r.history.time.iter().zip(&r.history.displacement).map(|(&time, u)| (time, -u[0][2])).collect();
        let (t_peak, w_max) = w_hist
            .iter()
            .copied()
            .filter(|(t, _)| *t > 0.25 * period_analytical && *t < 0.85 * period_analytical)
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap();
        let (t_trough, w_min) = w_hist
            .iter()
            .copied()
            .filter(|(t, _)| *t > 0.75 * period_analytical && *t < 1.35 * period_analytical)
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap();

        let w_step_est = 0.5 * (w_max + w_min);
        let period_est = 2.0 * (t_trough - t_peak);
        let omega_est = 2.0 * pi / period_est;
        assert!(((w_step_est - w_navier) / w_navier).abs() < 0.03, "{name}: step-mid deflection {w_step_est:.6e} vs Mindlin-Navier {w_navier:.6e}");
        // Compare the lumped-mass L/t = 20 Mindlin shell mesh against the thin Kirchhoff analytical limit.
        assert!(
            ((omega_est - omega_analytical) / omega_analytical).abs() < 0.05,
            "{name}: fundamental omega {omega_est:.3} vs analytical {omega_analytical:.3}"
        );

        // 2. Smooth-step quasi-static pressure ramp over 2*T_1 + hold: converges straight to w_navier.
        let t_ramp = 2.0 * period_analytical;
        let t_end = 2.5 * period_analytical;
        m.add_amplitude("ramp", Amplitude::SmoothStep { start_time: 0.0, start_value: 0.0, end_time: t_ramp, end_value: 1.0 }).unwrap();
        m.set_load_amplitude("press", Some("ramp")).unwrap();
        let mut qs = ExplicitDynamic::new(t_end);
        qs.nonlinear_geometry = false;
        qs.dt_scale = 0.8;
        qs.output_interval = Some(t_end);
        let mut step = m.step("Dynamic").unwrap().clone();
        step.procedure = Procedure::ExplicitDynamic(qs);
        m.replace_step(step).unwrap();
        let r_qs = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
        let c_idx = r_qs.nodes.binary_search(&center_lbl).unwrap();
        let w_qs = -r_qs.frames.last().unwrap().displacement[c_idx][2];
        let w_tol = if matches!(kind, ElementKind::Tri3) { 0.06 } else { 0.03 };
        assert!(((w_qs - w_navier) / w_navier).abs() < w_tol, "{name}: smooth-step deflection {w_qs:.6e} vs Mindlin-Navier {w_navier:.6e}");
    }
}

#[test]
fn scordelis_lo_roof_benchmark() {
    // [benchmark: MacNeal & Harder 1985] Cylindrical roof, R = 25, L = 50, t = 0.25, 80 deg arc,
    // E = 4.32e8, nu = 0, self-weight 90 per area (360 per volume). Quarter mesh 10x10 Quad4.
    const REFERENCE: f64 = 0.3024;
    let n = 10usize;
    let radius = 25.0;
    let length = 25.0;
    let arc = 40f64.to_radians();
    let thickness = 0.25;
    let rho = 1.0;

    let mut m = Model::default();
    let label = |i: usize, j: usize| (1 + i + (n + 1) * j) as u32;
    for j in 0..=n {
        for i in 0..=n {
            let (x, phi) = (length * i as f64 / n as f64, arc * j as f64 / n as f64);
            m.set_node(label(i, j), [x, radius * phi.sin(), radius * phi.cos()]).unwrap();
        }
    }
    let mut elements = Vec::new();
    for j in 0..n {
        for i in 0..n {
            let e = (1 + i + n * j) as u32;
            m.set_element(e, ElementKind::Quad4, vec![label(i, j), label(i + 1, j), label(i + 1, j + 1), label(i, j + 1)]).unwrap();
            elements.push(e);
        }
    }
    m.add_set("shell", Set { elements, ..Set::default() }).unwrap();
    let collect_nodes = |pred: &dyn Fn(usize, usize) -> bool| -> Vec<u32> {
        let mut out = Vec::new();
        for j in 0..=n {
            for i in 0..=n {
                if pred(i, j) {
                    out.push(label(i, j));
                }
            }
        }
        out
    };
    let free_edge_mid = label(0, n);
    m.add_set("diaphragm", Set { nodes: collect_nodes(&|i, _| i == n), ..Set::default() }).unwrap();
    m.add_set("midspan", Set { nodes: collect_nodes(&|i, _| i == 0), ..Set::default() }).unwrap();
    m.add_set("crown", Set { nodes: collect_nodes(&|_, j| j == 0), ..Set::default() }).unwrap();
    m.add_set("edge_mid", Set { nodes: vec![free_edge_mid], ..Set::default() }).unwrap();

    m.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 4.32e8, poisson: 0.0 }), density: Some(rho), ..Material::default() })
        .unwrap();
    m.add_section(
        "shell",
        Section {
            set: "shell".into(),
            material: "Mat".into(),
            kind: SectionKind::Shell { thickness, offset: 0.0, points: 3 },
            formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();

    // Fundamental period ~ 0.091 s at rho = 1.0: smooth-step ramp to 0.18 s, hold through 0.27 s
    // and average over one period [0.18, 0.27]. Linear benchmark (MacNeal & Harder 1985).
    let mut step = ExplicitDynamic::new(0.27);
    step.nonlinear_geometry = false;
    step.dt_scale = 0.85;
    step.history_interval = Some(0.001);
    step.history_nodes = Some("edge_mid".into());
    m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();

    add_disp_bc(&mut m, "Dynamic", "diaphragm", "diaphragm", [None, Some(0.0), Some(0.0), Some(0.0), None, None]);
    m.add_boundary_condition("midspan", BoundaryCondition::Symmetry { target: Target::Set("midspan".into()), plane: Symmetry::X }).unwrap();
    m.add_boundary_condition("crown", BoundaryCondition::Symmetry { target: Target::Set("crown".into()), plane: Symmetry::Y }).unwrap();
    m.set_boundary_condition_active("Dynamic", "midspan", true).unwrap();
    m.set_boundary_condition_active("Dynamic", "crown", true).unwrap();

    m.add_amplitude("ramp", Amplitude::SmoothStep { start_time: 0.0, start_value: 0.0, end_time: 0.18, end_value: 1.0 }).unwrap();
    m.add_load("weight", Load::BodyForce { set: "shell".into(), vector: [0.0, 0.0, -360.0] }).unwrap();
    m.set_load_active("Dynamic", "weight", true).unwrap();
    m.set_load_amplitude("weight", Some("ramp")).unwrap();

    let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    assert!(r.completed);
    assert!(r.energy.relative_error(r.initial_kinetic) < 0.01, "energy balance: {:?}", r.energy);
    let hold: Vec<f64> = r.history.time.iter().zip(&r.history.displacement).filter(|(t, _)| **t >= 0.18).map(|(_, u)| -u[0][2]).collect();
    let w_mean = hold.iter().sum::<f64>() / hold.len() as f64;
    let ratio = w_mean / REFERENCE;
    assert!((ratio - 1.0).abs() < 0.035, "Scordelis-Lo explicit w = {w_mean:.5} (ratio {ratio:.4} vs {REFERENCE})");
}

#[test]
fn loads_discrete_mass_scaling_mixed_mesh_and_determinism() {
    // 1. Cantilever strip with Moment + Gravity + rotational Spring/Dashpot + isotropic PointMass
    //    rotary inertia + MassScaling.
    let mut m = build_plate(4, 1, 2.0, 0.5, ElementKind::Quad4);
    m.add_material(
        "Mat",
        Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
    )
    .unwrap();
    let make_sec = |thickness: f64| Section {
        set: "all".into(),
        material: "Mat".into(),
        kind: SectionKind::Shell { thickness, offset: 0.0, points: 3 },
        formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
        reference_point: None,
    };
    m.add_section("sec", make_sec(0.1)).unwrap();

    let mut step = ExplicitDynamic::new(0.02);
    step.dt_scale = 0.8;
    step.history_interval = Some(0.002);
    step.history_nodes = Some("x1".into());
    m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
    m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("x0".into()) }).unwrap();
    m.set_boundary_condition_active("Dynamic", "fix", true).unwrap();
    m.add_load("moment", Load::Moment { target: Target::Set("x1".into()), vector: [0.0, 20.0, 0.0], distribution: Distribution::Total }).unwrap();
    m.add_load("grav", Load::Gravity { acceleration: [0.0, 0.0, -9.81], set: None }).unwrap();
    m.set_load_active("Dynamic", "moment", true).unwrap();
    m.set_load_active("Dynamic", "grav", true).unwrap();

    // Rotational spring + dashpot about Y (DOF 5) + isotropic point mass rotary inertia at tip nodes.
    m.add_mass(
        "tip_inertia",
        PointMass { target: Target::Set("x1".into()), mass: Some(Mass::Isotropic(0.02)), inertia: Some([0.002, 0.002, 0.002, 0.0, 0.0, 0.0]) },
    )
    .unwrap();
    m.add_spring("k_rot", Spring::Spring { first: Target::Set("x1".into()), second: None, direction: Direction::Dof(5), stiffness: 500.0 }).unwrap();
    m.add_spring("c_rot", Spring::Dashpot { first: Target::Set("x1".into()), second: None, direction: Direction::Dof(5), coefficient: 0.5 }).unwrap();

    let r_base = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    assert!(r_base.completed);
    assert!(r_base.energy.viscous > 0.0, "rotational dashpot should dissipate energy");
    assert!(!r_base.history.rotation.is_empty());
    assert!(!r_base.history.constraint_moment.is_empty());
    assert!(r_base.energy.relative_error(r_base.initial_kinetic) < 0.02, "{:?}", r_base.energy);

    // Mass scaling on shells adds translational mass and increases time increment.
    let mut ms_step = ExplicitDynamic::new(0.02);
    ms_step.dt_scale = 0.8;
    ms_step.mass_scaling = Some(MassScaling { target_increment: 4.0 * r_base.initial_increment, set: None });
    let mut step = m.step("Dynamic").unwrap().clone();
    step.procedure = Procedure::ExplicitDynamic(ms_step);
    m.replace_step(step).unwrap();
    let r_scaled = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    let ms = r_scaled.mass_scaling.as_ref().unwrap();
    assert_eq!(ms.elements, 4);
    assert!(ms.added_mass > 0.0);
    assert!(r_scaled.initial_increment > r_base.initial_increment);

    // 2. Unloaded free vibration energy conservation for Viscous and Stiffness hourglass.
    for hg_kind in [HourglassKind::Viscous, HourglassKind::Stiffness] {
        let mut hf = build_plate(3, 2, 1.5, 1.0, ElementKind::Quad4);
        hf.add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
        )
        .unwrap();
        hf.add_section(
            "sec",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Shell { thickness: 0.1, offset: 0.0, points: 3 },
                formulation: shell_formulation(ElementKind::Quad4),
                reference_point: None,
            },
        )
        .unwrap();
        let mut s = ExplicitDynamic::new(0.01);
        s.dt_scale = 0.2;
        s.hourglass = Hourglass { kind: hg_kind, coefficient: 0.1 };
        let node_coords: Vec<(u32, [f64; 3])> = hf.nodes().iter().map(|(&lbl, n)| (lbl, n.xyz)).collect();
        let mut init_vels = Vec::new();
        for (lbl, [x, y, _]) in node_coords {
            let name = format!("n_{lbl}");
            hf.add_set(&name, Set { nodes: vec![lbl], ..Set::default() }).unwrap();
            let u = x / 1.5;
            let v = 2.0 * (y - 0.5);
            init_vels.push(InitialVelocity { set: name, velocity: [0.5 * u * u, 0.0, -2.0 * u * (1.0 - 0.5 * v * v)] });
        }
        s.initial_velocities = init_vels;
        hf.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(s)), None).unwrap();
        let r = solve_explicit(&hf, Some("Dynamic"), &Limits::default()).unwrap();
        assert!(r.initial_kinetic > 0.0);
        assert!(r.energy.internal > 0.0);
        assert!(r.energy.hourglass > 0.0);
        assert!(r.energy.relative_error(r.initial_kinetic) < 0.01, "{hg_kind:?} {:?}", r.energy);
    }

    // 3. Mixed Hex8 solid + Quad4 shell mesh sharing nodes, bit-identical across 1 vs 4 threads.
    let mut mix = Model::default();
    let hex_pts = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
        [2.0, 0.0, 1.0],
        [2.0, 1.0, 1.0],
        [3.0, 0.0, 1.0],
        [3.0, 1.0, 1.0],
    ];
    for (i, &p) in hex_pts.iter().enumerate() {
        mix.set_node(i as u32 + 1, p).unwrap();
    }
    mix.set_element(1, ElementKind::Hex8, vec![1, 2, 3, 4, 5, 6, 7, 8]).unwrap();
    mix.set_element(2, ElementKind::Quad4, vec![6, 9, 10, 7]).unwrap();
    mix.set_element(3, ElementKind::Quad4, vec![9, 11, 12, 10]).unwrap();
    mix.add_set("solids", Set { elements: vec![1], ..Set::default() }).unwrap();
    mix.add_set("shells", Set { elements: vec![2, 3], ..Set::default() }).unwrap();
    mix.add_set("base", Set { nodes: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
    mix.add_set("tip", Set { nodes: vec![11, 12], ..Set::default() }).unwrap();
    mix.add_material(
        "Mat",
        Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
    )
    .unwrap();
    mix.add_section(
        "solid_sec",
        Section {
            set: "solids".into(),
            material: "Mat".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    mix.add_section(
        "shell_sec",
        Section {
            set: "shells".into(),
            material: "Mat".into(),
            kind: SectionKind::Shell { thickness: 0.1, offset: 0.0, points: 3 },
            formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    let mut step = ExplicitDynamic::new(0.01);
    step.output_interval = Some(0.01);
    mix.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
    mix.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    mix.set_boundary_condition_active("Dynamic", "fix", true).unwrap();
    mix.add_load("tip_load", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 0.0, -5.0], distribution: Distribution::Total }).unwrap();
    mix.set_load_active("Dynamic", "tip_load", true).unwrap();

    let run_1 = fieldcraft_parallel::with_threads(1, || solve_explicit(&mix, Some("Dynamic"), &Limits::default()).unwrap());
    let run_4 = fieldcraft_parallel::with_threads(4, || solve_explicit(&mix, Some("Dynamic"), &Limits::default()).unwrap());
    assert!(run_1.completed);
    assert_eq!(run_1.increments, run_4.increments);
    assert_eq!(run_1.initial_increment.to_bits(), run_4.initial_increment.to_bits());
    assert_eq!(run_1.energy.internal.to_bits(), run_4.energy.internal.to_bits());
    for (u1, u4) in run_1.frames.last().unwrap().displacement.iter().zip(&run_4.frames.last().unwrap().displacement) {
        for k in 0..3 {
            assert_eq!(u1[k].to_bits(), u4[k].to_bits());
        }
    }
    for (r1, r4) in run_1.frames.last().unwrap().rotation.iter().zip(&run_4.frames.last().unwrap().rotation) {
        for k in 0..3 {
            assert_eq!(r1[k].to_bits(), r4[k].to_bits());
        }
    }
}

#[test]
fn explicit_shell_refusals_and_warnings() {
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

    // Quad4 shell refusals: Full integration, incompatible_modes, hybrid, orthotropic,
    // hyperelastic, contact, products of inertia.
    let mut m = build_plate(1, 1, 1.0, 1.0, ElementKind::Quad4);
    let iso = Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() };
    m.add_material("Mat", iso.clone()).unwrap();
    m.add_section(
        "sec",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Shell { thickness: 0.1, offset: 0.0, points: 3 },
            formulation: Formulation { integration: Integration::Full, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01))), None).unwrap();
    expect_not_supported("quad4_shell_full", &m, "fully integrated or incompatible-mode quad4");

    let err_incompat = m
        .replace_section(
            "sec",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Shell { thickness: 0.1, offset: 0.0, points: 3 },
                formulation: Formulation { integration: Integration::Full, incompatible_modes: true, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap_err()
        .to_string();
    assert!(err_incompat.contains("incompatible modes"), "{err_incompat}");

    let err_hybrid = m
        .replace_section(
            "sec",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Shell { thickness: 0.1, offset: 0.0, points: 3 },
                formulation: Formulation { integration: Integration::Reduced, hybrid: true, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap_err()
        .to_string();
    assert!(err_hybrid.contains("hybrid"), "{err_hybrid}");

    // Reset valid Quad4 shell section and check unsupported materials.
    m.replace_section(
        "sec",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Shell { thickness: 0.1, offset: 0.0, points: 3 },
            formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();

    // Temperature warning is emitted on shells.
    {
        let mut mt = m.clone();
        mt.add_load("temp", Load::Temperature { target: Target::Set("all_nodes".into()), value: 350.0 }).unwrap();
        mt.set_load_active("Dynamic", "temp", true).unwrap();
        let r = solve_explicit(&mt, Some("Dynamic"), &Limits::default()).unwrap();
        assert!(r.warnings.iter().any(|w| w.contains("temperature") && w.contains("shell")), "{:?}", r.warnings);
    }

    for (label, mat, needle) in [
        (
            "ortho_shell",
            Material {
                elastic: Some(Elastic::EngineeringConstants { young: [YOUNG; 3], poisson: [0.3; 3], shear: [8e4; 3] }),
                density: Some(DENSITY),
                ..Material::default()
            },
            "orthotropic shell",
        ),
        ("hyperelastic_shell", Material { hyperelastic: Some(Hyperelastic::NeoHookean {}), ..iso }, "hyperelastic materials on shells"),
    ] {
        let mut mm = m.clone();
        mm.replace_material("Mat", mat).unwrap();
        expect_not_supported(label, &mm, needle);
    }

    // Contact on shell faces refused.
    {
        let mut mc = m.clone();
        mc.add_contact(
            "self",
            Contact {
                surfaces: ContactSurfaces::General { surface: Some("top".into()) },
                friction: Friction::NONE,
                penalty_scale: 1.0,
                initial_penetration: InitialPenetration::Adjust,
            },
        )
        .unwrap();
        expect_invalid("shell_contact", &mc, "contact acts on the faces of solid elements");
    }

    // Products of inertia on a shell node are refused (a diagonal anisotropic inertia is taken, as on beam nodes).
    {
        let mut ma = m.clone();
        ma.add_mass("aniso", PointMass { target: Target::Set("x0".into()), mass: None, inertia: Some([1.0, 2.0, 1.0, 0.1, 0.0, 0.0]) }).unwrap();
        expect_not_supported("aniso_inertia", &ma, "off-diagonal rotary inertia");
    }

    // Mixing 2D plane continuum and shell sections refused.
    {
        let mut mx = m.clone();
        for (i, p) in [[2.0, 0.0, 0.0], [3.0, 0.0, 0.0], [3.0, 1.0, 0.0], [2.0, 1.0, 0.0]].iter().enumerate() {
            mx.set_node(10 + i as u32, *p).unwrap();
        }
        mx.set_element(2, ElementKind::Quad4, vec![10, 11, 12, 13]).unwrap();
        mx.add_set("p2d", Set { elements: vec![2], ..Set::default() }).unwrap();
        mx.add_section(
            "sec2d",
            Section {
                set: "p2d".into(),
                material: "Mat".into(),
                kind: SectionKind::PlaneStress { thickness: 0.1 },
                formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap();
        expect_invalid("mix_2d_shell", &mx, "cannot be mixed in one model");
    }

    // Tri3 reduced integration refused.
    let mut mt3 = build_plate(1, 1, 1.0, 1.0, ElementKind::Tri3);
    mt3.add_material(
        "Mat",
        Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
    )
    .unwrap();
    mt3.add_section(
        "sec",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Shell { thickness: 0.1, offset: 0.0, points: 3 },
            formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    mt3.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01))), None).unwrap();
    expect_not_supported("tri3_shell_reduced", &mt3, "reduced integration of tri3");

    // Higher-order Quad8 and Tri6 shell elements refused.
    let mut m_q8 = Model::default();
    let q8_pts =
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.5, 0.0], [0.5, 1.0, 0.0], [0.0, 0.5, 0.0]];
    for (i, p) in q8_pts.iter().enumerate() {
        m_q8.set_node(i as u32 + 1, *p).unwrap();
    }
    m_q8.set_element(1, ElementKind::Quad8, (1..=8).collect()).unwrap();
    m_q8.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    m_q8.add_material(
        "Mat",
        Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
    )
    .unwrap();
    m_q8.add_section(
        "sec",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Shell { thickness: 0.1, offset: 0.0, points: 3 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m_q8.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01))), None).unwrap();
    expect_not_supported("quad8_shell", &m_q8, "quad8 elements");

    let mut m_t6 = Model::default();
    let t6_pts = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.5, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.0]];
    for (i, p) in t6_pts.iter().enumerate() {
        m_t6.set_node(i as u32 + 1, *p).unwrap();
    }
    m_t6.set_element(1, ElementKind::Tri6, (1..=6).collect()).unwrap();
    m_t6.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    m_t6.add_material(
        "Mat",
        Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
    )
    .unwrap();
    m_t6.add_section(
        "sec",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Shell { thickness: 0.1, offset: 0.0, points: 3 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m_t6.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01))), None).unwrap();
    expect_not_supported("tri6_shell", &m_t6, "tri6");

    // Single thickness integration point (`points: 1`) drops t³/12 bending stiffness and is refused.
    let mut m_p1 = Model::default();
    for (i, p) in [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]].iter().enumerate() {
        m_p1.set_node(i as u32 + 1, *p).unwrap();
    }
    m_p1.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
    m_p1.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    m_p1.add_material(
        "Mat",
        Material { elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }), density: Some(DENSITY), ..Material::default() },
    )
    .unwrap();
    m_p1.add_section(
        "sec",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Shell { thickness: 0.1, offset: 0.0, points: 1 },
            formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    m_p1.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01))), None).unwrap();
    let err_p1 = solve_explicit(&m_p1, Some("Dynamic"), &Limits::default()).unwrap_err().to_string();
    assert!(err_p1.contains("at least 2 Gauss points"), "expected points < 2 refusal, got: {err_p1}");
}

/// A mixed model sharing rotational nodes between a `Quad4` shell and a `Beam2` stiffener updates
/// every nodal `SO(3)` triad exactly once per increment (never once per element family):
/// prescribing a rigid-body rotation about Z produces the exact rotation angle with zero spurious
/// strain/stress and populates both `Frame::beams` and `Frame::shells`.
#[test]
fn mixed_beam_and_shell_updates_shared_triad_once_per_increment() {
    let mut m = Model::default();
    // 1 m x 1 m shell in XY with a beam stiffener attached along edge nodes 1-2.
    m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    m.set_node(2, [1.0, 0.0, 0.0]).unwrap();
    m.set_node(3, [1.0, 1.0, 0.0]).unwrap();
    m.set_node(4, [0.0, 1.0, 0.0]).unwrap();
    m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
    m.set_element(2, ElementKind::Beam2, vec![1, 2]).unwrap();
    m.add_set("plate", Set { elements: vec![1], ..Set::default() }).unwrap();
    m.add_set("stiffener", Set { elements: vec![2], ..Set::default() }).unwrap();
    m.add_set("all_nodes", Set { nodes: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
    m.add_material(
        "Steel",
        Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), density: Some(7850.0), ..Material::default() },
    )
    .unwrap();
    m.add_section(
        "Plate",
        Section {
            set: "plate".into(),
            material: "Steel".into(),
            kind: SectionKind::Shell { thickness: 0.02, offset: 0.0, points: 3 },
            formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    m.add_section(
        "Beam",
        Section {
            set: "stiffener".into(),
            material: "Steel".into(),
            kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.02, height: 0.04 }, orientation: [0.0, 1.0, 0.0] },
            formulation: Formulation { beam_theory: BeamTheory::Timoshenko, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();

    // Prescribe a constant rotation rate about Z on all nodes with zero translation so the
    // nonlinear corotational step exercises the shared triad update directly: with a single
    // update per increment, every node's final rotation vector equals [0, 0, target_angle] (not 2×).
    let target_angle = 0.6_f64;
    let end_time = 2.0e-4;
    let mut ed = ExplicitDynamic::new(end_time);
    ed.nonlinear_geometry = true;
    ed.output_interval = Some(end_time);
    m.add_step(Step::new("Mixed", Procedure::ExplicitDynamic(ed)), None).unwrap();
    add_disp_bc(&mut m, "Mixed", "spin", "all_nodes", [Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(target_angle)]);

    let result = solve_explicit(&m, Some("Mixed"), &Limits::default()).unwrap();
    assert!(result.completed && result.increments > 1);
    let last = result.frames.last().unwrap();
    assert_eq!(last.beams.len(), 1);
    assert_eq!(last.shells.len(), 1);
    assert_eq!(last.rotation.len(), 4);
    for (idx, rot) in last.rotation.iter().enumerate() {
        assert!(rot[0].abs() < 1e-12 && rot[1].abs() < 1e-12, "node {}: unexpected Rx/Ry {:?}", idx + 1, rot);
        assert!(
            (rot[2] - target_angle).abs() < 1e-10,
            "node {}: expected Rz = {target_angle} (single triad update per increment), got {}",
            idx + 1,
            rot[2]
        );
    }
}

/// A unit-square `Quad4` shell (thickness 0.1, reduced integration, three thickness points) whose section is `offset` of
/// its thickness off the nodes, with the step `Dynamic`.
fn one_quad(offset: f64, step: ExplicitDynamic) -> Model {
    let mut m = build_plate(1, 1, 1.0, 1.0, ElementKind::Quad4);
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
            kind: SectionKind::Shell { thickness: 0.1, offset, points: 3 },
            formulation: shell_formulation(ElementKind::Quad4),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
    m
}

/// The output limit counts the section forces and stresses of the shells: a limit just under what the frames keep is refused.
#[test]
fn the_output_limit_counts_shell_section_forces_and_stresses() {
    let end = 1.0e-4;
    let mut step = ExplicitDynamic::new(end);
    step.output_interval = Some(end);
    step.history_interval = Some(end);
    let m = one_quad(0.0, step);
    let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    let kept: usize = r
        .frames
        .iter()
        .map(|f| {
            3 * (f.displacement.len() + f.velocity.len() + f.rotation.len() + f.angular_velocity.len())
                + 6 * (f.stress.len() + f.strain.len())
                + f.shells.iter().map(|s| 10 + 26 * s.stress.forces.len()).sum::<usize>()
        })
        .sum();
    assert!(kept > 0 && r.frames.iter().all(|f| !f.shells.is_empty() && !f.rotation.is_empty()));
    let limits = Limits { max_output_values: kept - 1, ..Limits::default() };
    let err = solve_explicit(&m, Some("Dynamic"), &limits).expect_err("the frames alone hold more than the limit");
    assert!(matches!(err, Error::Limit(_)), "{err:?}");
}

/// A rotational spring on the nodes of a shell and the shell act on the same degrees of freedom (the drilling rotation):
/// the shell adds the squared bound of its nodes' springs to its own, and the increment stays below the combined bound.
#[test]
fn rotational_springs_on_shell_nodes_add_to_the_shell_bound() {
    let mut step = ExplicitDynamic::new(1.0e-4);
    step.dt_scale = 0.8;
    let mut m = one_quad(0.0, step.clone());
    m.add_spring("k_drill", Spring::Spring { first: Target::Set("all_nodes".into()), second: None, direction: Direction::Dof(6), stiffness: 1.0e4 })
        .unwrap();
    let resolved = m.resolve().unwrap();
    let st = m.step("Dynamic").unwrap();
    let sys = System::new(&m, &resolved, st, &step, &Limits::default()).unwrap();
    let shell = &sys.shells[0];
    assert!(shell.link_omega2 > 0.0, "the springs on its nodes reach the shell");
    let bound = 2.0 / (shell.omega2 + shell.link_omega2).sqrt();
    assert!(bound < 2.0 / shell.omega2.sqrt());
    assert!((shell.with_links(2.0 / shell.omega2.sqrt()) - bound).abs() <= 1.0e-12 * bound);
    let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    assert!(r.initial_increment <= 0.8 * bound * (1.0 + 1.0e-9), "{} vs {}", r.initial_increment, 0.8 * bound);

    // Without springs the shell's own bound stands.
    let plain = one_quad(0.0, step.clone());
    let resolved = plain.resolve().unwrap();
    let sys = System::new(&plain, &resolved, plain.step("Dynamic").unwrap(), &step, &Limits::default()).unwrap();
    assert_eq!(sys.shells[0].link_omega2, 0.0);
    assert_eq!(sys.shells[0].with_links(1.5e-3), 1.5e-3);
}

/// The totals of the nodal loads of a system: the forces and the moments about the nodes.
fn load_totals(sys: &System) -> ([f64; 3], [f64; 3]) {
    let (mut force, mut moment) = ([0.0; 3], [0.0; 3]);
    for node in 0..sys.labels.len() {
        let t = sys.trans_offset(node);
        let r = sys.rot_offset(node).unwrap();
        for k in 0..3 {
            force[k] += sys.external[t + k];
            moment[k] += sys.external[r + k];
        }
    }
    (force, moment)
}

/// A body force, gravity and a centrifugal acceleration act on the mid-surface of a shell whose section is off its nodes
/// (the eccentricity `e` along its normal): the loads carry the moment of `e n` about the nodes, and a spin is evaluated
/// at the mid-surface. A section on the nodes carries no moment.
#[test]
fn body_loads_on_an_offset_shell_have_a_moment_about_its_nodes() {
    let loaded = |offset: f64, load: Load| {
        let mut m = one_quad(offset, ExplicitDynamic::new(1.0e-4));
        m.add_load("body", load).unwrap();
        m.set_load_active("Dynamic", "body", true).unwrap();
        let resolved = m.resolve().unwrap();
        let step = m.step("Dynamic").unwrap();
        let Procedure::ExplicitDynamic(settings) = &step.procedure else { unreachable!() };
        let sys = System::new(&m, &resolved, step, settings, &Limits::default()).unwrap();
        load_totals(&sys)
    };
    let close = |got: f64, want: f64| (got - want).abs() <= 1.0e-12 + 1.0e-9 * want.abs();
    // The normal is +Z and the offset 0.25 of the thickness 0.1 puts the mid-surface at e = -0.025.
    let e = -0.025;

    // A body force per volume 10 along X: F = 10 t A = 1; the moment about Y is e F.
    let (force, moment) = loaded(0.25, Load::BodyForce { set: "all".into(), vector: [10.0, 0.0, 0.0] });
    assert!(close(force[0], 1.0) && close(moment[1], e * 1.0), "{force:?} {moment:?}");
    assert!(close(moment[0], 0.0) && close(moment[2], 0.0), "{moment:?}");
    let (_, moment) = loaded(0.0, Load::BodyForce { set: "all".into(), vector: [10.0, 0.0, 0.0] });
    assert_eq!(moment, [0.0; 3], "a section on the nodes has no moment");

    // Gravity along X with the density 1: F = 0.3, M_y = e F; along the normal it has no moment.
    let (force, moment) = loaded(0.25, Load::Gravity { acceleration: [3.0, 0.0, 0.0], set: None });
    assert!(close(force[0], 0.3) && close(moment[1], e * 0.3), "{force:?} {moment:?}");
    let (_, moment) = loaded(0.25, Load::Gravity { acceleration: [0.0, 0.0, -9.81], set: None });
    assert!(moment.iter().all(|m| m.abs() < 1.0e-12), "{moment:?}");

    // A spin of 2 about the X axis: the mid-surface is e off the axis plane, so the Z resultant is rho t A w^2 e = -0.01,
    // and the moment about X is -e times the Y resultant 0.2.
    let spin = |offset: f64| loaded(offset, Load::Centrifugal { angular_velocity: 2.0, point: [0.0, 0.0, 0.0], axis: [1.0, 0.0, 0.0], set: None });
    let (force, moment) = spin(0.25);
    assert!(close(force[1], 0.2) && close(force[2], 0.1 * 4.0 * e) && close(moment[0], -e * 0.2), "{force:?} {moment:?}");
    let (force, moment) = spin(0.0);
    assert!(close(force[1], 0.2) && force[2].abs() < 1.0e-12 && moment.iter().all(|m| m.abs() < 1.0e-12), "{force:?} {moment:?}");
}

const YIELD: f64 = 200.0;

/// A plate of thickness 0.1 in the x–y plane whose material yields at [`YIELD`] and hardens
/// with `modulus`.
fn plastic_plate(
    cells: [usize; 2],
    size: [f64; 2],
    kind: ElementKind,
    points: u32,
    modulus: f64,
    erosion: Option<f64>,
    step: ExplicitDynamic,
) -> Model {
    let mut m = build_plate(cells[0], cells[1], size[0], size[1], kind);
    m.add_material(
        "Mat",
        Material {
            elastic: Some(Elastic::Isotropic { young: YOUNG, poisson: POISSON }),
            density: Some(DENSITY),
            plastic: Some(Plastic::Bilinear { yield_stress: YIELD, hardening_modulus: modulus, hardening: Hardening::Isotropic }),
            erosion: erosion.map(|plastic_strain| Erosion { plastic_strain }),
            ..Material::default()
        },
    )
    .unwrap();
    m.add_section(
        "sec",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Shell { thickness: 0.1, offset: 0.0, points },
            formulation: shell_formulation(kind),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
    m
}

fn system_of(m: &Model) -> System {
    let resolved = m.resolve().unwrap();
    let step = m.step("Dynamic").unwrap();
    let Procedure::ExplicitDynamic(settings) = &step.procedure else { panic!("an explicit step") };
    System::new(m, &resolved, step, settings, &Limits::default()).unwrap()
}

/// A plate stretched by 25 % in both directions while it turns by 90 degrees about a skew axis.
/// With logarithmic strain ln λ = σ (1 − ν)/E + ε_p/2, σ = σ_y + H ε_p and the strain through
/// the thickness −2 ν σ/E − ε_p: closed forms of the stress, the thickness and N = σ t.
#[test]
fn a_plastic_shell_stretches_thins_and_turns() {
    for kind in [ElementKind::Quad4, ElementKind::Tri3] {
        let modulus = 1000.0;
        let mut step = ExplicitDynamic::new(1.0);
        step.nonlinear_geometry = true;
        let sys = system_of(&plastic_plate([1, 1], [1.0, 1.0], kind, 3, modulus, None, step));
        let (mut state, mut ws) = (State::new(&sys), Workspace::new(&sys));
        let bulk = BulkViscosity { linear: 0.0, quadratic: 0.0 };
        let v = vec![0.0; sys.dofs()];
        let mut u = vec![0.0; sys.dofs()];
        let axis = [2.0 / 3.0, -1.0 / 3.0, 2.0 / 3.0];
        let steps = 400;
        for k in 1..=steps {
            let part = k as f64 / steps as f64;
            let turn = exp_so3(axis.map(|c| c * part * std::f64::consts::FRAC_PI_2));
            let before = u.clone();
            for (i, x) in sys.xyz.iter().enumerate() {
                let now = apply(&turn, &x.map(|c| c * (1.0 + 0.25 * part)));
                let (off, roff) = (sys.trans_offset(i), sys.rot_offset(i).unwrap());
                for d in 0..3 {
                    u[off + d] = now[d] - x[d];
                    u[roff + d] = axis[d] * part * std::f64::consts::FRAC_PI_2;
                }
            }
            let du: Vec<f64> = u.iter().zip(&before).map(|(a, b)| a - b).collect();
            update_rotational_triads(&sys, &du, &mut state).unwrap();
            internal_forces(&sys, &Motion { u: &u, du: &du, v: &v, dt: 0.01, time: part, bulk: &bulk }, &mut state, &mut ws).unwrap();
        }
        let stretch = 1.25f64.ln();
        let sigma = (YIELD + 2.0 * modulus * stretch) / (1.0 + 2.0 * modulus * (1.0 - POISSON) / YOUNG);
        let plastic = (sigma - YIELD) / modulus;
        let thickness = (-2.0 * POISSON * sigma / YOUNG - plastic).exp();
        for ((shell, history), element) in state.shells.iter().zip(&state.shell_histories).zip(&state.elements) {
            let history = history.as_ref().unwrap();
            let n = shell.forces[0];
            eprintln!("{kind:?}: N = {:?}, σ t = {}, thickness {} against {thickness}", &n[..3], sigma * 0.1 * thickness, history.section.stretch);
            assert!((history.section.stretch / thickness - 1.0).abs() < 1e-5);
            assert!((n[0] / (sigma * 0.1 * thickness) - 1.0).abs() < 1e-5 && (n[1] / n[0] - 1.0).abs() < 1e-5);
            assert!(n[2..].iter().all(|x| x.abs() < 1e-5 * n[0]), "{n:?}");
            assert!((element.point.plastic_strain / plastic - 1.0).abs() < 1e-5);
            // Plastic flow keeps the volume (to the elastic strain): the work of the bilinear curve.
            let volume = 0.1 / state.elements.len() as f64;
            let work = (YIELD + 0.5 * modulus * plastic) * plastic * volume;
            assert!((element.plastic_work / work - 1.0).abs() < 0.01, "{} against {work}", element.plastic_work);
        }
    }
}

/// A plate bent to the same curvature κ in both directions: elastic–perfectly plastic layers
/// yield from the surfaces inwards, M/M_e = 3/2 − ½ (κ_e/κ)² with M_e = σ_y t²/6 and
/// κ_e = 2 σ_y (1 − ν)/(E t), and unload elastically. Fifteen stations integrate the section
/// within 0.7 % at any curvature.
#[test]
fn a_plastic_shell_bends_to_its_moment_curvature_curve() {
    for kind in [ElementKind::Quad4, ElementKind::Tri3] {
        let mut step = ExplicitDynamic::new(1.0);
        step.nonlinear_geometry = false;
        let sys = system_of(&plastic_plate([2, 2], [2.0, 2.0], kind, 15, 0.0, None, step));
        let (mut state, mut ws) = (State::new(&sys), Workspace::new(&sys));
        let bulk = BulkViscosity { linear: 0.0, quadratic: 0.0 };
        let v = vec![0.0; sys.dofs()];
        let mut u = vec![0.0; sys.dofs()];
        let first = 2.0 * YIELD * (1.0 - POISSON) / (YOUNG * 0.1);
        let elastic_limit = YIELD * 0.1 * 0.1 / 6.0;
        let mut bend = |ratio: f64| {
            let curvature = ratio * first;
            let before = u.clone();
            for (i, x) in sys.xyz.iter().enumerate() {
                let (off, roff) = (sys.trans_offset(i), sys.rot_offset(i).unwrap());
                u[off + 2] = -0.5 * curvature * (x[0] * x[0] + x[1] * x[1]);
                u[roff] = -curvature * x[1];
                u[roff + 1] = curvature * x[0];
            }
            let du: Vec<f64> = u.iter().zip(&before).map(|(a, b)| a - b).collect();
            internal_forces(&sys, &Motion { u: &u, du: &du, v: &v, dt: 0.01, time: 0.0, bulk: &bulk }, &mut state, &mut ws).unwrap();
            for s in &state.shells {
                let f = s.forces[0];
                assert!((f[3] - f[4]).abs() < 1e-6 * f[3] && f[5].abs() < 1e-6 * f[3], "{f:?}");
                assert!(f[..3].iter().chain(&f[6..]).all(|x| x.abs() < 1e-6 * YIELD * 0.1), "{f:?}");
            }
            state.shells[0].forces[0][3] / elastic_limit
        };
        let mut last = 0.0;
        for k in 1..=250 {
            let ratio = f64::from(k) / 50.0;
            last = bend(ratio);
            let exact = if ratio <= 1.0 { ratio } else { 1.5 - 0.5 / (ratio * ratio) };
            assert!((last / exact - 1.0).abs() < 0.008, "{kind:?}, κ/κ_e = {ratio}: {last} against {exact}");
        }
        for k in 1..=10 {
            let down = f64::from(k) / 10.0;
            let m = bend(5.0 - down);
            assert!((m - (last - down)).abs() < 1e-6, "{kind:?} unloading: {m} against {}", last - down);
        }
    }
}

/// A yield stress that falls faster than E/4(1 − ν), here 71 429, has no stable increment; a slower fall runs.
#[test]
fn a_plastic_shell_refuses_a_steep_fall_of_its_yield_stress() {
    let falls = |by: f64| {
        let mut m = plastic_plate([1, 1], [1.0, 1.0], ElementKind::Quad4, 5, 2000.0, None, ExplicitDynamic::new(0.1));
        let mut material = m.materials()["Mat"].clone();
        let points = vec![HardeningPoint { strain: 0.0, stress: YIELD }, HardeningPoint { strain: 0.001, stress: YIELD - 0.001 * by }];
        material.plastic = Some(Plastic::Table { points });
        m.replace_material("Mat", material).unwrap();
        m
    };
    let e = solve_explicit(&falls(72_000.0), Some("Dynamic"), &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("falls faster than E/4(1 − ν)"), "{e}");
    system_of(&falls(71_000.0));
}

/// The shell work is dispatched in chunks of 128 elements: a plate of more than one chunk (144
/// plastic shells) must give the same result on one thread and on four, as the strip above does.
#[test]
fn plastic_shells_are_deterministic_across_chunks() {
    let mut step = ExplicitDynamic::new(0.1);
    step.nonlinear_geometry = true;
    step.output_interval = Some(0.02);
    let mut m = plastic_plate([16, 9], [2.0, 0.5], ElementKind::Quad4, 5, 2000.0, None, step);
    add_disp_bc(&mut m, "Dynamic", "hold", "x0", [Some(0.0); 6]);
    add_disp_bc(&mut m, "Dynamic", "pull", "x1", [Some(0.3), Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0)]);
    let one = fieldcraft_parallel::with_threads(1, || solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap());
    let four = fieldcraft_parallel::with_threads(4, || solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap());
    // (Not whole results: the temperature of a material without one is NaN.)
    let (last, same) = (one.frames.last().unwrap(), four.frames.last().unwrap());
    assert!(one.energy == four.energy && one.eroded == four.eroded, "the result depends on the threads");
    assert!(last.displacement == same.displacement && last.stress == same.stress && last.plastic_strain == same.plastic_strain);
}

/// A plastic shell turns its stress with the spin, so it refuses the Green–Naghdi rate rather than run with the other
/// one. Without large deformation nothing turns, whatever the rate.
#[test]
fn a_plastic_shell_refuses_the_green_naghdi_rate() {
    let mut step = ExplicitDynamic::new(0.1);
    step.stress_rate = fieldcraft_model::StressRate::GreenNaghdi;
    let refused = plastic_plate([1, 1], [1.0, 1.0], ElementKind::Quad4, 5, 2000.0, None, step.clone());
    let e = solve_explicit(&refused, Some("Dynamic"), &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("Green–Naghdi stress rate on plastic shells"), "{e}");
    step.nonlinear_geometry = false;
    system_of(&plastic_plate([1, 1], [1.0, 1.0], ElementKind::Quad4, 5, 2000.0, None, step));
}

/// A strip pulled past its erosion strain: elements leave once every station has failed, the
/// energy account closes and the threads do not matter.
#[test]
fn a_plastic_strip_tears() {
    let mut step = ExplicitDynamic::new(0.1);
    step.nonlinear_geometry = true;
    step.output_interval = Some(0.02);
    let mut m = plastic_plate([8, 2], [2.0, 0.5], ElementKind::Quad4, 5, 2000.0, Some(0.15), step);
    add_disp_bc(&mut m, "Dynamic", "hold", "x0", [Some(0.0); 6]);
    add_disp_bc(&mut m, "Dynamic", "pull", "x1", [Some(0.6), Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0)]);
    let one = fieldcraft_parallel::with_threads(1, || solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap());
    let four = fieldcraft_parallel::with_threads(4, || solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap());
    let last = one.frames.last().unwrap();
    // (Not whole results: the temperature of a material without one is NaN.)
    let same = four.frames.last().unwrap();
    assert!(one.energy == four.energy && one.eroded == four.eroded, "the result depends on the threads");
    assert!(last.displacement == same.displacement && last.stress == same.stress && last.plastic_strain == same.plastic_strain);
    eprintln!(
        "torn strip: {} of 16 elements eroded, plastic work {:.3}, balance {:.2e}",
        one.eroded.len(),
        one.energy.plastic,
        one.energy.relative_error(0.0)
    );
    assert!(one.completed && !one.eroded.is_empty());
    assert!(one.eroded.iter().all(|e| e.failure == fieldcraft_explicit::elements::Failure::PlasticStrain && e.internal_energy > 0.0));
    assert_eq!(last.failed.iter().filter(|x| **x).count(), one.eroded.len());
    for ((failed, shell), strain) in last.failed.iter().zip(&last.shells).zip(&last.plastic_strain) {
        if *failed {
            assert!(*strain >= 0.15, "{strain}");
            assert!(shell.stress.forces.iter().flatten().all(|f| *f == 0.0));
        }
    }
    assert!(one.energy.plastic > 0.0 && one.energy.relative_error(0.0) < 0.02, "{:?}", one.energy);
}

/// A plate stretched to its erosion strain while its nodes' rotations put it in transverse shear, or turn against its plane: the
/// energy it is reported with is larger by the work of that strain γ = r t/T on the area A (1 + s t/T),
/// K A (r/T)² (t²/2 + s t³/(3 T)).
#[test]
fn a_torn_shells_energy_counts_its_shear_and_drilling() {
    use fieldcraft_fem::shell::{DRILLING, SHEAR_CORRECTION};
    let (end, stretch) = (0.1, 0.1);
    for kind in [ElementKind::Quad4, ElementKind::Tri3] {
        let torn = |tilt: f64, turn: f64| {
            let mut step = ExplicitDynamic::new(end);
            step.nonlinear_geometry = true;
            step.dt_scale = 0.05;
            let mut m = plastic_plate([1, 1], [1.0, 1.0], kind, 5, 2000.0, Some(0.05), step);
            for (name, set, pull) in [("hold", "x0", 0.0), ("pull", "x1", stretch)] {
                add_disp_bc(&mut m, "Dynamic", name, set, [Some(pull), Some(0.0), Some(0.0), Some(0.0), Some(tilt), Some(turn)]);
            }
            let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
            let count = if kind == ElementKind::Quad4 { 1 } else { 2 };
            assert!(r.completed && r.eroded.len() == count, "{kind:?}: {:?}", r.eroded);
            (r.eroded[0].time, r.energy.eroded)
        };
        let (time, plain) = torn(0.0, 0.0);
        let stiffness = YOUNG / (2.0 * (1.0 + POISSON)) * 0.1;
        for (tilt, turn, factor) in [(0.2, 0.0, SHEAR_CORRECTION), (0.0, 0.6, DRILLING)] {
            let (when, energy) = torn(tilt, turn);
            let rate = (tilt + turn) / end;
            let want = factor * stiffness * rate * rate * (0.5 * time * time + stretch / end * time.powi(3) / 3.0);
            eprintln!("{kind:?}: torn at {when:.4}, energy {plain:.4} and {:.4} more against {want:.4}", energy - plain);
            assert_eq!(when, time, "{kind:?}");
            assert!(((energy - plain) / want - 1.0).abs() < 0.01, "{kind:?}: {} against {want}", energy - plain);
        }
    }
}
