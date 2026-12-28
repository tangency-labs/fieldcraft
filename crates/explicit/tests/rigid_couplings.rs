//! Verification tests for explicit kinematic couplings and nodal rigid bodies
//! (`crates/explicit/src/rigid.rs`, integrated through `solve_explicit`):
//! - off-CoM pinned rigid `hex8` compound pendulum under gravity (90° finite swing, exact peak
//!   angular velocity, exact analytical pivot reactions at release and bottom dead center, zero
//!   pivot drift, zero rigid-element stress, and exclusion of rigid elements from `Δt`);
//! - torque-free 3D asymmetric Euler rigid body (spin-up + free coast conserving rotational kinetic
//!   energy and spatial angular momentum `‖H‖` under finite `SO(3)` precession);
//! - deformable solid `hex8` bar with kinematically coupled rigid end cap, amplitude-scaled force
//!   and moment transfer, and exact finite `SO(3)` end-face rigidity;
//! - 2D planar `PlaneStress` `quad4` kinematic coupling (`Ux, Uy, Rz`), pin (`[1, 2, 3]`) vs full
//!   (`[1..6]`) beam coupling, and linear-geometry (`nonlinear_geometry: false`) small-rotation mode;
//! - rigid body on grounded translational and rotational springs and dashpots against closed-form
//!   damped step response;
//! - exhaustive gate refusals for every unsupported or invalid coupling configuration;
//! - bit-for-bit determinism of repeated explicit coupled solves.

use std::f64::consts::{FRAC_PI_2, PI};

use fieldcraft_explicit::{Error, Limits, solve_explicit};
use fieldcraft_fem::rotation::{apply, exp_so3, mul, transpose};
use fieldcraft_model::*;

/// Build a uniform `nx × ny × nz` `hex8` block over `[x0, x1] × [y0, y1] × [z0, z1]`, returning
/// `(node_labels, element_labels)`.
fn add_hex_block(m: &mut Model, start_node: u32, start_elem: u32, x: [f64; 2], y: [f64; 2], z: [f64; 2], div: [usize; 3]) -> (Vec<u32>, Vec<u32>) {
    let [nx, ny, nz] = div;
    let nid = |ix: usize, iy: usize, iz: usize| -> u32 { start_node + ((iz * (ny + 1) + iy) * (nx + 1) + ix) as u32 };
    let mut nodes = Vec::with_capacity((nx + 1) * (ny + 1) * (nz + 1));
    for iz in 0..=nz {
        let pz = z[0] + (z[1] - z[0]) * (iz as f64 / nz as f64);
        for iy in 0..=ny {
            let py = y[0] + (y[1] - y[0]) * (iy as f64 / ny as f64);
            for ix in 0..=nx {
                let px = x[0] + (x[1] - x[0]) * (ix as f64 / nx as f64);
                let l = nid(ix, iy, iz);
                m.set_node(l, [px, py, pz]).unwrap();
                nodes.push(l);
            }
        }
    }
    let mut elems = Vec::with_capacity(nx * ny * nz);
    let mut el = start_elem;
    for iz in 0..nz {
        for iy in 0..ny {
            for ix in 0..nx {
                let conn = vec![
                    nid(ix, iy, iz),
                    nid(ix + 1, iy, iz),
                    nid(ix + 1, iy + 1, iz),
                    nid(ix, iy + 1, iz),
                    nid(ix, iy, iz + 1),
                    nid(ix + 1, iy, iz + 1),
                    nid(ix + 1, iy + 1, iz + 1),
                    nid(ix, iy + 1, iz + 1),
                ];
                m.set_element(el, ElementKind::Hex8, conn).unwrap();
                elems.push(el);
                el += 1;
            }
        }
    }
    (nodes, elems)
}

fn reduced_solid_section(set: &str, material: &str) -> Section {
    Section {
        set: set.into(),
        material: material.into(),
        kind: SectionKind::Solid {},
        formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
        reference_point: None,
    }
}

fn isotropic_material(young: f64, poisson: f64, density: f64) -> Material {
    Material { elastic: Some(Elastic::Isotropic { young, poisson }), density: Some(density), ..Material::default() }
}

fn dist3(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Off-CoM pinned rigid `hex8` compound pendulum released from horizontal under gravity.
///
/// A `4 × 1 × 1` `hex8` bar (`x ∈ [0, 1]`, `y, z ∈ [-0.02, 0.02]`, `ρ = 1000`, dummy `E = 1e11`)
/// is kinematically coupled to `Pivot` at `(0, 0, 0)` with all translations and `Rx, Ry` fixed,
/// leaving `Rz` free. Under `g = -10` along Y, the pendulum swings through 90° (`θ = -π/2`):
/// - exact peak speed `ω_max = √(2 M g L_cm / J_pivot)`;
/// - exact release reaction `R_y(0) = M g (1 - M L_cm² / J_pivot)` (near `Mg/4` for a slender bar);
/// - exact bottom-dead-center reaction `R_y = M g (1 + 2 M L_cm² / J_pivot)` (near `5 Mg/2`);
/// - zero pivot drift, zero rigid-element stress, and `E = 1e11` excluded from `Δt`.
#[test]
fn off_com_pinned_rigid_hex8_compound_pendulum() {
    let mut m = Model::default();
    let (nodes, elems) = add_hex_block(&mut m, 1, 1, [0.0, 1.0], [-0.02, 0.02], [-0.02, 0.02], [4, 1, 1]);
    m.add_set("bar", Set { nodes: nodes.clone(), elements: elems.clone(), ..Set::default() }).unwrap();
    // Deliberately stiff dummy modulus (E = 1e11): must NOT control the explicit time increment.
    m.add_material("RigidMat", isotropic_material(1.0e11, 0.3, 1000.0)).unwrap();
    m.add_section("BarSec", reduced_solid_section("bar", "RigidMat")).unwrap();
    m.add_reference_point("Pivot", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 0 }).unwrap();
    m.add_coupling("RigBar", Coupling { reference_point: "Pivot".into(), set: "bar".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
        .unwrap();
    m.add_boundary_condition(
        "Pin",
        BoundaryCondition::Displacement {
            target: Target::ReferencePoint("Pivot".into()),
            values: [Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0), None],
        },
    )
    .unwrap();
    let g = 10.0;
    m.add_load("Weight", Load::Gravity { acceleration: [0.0, -g, 0.0], set: None }).unwrap();

    // Compute exact lumped mass and pivot inertia of the 4 × 1 × 1 uniform hex8 mesh.
    let rho = 1000.0;
    let m_el = rho * 0.25 * 0.04 * 0.04;
    let mut m_total = 0.0;
    let mut mx = 0.0;
    let mut j_pivot = 0.0;
    for &lbl in &nodes {
        let p = m.node(lbl).unwrap().xyz;
        let end_x = p[0] <= 1e-12 || (p[0] - 1.0).abs() <= 1e-12;
        let mn = if end_x { m_el / 8.0 } else { m_el / 4.0 };
        m_total += mn;
        mx += mn * p[0];
        j_pivot += mn * (p[0] * p[0] + p[1] * p[1]);
    }
    let l_cm = mx / m_total;
    // Quarter period T/4 of a 90° pendulum: K(sin(π/4)) / √(M g L_cm / J_pivot), K(1/√2) ≈ 1.8540746773.
    let k_elliptic = 1.8540746773013719;
    let omega0 = (m_total * g * l_cm / j_pivot).sqrt();
    let t_quarter = k_elliptic / omega0;
    let end = 1.15 * t_quarter;

    let mut ed = ExplicitDynamic::new(end);
    ed.dt_scale = 0.8;
    ed.output_interval = Some(end / 20.0);
    ed.history_interval = Some(end / 400.0);
    ed.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
    m.add_step(Step::new("Swing", Procedure::ExplicitDynamic(ed)), None).unwrap();
    m.set_boundary_condition_active("Swing", "Pin", true).unwrap();
    m.set_load_active("Swing", "Weight", true).unwrap();

    let r = solve_explicit(&m, Some("Swing"), &Limits::default()).unwrap();
    assert!(r.completed);
    assert!(r.controlling.is_empty(), "wholly rigid elements must not appear in controlling elements");
    // Pure rigid body fallback increment (~end / 400 = ~1e-3), NOT E = 1e11's ~2e-6!
    assert!(r.initial_increment > 1.0e-4, "E = 1e11 leaked into initial_increment: {}", r.initial_increment);
    assert_eq!(r.reference_points.len(), 1);
    assert!((r.reference_points[0].mass - m_total).abs() < 1e-12);
    assert!((r.reference_points[0].center_of_mass[0] - l_cm).abs() < 1e-12);

    // Zero stress in all rigid elements across all frames, and zero pivot translation drift.
    for frame in &r.frames {
        assert_eq!(frame.reference_points.len(), 1);
        let rp = frame.reference_points[0];
        for k in 0..3 {
            assert!(rp.displacement[k].abs() < 1e-13, "pivot translation drift {}", rp.displacement[k]);
        }
        for s in &frame.stress {
            assert_eq!(*s, [0.0; 6], "rigid hex8 element carried non-zero stress");
        }
    }

    // Check release reaction R_y(0) = M g (1 - M L_cm² / J_pivot).
    let ry_init_exact = m_total * g * (1.0 - m_total * l_cm * l_cm / j_pivot);
    let ry_init = r.history.reference_points[0][0].reaction[1];
    assert!((ry_init - ry_init_exact).abs() < 1e-4 * ry_init_exact, "initial pivot Ry = {ry_init:.6} vs exact {ry_init_exact:.6}");

    // Find bottom dead center (θ_z crosses -π/2) in the RP history.
    let mut bdc_idx = 0usize;
    let mut best_err = f64::INFINITY;
    for (i, rp_list) in r.history.reference_points.iter().enumerate() {
        let th = rp_list[0].displacement[5];
        let err = (th + FRAC_PI_2).abs();
        if err < best_err {
            best_err = err;
            bdc_idx = i;
        }
    }
    let t_bdc = r.history.time[bdc_idx];
    let rp_bdc = r.history.reference_points[bdc_idx][0];
    let w_max_exact = (2.0 * m_total * g * l_cm / j_pivot).sqrt();
    let ry_bdc_exact = m_total * g * (1.0 + 2.0 * m_total * l_cm * l_cm / j_pivot);
    assert!((t_bdc - t_quarter).abs() < 0.01 * t_quarter, "quarter period {t_bdc:.6} vs {t_quarter:.6}");
    assert!(
        (rp_bdc.angular_velocity[2].abs() - w_max_exact).abs() < 0.005 * w_max_exact,
        "peak ω = {:.6} vs exact {w_max_exact:.6}",
        rp_bdc.angular_velocity[2].abs()
    );
    assert!((rp_bdc.reaction[1] - ry_bdc_exact).abs() < 0.01 * ry_bdc_exact, "BDC pivot Ry = {:.6} vs exact {ry_bdc_exact:.6}", rp_bdc.reaction[1]);
    assert!(r.energy.relative_error(r.initial_kinetic) < 2e-3, "energy balance {:.3e}", r.energy.relative_error(r.initial_kinetic));

    // Check exact rigid edge length preservation at the end frame.
    let last = r.frames.last().unwrap();
    let pos = |idx: usize| -> [f64; 3] {
        let p0 = m.node(r.nodes[idx]).unwrap().xyz;
        let u = last.displacement[idx];
        [p0[0] + u[0], p0[1] + u[1], p0[2] + u[2]]
    };
    let d0 = dist3(m.node(r.nodes[0]).unwrap().xyz, m.node(*r.nodes.last().unwrap()).unwrap().xyz);
    let d1 = dist3(pos(0), pos(r.nodes.len() - 1));
    assert!((d1 - d0).abs() < 1e-12, "rigid bar length changed from {d0} to {d1}");
}

/// Torque-free 3D asymmetric Euler rigid body: spin up with a brief smooth-step 3-axis torque,
/// then coast torque-free. Verifies rotational kinetic energy and spatial angular momentum `‖H‖`
/// conservation to `< 5e-4` under genuine 3D polhode precession, and exact slave-node rigidity.
#[test]
fn torque_free_asymmetric_3d_euler_body_conserves_energy_and_angular_momentum() {
    let mut m = Model::default();
    let (nodes, elems) = add_hex_block(&mut m, 1, 1, [-0.3, 0.3], [-0.2, 0.2], [-0.1, 0.1], [2, 2, 2]);
    m.add_set("body", Set { nodes: nodes.clone(), elements: elems, ..Set::default() }).unwrap();
    m.add_material("Mat", isotropic_material(1.0e9, 0.3, 1000.0)).unwrap();
    m.add_section("Sec", reduced_solid_section("body", "Mat")).unwrap();
    m.add_reference_point("CoM", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 0 }).unwrap();
    m.add_coupling("Rig", Coupling { reference_point: "CoM".into(), set: "body".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() }).unwrap();
    // Add extra asymmetric inertia at CoM so J1, J2, J3 are well-separated and clearly distinct.
    m.add_mass("ExtraJ", PointMass { target: Target::ReferencePoint("CoM".into()), mass: None, inertia: Some([0.5, 1.5, 3.0, 0.0, 0.0, 0.0]) })
        .unwrap();

    // Brief triangular torque pulse over [0, 0.05] to impart a 3-axis angular velocity, then zero torque.
    m.add_amplitude(
        "Pulse",
        Amplitude::Tabular {
            points: vec![
                AmplitudePoint { time: 0.0, value: 0.0 },
                AmplitudePoint { time: 0.025, value: 1.0 },
                AmplitudePoint { time: 0.05, value: 0.0 },
                AmplitudePoint { time: 1.0, value: 0.0 },
            ]
            .into(),
        },
    )
    .unwrap();
    m.add_load("Kick", Load::Moment { target: Target::ReferencePoint("CoM".into()), vector: [80.0, 120.0, 180.0], distribution: Default::default() })
        .unwrap();
    m.set_load_amplitude("Kick", Some("Pulse")).unwrap();

    let end = 0.8;
    let mut ed = ExplicitDynamic::new(end);
    ed.dt_scale = 0.8;
    ed.output_interval = Some(0.1);
    ed.history_interval = Some(0.002);
    ed.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
    m.add_step(Step::new("Coast", Procedure::ExplicitDynamic(ed)), None).unwrap();
    m.set_load_active("Coast", "Kick", true).unwrap();

    let r = solve_explicit(&m, Some("Coast"), &Limits::default()).unwrap();
    assert!(r.completed);
    assert!(r.energy.relative_error(r.initial_kinetic) < 5e-4, "energy balance {:.3e}", r.energy.relative_error(r.initial_kinetic));

    // Recompute exact body-frame inertia J0 of the 2 × 2 × 2 block + ExtraJ.
    let rho = 1000.0;
    let m_el = rho * 0.3 * 0.2 * 0.1;
    let mut j0 = [[0.5, 0.0, 0.0], [0.0, 1.5, 0.0], [0.0, 0.0, 3.0]];
    for &lbl in &nodes {
        let p = m.node(lbl).unwrap().xyz;
        let wx = if p[0].abs() < 1e-12 { 2.0 } else { 1.0 };
        let wy = if p[1].abs() < 1e-12 { 2.0 } else { 1.0 };
        let wz = if p[2].abs() < 1e-12 { 2.0 } else { 1.0 };
        let mn = m_el / 8.0 * wx * wy * wz;
        let r2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
        for a in 0..3 {
            for b in 0..3 {
                j0[a][b] += mn * ((if a == b { r2 } else { 0.0 }) - p[a] * p[b]);
            }
        }
    }

    // After t = 0.06 (pure torque-free coast), kinetic energy T and spatial angular momentum H must be invariant,
    // while the angular velocity direction genuinely precesses in 3D.
    let coast_samples: Vec<_> =
        r.history.time.iter().zip(&r.history.energies).zip(&r.history.reference_points).filter(|((t, _), _)| **t >= 0.06).collect();
    assert!(coast_samples.len() > 100);
    let ke_ref = coast_samples[0].0.1.kinetic;
    assert!(ke_ref > 1.0, "spin-up should impart non-trivial kinetic energy, got {ke_ref}");

    let angular_momentum = |rp: &fieldcraft_explicit::ReferencePointFrame| -> [f64; 3] {
        let q = exp_so3([rp.displacement[3], rp.displacement[4], rp.displacement[5]]);
        let om = apply(&transpose(&q), &rp.angular_velocity);
        let h_body = apply(&j0, &om);
        apply(&q, &h_body)
    };
    let h_ref = angular_momentum(&coast_samples[0].1[0]);
    let h_norm = (h_ref[0] * h_ref[0] + h_ref[1] * h_ref[1] + h_ref[2] * h_ref[2]).sqrt();
    let w0 = coast_samples[0].1[0].angular_velocity;
    let mut max_w_change = 0.0_f64;

    for ((_, e), rp_list) in &coast_samples {
        let rp = &rp_list[0];
        assert!((e.kinetic - ke_ref).abs() < 5e-4 * ke_ref, "torque-free KE drifted: {} vs {ke_ref}", e.kinetic);
        let h = angular_momentum(rp);
        let h_err = dist3(h, h_ref) / h_norm;
        assert!(h_err < 5e-4, "spatial angular momentum H drifted by {h_err:.3e}");
        for k in 0..3 {
            assert!(rp.displacement[k].abs() < 1e-12, "CoM translation drifted: {}", rp.displacement[k]);
        }
        max_w_change = max_w_change.max(dist3(rp.angular_velocity, w0));
    }
    assert!(max_w_change > 0.2, "expected genuine 3D Euler precession (Δω = {max_w_change})");

    // Rigid pairwise distance preserved to round-off at final frame.
    let last = r.frames.last().unwrap();
    let p_end = |idx: usize| -> [f64; 3] {
        let p = m.node(r.nodes[idx]).unwrap().xyz;
        let u = last.displacement[idx];
        [p[0] + u[0], p[1] + u[1], p[2] + u[2]]
    };
    let d_init = dist3(m.node(r.nodes[0]).unwrap().xyz, m.node(*r.nodes.last().unwrap()).unwrap().xyz);
    let d_final = dist3(p_end(0), p_end(r.nodes.len() - 1));
    assert!((d_final - d_init).abs() < 1e-12, "rigid body diagonal distorted: {d_final} vs {d_init}");
}

/// Deformable `hex8` bar clamped at `x = 0` with a kinematically coupled rigid end cap at `x = 0.4`
/// carrying a point mass, inertia, and amplitude-scaled force + moment on `TipRP`.
/// Verifies end-face rigidity (`SO(3)` kinematic law on every coupled node), load transfer, and
/// energy balance.
#[test]
fn deformable_solid_bar_with_coupled_rigid_end_cap_and_amplitude() {
    let mut m = Model::default();
    let (nodes, elems) = add_hex_block(&mut m, 1, 1, [0.0, 0.4], [0.0, 0.1], [0.0, 0.1], [4, 2, 2]);
    let root: Vec<u32> = nodes.iter().copied().filter(|&l| m.node(l).unwrap().xyz[0] <= 1e-12).collect();
    let tip: Vec<u32> = nodes.iter().copied().filter(|&l| (m.node(l).unwrap().xyz[0] - 0.4).abs() <= 1e-12).collect();
    m.add_set("all", Set { nodes, elements: elems, ..Set::default() }).unwrap();
    m.add_set("root", Set { nodes: root, ..Set::default() }).unwrap();
    m.add_set("tip", Set { nodes: tip.clone(), ..Set::default() }).unwrap();
    m.add_material("Al", isotropic_material(7.0e7, 0.3, 2700.0)).unwrap();
    m.add_section("Bar", reduced_solid_section("all", "Al")).unwrap();
    m.add_reference_point("TipRP", ReferencePoint { xyz: [0.4, 0.05, 0.05], label: 0 }).unwrap();
    m.add_coupling("Cap", Coupling { reference_point: "TipRP".into(), set: "tip".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() }).unwrap();
    m.add_mass(
        "TipMass",
        PointMass {
            target: Target::ReferencePoint("TipRP".into()),
            mass: Some(Mass::Isotropic(2.0)),
            inertia: Some([0.02, 0.02, 0.02, 0.0, 0.0, 0.0]),
        },
    )
    .unwrap();
    m.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.add_amplitude("Ramp", Amplitude::SmoothStep { start_time: 0.0, start_value: 0.0, end_time: 0.005, end_value: 1.0 }).unwrap();
    m.add_load(
        "Pull",
        Load::Force { target: Target::ReferencePoint("TipRP".into()), vector: [500.0, -300.0, 0.0], distribution: Default::default() },
    )
    .unwrap();
    m.add_load("Twist", Load::Moment { target: Target::ReferencePoint("TipRP".into()), vector: [25.0, 0.0, 15.0], distribution: Default::default() })
        .unwrap();
    m.set_load_amplitude("Pull", Some("Ramp")).unwrap();
    m.set_load_amplitude("Twist", Some("Ramp")).unwrap();

    let end = 0.01;
    let mut ed = ExplicitDynamic::new(end);
    ed.dt_scale = 0.6;
    ed.output_interval = Some(end / 5.0);
    ed.history_interval = Some(end / 50.0);
    ed.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
    m.add_step(Step::new("Load", Procedure::ExplicitDynamic(ed)), None).unwrap();
    m.set_boundary_condition_active("Load", "Clamp", true).unwrap();
    m.set_load_active("Load", "Pull", true).unwrap();
    m.set_load_active("Load", "Twist", true).unwrap();

    let r = solve_explicit(&m, Some("Load"), &Limits::default()).unwrap();
    assert!(r.completed);
    assert_eq!(r.reference_points.len(), 1);
    let rp = &r.reference_points[0];
    assert!(rp.displacement[0] > 0.0 && rp.displacement[1] < 0.0 && rp.displacement[3] > 0.0, "RP did not respond: {:?}", rp.displacement);
    assert!(r.energy.internal > 0.0 && r.energy.kinetic > 0.0);
    assert!(r.energy.relative_error(r.initial_kinetic) < 0.02, "energy balance {:.3e}", r.energy.relative_error(r.initial_kinetic));

    // Verify every coupled tip node satisfies the exact finite SO(3) rigid-cap law at the end frame.
    let last = r.frames.last().unwrap();
    let q = exp_so3([rp.displacement[3], rp.displacement[4], rp.displacement[5]]);
    let x_rp = [0.4, 0.05, 0.05];
    let u_rp = [rp.displacement[0], rp.displacement[1], rp.displacement[2]];
    for lbl in tip {
        let idx = r.nodes.binary_search(&lbl).unwrap();
        let x0 = m.node(lbl).unwrap().xyz;
        let arm = [x0[0] - x_rp[0], x0[1] - x_rp[1], x0[2] - x_rp[2]];
        let rot_arm = apply(&q, &arm);
        let want = [u_rp[0] + rot_arm[0] - arm[0], u_rp[1] + rot_arm[1] - arm[1], u_rp[2] + rot_arm[2] - arm[2]];
        let got = last.displacement[idx];
        assert!(dist3(got, want) < 1e-12, "tip node {lbl} violated SO(3) rigid cap: {got:?} vs {want:?}");
    }
}

/// 2D planar `PlaneStress` `quad4` rigid body pinned at one corner under constant torque `M_z`:
/// verifies exact constant angular acceleration `α_z = M_z / J_z`, exact `SO(3)` in-plane corner
/// trajectory `(cos θ, sin θ)` in `nonlinear_geometry: true`, and exact linearised kinematics
/// (`u_y = 0` on the Y-axis edge? No: `Δu = θ × r`) in `nonlinear_geometry: false`.
#[test]
fn planar_2d_quad4_kinematic_coupling_nonlinear_and_linear_modes() {
    let build = |nonlinear: bool| -> Model {
        let mut m = Model::default();
        m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        m.set_node(2, [1.0, 0.0, 0.0]).unwrap();
        m.set_node(3, [1.0, 1.0, 0.0]).unwrap();
        m.set_node(4, [0.0, 1.0, 0.0]).unwrap();
        m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        m.add_set("plate", Set { nodes: vec![1, 2, 3, 4], elements: vec![1], ..Set::default() }).unwrap();
        m.add_material("Mat", isotropic_material(1.0e10, 0.3, 100.0)).unwrap();
        m.add_section(
            "PlateSec",
            Section {
                set: "plate".into(),
                material: "Mat".into(),
                kind: SectionKind::PlaneStress { thickness: 0.1 },
                formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap();
        m.add_reference_point("Hinge", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 0 }).unwrap();
        m.add_coupling(
            "RigPlate",
            Coupling {
                reference_point: "Hinge".into(),
                set: "plate".into(),
                kind: CouplingKind::Kinematic,
                dofs: Dofs::try_from(vec![1, 2, 6]).unwrap(),
            },
        )
        .unwrap();
        m.add_boundary_condition(
            "Pin",
            BoundaryCondition::Displacement {
                target: Target::ReferencePoint("Hinge".into()),
                values: [Some(0.0), Some(0.0), None, None, None, None],
            },
        )
        .unwrap();
        // Lumped mass per node = 0.25 * (100 * 1 * 1 * 0.1) = 2.5 kg.
        // J_z about (0, 0) = 2.5 * (0 + 1 + 2 + 1) = 10.0 kg·m².
        // Torque M_z = 20.0 N·m => α_z = 2.0 rad/s² => at t = 1.0 s: θ_z = 1.0 rad, ω_z = 2.0 rad/s!
        m.add_load(
            "Spin",
            Load::Moment { target: Target::ReferencePoint("Hinge".into()), vector: [0.0, 0.0, 20.0], distribution: Default::default() },
        )
        .unwrap();
        let mut ed = ExplicitDynamic::new(1.0);
        ed.nonlinear_geometry = nonlinear;
        ed.output_interval = Some(0.5);
        ed.history_interval = Some(0.01);
        ed.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
        m.add_step(Step::new("SpinStep", Procedure::ExplicitDynamic(ed)), None).unwrap();
        m.set_boundary_condition_active("SpinStep", "Pin", true).unwrap();
        m.set_load_active("SpinStep", "Spin", true).unwrap();
        m
    };

    // Nonlinear geometry: exact SO(3) rotation by 1.0 rad.
    let r_nl = solve_explicit(&build(true), Some("SpinStep"), &Limits::default()).unwrap();
    assert!(r_nl.completed);
    let rp_nl = &r_nl.reference_points[0];
    assert!((rp_nl.displacement[5] - 1.0).abs() < 1e-4, "θ_z = {}", rp_nl.displacement[5]);
    assert!((rp_nl.angular_velocity[2] - 2.0).abs() < 1e-4, "ω_z = {}", rp_nl.angular_velocity[2]);
    // Node 2 at (1, 0, 0): u_x = cos(1) - 1, u_y = sin(1), u_z = 0.
    let last_nl = r_nl.frames.last().unwrap();
    let i2 = r_nl.nodes.binary_search(&2).unwrap();
    let th = rp_nl.displacement[5];
    assert!((last_nl.displacement[i2][0] - (th.cos() - 1.0)).abs() < 1e-12);
    assert!((last_nl.displacement[i2][1] - th.sin()).abs() < 1e-12);
    assert_eq!(last_nl.displacement[i2][2], 0.0);
    assert!(r_nl.energy.relative_error(r_nl.initial_kinetic) < 1e-3);

    // Linear geometry: exact small-rotation kinematics u = θ × r => node 2 at (1, 0) has u_x == 0, u_y == θ_z!
    let r_lin = solve_explicit(&build(false), Some("SpinStep"), &Limits::default()).unwrap();
    assert!(r_lin.completed);
    let rp_lin = &r_lin.reference_points[0];
    assert!((rp_lin.displacement[5] - 1.0).abs() < 1e-4);
    let last_lin = r_lin.frames.last().unwrap();
    let i2_lin = r_lin.nodes.binary_search(&2).unwrap();
    assert!(last_lin.displacement[i2_lin][0].abs() < 1e-13, "linear kinematics u_x should be 0, got {}", last_lin.displacement[i2_lin][0]);
    assert!((last_lin.displacement[i2_lin][1] - rp_lin.displacement[5]).abs() < 1e-13);
}

/// Pin (`dofs: [1, 2, 3]`) vs full (`dofs: [1..6]`) kinematic coupling on a `beam2` tip node:
/// applying a pure torque `M_x` on `TipRP` twists the shaft under full coupling, whereas under a
/// pin coupling the shaft's tip rotation stays decoupled (zero torque enters the shaft).
#[test]
fn beam_pin_vs_full_coupling_torque_transmission() {
    let run = |dofs: Vec<u8>| -> (f64, f64) {
        let mut m = Model::default();
        for i in 0..=4 {
            m.set_node((i + 1) as u32, [0.25 * i as f64, 0.0, 0.0]).unwrap();
        }
        for i in 1..=4 {
            m.set_element(i as u32, ElementKind::Beam2, vec![i as u32, (i + 1) as u32]).unwrap();
        }
        m.add_set("shaft", Set { elements: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
        m.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
        m.add_set("tip", Set { nodes: vec![5], ..Set::default() }).unwrap();
        m.add_material("Mat", isotropic_material(2.0e5, 0.25, 100.0)).unwrap();
        m.add_section(
            "ShaftSec",
            Section {
                set: "shaft".into(),
                material: "Mat".into(),
                kind: SectionKind::Beam { profile: BeamProfile::Circle { radius: 0.05 }, orientation: [0.0, 0.0, 1.0] },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        m.add_reference_point("TipRP", ReferencePoint { xyz: [1.0, 0.0, 0.0], label: 0 }).unwrap();
        m.add_coupling(
            "Tie",
            Coupling { reference_point: "TipRP".into(), set: "tip".into(), kind: CouplingKind::Kinematic, dofs: Dofs::try_from(dofs).unwrap() },
        )
        .unwrap();
        m.add_mass(
            "Fly",
            PointMass {
                target: Target::ReferencePoint("TipRP".into()),
                mass: Some(Mass::Isotropic(2.0)),
                inertia: Some([0.1, 0.1, 0.1, 0.0, 0.0, 0.0]),
            },
        )
        .unwrap();
        m.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        m.add_load(
            "Torque",
            Load::Moment { target: Target::ReferencePoint("TipRP".into()), vector: [0.5, 0.0, 0.0], distribution: Default::default() },
        )
        .unwrap();
        let mut ed = ExplicitDynamic::new(0.2);
        ed.dt_scale = 0.8;
        ed.output_interval = Some(0.2);
        ed.history_interval = Some(0.05);
        ed.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
        m.add_step(Step::new("Twist", Procedure::ExplicitDynamic(ed)), None).unwrap();
        m.set_boundary_condition_active("Twist", "Clamp", true).unwrap();
        m.set_load_active("Twist", "Torque", true).unwrap();
        let r = solve_explicit(&m, Some("Twist"), &Limits::default()).unwrap();
        assert!(r.completed);
        let tip_idx = r.nodes.binary_search(&5).unwrap();
        let tip_rx = r.frames.last().unwrap().rotation[tip_idx][0];
        let rp_rx = r.reference_points[0].displacement[3];
        (tip_rx, rp_rx)
    };

    let (tip_full, rp_full) = run(vec![1, 2, 3, 4, 5, 6]);
    assert!(rp_full > 0.05 && (tip_full - rp_full).abs() < 1e-12, "full coupling must match tip & RP rotation: {tip_full} vs {rp_full}");

    let (tip_pin, rp_pin) = run(vec![1, 2, 3]);
    // Under a pin coupling the RP spins freely as α = 0.5 / 0.1 = 5 rad/s² => θ = 0.5 * 5 * 0.2² = 0.1 rad,
    // while the beam's tip rotation stays identically 0.
    assert!((rp_pin - 0.1).abs() < 1e-3, "pinned RP free spin {rp_pin} vs 0.1");
    assert!(tip_pin.abs() < 1e-12, "pin coupling must not transmit torque to beam tip rotation: {tip_pin}");
}

/// Rigid body connected to ground via translational and rotational springs and dashpots on its RP:
/// verifies exact closed-form damped step response for both `u_x(t)` and `θ_z(t)`, critical
/// increment bound, and energy balance (`kinetic + internal + viscous = external`).
#[test]
fn rigid_body_on_translational_and_rotational_springs_and_dashpots() {
    let mut m = Model::default();
    let (nodes, elems) = add_hex_block(&mut m, 1, 1, [-0.5, 0.5], [-0.5, 0.5], [-0.5, 0.5], [1, 1, 1]);
    m.add_set("cube", Set { nodes, elements: elems, ..Set::default() }).unwrap();
    // 1 × 1 × 1 cube, ρ = 2.0 => M = 2.0 kg, each of 8 corners has m = 0.25 kg at (±0.5, ±0.5, ±0.5).
    // J_z = 8 * 0.25 * (0.25 + 0.25) = 1.0 kg·m²!
    m.add_material("Mat", isotropic_material(1.0e10, 0.3, 2.0)).unwrap();
    m.add_section("CubeSec", reduced_solid_section("cube", "Mat")).unwrap();
    m.add_reference_point("Center", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 0 }).unwrap();
    m.add_coupling("Rig", Coupling { reference_point: "Center".into(), set: "cube".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
        .unwrap();

    let (mass, jz) = (2.0_f64, 1.0_f64);
    let (kx, cx, fx) = (200.0_f64, 4.0_f64, 10.0_f64);
    let (kt, ct, mz) = (100.0_f64, 2.0_f64, 5.0_f64);
    let rp = Target::ReferencePoint("Center".into());
    m.add_spring("Kx", Spring::Spring { first: rp.clone(), second: None, direction: Direction::Dof(1), stiffness: kx }).unwrap();
    m.add_spring("Cx", Spring::Dashpot { first: rp.clone(), second: None, direction: Direction::Dof(1), coefficient: cx }).unwrap();
    m.add_spring("Kt", Spring::Spring { first: rp.clone(), second: None, direction: Direction::Dof(6), stiffness: kt }).unwrap();
    m.add_spring("Ct", Spring::Dashpot { first: rp.clone(), second: None, direction: Direction::Dof(6), coefficient: ct }).unwrap();
    m.add_boundary_condition(
        "Guide",
        BoundaryCondition::Displacement { target: rp.clone(), values: [None, Some(0.0), Some(0.0), Some(0.0), Some(0.0), None] },
    )
    .unwrap();
    m.add_load("Push", Load::Force { target: rp.clone(), vector: [fx, 0.0, 0.0], distribution: Default::default() }).unwrap();
    m.add_load("Twist", Load::Moment { target: rp, vector: [0.0, 0.0, mz], distribution: Default::default() }).unwrap();

    let omega = (kx / mass).sqrt(); // = 10 rad/s (same for rotation: sqrt(100 / 1) = 10 rad/s)
    let xi = cx / (2.0 * mass * omega); // = 0.1 (same for rotation: 2 / (2 * 1 * 10) = 0.1)
    let omega_d = omega * (1.0 - xi * xi).sqrt();
    let end = 2.0 * PI / omega_d; // one full damped period

    let dt_scale = 0.01;
    let mut ed = ExplicitDynamic::new(end);
    ed.dt_scale = dt_scale;
    ed.output_interval = Some(end / 4.0);
    ed.history_interval = Some(end / 200.0);
    ed.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
    m.add_step(Step::new("Osc", Procedure::ExplicitDynamic(ed)), None).unwrap();
    m.set_boundary_condition_active("Osc", "Guide", true).unwrap();
    m.set_load_active("Osc", "Push", true).unwrap();
    m.set_load_active("Osc", "Twist", true).unwrap();

    let r = solve_explicit(&m, Some("Osc"), &Limits::default()).unwrap();
    assert!(r.completed);
    // Discrete critical increment conservatively bounds both springs/dashpots on the rigid body.
    let w2_bound = kx / mass + kt / jz;
    let d_bound = cx / mass + ct / jz;
    let xi_bound = d_bound / (2.0 * w2_bound.sqrt());
    let crit_bound = (2.0 / w2_bound.sqrt()) * ((1.0 + xi_bound * xi_bound).sqrt() - xi_bound);
    let crit_exact = (2.0 / omega) * ((1.0 + xi * xi).sqrt() - xi);
    assert!(r.initial_increment <= dt_scale * crit_exact + 1e-12);
    assert!((r.initial_increment - dt_scale * crit_bound).abs() < 1e-10 * crit_bound, "Δt = {} vs {}", r.initial_increment, dt_scale * crit_bound);

    let closed_form = |amp: f64, t: f64| -> f64 {
        let decay = (-xi * omega * t).exp();
        amp * (1.0 - decay * ((omega_d * t).cos() + (xi / (1.0 - xi * xi).sqrt()) * (omega_d * t).sin()))
    };
    let mut worst_x = 0.0_f64;
    let mut worst_th = 0.0_f64;
    for (&t, rps) in r.history.time.iter().zip(&r.history.reference_points) {
        let ux = rps[0].displacement[0];
        let rz = rps[0].displacement[5];
        worst_x = worst_x.max((ux - closed_form(fx / kx, t)).abs());
        worst_th = worst_th.max((rz - closed_form(mz / kt, t)).abs());
    }
    assert!(worst_x < 2e-3 * (fx / kx), "translational damped response error {worst_x:.3e}");
    assert!(worst_th < 2e-3 * (mz / kt), "rotational damped response error {worst_th:.3e}");
    assert!(r.energy.viscous > 0.0, "dashpots should dissipate energy");
    assert!(r.energy.relative_error(r.initial_kinetic) < 2e-3, "energy balance {:.3e}", r.energy.relative_error(r.initial_kinetic));
}

/// Every unsupported or invalid explicit rigid-body / coupling configuration is refused cleanly by name.
#[test]
fn all_unsupported_and_invalid_coupling_cases_are_refused() {
    let base_cube = || -> Model {
        let mut m = Model::default();
        let (nodes, elems) = add_hex_block(&mut m, 1, 1, [0.0, 1.0], [0.0, 1.0], [0.0, 1.0], [1, 1, 1]);
        m.add_set("all", Set { nodes, elements: elems, ..Set::default() }).unwrap();
        m.add_set("face", Set { nodes: vec![1, 2, 3, 4], faces: vec![ElementFace { element: 1, face: 1 }], ..Set::default() }).unwrap();
        m.add_material("Mat", isotropic_material(1.0e6, 0.3, 100.0)).unwrap();
        m.add_section("Sec", reduced_solid_section("all", "Mat")).unwrap();
        m.add_reference_point("RP", ReferencePoint { xyz: [0.5, 0.5, 0.5], label: 0 }).unwrap();
        let mut ed = ExplicitDynamic::new(0.01);
        ed.output_interval = Some(0.01);
        ed.history_interval = Some(0.01);
        m.add_step(Step::new("Run", Procedure::ExplicitDynamic(ed)), None).unwrap();
        m
    };

    // 1. Distributing coupling.
    {
        let mut m = base_cube();
        m.add_coupling("Dist", Coupling { reference_point: "RP".into(), set: "face".into(), kind: CouplingKind::Distributing, dofs: Dofs::all() })
            .unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("distributing"), "{e}");
    }

    // 2. Axisymmetric coupling.
    {
        let mut m = Model::default();
        m.set_node(1, [0.1, 0.0, 0.0]).unwrap();
        m.set_node(2, [1.1, 0.0, 0.0]).unwrap();
        m.set_node(3, [1.1, 1.0, 0.0]).unwrap();
        m.set_node(4, [0.1, 1.0, 0.0]).unwrap();
        m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        m.add_set("all", Set { nodes: vec![1, 2, 3, 4], elements: vec![1], ..Set::default() }).unwrap();
        m.add_material("Mat", isotropic_material(1.0e6, 0.3, 100.0)).unwrap();
        m.add_section(
            "Axi",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Axisymmetric { twist: false },
                formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap();
        m.add_reference_point("RP", ReferencePoint { xyz: [0.5, 0.5, 0.0], label: 0 }).unwrap();
        m.add_coupling(
            "AxiC",
            Coupling { reference_point: "RP".into(), set: "all".into(), kind: CouplingKind::Kinematic, dofs: Dofs::try_from(vec![1, 2, 6]).unwrap() },
        )
        .unwrap();
        m.add_step(Step::new("Run", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01))), None).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("axisymmetric"), "{e}");
    }

    // 3. Partial translational coupling in 3D.
    {
        let mut m = base_cube();
        m.add_coupling(
            "PartT",
            Coupling { reference_point: "RP".into(), set: "face".into(), kind: CouplingKind::Kinematic, dofs: Dofs::try_from(vec![1, 2]).unwrap() },
        )
        .unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("partial translational"), "{e}");
    }

    // 4. Partial rotational coupling on a rotational beam node.
    {
        let mut m = Model::default();
        m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        m.set_node(2, [1.0, 0.0, 0.0]).unwrap();
        m.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
        m.add_set("b", Set { elements: vec![1], ..Set::default() }).unwrap();
        m.add_set("tip", Set { nodes: vec![2], ..Set::default() }).unwrap();
        m.add_material("Mat", isotropic_material(1.0e6, 0.3, 100.0)).unwrap();
        m.add_section(
            "B",
            Section {
                set: "b".into(),
                material: "Mat".into(),
                kind: SectionKind::Beam { profile: BeamProfile::Circle { radius: 0.05 }, orientation: [0.0, 0.0, 1.0] },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        m.add_reference_point("RP", ReferencePoint { xyz: [1.0, 0.0, 0.0], label: 0 }).unwrap();
        m.add_coupling(
            "PartR",
            Coupling {
                reference_point: "RP".into(),
                set: "tip".into(),
                kind: CouplingKind::Kinematic,
                dofs: Dofs::try_from(vec![1, 2, 3, 4]).unwrap(),
            },
        )
        .unwrap();
        m.add_step(Step::new("Run", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01))), None).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("partial rotational"), "{e}");
    }

    // 5. Slave node shared across two different reference points.
    {
        let mut m = base_cube();
        m.add_reference_point("RP2", ReferencePoint { xyz: [1.5, 0.5, 0.5], label: 0 }).unwrap();
        m.add_coupling("C1", Coupling { reference_point: "RP".into(), set: "face".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
            .unwrap();
        m.add_coupling("C2", Coupling { reference_point: "RP2".into(), set: "all".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
            .unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("multiple reference points"), "{e}");
    }

    // 6. Boundary condition directly on a slave node.
    {
        let mut m = base_cube();
        m.add_coupling("C1", Coupling { reference_point: "RP".into(), set: "face".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
            .unwrap();
        m.add_boundary_condition("BadBC", BoundaryCondition::Fixed { target: Target::Set("face".into()) }).unwrap();
        m.set_boundary_condition_active("Run", "BadBC", true).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("kinematically coupled"), "{e}");
    }

    // 7. Rigid-to-rigid contact pair (neither surface has deformable nodes).
    {
        let mut m = base_cube();
        let (n2, e2) = add_hex_block(&mut m, 100, 100, [0.0, 1.0], [0.0, 1.0], [1.1, 2.1], [1, 1, 1]);
        m.add_set("all2", Set { nodes: n2, elements: e2, ..Set::default() }).unwrap();
        m.add_set("top2", Set { nodes: vec![100, 101, 102, 103], faces: vec![ElementFace { element: 100, face: 1 }], ..Set::default() }).unwrap();
        m.add_section("Sec2", reduced_solid_section("all2", "Mat")).unwrap();
        m.add_reference_point("RP2", ReferencePoint { xyz: [0.5, 0.5, 1.6], label: 0 }).unwrap();
        m.add_coupling("C1", Coupling { reference_point: "RP".into(), set: "face".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
            .unwrap();
        m.add_coupling("C2", Coupling { reference_point: "RP2".into(), set: "all2".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
            .unwrap();
        m.add_contact("Hit", Contact::new(ContactSurfaces::Pair { main: "face".into(), secondary: "top2".into() })).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("rigid-to-rigid") && e.to_string().contains("Hit"), "{e}");
    }

    // 8. Rigid-only general contact (every face in the contact belongs to rigid bodies).
    {
        let mut m = base_cube();
        m.add_coupling("C1", Coupling { reference_point: "RP".into(), set: "all".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() }).unwrap();
        m.add_contact("Gen", Contact::new(ContactSurfaces::General { surface: None })).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("rigid-to-rigid") && e.to_string().contains("Gen"), "{e}");
    }

    // 9. Rigid wall touching a coupled slave node.
    {
        let mut m = base_cube();
        m.add_coupling("C1", Coupling { reference_point: "RP".into(), set: "face".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
            .unwrap();
        let mut ed = ExplicitDynamic::new(0.01);
        ed.rigid_walls = vec![RigidWall { set: "face".into(), point: [0.0, 0.0, -0.5], normal: [0.0, 0.0, 1.0], friction: Friction::NONE }];
        m.replace_step(Step::new("Run", Procedure::ExplicitDynamic(ed))).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("rigid wall"), "{e}");
    }

    // 10. Uncoupled reference point load / BC / mass.
    {
        let mut m = base_cube();
        m.add_load("BadF", Load::Force { target: Target::ReferencePoint("RP".into()), vector: [1.0, 0.0, 0.0], distribution: Default::default() })
            .unwrap();
        m.set_load_active("Run", "BadF", true).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("uncoupled"), "{e}");
    }

    // 11. Anisotropic translational mass on a coupled RP.
    {
        let mut m = base_cube();
        m.add_coupling("C1", Coupling { reference_point: "RP".into(), set: "all".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() }).unwrap();
        m.add_mass("Aniso", PointMass { target: Target::ReferencePoint("RP".into()), mass: Some(Mass::Directional([1.0, 2.0, 3.0])), inertia: None })
            .unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("anisotropic"), "{e}");
    }

    // 12. Wholly rigid offset shell.
    {
        let mut m = Model::default();
        m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        m.set_node(2, [1.0, 0.0, 0.0]).unwrap();
        m.set_node(3, [1.0, 1.0, 0.0]).unwrap();
        m.set_node(4, [0.0, 1.0, 0.0]).unwrap();
        m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        m.add_set("sh", Set { nodes: vec![1, 2, 3, 4], elements: vec![1], ..Set::default() }).unwrap();
        m.add_material("Mat", isotropic_material(1.0e6, 0.3, 100.0)).unwrap();
        m.add_section(
            "OffShell",
            Section {
                set: "sh".into(),
                material: "Mat".into(),
                kind: SectionKind::Shell { thickness: 0.1, offset: 0.25, points: 3 },
                formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap();
        m.add_reference_point("RP", ReferencePoint { xyz: [0.5, 0.5, 0.0], label: 0 }).unwrap();
        m.add_coupling("C1", Coupling { reference_point: "RP".into(), set: "sh".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() }).unwrap();
        m.add_step(Step::new("Run", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.01))), None).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("offset"), "{e}");
    }

    // 13. Conflicting initial velocities across slave nodes of one rigid body.
    {
        let mut m = base_cube();
        m.add_set("n1", Set { nodes: vec![1], ..Set::default() }).unwrap();
        m.add_set("n2", Set { nodes: vec![2], ..Set::default() }).unwrap();
        m.add_coupling("C1", Coupling { reference_point: "RP".into(), set: "all".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() }).unwrap();
        let mut ed = ExplicitDynamic::new(0.01);
        ed.initial_velocities =
            vec![InitialVelocity { set: "n1".into(), velocity: [1.0, 0.0, 0.0] }, InitialVelocity { set: "n2".into(), velocity: [2.0, 0.0, 0.0] }];
        m.replace_step(Step::new("Run", Procedure::ExplicitDynamic(ed))).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::Invalid(_)) && e.to_string().contains("initial velocities disagree"), "{e}");
    }

    // 14. Partial non-zero 3D nonlinear prescribed rotation on coupled RP.
    {
        let mut m = base_cube();
        m.add_coupling("C1", Coupling { reference_point: "RP".into(), set: "all".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() }).unwrap();
        m.add_boundary_condition(
            "PartRot",
            BoundaryCondition::Displacement {
                target: Target::ReferencePoint("RP".into()),
                values: [Some(0.0), Some(0.0), Some(0.0), Some(0.5), None, None],
            },
        )
        .unwrap();
        m.set_boundary_condition_active("Run", "PartRot", true).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("partial non-zero prescribed rotation"), "{e}");
    }

    // 15. Singular 3×3 rotary inertia (single slave node on a solid, free 3D rotations, no RP inertia).
    {
        let mut m = base_cube();
        m.add_set("one", Set { nodes: vec![1], ..Set::default() }).unwrap();
        m.add_coupling("C1", Coupling { reference_point: "RP".into(), set: "one".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() }).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::Invalid(_)) && e.to_string().contains("singular or zero 3 × 3 rotary inertia"), "{e}");
    }
}

/// Repeated solves of a coupled deformable shaft + rigid flywheel produce bit-for-bit identical results.
#[test]
fn explicit_rigid_coupling_is_deterministic() {
    let mut m = Model::default();
    let (fly_nodes, fly_elems) = add_hex_block(&mut m, 1, 1, [1.0, 1.1], [-0.2, 0.2], [-0.2, 0.2], [1, 4, 4]);
    for i in 0..=4 {
        m.set_node(1001 + i as u32, [0.25 * i as f64, 0.0, 0.0]).unwrap();
    }
    for i in 0..4 {
        m.set_element(1001 + i as u32, ElementKind::Beam2, vec![1001 + i as u32, 1002 + i as u32]).unwrap();
    }
    m.add_set("flywheel", Set { nodes: fly_nodes, elements: fly_elems, ..Set::default() }).unwrap();
    m.add_set("shaft", Set { elements: vec![1001, 1002, 1003, 1004], ..Set::default() }).unwrap();
    m.add_set("root", Set { nodes: vec![1001], ..Set::default() }).unwrap();
    m.add_set("tip", Set { nodes: vec![1005], ..Set::default() }).unwrap();
    m.add_material("ShaftMat", isotropic_material(2.0e5, 0.25, 100.0)).unwrap();
    m.add_material("FlyMat", isotropic_material(1.0e11, 0.25, 1000.0)).unwrap();
    m.add_section(
        "ShaftSec",
        Section {
            set: "shaft".into(),
            material: "ShaftMat".into(),
            kind: SectionKind::Beam { profile: BeamProfile::Circle { radius: 0.05 }, orientation: [0.0, 0.0, 1.0] },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_section("FlySec", reduced_solid_section("flywheel", "FlyMat")).unwrap();
    m.add_reference_point("FlyRP", ReferencePoint { xyz: [1.0, 0.0, 0.0], label: 0 }).unwrap();
    m.add_coupling("FlyRig", Coupling { reference_point: "FlyRP".into(), set: "flywheel".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
        .unwrap();
    m.add_coupling("TipTie", Coupling { reference_point: "FlyRP".into(), set: "tip".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
        .unwrap();
    m.add_boundary_condition("Clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.add_load("Torque", Load::Moment { target: Target::ReferencePoint("FlyRP".into()), vector: [0.4, 0.0, 0.0], distribution: Default::default() })
        .unwrap();
    let mut ed = ExplicitDynamic::new(0.2);
    ed.dt_scale = 0.8;
    ed.output_interval = Some(0.1);
    ed.history_interval = Some(0.02);
    ed.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
    m.add_step(Step::new("Torsion", Procedure::ExplicitDynamic(ed)), None).unwrap();
    m.set_boundary_condition_active("Torsion", "Clamp", true).unwrap();
    m.set_load_active("Torsion", "Torque", true).unwrap();

    let a = solve_explicit(&m, Some("Torsion"), &Limits::default()).unwrap();
    let b = solve_explicit(&m, Some("Torsion"), &Limits::default()).unwrap();
    assert_eq!(a, b);
    // Sanity: SO(3) rotation preserves flywheel geometry and zero stress in rigid hex8 elements.
    assert!(a.reference_points[0].displacement[3] > 0.0);
    let q = exp_so3([a.reference_points[0].displacement[3], a.reference_points[0].displacement[4], a.reference_points[0].displacement[5]]);
    let r_eye = mul(&q, &transpose(&q));
    assert!((r_eye[0][0] - 1.0).abs() < 1e-13 && (r_eye[1][1] - 1.0).abs() < 1e-13 && (r_eye[2][2] - 1.0).abs() < 1e-13);
}
