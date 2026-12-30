//! Verification tests for explicit 2-node structural beam elements (`Beam2`, Timoshenko and
//! Euler–Bernoulli):
//! - rigid-body translation and finite 3D SO(3) rotation objectivity (zero strain and zero nodal
//!   internal forces/moments under large rigid rotations);
//! - small-deformation cantilever static/quasi-static bending under tip force and tip moment
//!   (both Timoshenko shear-deformable and Euler–Bernoulli theories);
//! - transient free vibration and fundamental bending natural frequency against Euler–Bernoulli
//!   analytical eigenvalue `ω₁ = (1.87510407)² √(EI / (ρ A L⁴))`;
//! - applied moments, rotational boundary conditions, axis and inclined symmetry planes, 2D planar
//!   beams (`Ux, Uy, Rz`) coupled with `Quad4` continuum;
//! - rotational springs/dashpots and isotropic point-mass rotary inertia;
//! - yielding beams: the moment–curvature curve of a rectangle, the collapse load of a cantilever,
//!   a stretch to the bilinear curve and erosion;
//! - mass scaling, energy balance (translational + rotational kinetic + internal = external +
//!   constraint), determinism across thread counts, and gate refusals for unsupported features.

use std::f64::consts::PI;

use fieldcraft_explicit::elements::{Motion, State, Workspace, internal_forces, update_rotational_triads};
use fieldcraft_explicit::system::System;
use fieldcraft_explicit::{Error, Limits, solve_explicit};
use fieldcraft_fem::rotation;
use fieldcraft_model::*;

const STEEL_E: f64 = 2.1e11;
const STEEL_NU: f64 = 0.3;
const STEEL_RHO: f64 = 7850.0;

fn beam_model(n_elems: usize, length: f64, profile: BeamProfile, orientation: [f64; 3], theory: BeamTheory, step: ExplicitDynamic) -> Model {
    let mut m = Model::default();
    for i in 0..=n_elems {
        m.set_node((i + 1) as u32, [i as f64 * length / n_elems as f64, 0.0, 0.0]).unwrap();
    }
    for i in 1..=n_elems {
        m.set_element(i as u32, ElementKind::Beam2, vec![i as u32, (i + 1) as u32]).unwrap();
    }
    let all_elems: Vec<u32> = (1..=n_elems as u32).collect();
    let all_nodes: Vec<u32> = (1..=(n_elems + 1) as u32).collect();
    m.add_set("beam", Set { elements: all_elems, ..Set::default() }).unwrap();
    m.add_set("all_nodes", Set { nodes: all_nodes, ..Set::default() }).unwrap();
    m.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_set("tip", Set { nodes: vec![(n_elems + 1) as u32], ..Set::default() }).unwrap();
    m.add_material(
        "Steel",
        Material { elastic: Some(Elastic::Isotropic { young: STEEL_E, poisson: STEEL_NU }), density: Some(STEEL_RHO), ..Material::default() },
    )
    .unwrap();
    let formulation = Formulation { beam_theory: theory, ..Formulation::default() };
    m.add_section(
        "BeamSec",
        Section {
            set: "beam".into(),
            material: "Steel".into(),
            kind: SectionKind::Beam { profile, orientation },
            formulation,
            reference_point: None,
        },
    )
    .unwrap();
    m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(step)), None).unwrap();
    m
}

fn zero_upcrossings(trace: &[(f64, f64)], after: f64) -> Vec<f64> {
    trace
        .windows(2)
        .filter_map(|w| {
            let ((t0, y0), (t1, y1)) = (w[0], w[1]);
            if t0 >= after && y0 <= 0.0 && y1 > 0.0 {
                let frac = -y0 / (y1 - y0);
                Some(t0 + frac * (t1 - t0))
            } else {
                None
            }
        })
        .collect()
}

#[test]
fn rigid_translation_and_finite_3d_rotation_objectivity() {
    let profile = BeamProfile::Rectangle { width: 0.02, height: 0.04 };
    for theory in [BeamTheory::Timoshenko, BeamTheory::EulerBernoulli] {
        // 1. Rigid body translation in full solve_explicit with nonlinear geometry.
        let end = 2.0e-4;
        let mut step = ExplicitDynamic::new(end);
        step.nonlinear_geometry = true;
        step.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
        step.output_interval = Some(end / 2.0);
        step.history_interval = Some(end / 4.0);
        step.initial_velocities = vec![InitialVelocity { set: "all_nodes".into(), velocity: [3.0, -2.0, 1.5] }];
        let m = beam_model(4, 0.4, profile, [0.0, 1.0, 0.0], theory, step);
        let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
        assert!(r.completed);
        let last = r.frames.last().unwrap();
        for s in &last.stress {
            for c in s {
                assert!(c.abs() < 1.0e-11 * STEEL_E, "rigid translation stress {c} for {theory:?}");
            }
        }
        for bf in &last.beams {
            for end_f in bf.forces.ends {
                for c in end_f {
                    assert!(c.abs() < 1.0e-5, "rigid translation beam end force {c} for {theory:?}");
                }
            }
        }
        assert!(r.energy.internal.abs() < 1.0e-11, "strain energy {}", r.energy.internal);
        assert!(r.energy.relative_error(r.initial_kinetic) < 1.0e-11);

        // 2. Finite 3D SO(3) rotation objectivity: drive a tilted two-node beam through >120°
        //    incremental spatial rotations about axis (1, 1, 1)/√3 around node 1; strain, stress,
        //    and all 12 nodal internal forces/moments must remain zero to round-off.
        let mut rot_step = ExplicitDynamic::new(1.0);
        rot_step.nonlinear_geometry = true;
        let mut rm = beam_model(2, 0.5, profile, [0.0, 1.0, 0.0], theory, rot_step);
        // Replace with tilted single-element geometry to avoid alignment with coordinate axes.
        rm.set_node(2, [0.25, 0.1, -0.05]).unwrap();
        rm.set_node(3, [0.5, 0.2, -0.1]).unwrap();
        let resolved = rm.resolve().unwrap();
        let st = rm.step("Dynamic").unwrap();
        let Procedure::ExplicitDynamic(settings) = &st.procedure else { panic!() };
        let sys = System::new(&rm, &resolved, st, settings, &Limits::default()).unwrap();
        let mut state = State::new(&sys);
        let mut ws = Workspace::new(&sys);

        let inv_sqrt3 = 1.0 / 3.0f64.sqrt();
        let axis = [inv_sqrt3; 3];
        let steps = 120usize;
        let total_angle = 2.2; // > 125°
        let d_angle = total_angle / steps as f64;
        let d_theta = axis.map(|c| c * d_angle);
        let bulk = BulkViscosity { linear: 0.0, quadratic: 0.0 };

        let mut u = vec![0.0; sys.dofs()];
        let mut du = vec![0.0; sys.dofs()];
        let mut v = vec![0.0; sys.dofs()];
        let dt = 1.0e-4;
        let mut r_total = rotation::IDENTITY;
        for step_k in 1..=steps {
            let dq = rotation::exp_so3(d_theta);
            r_total = rotation::mul(&dq, &r_total);
            du.fill(0.0);
            for node in 0..sys.labels.len() {
                let x0 = sys.xyz[node];
                let x_target = rotation::apply(&r_total, &x0);
                let off = sys.trans_offset(node);
                for k in 0..3 {
                    let u_new = x_target[k] - x0[k];
                    du[off + k] = u_new - u[off + k];
                    u[off + k] = u_new;
                    v[off + k] = du[off + k] / dt;
                }
                if let Some(roff) = sys.rot_offset(node) {
                    for k in 0..3 {
                        du[roff + k] = d_theta[k];
                        u[roff + k] += d_theta[k];
                        v[roff + k] = d_theta[k] / dt;
                    }
                }
            }
            update_rotational_triads(&sys, &du, &mut state).unwrap();
            let motion = Motion { u: &u, du: &du, v: &v, dt, time: step_k as f64 * dt, bulk: &bulk };
            internal_forces(&sys, &motion, &mut state, &mut ws).unwrap();
        }
        for es in &state.elements {
            for c in es.point.stress {
                assert!(c.abs() < 1.0e-11 * STEEL_E, "corotational rigid 3D rotation stress {c} for {theory:?}");
            }
        }
        for bf in &state.beams {
            for end_f in bf.ends {
                for c in end_f {
                    assert!(c.abs() < 1.0e-5, "corotational rigid 3D rotation section force {c} for {theory:?}");
                }
            }
        }
        for f in &ws.stress_force {
            assert!(f.abs() < 1.0e-5, "corotational rigid 3D rotation global force {f} for {theory:?}");
        }
    }
}

#[test]
fn small_deformation_cantilever_bending_and_applied_moment() {
    // Compare both Timoshenko and Euler-Bernoulli cantilevers under slowly ramped tip force F_y
    // and tip moment M_z, averaging over one natural period after ramp completion so dynamic
    // oscillation cancels to the exact static Timoshenko / Euler-Bernoulli deflection.
    let (width, height) = (0.04, 0.04);
    let profile = BeamProfile::Rectangle { width, height };
    let props = profile.properties(STEEL_NU);
    let g_mod = STEEL_E / (2.0 * (1.0 + STEEL_NU));
    let length = 0.4;
    let t1 = 2.0 * PI * length * length * (STEEL_RHO * props.area / (STEEL_E * props.iz)).sqrt() / (1.87510407 * 1.87510407);
    let t_ramp = 4.0 * t1;
    let end = t_ramp + 2.0 * t1;

    for theory in [BeamTheory::Timoshenko, BeamTheory::EulerBernoulli] {
        // A. Tip transverse force F_y
        let tip_force = 400.0;
        let mut step = ExplicitDynamic::new(end);
        step.nonlinear_geometry = false;
        step.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
        step.dt_scale = 0.8;
        step.history_nodes = Some("tip".into());
        step.history_interval = Some(end / 400.0);
        step.output_interval = Some(end / 4.0);
        let mut m = beam_model(4, length, profile, [0.0, 1.0, 0.0], theory, step);
        m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        m.set_boundary_condition_active("Dynamic", "clamp", true).unwrap();
        m.add_amplitude("ramp", Amplitude::SmoothStep { start_time: 0.0, start_value: 0.0, end_time: t_ramp, end_value: 1.0 }).unwrap();
        m.add_load("fy", Load::Force { target: Target::Set("tip".into()), vector: [0.0, tip_force, 0.0], distribution: Distribution::Total })
            .unwrap();
        m.set_load_active("Dynamic", "fy", true).unwrap();
        m.set_load_amplitude("fy", Some("ramp")).unwrap();

        let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
        assert!(r.completed);
        assert!(r.energy.relative_error(r.initial_kinetic) < 0.01, "energy balance {:?}", r.energy);

        let mean_w: f64 = r.history.time.iter().zip(&r.history.displacement).filter(|(t, _)| **t >= t_ramp).map(|(_, d)| d[0][1]).sum::<f64>()
            / r.history.time.iter().filter(|t| **t >= t_ramp).count() as f64;
        let mean_rz: f64 = r.history.time.iter().zip(&r.history.rotation).filter(|(t, _)| **t >= t_ramp).map(|(_, rot)| rot[0][2]).sum::<f64>()
            / r.history.time.iter().filter(|t| **t >= t_ramp).count() as f64;

        let shear_term = match theory {
            BeamTheory::Timoshenko => tip_force * length / (g_mod * props.shear_y),
            BeamTheory::EulerBernoulli => 0.0,
        };
        let w_exact = tip_force * length.powi(3) / (3.0 * STEEL_E * props.iz) + shear_term;
        let rz_exact = tip_force * length.powi(2) / (2.0 * STEEL_E * props.iz);
        let w_err = (mean_w - w_exact).abs() / w_exact;
        let rz_err = (mean_rz - rz_exact).abs() / rz_exact;
        assert!(w_err < 0.02, "{theory:?}: tip deflection {mean_w:.6e} vs {w_exact:.6e} (err {w_err:.3e})");
        assert!(rz_err < 0.02, "{theory:?}: tip rotation {mean_rz:.6e} vs {rz_exact:.6e} (err {rz_err:.3e})");

        // B. Pure tip moment M_z
        let tip_moment = 50.0;
        let mut m2 = m.clone();
        m2.set_load_active("Dynamic", "fy", false).unwrap();
        m2.remove_load("fy").unwrap();
        m2.add_load("mz", Load::Moment { target: Target::Set("tip".into()), vector: [0.0, 0.0, tip_moment], distribution: Distribution::Total })
            .unwrap();
        m2.set_load_active("Dynamic", "mz", true).unwrap();
        m2.set_load_amplitude("mz", Some("ramp")).unwrap();
        let r2 = solve_explicit(&m2, Some("Dynamic"), &Limits::default()).unwrap();
        assert!(r2.completed);
        assert!(r2.energy.relative_error(r2.initial_kinetic) < 0.01, "moment energy {:?}", r2.energy);

        let mean_w2: f64 = r2.history.time.iter().zip(&r2.history.displacement).filter(|(t, _)| **t >= t_ramp).map(|(_, d)| d[0][1]).sum::<f64>()
            / r2.history.time.iter().filter(|t| **t >= t_ramp).count() as f64;
        let mean_rz2: f64 = r2.history.time.iter().zip(&r2.history.rotation).filter(|(t, _)| **t >= t_ramp).map(|(_, rot)| rot[0][2]).sum::<f64>()
            / r2.history.time.iter().filter(|t| **t >= t_ramp).count() as f64;
        let w2_exact = tip_moment * length.powi(2) / (2.0 * STEEL_E * props.iz);
        let rz2_exact = tip_moment * length / (STEEL_E * props.iz);
        assert!((mean_w2 - w2_exact).abs() / w2_exact < 0.02, "{theory:?}: moment tip w {mean_w2:.6e} vs {w2_exact:.6e}");
        assert!((mean_rz2 - rz2_exact).abs() / rz2_exact < 0.02, "{theory:?}: moment tip rz {mean_rz2:.6e} vs {rz2_exact:.6e}");
        assert!(!r2.history.constraint_moment.is_empty());
    }
}

#[test]
fn cantilever_fundamental_frequency_analytical() {
    // Slender Euler-Bernoulli cantilever beam excited by a brief transverse tip pulse, then free
    // vibration over > 2.5 periods; zero-upcrossings recover analytical f₁ = (1.87510407)²/(2π L²) √(EI/ρA).
    let (width, height) = (0.02, 0.02);
    let profile = BeamProfile::Rectangle { width, height };
    let props = profile.properties(STEEL_NU);
    let length = 0.5;
    let beta_1l = 1.875_104_07f64;
    let f1_exact = beta_1l * beta_1l / (2.0 * PI * length * length) * (STEEL_E * props.iz / (STEEL_RHO * props.area)).sqrt();
    let t1_exact = 1.0 / f1_exact;
    let pulse_dur = 0.25 * t1_exact;
    let end = 3.5 * t1_exact;

    let mut step = ExplicitDynamic::new(end);
    step.nonlinear_geometry = true;
    step.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
    step.dt_scale = 0.8;
    step.history_nodes = Some("tip".into());
    step.history_interval = Some(end / 1000.0);
    let mut m = beam_model(8, length, profile, [0.0, 1.0, 0.0], BeamTheory::EulerBernoulli, step);
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.set_boundary_condition_active("Dynamic", "clamp", true).unwrap();
    m.add_amplitude(
        "pulse",
        Amplitude::Tabular {
            points: vec![
                AmplitudePoint { time: 0.0, value: 0.0 },
                AmplitudePoint { time: 0.5 * pulse_dur, value: 1.0 },
                AmplitudePoint { time: pulse_dur, value: 0.0 },
                AmplitudePoint { time: end, value: 0.0 },
            ]
            .into(),
        },
    )
    .unwrap();
    m.add_load("fy", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 20.0, 0.0], distribution: Distribution::Total }).unwrap();
    m.set_load_active("Dynamic", "fy", true).unwrap();
    m.set_load_amplitude("fy", Some("pulse")).unwrap();

    let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    assert!(r.completed);
    assert!(r.energy.relative_error(r.initial_kinetic) < 0.005, "free vibration energy {:?}", r.energy);

    let trace: Vec<(f64, f64)> = r.history.time.iter().zip(&r.history.displacement).map(|(t, d)| (*t, d[0][1])).collect();
    let crossings = zero_upcrossings(&trace, 0.35 * t1_exact);
    assert!(crossings.len() >= 2, "expected at least 2 zero-upcrossings, got {:?}", crossings);
    let period = crossings[1] - crossings[0];
    let f1_measured = 1.0 / period;
    let rel_err = (f1_measured - f1_exact).abs() / f1_exact;
    assert!(rel_err < 0.03, "cantilever f₁ {f1_measured:.3} Hz vs analytical {f1_exact:.3} Hz (err {rel_err:.3e})");
}

#[test]
fn planar_beam_and_mixed_continuum_coupling() {
    // 1x1 Quad4 plane-stress cell on [0, 0.2] x [0, 0.2] + 3 Beam2 elements anchored along edge
    // 1-2 and extending to nodes 5 and 6; Quad4 nodes 3 and 4 have 3 DOFs while nodes 1, 2, 5, 6
    // have 6 DOFs (exercising heterogeneous node_offset layout across Quad4 + Beam2).
    let mut m = Model::default();
    m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    m.set_node(2, [0.2, 0.0, 0.0]).unwrap();
    m.set_node(3, [0.2, 0.2, 0.0]).unwrap();
    m.set_node(4, [0.0, 0.2, 0.0]).unwrap();
    m.set_node(5, [0.4, 0.0, 0.0]).unwrap();
    m.set_node(6, [0.6, 0.0, 0.0]).unwrap();
    m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
    m.set_element(2, ElementKind::Beam2, vec![1, 2]).unwrap();
    m.set_element(3, ElementKind::Beam2, vec![2, 5]).unwrap();
    m.set_element(4, ElementKind::Beam2, vec![5, 6]).unwrap();

    m.add_set("quad", Set { elements: vec![1], ..Set::default() }).unwrap();
    m.add_set("beam", Set { elements: vec![2, 3, 4], ..Set::default() }).unwrap();
    m.add_set("left", Set { nodes: vec![1, 4], ..Set::default() }).unwrap();
    m.add_set("tip", Set { nodes: vec![6], ..Set::default() }).unwrap();
    m.add_material(
        "Steel",
        Material { elastic: Some(Elastic::Isotropic { young: STEEL_E, poisson: STEEL_NU }), density: Some(STEEL_RHO), ..Material::default() },
    )
    .unwrap();
    m.add_section(
        "Plate",
        Section {
            set: "quad".into(),
            material: "Steel".into(),
            kind: SectionKind::PlaneStress { thickness: 0.02 },
            formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    // Planar beam must orient along Z (width out of plane, height in XY).
    m.add_section(
        "Arm",
        Section {
            set: "beam".into(),
            material: "Steel".into(),
            kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.02, height: 0.03 }, orientation: [0.0, 0.0, 1.0] },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_boundary_condition("clamp_left", BoundaryCondition::Fixed { target: Target::Set("left".into()) }).unwrap();
    m.add_load("mz", Load::Moment { target: Target::Set("tip".into()), vector: [0.0, 0.0, 25.0], distribution: Distribution::Total }).unwrap();
    let mut step = ExplicitDynamic::new(8.0e-4);
    step.output_interval = Some(4.0e-4);
    let mut s = Step::new("Dynamic", Procedure::ExplicitDynamic(step));
    s.boundary_conditions.insert("clamp_left".into());
    s.loads.insert("mz".into());
    m.add_step(s, None).unwrap();

    let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    assert!(r.completed);
    let last = r.frames.last().unwrap();
    let tip_idx = r.nodes.binary_search(&6).unwrap();
    assert!(last.displacement[tip_idx][1] > 0.0, "expected XY bending displacement");
    assert_eq!(last.displacement[tip_idx][2], 0.0, "planar beam Uz must stay zero");
    assert!(last.rotation[tip_idx][2] > 0.0, "expected Rz rotation under moment Mz");
    assert_eq!(last.rotation[tip_idx][0], 0.0, "planar beam Rx must stay zero");
    assert_eq!(last.rotation[tip_idx][1], 0.0, "planar beam Ry must stay zero");
}

#[test]
fn discrete_rotary_inertia_springs_dashpots_and_symmetry() {
    // Grounded beam node rotated about Z against a torsional spring + isotropic point-mass rotary
    // inertia + rotational dashpot, plus an inclined symmetry plane on another beam.
    let profile = BeamProfile::Circle { radius: 0.01 };
    let k_rot = 500.0;
    let extra_inertia = 0.05;
    let moment_z = 2.0;

    let mut step = ExplicitDynamic::new(0.05);
    step.nonlinear_geometry = false;
    step.dt_scale = 0.5;
    step.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
    step.history_nodes = Some("tip".into());
    step.history_interval = Some(5.0e-4);
    let mut m = beam_model(1, 0.2, profile, [0.0, 1.0, 0.0], BeamTheory::EulerBernoulli, step);
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.set_boundary_condition_active("Dynamic", "clamp", true).unwrap();
    // Hold translations at tip so node 2 acts purely in torsion + bending rotation constrained by spring/mass.
    m.add_boundary_condition(
        "hold_tip_u",
        BoundaryCondition::Displacement { target: Target::Set("tip".into()), values: [Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0), None] },
    )
    .unwrap();
    m.set_boundary_condition_active("Dynamic", "hold_tip_u", true).unwrap();
    m.add_mass(
        "tip_inertia",
        PointMass {
            target: Target::Set("tip".into()),
            mass: Some(Mass::Isotropic(1.0)),
            inertia: Some([extra_inertia, extra_inertia, extra_inertia, 0.0, 0.0, 0.0]),
        },
    )
    .unwrap();
    m.add_spring("torsion_spring", Spring::Spring { first: Target::Set("tip".into()), second: None, direction: Direction::Dof(6), stiffness: k_rot })
        .unwrap();
    m.add_spring(
        "torsion_dashpot",
        Spring::Dashpot { first: Target::Set("tip".into()), second: None, direction: Direction::Dof(6), coefficient: 0.5 },
    )
    .unwrap();
    m.add_load("torque", Load::Moment { target: Target::Set("tip".into()), vector: [0.0, 0.0, moment_z], distribution: Distribution::Total })
        .unwrap();
    m.set_load_active("Dynamic", "torque", true).unwrap();

    let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    assert!(r.completed);
    assert!(r.energy.viscous > 0.0, "rotational dashpot must dissipate energy");
    assert!(r.energy.relative_error(r.initial_kinetic) < 0.005, "{:?}", r.energy);
    assert!(r.history.rotation.last().unwrap()[0][2] > 0.0);

    // Inclined symmetry plane at 45 deg in XY constrains normal translation AND in-plane tangent
    // rotations (leaving only rotation about normal (1,1,0)/√2 free).
    let mut s2 = ExplicitDynamic::new(2.0e-4);
    s2.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
    s2.output_interval = Some(2.0e-4);
    let mut m_sym = beam_model(1, 0.3, BeamProfile::Circle { radius: 0.015 }, [0.0, 1.0, 0.0], BeamTheory::Timoshenko, s2);
    m_sym.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m_sym.set_boundary_condition_active("Dynamic", "clamp", true).unwrap();
    let plane = Symmetry::from_normal([1.0, 1.0, 0.0]).unwrap();
    m_sym.add_boundary_condition("incl", BoundaryCondition::Symmetry { target: Target::Set("tip".into()), plane }).unwrap();
    m_sym.set_boundary_condition_active("Dynamic", "incl", true).unwrap();
    m_sym.add_load("torq", Load::Moment { target: Target::Set("tip".into()), vector: [1.0, 1.0, 5.0], distribution: Distribution::Total }).unwrap();
    m_sym.set_load_active("Dynamic", "torq", true).unwrap();
    let r_sym = solve_explicit(&m_sym, Some("Dynamic"), &Limits::default()).unwrap();
    assert!(r_sym.completed);
    let tip_rot = r_sym.frames.last().unwrap().rotation[1];
    let tip_disp = r_sym.frames.last().unwrap().displacement[1];
    // Displacement along normal (1,1,0)/√2 is zero; rotation perpendicular to normal (1,-1,0)/√2 and Z are zero.
    assert!((tip_disp[0] + tip_disp[1]).abs() < 1.0e-12, "normal displacement must stay zero: {tip_disp:?}");
    assert!((tip_rot[0] - tip_rot[1]).abs() < 1.0e-10 && tip_rot[2].abs() < 1.0e-10, "in-plane rotations must stay zero: {tip_rot:?}");
}

#[test]
fn mass_scaling_and_thread_determinism() {
    let profile = BeamProfile::Rectangle { width: 0.02, height: 0.03 };
    let mut step = ExplicitDynamic::new(4.0e-4);
    step.nonlinear_geometry = true;
    step.dt_scale = 0.8;
    step.output_interval = Some(2.0e-4);
    let mut m = beam_model(8, 0.8, profile, [0.0, 1.0, 0.0], BeamTheory::Timoshenko, step);
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.set_boundary_condition_active("Dynamic", "clamp", true).unwrap();
    m.add_load("fy", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 100.0, 0.0], distribution: Distribution::Total }).unwrap();
    m.set_load_active("Dynamic", "fy", true).unwrap();

    let base_1 = fieldcraft_parallel::with_threads(1, || solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap());
    let base_4 = fieldcraft_parallel::with_threads(4, || solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap());
    assert_eq!(base_1.increments, base_4.increments);
    assert_eq!(base_1.frames.last().unwrap().displacement, base_4.frames.last().unwrap().displacement);
    assert_eq!(base_1.frames.last().unwrap().rotation, base_4.frames.last().unwrap().rotation);
    assert_eq!(base_1.frames.last().unwrap().beams.len(), base_4.frames.last().unwrap().beams.len());
    for (a, b) in base_1.frames.last().unwrap().beams.iter().zip(&base_4.frames.last().unwrap().beams) {
        assert_eq!(a.forces.ends, b.forces.ends);
    }

    // Mass scaling raises initial increment and tracks rotational + translational added kinetic energy.
    let target_dt = 4.0 * base_1.initial_increment;
    let mut new_step = m.step("Dynamic").unwrap().clone();
    if let Procedure::ExplicitDynamic(ref mut s) = new_step.procedure {
        s.mass_scaling = Some(MassScaling { target_increment: target_dt, set: None });
    }
    m.replace_step(new_step).unwrap();
    let scaled = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    assert!(scaled.initial_increment >= target_dt * 0.99, "{} vs {target_dt}", scaled.initial_increment);
    assert!(scaled.increments < base_1.increments);
    let summary = scaled.mass_scaling.as_ref().unwrap();
    assert!(summary.added_mass > 0.0);
    assert!(scaled.energy.added_kinetic > 0.0);
    assert!(scaled.energy.relative_error(scaled.initial_kinetic) < 0.01, "{:?}", scaled.energy);
}

/// More beams than one evaluation chunk holds (a chunk is 128 elements): the result does not depend on the thread count.
#[test]
fn many_beams_give_the_same_result_on_any_thread_count() {
    let mut step = ExplicitDynamic::new(2.0e-5);
    step.nonlinear_geometry = true;
    step.dt_scale = 0.8;
    step.output_interval = Some(1.0e-5);
    let mut m = beam_model(300, 3.0, BeamProfile::Rectangle { width: 0.02, height: 0.03 }, [0.0, 1.0, 0.0], BeamTheory::Timoshenko, step);
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.set_boundary_condition_active("Dynamic", "clamp", true).unwrap();
    m.add_load("fy", Load::Force { target: Target::Set("tip".into()), vector: [0.0, 100.0, 0.0], distribution: Distribution::Total }).unwrap();
    m.set_load_active("Dynamic", "fy", true).unwrap();
    let one = fieldcraft_parallel::with_threads(1, || solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap());
    let four = fieldcraft_parallel::with_threads(4, || solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap());
    assert!(one.increments > 0 && one.frames.last().unwrap().beams.len() == 300);
    assert_eq!(one.increments, four.increments);
    let (a, b) = (one.frames.last().unwrap(), four.frames.last().unwrap());
    assert_eq!(a.displacement, b.displacement);
    assert_eq!(a.rotation, b.rotation);
    for (x, y) in a.beams.iter().zip(&b.beams) {
        assert_eq!(x.forces.ends, y.forces.ends);
    }
}

#[test]
fn refuses_unsupported_beam_features() {
    let profile = BeamProfile::Rectangle { width: 0.02, height: 0.03 };
    let expect_not_supported = |label: &str, m: &Model, needle: &str| {
        let err = solve_explicit(m, Some("Dynamic"), &Limits::default()).expect_err(label);
        assert!(matches!(err, Error::NotSupported(_)), "{label}: expected NotSupported, got {err:?}");
        let msg = err.to_string();
        assert!(msg.contains(needle), "{label}: expected `{needle}` in `{msg}`");
    };

    // 1. Reduced integration or incompatible modes on Beam2 refused.
    let mut m_red = beam_model(1, 0.2, profile, [0.0, 1.0, 0.0], BeamTheory::Timoshenko, ExplicitDynamic::new(1.0e-4));
    let mut sec = m_red.section("BeamSec").unwrap().clone();
    sec.formulation.integration = Integration::Reduced;
    m_red.replace_section("BeamSec", sec).unwrap();
    expect_not_supported("beam_reduced", &m_red, "reduced integration");

    // 2. Beam3 refused.
    let mut m_b3 = Model::default();
    m_b3.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    m_b3.set_node(2, [0.2, 0.0, 0.0]).unwrap();
    m_b3.set_node(3, [0.1, 0.0, 0.0]).unwrap();
    m_b3.set_element(1, ElementKind::Beam3, vec![1, 2, 3]).unwrap();
    m_b3.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    m_b3.add_material(
        "Mat",
        Material { elastic: Some(Elastic::Isotropic { young: STEEL_E, poisson: STEEL_NU }), density: Some(STEEL_RHO), ..Material::default() },
    )
    .unwrap();
    m_b3.add_section(
        "Sec",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Beam { profile, orientation: [0.0, 1.0, 0.0] },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m_b3.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(1.0e-4))), None).unwrap();
    expect_not_supported("beam3", &m_b3, "beam3");

    // 3. Orthotropic and hyperelastic beam materials refused, and plastic ones without a shape.
    let mut m_mat = beam_model(1, 0.2, profile, [0.0, 1.0, 0.0], BeamTheory::Timoshenko, ExplicitDynamic::new(1.0e-4));
    m_mat
        .replace_material(
            "Steel",
            Material {
                elastic: Some(Elastic::EngineeringConstants { young: [STEEL_E; 3], poisson: [0.0; 3], shear: [STEEL_E / 2.0; 3] }),
                density: Some(STEEL_RHO),
                ..Material::default()
            },
        )
        .unwrap();
    expect_not_supported("ortho_beam", &m_mat, "orthotropic");

    m_mat
        .replace_material(
            "Steel",
            Material {
                elastic: Some(Elastic::Isotropic { young: STEEL_E, poisson: STEEL_NU }),
                density: Some(STEEL_RHO),
                plastic: Some(Plastic::Bilinear { yield_stress: 2.5e8, hardening_modulus: 1.0e9, hardening: Hardening::Isotropic }),
                ..Material::default()
            },
        )
        .unwrap();
    let mut general = m_mat.section("BeamSec").unwrap().clone();
    let shape = SectionKind::Beam { profile, orientation: [0.0, 1.0, 0.0] };
    general.kind = SectionKind::Beam {
        profile: BeamProfile::General { area: 6.0e-4, iy: 4.5e-8, iz: 2.0e-8, torsion: 4.7e-8, shear_y: 5.0e-4, shear_z: 5.0e-4 },
        orientation: [0.0, 1.0, 0.0],
    };
    m_mat.replace_section("BeamSec", general.clone()).unwrap();
    expect_not_supported("plastic_general_beam", &m_mat, "general profile");
    general.kind = shape;
    m_mat.replace_section("BeamSec", general).unwrap();

    m_mat
        .replace_material(
            "Steel",
            Material {
                elastic: Some(Elastic::Isotropic { young: STEEL_E, poisson: STEEL_NU }),
                density: Some(STEEL_RHO),
                hyperelastic: Some(Hyperelastic::NeoHookean {}),
                ..Material::default()
            },
        )
        .unwrap();
    expect_not_supported("hyperelastic_beam", &m_mat, "hyperelastic materials on beams");

    // 4. Pipe pressure on beam refused.
    let mut m_pipe = beam_model(
        1,
        0.2,
        BeamProfile::Pipe { radius: 0.02, thickness: 0.002 },
        [0.0, 1.0, 0.0],
        BeamTheory::Timoshenko,
        ExplicitDynamic::new(1.0e-4),
    );
    m_pipe.add_load("p", Load::PipePressure { set: "beam".into(), internal: 1.0e5, external: 0.0 }).unwrap();
    m_pipe.set_load_active("Dynamic", "p", true).unwrap();
    expect_not_supported("pipe_pressure", &m_pipe, "pipe pressures");

    // 5. Off-diagonal rotary inertia on beam node refused.
    let mut m_offdiag = beam_model(1, 0.2, profile, [0.0, 1.0, 0.0], BeamTheory::Timoshenko, ExplicitDynamic::new(1.0e-4));
    m_offdiag.add_mass("pm", PointMass { target: Target::Set("tip".into()), mass: None, inertia: Some([1.0, 2.0, 1.0, 0.1, 0.0, 0.0]) }).unwrap();
    expect_not_supported("off_diagonal_inertia", &m_offdiag, "off-diagonal");

    // 6. Solid node receiving Load::Moment refused.
    let mut m_solid = Model::default();
    let pts =
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]];
    for (i, p) in pts.iter().enumerate() {
        m_solid.set_node(i as u32 + 1, *p).unwrap();
    }
    m_solid.set_element(1, ElementKind::Hex8, (1..=8).collect()).unwrap();
    m_solid.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    m_solid.add_set("n1", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m_solid
        .add_material(
            "Mat",
            Material { elastic: Some(Elastic::Isotropic { young: STEEL_E, poisson: STEEL_NU }), density: Some(STEEL_RHO), ..Material::default() },
        )
        .unwrap();
    m_solid
        .add_section(
            "Sec",
            Section {
                set: "all".into(),
                material: "Mat".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap();
    m_solid.add_load("mom", Load::Moment { target: Target::Set("n1".into()), vector: [0.0, 0.0, 1.0], distribution: Distribution::Total }).unwrap();
    let mut st = Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(1.0e-4)));
    st.loads.insert("mom".into());
    m_solid.add_step(st, None).unwrap();
    let err_mom = solve_explicit(&m_solid, Some("Dynamic"), &Limits::default()).expect_err("moment_on_solid");
    assert!(matches!(err_mom, Error::Model(_)) && err_mom.to_string().contains("no nodes with rotations"), "{err_mom:?}");
}

#[test]
fn cantilever_torsion_natural_frequency_analytical() {
    // Slender clamped-free circular shaft (L_e / R = 10, where HRZ bending rotary inertia is
    // > 5x larger than half polar inertia ½ ρ J L): free torsional vibration recovers the exact
    // analytical 1st torsional natural frequency f₁ = (1 / 4L) √(G / ρ), both axis-aligned and
    // along a skewed 3D axis (1, 1, 1)/√3.
    let radius = 0.01;
    let profile = BeamProfile::Circle { radius };
    let length = 1.0;
    let n_elems = 10usize;
    let g_mod = STEEL_E / (2.0 * (1.0 + STEEL_NU));
    let c_shear = (g_mod / STEEL_RHO).sqrt();
    let f1_exact = c_shear / (4.0 * length);
    let t1_exact = 1.0 / f1_exact;
    let pulse_dur = 0.25 * t1_exact;
    let end = 3.5 * t1_exact;

    let inv_sqrt3 = 1.0 / 3.0f64.sqrt();
    let cases = [
        ("aligned_timoshenko", [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], BeamTheory::Timoshenko),
        ("aligned_euler_bernoulli", [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], BeamTheory::EulerBernoulli),
        ("skewed_3d_timoshenko", [inv_sqrt3; 3], [0.0, 0.0, 1.0], BeamTheory::Timoshenko),
    ];

    for (name, axis, orientation, theory) in cases {
        let mut step = ExplicitDynamic::new(end);
        step.nonlinear_geometry = true;
        step.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
        step.dt_scale = 0.8;
        step.history_nodes = Some("tip".into());
        step.history_interval = Some(end / 1000.0);

        let mut m = beam_model(n_elems, length, profile, orientation, theory, step);
        for i in 0..=n_elems {
            let s = i as f64 * length / n_elems as f64;
            m.set_node((i + 1) as u32, axis.map(|c| c * s)).unwrap();
        }
        m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        m.set_boundary_condition_active("Dynamic", "clamp", true).unwrap();
        m.add_amplitude(
            "pulse",
            Amplitude::Tabular {
                points: vec![
                    AmplitudePoint { time: 0.0, value: 0.0 },
                    AmplitudePoint { time: 0.5 * pulse_dur, value: 1.0 },
                    AmplitudePoint { time: pulse_dur, value: 0.0 },
                    AmplitudePoint { time: end, value: 0.0 },
                ]
                .into(),
            },
        )
        .unwrap();
        m.add_load("torque", Load::Moment { target: Target::Set("tip".into()), vector: axis.map(|c| c * 10.0), distribution: Distribution::Total })
            .unwrap();
        m.set_load_active("Dynamic", "torque", true).unwrap();
        m.set_load_amplitude("torque", Some("pulse")).unwrap();

        let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
        assert!(r.completed, "{name}");
        assert!(r.energy.relative_error(r.initial_kinetic) < 0.005, "{name}: energy {:?}", r.energy);

        let trace: Vec<(f64, f64)> = r
            .history
            .time
            .iter()
            .zip(&r.history.rotation)
            .map(|(t, rot)| (*t, rot[0][0] * axis[0] + rot[0][1] * axis[1] + rot[0][2] * axis[2]))
            .collect();
        let crossings = zero_upcrossings(&trace, 0.35 * t1_exact);
        assert!(crossings.len() >= 2, "{name}: expected >= 2 zero-upcrossings, got {:?}", crossings);
        let period = crossings[1] - crossings[0];
        let f1_measured = 1.0 / period;
        let rel_err = (f1_measured - f1_exact).abs() / f1_exact;
        assert!(rel_err < 0.02, "{name}: torsion f₁ {f1_measured:.3} Hz vs analytical {f1_exact:.3} Hz (err {rel_err:.3e})");
    }
}

#[test]
fn planar_beam_accepts_2d_i33_rotary_inertia() {
    // 2D planar model (Quad4 + Beam2) with a 2D point mass specifying ONLY I33 (about Z):
    // must be accepted rather than refused as anisotropic, and must visibly slow tip rotation.
    let build = |extra_i33: Option<f64>| -> Model {
        let mut m = Model::default();
        m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        m.set_node(2, [0.2, 0.0, 0.0]).unwrap();
        m.set_node(3, [0.2, 0.2, 0.0]).unwrap();
        m.set_node(4, [0.0, 0.2, 0.0]).unwrap();
        m.set_node(5, [0.4, 0.0, 0.0]).unwrap();
        m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        m.set_element(2, ElementKind::Beam2, vec![2, 5]).unwrap();
        m.add_set("quad", Set { elements: vec![1], ..Set::default() }).unwrap();
        m.add_set("beam", Set { elements: vec![2], ..Set::default() }).unwrap();
        m.add_set("left", Set { nodes: vec![1, 4], ..Set::default() }).unwrap();
        m.add_set("tip", Set { nodes: vec![5], ..Set::default() }).unwrap();
        m.add_material(
            "Steel",
            Material { elastic: Some(Elastic::Isotropic { young: STEEL_E, poisson: STEEL_NU }), density: Some(STEEL_RHO), ..Material::default() },
        )
        .unwrap();
        m.add_section(
            "Plate",
            Section {
                set: "quad".into(),
                material: "Steel".into(),
                kind: SectionKind::PlaneStress { thickness: 0.02 },
                formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
                reference_point: None,
            },
        )
        .unwrap();
        m.add_section(
            "Arm",
            Section {
                set: "beam".into(),
                material: "Steel".into(),
                kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.02, height: 0.03 }, orientation: [0.0, 0.0, 1.0] },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        if let Some(i33) = extra_i33 {
            m.add_mass("tip_i33", PointMass { target: Target::Set("tip".into()), mass: None, inertia: Some([0.0, 0.0, i33, 0.0, 0.0, 0.0]) })
                .unwrap();
        }
        m.add_boundary_condition("clamp_left", BoundaryCondition::Fixed { target: Target::Set("left".into()) }).unwrap();
        m.add_load("mz", Load::Moment { target: Target::Set("tip".into()), vector: [0.0, 0.0, 40.0], distribution: Distribution::Total }).unwrap();
        let mut step = ExplicitDynamic::new(4.0e-4);
        step.output_interval = Some(4.0e-4);
        let mut s = Step::new("Dynamic", Procedure::ExplicitDynamic(step));
        s.boundary_conditions.insert("clamp_left".into());
        s.loads.insert("mz".into());
        m.add_step(s, None).unwrap();
        m
    };

    let base = solve_explicit(&build(None), Some("Dynamic"), &Limits::default()).unwrap();
    let weighted = solve_explicit(&build(Some(0.02)), Some("Dynamic"), &Limits::default()).unwrap();
    assert!(base.completed && weighted.completed);
    let tip_idx = weighted.nodes.binary_search(&5).unwrap();
    let rz_base = base.frames.last().unwrap().rotation[tip_idx][2];
    let rz_weighted = weighted.frames.last().unwrap().rotation[tip_idx][2];
    assert!(rz_weighted > 0.0 && rz_weighted < 0.5 * rz_base, "2D I33 inertia must slow tip rotation: {rz_weighted:.6e} vs {rz_base:.6e}");
    assert_eq!(weighted.frames.last().unwrap().rotation[tip_idx][0], 0.0);
    assert_eq!(weighted.frames.last().unwrap().rotation[tip_idx][1], 0.0);
}

#[test]
fn cantilever_rollup_full_circle_tip_moment() {
    // Classic large-rotation elastica benchmark: a straight cantilever of length L rolled into a
    // complete 2π circle by tip moment M = 2π E I / L (Simo & Vu-Quoc 1986; Crisfield 1990).
    // At static equilibrium:
    // - tip returns to the origin (0, 0) (u_x = -L, u_y = 0);
    // - midpoint (s = L/2) sits at the crown (0, L/π);
    // - quarter-point (s = L/4) sits at (L/(2π), L/(2π)) with rotation +π/2;
    // - three-quarter-point (s = 3L/4) sits at (-L/(2π), L/(2π)) with rotation -π/2;
    // - bending moment M_z = M uniformly along all elements.
    let n_elems = 16usize;
    let length = 0.8;
    let le = length / n_elems as f64;
    let profile = BeamProfile::Rectangle { width: 0.02, height: 0.02 };
    let props = profile.properties(STEEL_NU);
    let ei = STEEL_E * props.iz;
    let m_circle = 2.0 * PI * ei / length;

    let beta_1l = 1.875_104_07f64;
    let omega1 = beta_1l * beta_1l / (length * length) * (ei / (STEEL_RHO * props.area)).sqrt();
    let t1 = 2.0 * PI / omega1;
    let t_ramp = 2.5 * t1;
    let end = 4.5 * t1;

    let mut step = ExplicitDynamic::new(end);
    step.nonlinear_geometry = true;
    step.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
    step.dt_scale = 0.8;
    step.output_interval = Some(end / 4.0);
    step.history_nodes = Some("tip".into());
    step.history_interval = Some(end / 100.0);

    let mut m = beam_model(n_elems, length, profile, [0.0, 1.0, 0.0], BeamTheory::EulerBernoulli, step);
    let free_nodes: Vec<u32> = (2..=(n_elems + 1) as u32).collect();
    m.add_set("free", Set { nodes: free_nodes, ..Set::default() }).unwrap();
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.set_boundary_condition_active("Dynamic", "clamp", true).unwrap();

    // Critical mass-proportional viscous damping on Ux/Uy via grounded dashpots damps transient
    // ringing without altering static equilibrium (v = 0 at rest) or energy conservation.
    let m_node = STEEL_RHO * props.area * le;
    let c_damp = 2.0 * omega1 * m_node;
    m.add_spring("damp_x", Spring::Dashpot { first: Target::Set("free".into()), second: None, direction: Direction::Dof(1), coefficient: c_damp })
        .unwrap();
    m.add_spring("damp_y", Spring::Dashpot { first: Target::Set("free".into()), second: None, direction: Direction::Dof(2), coefficient: c_damp })
        .unwrap();

    m.add_amplitude("ramp", Amplitude::SmoothStep { start_time: 0.0, start_value: 0.0, end_time: t_ramp, end_value: 1.0 }).unwrap();
    m.add_load("mz", Load::Moment { target: Target::Set("tip".into()), vector: [0.0, 0.0, m_circle], distribution: Distribution::Total }).unwrap();
    m.set_load_active("Dynamic", "mz", true).unwrap();
    m.set_load_amplitude("mz", Some("ramp")).unwrap();

    let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    assert!(r.completed);
    assert!(r.energy.relative_error(r.initial_kinetic) < 0.01, "roll-up energy balance {:?}", r.energy);

    let last = r.frames.last().unwrap();
    let pos = |label: u32| -> [f64; 3] {
        let idx = r.nodes.binary_search(&label).unwrap();
        let x0 = (label - 1) as f64 * le;
        let u = last.displacement[idx];
        [x0 + u[0], u[1], u[2]]
    };
    let rot_z = |label: u32| -> f64 {
        let idx = r.nodes.binary_search(&label).unwrap();
        last.rotation[idx][2]
    };

    // Tip (node 17) returns to the origin (0, 0).
    let p_tip = pos((n_elems + 1) as u32);
    assert!(p_tip[0].abs() < 0.02 * length && p_tip[1].abs() < 0.02 * length, "tip should close at origin, got {p_tip:?}");

    // Midpoint (node 9, s = L/2) sits at the top of the circle (0, L/π).
    let p_mid = pos((n_elems / 2 + 1) as u32);
    let y_crown = length / PI;
    assert!(p_mid[0].abs() < 0.02 * length && (p_mid[1] - y_crown).abs() < 0.02 * length, "midpoint {p_mid:?} vs (0, {y_crown:.4})");

    // Quarter-point (node 5, s = L/4) at (L/(2π), L/(2π)), rotation +π/2.
    let radius_c = length / (2.0 * PI);
    let p_q1 = pos((n_elems / 4 + 1) as u32);
    assert!(
        (p_q1[0] - radius_c).abs() < 0.02 * length && (p_q1[1] - radius_c).abs() < 0.02 * length,
        "quarter {p_q1:?} vs ({radius_c:.4}, {radius_c:.4})"
    );
    assert!((rot_z((n_elems / 4 + 1) as u32) - 0.5 * PI).abs() < 0.04, "quarter rot {}", rot_z((n_elems / 4 + 1) as u32));

    // Three-quarter-point (node 13, s = 3L/4) at (-L/(2π), L/(2π)), rotation -π/2.
    let p_q3 = pos((3 * n_elems / 4 + 1) as u32);
    assert!(
        (p_q3[0] + radius_c).abs() < 0.02 * length && (p_q3[1] - radius_c).abs() < 0.02 * length,
        "3/4 {p_q3:?} vs ({:.4}, {radius_c:.4})",
        -radius_c
    );
    assert!((rot_z((3 * n_elems / 4 + 1) as u32) + 0.5 * PI).abs() < 0.04, "3/4 rot {}", rot_z((3 * n_elems / 4 + 1) as u32));

    // Uniform bending moment M_z = M across all 16 beam elements.
    assert_eq!(last.beams.len(), n_elems);
    for bf in &last.beams {
        let mz_end = bf.forces.ends[1][5];
        assert!((mz_end - m_circle).abs() / m_circle < 0.03, "beam {} Mz {mz_end:.2} vs {m_circle:.2}", bf.label);
    }
}

/// Anisotropic diagonal 3D point-mass rotary inertia (`I11 != I22 != I33`) is accepted on 3D beam
/// nodes, integrates the body-frame Euler equations with distinct axis responses, and conserves
/// energy.
#[test]
fn anisotropic_diagonal_3d_rotary_inertia_is_accepted() {
    let profile = BeamProfile::Circle { radius: 0.01 };
    let mut step = ExplicitDynamic::new(1.0e-3);
    step.dt_scale = 0.8;
    step.nonlinear_geometry = true;
    step.output_interval = Some(2.0e-4);
    step.history_interval = Some(1.0e-4);
    let mut m = beam_model(2, 0.4, profile, [0.0, 1.0, 0.0], BeamTheory::Timoshenko, step);
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.set_boundary_condition_active("Dynamic", "clamp", true).unwrap();
    m.add_mass(
        "tip_aniso",
        PointMass { target: Target::Set("tip".into()), mass: Some(Mass::Isotropic(0.5)), inertia: Some([0.005, 0.04, 0.01, 0.0, 0.0, 0.0]) },
    )
    .unwrap();
    m.add_load("m_tip", Load::Moment { target: Target::Set("tip".into()), vector: [2.0, 4.0, 4.0], distribution: Distribution::Total }).unwrap();
    m.set_load_active("Dynamic", "m_tip", true).unwrap();

    let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    assert!(r.completed);
    assert!(r.energy.relative_error(r.initial_kinetic) < 0.01, "energy balance {:?}", r.energy);
    let last = r.frames.last().unwrap();
    let tip = r.nodes.binary_search(&3).unwrap();
    // Equal moments about Y and Z (4 N·m) with Iyy = 4 * Izz produce a smaller rotation about Y than Z.
    let ry = last.rotation[tip][1].abs();
    let rz = last.rotation[tip][2].abs();
    assert!(ry > 0.0 && rz > 2.0 * ry, "expected smaller rotation about heavier Y axis: ry={ry:.6e}, rz={rz:.6e}");
}

/// Mixing a beam section with an axisymmetric section in one model is refused cleanly.
#[test]
fn beam_and_axisymmetric_mix_is_refused() {
    let mut m = Model::default();
    for (label, xyz) in [(1, [0.0, 0.0, 0.0]), (2, [0.1, 0.0, 0.0]), (3, [0.1, 0.1, 0.0]), (4, [0.0, 0.1, 0.0]), (5, [0.2, 0.0, 0.0])] {
        m.set_node(label, xyz).unwrap();
    }
    m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
    m.set_element(2, ElementKind::Beam2, vec![2, 5]).unwrap();
    m.add_set("axisym", Set { elements: vec![1], ..Set::default() }).unwrap();
    m.add_set("beam", Set { elements: vec![2], ..Set::default() }).unwrap();
    m.add_material(
        "Steel",
        Material { elastic: Some(Elastic::Isotropic { young: STEEL_E, poisson: STEEL_NU }), density: Some(STEEL_RHO), ..Material::default() },
    )
    .unwrap();
    m.add_section(
        "Cyl",
        Section {
            set: "axisym".into(),
            material: "Steel".into(),
            kind: SectionKind::Axisymmetric { twist: false },
            formulation: Formulation { integration: Integration::Reduced, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    m.add_section(
        "Bar",
        Section {
            set: "beam".into(),
            material: "Steel".into(),
            kind: SectionKind::Beam { profile: BeamProfile::Rectangle { width: 0.01, height: 0.02 }, orientation: [0.0, 0.0, 1.0] },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_step(Step::new("Dynamic", Procedure::ExplicitDynamic(ExplicitDynamic::new(1.0e-5))), None).unwrap();
    let err = solve_explicit(&m, Some("Dynamic"), &Limits::default()).expect_err("beam+axisymmetric must be refused");
    assert!(matches!(err, Error::Model(_) | Error::Invalid(_)) && err.to_string().contains("cannot be mixed"), "{err:?}");
}

/// The tip of a beam at 45 degrees in the XY plane: its rotary inertia has a product of inertia in
/// global axes, so the rotations are coupled.
fn skew_beam_model(step: ExplicitDynamic) -> Model {
    let length = 0.3;
    let mut m = beam_model(1, length, BeamProfile::Rectangle { width: 0.01, height: 0.02 }, [0.0, 0.0, 1.0], BeamTheory::EulerBernoulli, step);
    let c = length / 2.0_f64.sqrt();
    m.set_node(2, [c, c, 0.0]).unwrap();
    m
}

/// With one rotation of a node held, the others do not move with a moment about the held axis, even where the
/// rotary inertia has products of inertia (the reaction takes the whole moment); at the midpoint stage of
/// nonlinear geometry too.
#[test]
fn a_held_rotation_of_a_skew_beam_node_does_not_move_the_free_rotations() {
    let moment = 3.0;
    for nonlinear in [false, true] {
        let mut step = ExplicitDynamic::new(2.0e-4);
        step.nonlinear_geometry = nonlinear;
        step.dt_scale = 0.8;
        step.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
        step.history_nodes = Some("tip".into());
        step.history_interval = Some(2.0e-5);
        let mut m = skew_beam_model(step);
        m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        m.set_boundary_condition_active("Dynamic", "clamp", true).unwrap();
        m.add_boundary_condition(
            "hold_tip",
            BoundaryCondition::Displacement { target: Target::Set("tip".into()), values: [Some(0.0), Some(0.0), Some(0.0), Some(0.0), None, None] },
        )
        .unwrap();
        m.set_boundary_condition_active("Dynamic", "hold_tip", true).unwrap();
        m.add_load("mx", Load::Moment { target: Target::Set("tip".into()), vector: [moment, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
        m.set_load_active("Dynamic", "mx", true).unwrap();
        let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
        assert!(r.completed);
        let turned = r.history.rotation.last().unwrap()[0];
        assert!(turned.iter().all(|a| a.abs() < 1.0e-12), "nonlinear {nonlinear}: the free rotations moved: {turned:?}");
        let reaction = r.history.constraint_moment.last().unwrap();
        assert!((reaction[0].abs() - moment).abs() < 1.0e-9 * moment, "nonlinear {nonlinear}: reaction {reaction:?}");
        assert!(reaction[1].abs() < 1.0e-9 * moment && reaction[2].abs() < 1.0e-9 * moment, "nonlinear {nonlinear}: reaction {reaction:?}");
    }
}

/// Under nonlinear geometry the midpoint stage keeps the held rotations: with Rx held at zero, Ry prescribed and Rz
/// free on a beam with unequal rotary inertias, a moment about X only loads the reaction, so the free Rz turn is the
/// same with and without it (the gyroscopic term would kick it if the stage let the moment spin X up).
#[test]
fn the_midpoint_stage_keeps_the_held_rotations() {
    let mut z_turn = Vec::new();
    for moment in [0.0, 5.0] {
        let mut step = ExplicitDynamic::new(2.0e-4);
        step.nonlinear_geometry = true;
        step.dt_scale = 0.8;
        step.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
        step.history_nodes = Some("tip".into());
        step.history_interval = Some(2.0e-5);
        let mut m = beam_model(1, 0.3, BeamProfile::Circle { radius: 0.01 }, [0.0, 1.0, 0.0], BeamTheory::EulerBernoulli, step);
        m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        m.set_boundary_condition_active("Dynamic", "clamp", true).unwrap();
        m.add_boundary_condition(
            "turn_tip",
            BoundaryCondition::Displacement {
                target: Target::Set("tip".into()),
                values: [Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.05), None],
            },
        )
        .unwrap();
        m.set_boundary_condition_active("Dynamic", "turn_tip", true).unwrap();
        if moment != 0.0 {
            m.add_load("mx", Load::Moment { target: Target::Set("tip".into()), vector: [moment, 0.0, 0.0], distribution: Distribution::Total })
                .unwrap();
            m.set_load_active("Dynamic", "mx", true).unwrap();
        }
        let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
        assert!(r.completed);
        let turned = r.history.rotation.last().unwrap()[0];
        assert!((turned[1] - 0.05).abs() < 1.0e-9, "Ry follows its prescribed value: {turned:?}");
        z_turn.push(turned[2]);
    }
    assert!(z_turn.iter().all(|z| z.abs() < 1.0e-12), "Rz must stay at zero with and without the moment: {z_turn:?}");
}

/// A prescribed rotation rate on a node of an inclined symmetry plane drags the other tangent rotation along from the
/// first sample on: the initial angular velocity satisfies the symmetry rows.
#[test]
fn the_initial_angular_velocity_satisfies_the_inclined_symmetry_rows() {
    let mut step = ExplicitDynamic::new(2.0e-4);
    step.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
    step.history_nodes = Some("tip".into());
    step.history_interval = Some(2.0e-5);
    let mut m = beam_model(1, 0.3, BeamProfile::Circle { radius: 0.015 }, [0.0, 1.0, 0.0], BeamTheory::Timoshenko, step);
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.set_boundary_condition_active("Dynamic", "clamp", true).unwrap();
    let plane = Symmetry::from_normal([1.0, 1.0, 0.0]).unwrap();
    m.add_boundary_condition("incl", BoundaryCondition::Symmetry { target: Target::Set("tip".into()), plane }).unwrap();
    m.set_boundary_condition_active("Dynamic", "incl", true).unwrap();
    m.add_boundary_condition(
        "turn",
        BoundaryCondition::Displacement { target: Target::Set("tip".into()), values: [None, None, None, Some(0.02), None, None] },
    )
    .unwrap();
    m.set_boundary_condition_active("Dynamic", "turn", true).unwrap();
    let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    let w = r.history.angular_velocity[0][0];
    assert!(w[0] > 0.0, "the prescribed Rx rate: {w:?}");
    assert!((w[0] - w[1]).abs() < 1.0e-9 * w[0] && w[2].abs() < 1.0e-9 * w[0], "Ry must follow Rx and Rz stay at zero at t = 0: {w:?}");
}

/// Rotational springs on a skew beam node are bounded with its coupled inverse inertia, and the beam adds
/// the springs on its nodes to its own bound; a stretched beam keeps its stiffness at the reference length.
#[test]
fn rotational_springs_on_a_skew_beam_node_are_bounded_with_the_coupled_inertia() {
    let k = 1.0e6;
    let mut step = ExplicitDynamic::new(1.0e-4);
    step.dt_scale = 0.8;
    step.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 0.0 };
    let mut m = skew_beam_model(step.clone());
    for (name, dof) in [("about_x", 4), ("about_y", 5)] {
        m.add_spring(name, Spring::Spring { first: Target::Set("tip".into()), second: None, direction: Direction::Dof(dof), stiffness: k }).unwrap();
    }
    let resolved = m.resolve().unwrap();
    let st = m.step("Dynamic").unwrap();
    let sys = System::new(&m, &resolved, st, &step, &Limits::default()).unwrap();
    // The largest eigenvalue of the XY block of the inverse inertia: the equal springs about X and Y turn the
    // node with ω² = k λmax.
    let j = sys.node_rotary_inertia(sys.node(2).unwrap()).unwrap();
    let det = j[0][0] * (j[1][1] * j[2][2] - j[1][2] * j[2][1]) - j[0][1] * (j[0][1] * j[2][2] - j[1][2] * j[0][2])
        + j[0][2] * (j[0][1] * j[1][2] - j[1][1] * j[0][2]);
    let xx = (j[1][1] * j[2][2] - j[1][2] * j[2][1]) / det;
    let yy = (j[0][0] * j[2][2] - j[0][2] * j[2][0]) / det;
    let xy = (j[0][2] * j[1][2] - j[0][1] * j[2][2]) / det;
    assert!(xy.abs() > 0.0, "the skew beam has a product of inertia");
    let lambda = 0.5 * (xx + yy + ((xx - yy).powi(2) + 4.0 * xy * xy).sqrt());
    let (link_dt, _) = sys.discrete_increment.clone().unwrap();
    assert!(link_dt <= 2.0 / (k * lambda).sqrt() * (1.0 + 1.0e-12), "link increment {link_dt:.6e} above {:.6e}", 2.0 / (k * lambda).sqrt());

    // The beam's bound carries the springs of its nodes.
    let b = &sys.beams[0];
    assert!(b.link_omega2 > 0.0);
    let bound = 2.0 / (b.omega2 + b.link_omega2).sqrt();
    assert!(bound < 2.0 / b.omega2.sqrt());
    let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    assert!(r.initial_increment <= step.dt_scale * bound * (1.0 + 1.0e-12), "{} vs {}", r.initial_increment, step.dt_scale * bound);

    // The stiffnesses are those of the reference length: stretched, the bound is the one at rest; shortened, higher.
    let rest = b.frequency_bound(b.length, false);
    assert!((rest - (b.omega2 + b.link_omega2)).abs() <= 1.0e-12 * rest);
    assert_eq!(b.frequency_bound(1.1 * b.length, false), rest);
    assert!(b.frequency_bound(0.9 * b.length, false) > rest);
}

/// The dashpots on a beam's nodes damp its stable increment: (2/ω)(√(1 + ξ²) − ξ) on the beam's bound with the springs.
#[test]
fn dashpots_on_a_beam_node_shorten_its_increment() {
    let step = ExplicitDynamic::new(1.0e-4);
    let mut m = beam_model(1, 0.3, BeamProfile::Rectangle { width: 0.01, height: 0.02 }, [0.0, 1.0, 0.0], BeamTheory::Timoshenko, step.clone());
    m.add_spring("damper", Spring::Dashpot { first: Target::Set("tip".into()), second: None, direction: Direction::Dof(2), coefficient: 1.0e5 })
        .unwrap();
    let resolved = m.resolve().unwrap();
    let st = m.step("Dynamic").unwrap();
    let sys = System::new(&m, &resolved, st, &step, &Limits::default()).unwrap();
    let b = &sys.beams[0];
    assert!(b.link_damping > 0.0);
    let undamped = 2.0 / b.frequency_bound(b.length, false).sqrt();
    assert!(b.increment(b.length, false) < undamped, "{} vs {undamped}", b.increment(b.length, false));
}

/// The output limit counts the rotations, angular velocities and the section forces of the beams: a limit just
/// under what the frames keep is refused.
#[test]
fn the_output_limit_counts_rotations_and_beam_forces() {
    let end = 2.0e-4;
    let mut step = ExplicitDynamic::new(end);
    step.nonlinear_geometry = true;
    step.output_interval = Some(end);
    step.history_interval = Some(end);
    let mut m = beam_model(4, 0.4, BeamProfile::Circle { radius: 0.01 }, [0.0, 1.0, 0.0], BeamTheory::EulerBernoulli, step);
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.set_boundary_condition_active("Dynamic", "clamp", true).unwrap();
    let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    let kept: usize = r
        .frames
        .iter()
        .map(|f| {
            3 * (f.displacement.len() + f.velocity.len() + f.rotation.len() + f.angular_velocity.len())
                + 6 * (f.stress.len() + f.strain.len())
                + 30 * f.beams.len()
        })
        .sum();
    assert!(kept > 0 && r.frames.iter().all(|f| !f.beams.is_empty() && !f.rotation.is_empty()));
    let limits = Limits { max_output_values: kept - 1, ..Limits::default() };
    let err = solve_explicit(&m, Some("Dynamic"), &limits).expect_err("the frames alone hold more than the limit");
    assert!(matches!(err, Error::Limit(_)), "{err:?}");
}

/// A beam model whose material is bilinear.
fn yielding(mut m: Model, yield_stress: f64, hardening_modulus: f64, erosion: Option<f64>) -> Model {
    let mut steel = m.material("Steel").unwrap().clone();
    steel.plastic = Some(Plastic::Bilinear { yield_stress, hardening_modulus, hardening: Hardening::Isotropic });
    steel.erosion = erosion.map(|plastic_strain| Erosion { plastic_strain });
    m.replace_material("Steel", steel).unwrap();
    m
}

/// A rectangle of an ideally plastic material bent by prescribed rotations: M/M_e = κ/κ_e to first
/// yield, 3/2 − ½ (κ_e/κ)² past it, elastic on the way back.
#[test]
fn a_plastic_beam_bends_to_its_moment_curvature_curve() {
    let (width, height, yield_stress) = (0.02, 0.04, 2.5e8);
    let mut step = ExplicitDynamic::new(1.0);
    step.nonlinear_geometry = false;
    let profile = BeamProfile::Rectangle { width, height };
    let m = yielding(beam_model(3, 0.6, profile, [0.0, 1.0, 0.0], BeamTheory::Timoshenko, step), yield_stress, 0.0, None);
    let resolved = m.resolve().unwrap();
    let step = m.step("Dynamic").unwrap();
    let Procedure::ExplicitDynamic(settings) = &step.procedure else { panic!("an explicit step") };
    let sys = System::new(&m, &resolved, step, settings, &Limits::default()).unwrap();
    let (mut state, mut ws) = (State::new(&sys), Workspace::new(&sys));
    let bulk = BulkViscosity { linear: 0.0, quadratic: 0.0 };
    let v = vec![0.0; sys.dofs()];
    let mut u = vec![0.0; sys.dofs()];
    let first = 2.0 * yield_stress / (STEEL_E * height);
    let elastic_limit = yield_stress * width * height * height / 6.0;
    let mut bend = |ratio: f64| {
        let curvature = ratio * first;
        let before = u.clone();
        for (i, x) in sys.xyz.iter().enumerate() {
            u[sys.trans_offset(i) + 2] = -0.5 * curvature * x[0] * x[0];
            u[sys.rot_offset(i).unwrap() + 1] = curvature * x[0];
        }
        let du: Vec<f64> = u.iter().zip(&before).map(|(a, b)| a - b).collect();
        internal_forces(&sys, &Motion { u: &u, du: &du, v: &v, dt: 0.01, time: 0.0, bulk: &bulk }, &mut state, &mut ws).unwrap();
        for b in &state.beams {
            for end in b.ends {
                assert!((end[4] - state.beams[0].ends[0][4]).abs() < 1e-6 * elastic_limit, "{end:?}");
                assert!([0, 1, 2, 3, 5].iter().all(|k| end[*k].abs() < 1e-6 * elastic_limit), "{end:?}");
            }
        }
        state.beams[0].ends[0][4] / elastic_limit
    };
    let mut last = 0.0;
    for k in 1..=250 {
        let ratio = f64::from(k) / 50.0;
        last = bend(ratio);
        let exact = if ratio <= 1.0 { ratio } else { 1.5 - 0.5 / (ratio * ratio) };
        assert!((last / exact - 1.0).abs() < 0.03, "κ/κ_e = {ratio}: {last} against {exact}");
    }
    eprintln!("moment at five times the yield curvature: {last:.4} M_e against 1.48");
    assert!((last / 1.48 - 1.0).abs() < 0.01, "{last}");
    for k in 1..=10 {
        let down = f64::from(k) / 10.0;
        let m = bend(5.0 - down);
        assert!((m - (last - down)).abs() < 1e-6, "unloading: {m} against {}", last - down);
    }
}

/// A cantilever of an ideally plastic rectangle whose tip is pushed to five times its deflection at
/// first yield carries its collapse load, M_p over the arm to the hinge, at the middle of the
/// element at the clamp.
#[test]
fn a_plastic_cantilever_carries_its_collapse_load() {
    let (length, count, height, yield_stress) = (1.0, 10, 0.04, 2.5e8);
    let end = 0.6;
    let mut step = ExplicitDynamic::new(end);
    step.nonlinear_geometry = false;
    step.output_interval = Some(end / 200.0);
    let profile = BeamProfile::Rectangle { width: 0.02, height };
    let mut m = yielding(beam_model(count, length, profile, [0.0, 1.0, 0.0], BeamTheory::Timoshenko, step), yield_stress, 0.0, None);
    let push = -5.0 * 2.0 * yield_stress / (STEEL_E * height) * length * length / 3.0;
    m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    let values = [None, None, Some(push), None, None, None];
    m.add_boundary_condition("push", BoundaryCondition::Displacement { target: Target::Set("tip".into()), values }).unwrap();
    for name in ["clamp", "push"] {
        m.set_boundary_condition_active("Dynamic", name, true).unwrap();
    }
    let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
    let late: Vec<f64> = r.frames.iter().filter(|f| f.time > 0.75 * end).map(|f| f.beams[0].forces.ends[0][2].abs()).collect();
    let load = late.iter().sum::<f64>() / late.len() as f64;
    let plastic_moment = yield_stress * 0.02 * height * height / 4.0;
    let want = plastic_moment / (length - 0.5 * length / count as f64);
    let last = r.frames.last().unwrap();
    eprintln!("collapse load {load:.1} against {want:.1}; plastic strains {:?}; balance {:.1e}", last.plastic_strain, r.energy.relative_error(0.0));
    assert!((load / want - 1.0).abs() < 0.03, "{load} against {want}");
    assert!(last.plastic_strain[0] > 5.0 * last.plastic_strain[2], "one hinge, at the clamp: {:?}", last.plastic_strain);
    assert!(r.energy.plastic > 0.0 && r.energy.relative_error(0.0) < 0.02, "{:?}", r.energy);
}

/// A beam stretched by 25 % has the Cauchy stress of the bilinear curve at the strain ln(l/L) on a
/// section thinned by plastic flow, as a truss has; past its erosion strain it is removed.
#[test]
fn a_plastic_beam_stretches_thins_and_tears() {
    let (yield_stress, h) = (2.5e8, 2.1e9);
    let profile = BeamProfile::Box { width: 0.03, height: 0.05, thickness: 0.004 };
    let area = profile.properties(STEEL_NU).area;
    for erosion in [None, Some(0.15)] {
        let mut step = ExplicitDynamic::new(0.01);
        step.output_interval = Some(0.005);
        let mut m = yielding(beam_model(1, 1.0, profile, [0.0, 1.0, 0.0], BeamTheory::Timoshenko, step), yield_stress, h, erosion);
        m.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
        let values = [Some(0.25), Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0)];
        m.add_boundary_condition("pull", BoundaryCondition::Displacement { target: Target::Set("tip".into()), values }).unwrap();
        for name in ["clamp", "pull"] {
            m.set_boundary_condition_active("Dynamic", name, true).unwrap();
        }
        let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
        let last = r.frames.last().unwrap();
        if let Some(limit) = erosion {
            assert!(r.completed && r.eroded.len() == 1 && last.failed[0] && last.stress[0] == [0.0; 6], "{:?}", r.eroded);
            // ln(1 + 25 t) at the plastic strain `limit`.
            let total = limit + (yield_stress + h * limit) / STEEL_E;
            assert!((r.eroded[0].time - (total.exp() - 1.0) / 25.0).abs() < 1e-4, "{:?}", r.eroded);
            continue;
        }
        let e = 1.25f64.ln();
        let want = (yield_stress + h * e) / (1.0 + h / STEEL_E);
        let force = last.beams[0].forces.ends[1][0];
        eprintln!("stretched beam: σ {:.5e} against {want:.5e}, N {force:.5e} against {:.5e}", last.stress[0][0], want * area / 1.25);
        assert!((last.stress[0][0] / want - 1.0).abs() < 1e-5);
        assert!((force / (want * area / 1.25) - 1.0).abs() < 1e-5);
        assert!((last.plastic_strain[0] - (e - want / STEEL_E)).abs() < 1e-6);
    }
}

/// A beam stretched to its erosion strain while it is twisted by θ, or while both its ends turn by φ: the energy it is reported
/// with is larger by ½ (G J/L) θ², or by 6 E I/(L (1 + Φ)) φ² with Φ = 12 E I/(G A_s L²), at that moment.
#[test]
fn a_torn_beams_energy_counts_its_twist_and_shear() {
    let end = 0.1;
    let profile = BeamProfile::Box { width: 0.03, height: 0.05, thickness: 0.004 };
    let torn = |root: [f64; 3], tip: [f64; 3]| {
        let mut step = ExplicitDynamic::new(end);
        step.dt_scale = 0.5;
        let mut m = yielding(beam_model(1, 1.0, profile, [0.0, 1.0, 0.0], BeamTheory::Timoshenko, step), 2.5e7, 0.0, Some(0.15));
        for (name, pull, turn) in [("root", 0.0, root), ("tip", 0.25, tip)] {
            let values = [Some(pull), Some(0.0), Some(0.0), Some(turn[0]), Some(turn[1]), Some(turn[2])];
            m.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values }).unwrap();
            m.set_boundary_condition_active("Dynamic", name, true).unwrap();
        }
        let r = solve_explicit(&m, Some("Dynamic"), &Limits::default()).unwrap();
        assert!(r.completed && r.eroded.len() == 1, "{:?}", r.eroded);
        (r.eroded[0].time, r.eroded[0].internal_energy)
    };
    let (time, plain) = torn([0.0; 3], [0.0; 3]);
    let (p, g) = (profile.properties(STEEL_NU), STEEL_E / (2.0 * (1.0 + STEEL_NU)));
    let bend = |inertia: f64, area: f64| 6.0 * STEEL_E * inertia / (1.0 + 12.0 * STEEL_E * inertia / (g * area));
    let (twist, turn) = ([0.5, 0.0, 0.0], [[0.0, 0.2, 0.0], [0.0, 0.0, 0.2]]);
    let cases = [
        ([0.0; 3], twist, 0.125 * g * p.torsion),
        (turn[0], turn[0], 0.04 * bend(p.iy, p.shear_z)),
        (turn[1], turn[1], 0.04 * bend(p.iz, p.shear_y)),
    ];
    for (root, tip, most) in cases {
        let (when, energy) = torn(root, tip);
        let want = most * (when / end).powi(2);
        eprintln!("torn at {when:.3e}: energy {plain:.1} and {:.1} more against {want:.1}", energy - plain);
        assert!((when / time - 1.0).abs() < 0.01, "{when} against {time}");
        assert!(((energy - plain) / want - 1.0).abs() < 0.01, "{} against {want}", energy - plain);
    }
}
