//! Verification tests for penalty contact and Coulomb friction on rigid-body slave nodes in
//! explicit dynamics (`crates/explicit/src/{contact,rigid,integrate}.rs`):
//! - deformable elastic `hex8` bar impacting a fixed rigid coupled wall (both rigid-main /
//!   deformable-secondary AND swapped deformable-main / rigid-secondary, plus general contact):
//!   contact duration `2 L / c`, plateau force `ρ c A |v₀|`, exact rigid-wall RP reaction
//!   `R_x == F_contact`, momentum reversal, rigid-element `Δt` exclusion, and energy balance;
//! - free moving rigid impactor (both equal-mass and lightweight compliance-bounded cases)
//!   striking a free deformable bar: exact linear momentum conservation `M v_r + Σ m_i v_i == M v₀`
//!   to round-off and energy conservation;
//! - eccentric impact on both a completely free rigid bar and a fixed-pivot rigid lever: exact
//!   linear and angular momentum conservation and angular impulse `I ω = d × J`;
//! - frictional sliding of a rigid slider over a deformable slab: deceleration `-μ g`, stopping
//!   time `v₀ / (μ g)`, stopping distance `v₀² / (2 μ g)`, friction dissipation `½ M v₀²`, and
//!   exact overturning torque `μ F_n h` (measured both as RP reaction moment when pitch is held
//!   and as forward pitch angle `θ_y > 0` when pitch is free);
//! - rigid-to-rigid contact refusals (pair and general, with or without unrelated deformable
//!   parts), initial-penetration adjustment and refusal, and multi-thread bit-for-bit determinism.

use fieldcraft_explicit::{Error, ExplicitResult, Limits, solve_explicit};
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

fn faces_where(m: &Model, elems: &[u32], pred: impl Fn([f64; 3]) -> bool) -> Vec<ElementFace> {
    let mut out = Vec::new();
    for &e in elems {
        let el = m.element(e).unwrap();
        for (i, local) in el.kind.faces().iter().enumerate() {
            let c = [0, 1, 2].map(|d| local.iter().map(|n| m.node(el.nodes[*n]).unwrap().xyz[d]).sum::<f64>() / local.len() as f64);
            if pred(c) {
                out.push(ElementFace { element: e, face: i as u8 + 1 });
            }
        }
    }
    out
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

fn mean_velocity(r: &ExplicitResult, nodes: &[u32]) -> [f64; 3] {
    let last = r.frames.last().unwrap();
    let mut v = [0.0; 3];
    for &lbl in nodes {
        let idx = r.nodes.binary_search(&lbl).unwrap();
        for (dst, &src) in v.iter_mut().zip(&last.velocity[idx]) {
            *dst += src / nodes.len() as f64;
        }
    }
    v
}

/// Exact lumped nodal masses for a uniform `nx × ny × nz` `hex8` grid with element mass `m_el`.
fn uniform_hex_nodal_masses(m: &Model, nodes: &[u32], x: [f64; 2], y: [f64; 2], z: [f64; 2], div: [usize; 3], rho: f64) -> Vec<(u32, f64)> {
    let dx = (x[1] - x[0]) / div[0] as f64;
    let dy = (y[1] - y[0]) / div[1] as f64;
    let dz = (z[1] - z[0]) / div[2] as f64;
    let m_el = rho * dx * dy * dz;
    let edge = |v: f64, bounds: [f64; 2]| -> f64 { if (v - bounds[0]).abs() < 1e-12 || (v - bounds[1]).abs() < 1e-12 { 1.0 } else { 2.0 } };
    nodes
        .iter()
        .map(|&lbl| {
            let p = m.node(lbl).unwrap().xyz;
            let mult = edge(p[0], x) * edge(p[1], y) * edge(p[2], z);
            (lbl, (m_el / 8.0) * mult)
        })
        .collect()
}

/// 1. Deformable elastic `hex8` bar impacting a fixed rigid coupled wall block (non-matching face,
///    dummy `E = 1e11` excluded from `Δt`): tested for rigid-main/deformable-secondary, swapped
///    deformable-main/rigid-secondary, and general contact.
#[test]
fn deformable_bar_impacts_fixed_rigid_wall_in_both_pair_orders_and_general() {
    #[derive(Clone, Copy, Debug)]
    enum Mode {
        RigidMain,
        DeformableMain,
        General,
    }

    let (e_bar, rho_bar, l_bar, w_bar, v0) = (1.0e4_f64, 1.0_f64, 2.0_f64, 0.1_f64, 0.1_f64);
    let c_wave = (e_bar / rho_bar).sqrt();
    let duration = 2.0 * l_bar / c_wave; // 0.04 s
    let plateau = rho_bar * c_wave * w_bar * w_bar * v0; // 0.1 N
    let end = 0.07;

    let run = |mode: Mode| -> (ExplicitResult, Vec<u32>) {
        let mut m = Model::default();
        // Non-matching coarse fixed rigid wall at x ∈ [-0.5, 0.0] with dummy E = 1e11.
        let (wall_nodes, wall_elems) = add_hex_block(&mut m, 1, 1, [-0.5, 0.0], [-0.1, 0.2], [-0.1, 0.2], [1, 1, 1]);
        // Deformable elastic bar at x ∈ [0.0, 2.0], 80 × 1 × 1 hex8.
        let (bar_nodes, bar_elems) = add_hex_block(&mut m, 100, 100, [0.0, l_bar], [0.0, w_bar], [0.0, w_bar], [80, 1, 1]);
        m.add_set("wall", Set { nodes: wall_nodes, elements: wall_elems.clone(), ..Set::default() }).unwrap();
        m.add_set("bar", Set { nodes: bar_nodes.clone(), elements: bar_elems.clone(), ..Set::default() }).unwrap();
        let wall_face = faces_where(&m, &wall_elems, |c| c[0].abs() < 1e-9);
        let bar_front = faces_where(&m, &bar_elems, |c| c[0].abs() < 1e-9);
        m.add_set("wall_face", Set { faces: wall_face, ..Set::default() }).unwrap();
        m.add_set("bar_front", Set { faces: bar_front, ..Set::default() }).unwrap();

        m.add_material("WallMat", isotropic_material(1.0e11, 0.25, 1.0)).unwrap();
        m.add_material("BarMat", isotropic_material(e_bar, 0.0, rho_bar)).unwrap();
        m.add_section("WallSec", reduced_solid_section("wall", "WallMat")).unwrap();
        m.add_section("BarSec", reduced_solid_section("bar", "BarMat")).unwrap();

        m.add_reference_point("WallRP", ReferencePoint { xyz: [-0.25, 0.05, 0.05], label: 0 }).unwrap();
        m.add_coupling(
            "WallRig",
            Coupling { reference_point: "WallRP".into(), set: "wall".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() },
        )
        .unwrap();
        m.add_boundary_condition("FixWall", BoundaryCondition::Fixed { target: Target::ReferencePoint("WallRP".into()) }).unwrap();

        match mode {
            Mode::RigidMain => {
                m.add_contact("Hit", Contact::new(ContactSurfaces::Pair { main: "wall_face".into(), secondary: "bar_front".into() })).unwrap();
            }
            Mode::DeformableMain => {
                m.add_contact("Hit", Contact::new(ContactSurfaces::Pair { main: "bar_front".into(), secondary: "wall_face".into() })).unwrap();
            }
            Mode::General => {
                m.add_contact("Hit", Contact::new(ContactSurfaces::General { surface: None })).unwrap();
            }
        }

        let mut ed = ExplicitDynamic::new(end);
        ed.dt_scale = 0.9;
        ed.max_increments = 2000;
        ed.output_interval = Some(end / 4.0);
        ed.history_interval = Some(end / 400.0);
        ed.initial_velocities = vec![InitialVelocity { set: "bar".into(), velocity: [-v0, 0.0, 0.0] }];
        ed.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 1.5 };
        m.add_step(Step::new("Impact", Procedure::ExplicitDynamic(ed)), None).unwrap();
        m.set_boundary_condition_active("Impact", "FixWall", true).unwrap();

        let r = solve_explicit(&m, Some("Impact"), &Limits::default()).unwrap();
        assert!(r.completed, "{mode:?}: {:?}", r.warnings);
        (r, bar_nodes)
    };

    let (r_rm, bar_nodes) = run(Mode::RigidMain);
    let (r_dm, _) = run(Mode::DeformableMain);
    let (r_gen, _) = run(Mode::General);

    for (label, r) in [("rigid-main", &r_rm), ("deformable-main", &r_dm), ("general", &r_gen)] {
        // Rigid wall E = 1e11 must NOT control Δt.
        assert!(r.initial_increment > 1.0e-4, "{label}: rigid wall E leaked into Δt = {}", r.initial_increment);
        assert!(r.increments < 600, "{label}: unexpected increment count {}", r.increments);
        assert_eq!(r.reference_points.len(), 1);
        assert_eq!(r.reference_points[0].displacement, [0.0; 6], "{label}: fixed rigid wall moved");
        assert_eq!(r.reference_points[0].velocity, [0.0; 3], "{label}: fixed rigid wall has velocity");
        // Rigid wall element (label 1) carries identically zero stress across every frame.
        let wall_el_idx = r.elements.binary_search(&1).unwrap();
        for frame in &r.frames {
            assert_eq!(frame.stress[wall_el_idx], [0.0; 6], "{label}: rigid wall element carried stress");
        }

        // Contact duration and plateau force match 1D elastic wave theory.
        let cs = &r.contacts[0];
        let first = cs.first_contact.unwrap();
        let last = cs.last_contact.unwrap();
        assert!(first < 0.02 * duration, "{label}: contact started late at {first}");
        assert!(((last - first) - duration).abs() < 0.08 * duration, "{label}: duration {} vs {duration}", last - first);
        let mid_forces: Vec<f64> = r
            .history
            .time
            .iter()
            .zip(&r.history.contact_force)
            .filter(|(t, _)| **t > 0.25 * duration && **t < 0.75 * duration)
            .map(|(_, cf)| cf[0])
            .collect();
        let mean_f = mid_forces.iter().sum::<f64>() / mid_forces.len() as f64;
        assert!((mean_f - plateau).abs() < 0.03 * plateau, "{label}: plateau force {mean_f} vs {plateau}");

        // Rigid wall RP reaction equals the contact normal force at every single history sample!
        for ((cf, rps), cforce) in r.history.contact_force.iter().zip(&r.history.reference_points).zip(&r.history.constraint_force) {
            let fn_ = cf[0];
            let rx = rps[0].reaction[0];
            assert!((rx - fn_).abs() < 1e-11 * plateau.max(1.0), "{label}: RP reaction {rx} != contact force {fn_}");
            assert!((cforce[0] - rx).abs() < 1e-11 * plateau.max(1.0), "{label}: constraint_force {} != RP reaction {rx}", cforce[0]);
            assert!(
                rps[0].reaction[1].abs() < 1e-12 && rps[0].reaction[2].abs() < 1e-12,
                "{label}: spurious transverse reaction {:?}",
                rps[0].reaction
            );
        }

        // Exact momentum reversal & energy conservation after separation.
        let v_bar = mean_velocity(r, &bar_nodes);
        assert!((v_bar[0] - v0).abs() < 0.02 * v0, "{label}: rebound velocity {} vs {v0}", v_bar[0]);
        assert!(v_bar[1].abs() < 1e-12 && v_bar[2].abs() < 1e-12);
        let ke_ratio = r.energy.kinetic / r.initial_kinetic;
        assert!(ke_ratio > 0.97 && ke_ratio <= 1.0 + 1e-6, "{label}: KE ratio {ke_ratio}");
        assert!(r.energy.contact.abs() < 0.01 * r.initial_kinetic, "{label}: residual contact energy {}", r.energy.contact);
        assert!(r.energy.relative_error(r.initial_kinetic) < 0.005, "{label}: energy balance {:.3e}", r.energy.relative_error(r.initial_kinetic));
    }

    // Main/secondary swap symmetry: RigidMain and DeformableMain produce matching responses to round-off.
    assert!((r_rm.contacts[0].peak_force - r_dm.contacts[0].peak_force).abs() < 1e-11);
    assert!((r_rm.contacts[0].last_contact.unwrap() - r_dm.contacts[0].last_contact.unwrap()).abs() < 1e-12);
    assert!((mean_velocity(&r_rm, &bar_nodes)[0] - mean_velocity(&r_dm, &bar_nodes)[0]).abs() < 1e-11);
}

/// 2. Free moving rigid impactor striking a free deformable elastic bar: verifies exact linear
///    momentum conservation `M v_r + Σ m_i v_i == M v₀` to round-off and energy balance for both
///    equal-mass and lightweight (rigid-compliance-stabilized) impactors.
#[test]
fn free_moving_rigid_impactor_strikes_deformable_bar_conserving_momentum_and_energy() {
    let (e_bar, rho_bar, l_bar, w_bar, v0) = (1.0e4_f64, 1.0_f64, 2.0_f64, 0.1_f64, 0.2_f64);
    for (case, rho_rig) in [("equal-mass", 4.0_f64), ("light-impactor", 0.1_f64)] {
        let mut m = Model::default();
        let (imp_nodes, imp_elems) = add_hex_block(&mut m, 1, 1, [-0.5, 0.0], [0.0, w_bar], [0.0, w_bar], [1, 1, 1]);
        let (bar_nodes, bar_elems) = add_hex_block(&mut m, 100, 100, [0.0, l_bar], [0.0, w_bar], [0.0, w_bar], [40, 1, 1]);
        m.add_set("imp", Set { nodes: imp_nodes, elements: imp_elems.clone(), ..Set::default() }).unwrap();
        m.add_set("bar", Set { nodes: bar_nodes.clone(), elements: bar_elems.clone(), ..Set::default() }).unwrap();
        let imp_face = faces_where(&m, &imp_elems, |c| c[0].abs() < 1e-9);
        let bar_front = faces_where(&m, &bar_elems, |c| c[0].abs() < 1e-9);
        m.add_set("imp_face", Set { faces: imp_face, ..Set::default() }).unwrap();
        m.add_set("bar_front", Set { faces: bar_front, ..Set::default() }).unwrap();

        m.add_material("RigMat", isotropic_material(1.0e11, 0.25, rho_rig)).unwrap();
        m.add_material("BarMat", isotropic_material(e_bar, 0.0, rho_bar)).unwrap();
        m.add_section("ImpSec", reduced_solid_section("imp", "RigMat")).unwrap();
        m.add_section("BarSec", reduced_solid_section("bar", "BarMat")).unwrap();

        m.add_reference_point("ImpRP", ReferencePoint { xyz: [-0.25, 0.05, 0.05], label: 0 }).unwrap();
        m.add_coupling("ImpRig", Coupling { reference_point: "ImpRP".into(), set: "imp".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
            .unwrap();
        m.add_contact("Strike", Contact::new(ContactSurfaces::Pair { main: "imp_face".into(), secondary: "bar_front".into() })).unwrap();

        let end = 0.08;
        let mut ed = ExplicitDynamic::new(end);
        ed.dt_scale = 0.9;
        ed.max_increments = 2000;
        ed.output_interval = Some(end / 4.0);
        ed.history_interval = Some(end / 200.0);
        ed.initial_velocities = vec![InitialVelocity { set: "imp".into(), velocity: [v0, 0.0, 0.0] }];
        ed.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 1.5 };
        m.add_step(Step::new("Impact", Procedure::ExplicitDynamic(ed)), None).unwrap();

        let r = solve_explicit(&m, Some("Impact"), &Limits::default()).unwrap();
        assert!(r.completed, "{case}: {:?}", r.warnings);
        let m_rig = rho_rig * 0.5 * w_bar * w_bar;
        let p0 = m_rig * v0;
        assert!((r.reference_points[0].mass - m_rig).abs() < 1e-12);
        assert!(r.contacts[0].peak_force > 0.0, "{case}: expected active contact");
        assert!(r.contacts[0].last_contact.unwrap() < end * 0.9, "{case}: impactor should separate before end");

        // Exact linear momentum conservation across every history sample.
        for p in &r.history.momentum {
            assert!((p[0] - p0).abs() < 1e-12 * p0, "{case}: momentum P_x = {} drifted from {p0}", p[0]);
            assert!(p[1].abs() < 1e-12 * p0 && p[2].abs() < 1e-12 * p0, "{case}: transverse momentum {p:?}");
        }

        // Independently sum M_rig v_rig + Σ m_i v_i from the final frame.
        let last = r.frames.last().unwrap();
        let bar_masses = uniform_hex_nodal_masses(&m, &bar_nodes, [0.0, l_bar], [0.0, w_bar], [0.0, w_bar], [40, 1, 1], rho_bar);
        let p_bar_x: f64 = bar_masses
            .iter()
            .map(|&(lbl, mn)| {
                let idx = r.nodes.binary_search(&lbl).unwrap();
                mn * last.velocity[idx][0]
            })
            .sum();
        let p_rig_x = m_rig * r.reference_points[0].velocity[0];
        assert!((p_rig_x + p_bar_x - p0).abs() < 1e-12 * p0, "{case}: frame momentum {} + {} != {p0}", p_rig_x, p_bar_x);
        assert!(p_bar_x > 0.0, "{case}: deformable bar must gain positive momentum");
        assert!(r.reference_points[0].velocity[0] < v0, "{case}: rigid impactor must decelerate");
        // Bound the energy-balance residual by the central-difference velocity offset
        // (Δt²/8) Fᵀ M⁻¹ F from the run's peak contact force, time increment, and contacting
        // masses (rigid impactor plus the four symmetrically loaded bar front-face nodes).
        let f_peak = r.contacts[0].peak_force;
        let dt = r.initial_increment;
        let m_bar_front: f64 = bar_masses.iter().filter(|&&(lbl, _)| m.node(lbl).unwrap().xyz[0].abs() < 1e-9).map(|&(_, mn)| mn).sum();
        let cd_offset = (dt * dt / 8.0) * f_peak * f_peak * (1.0 / m_rig + 1.0 / m_bar_front);
        assert!(
            r.energy.balance.abs() <= cd_offset,
            "{case}: |energy balance| {:.3e} exceeds central-difference offset {:.3e} (rel {:.3e})",
            r.energy.balance.abs(),
            cd_offset,
            r.energy.relative_error(r.initial_kinetic)
        );
    }
}

/// 3. Eccentric impact of a deformable striker hitting off-center at lever arm `d` on (a) a
///    completely free rigid bar and (b) a fixed-pivot rigid lever: verifies linear and angular
///    momentum conservation and exact angular impulse `I_z ω_z = -d J_x`.
#[test]
fn eccentric_impact_on_free_and_pivoted_rigid_body_matches_angular_impulse() {
    let d_arm = 0.6_f64;
    let v0 = 1.0_f64;
    let (rho_t, rho_s, e_s) = (100.0_f64, 200.0_f64, 2.0e5_f64);

    let build_and_run = |pivoted: bool| -> (Model, ExplicitResult, Vec<u32>, Vec<u32>) {
        let mut m = Model::default();
        // Rigid target bar: x ∈ [0, 0.2], y ∈ [-1, 1], z ∈ [-0.1, 0.1], 1 × 4 × 1 hex8, CoM at (0.1, 0, 0).
        let (t_nodes, t_elems) = add_hex_block(&mut m, 1, 1, [0.0, 0.2], [-1.0, 1.0], [-0.1, 0.1], [1, 4, 1]);
        // Narrow deformable elastic striker hitting strictly inside the top-right face y ∈ [0.55, 0.65], z ∈ [-0.05, 0.05].
        let (s_nodes, s_elems) = add_hex_block(&mut m, 100, 100, [-0.4, 0.0], [0.55, 0.65], [-0.05, 0.05], [16, 1, 1]);
        m.add_set("target", Set { nodes: t_nodes.clone(), elements: t_elems.clone(), ..Set::default() }).unwrap();
        m.add_set("striker", Set { nodes: s_nodes.clone(), elements: s_elems.clone(), ..Set::default() }).unwrap();
        let target_left = faces_where(&m, &t_elems, |c| c[0].abs() < 1e-9);
        let striker_right = faces_where(&m, &s_elems, |c| c[0].abs() < 1e-9);
        m.add_set("target_left", Set { faces: target_left, ..Set::default() }).unwrap();
        m.add_set("striker_right", Set { faces: striker_right, ..Set::default() }).unwrap();

        m.add_material("RigMat", isotropic_material(1.0e11, 0.25, rho_t)).unwrap();
        m.add_material("StrMat", isotropic_material(e_s, 0.0, rho_s)).unwrap();
        m.add_section("TargetSec", reduced_solid_section("target", "RigMat")).unwrap();
        m.add_section("StrikerSec", reduced_solid_section("striker", "StrMat")).unwrap();

        m.add_reference_point("TargetRP", ReferencePoint { xyz: [0.1, 0.0, 0.0], label: 0 }).unwrap();
        m.add_coupling(
            "TargetRig",
            Coupling { reference_point: "TargetRP".into(), set: "target".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() },
        )
        .unwrap();
        m.add_contact("OffCenter", Contact::new(ContactSurfaces::Pair { main: "target_left".into(), secondary: "striker_right".into() })).unwrap();

        let end = 0.06;
        let mut ed = ExplicitDynamic::new(end);
        ed.dt_scale = 0.8;
        ed.max_increments = 2000;
        ed.output_interval = Some(end / 2.0);
        ed.history_interval = Some(end / 300.0);
        ed.initial_velocities = vec![InitialVelocity { set: "striker".into(), velocity: [v0, 0.0, 0.0] }];
        ed.bulk_viscosity = BulkViscosity { linear: 0.0, quadratic: 1.5 };
        m.add_step(Step::new("Hit", Procedure::ExplicitDynamic(ed)), None).unwrap();

        if pivoted {
            m.add_boundary_condition(
                "Hinge",
                BoundaryCondition::Displacement {
                    target: Target::ReferencePoint("TargetRP".into()),
                    values: [Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0), None],
                },
            )
            .unwrap();
            m.set_boundary_condition_active("Hit", "Hinge", true).unwrap();
        }

        let r = solve_explicit(&m, Some("Hit"), &Limits::default()).unwrap();
        assert!(r.completed, "pivoted={pivoted}: {:?}", r.warnings);
        (m, r, t_nodes, s_nodes)
    };

    // Part A: completely free rigid bar.
    let (m_free, r_free, t_nodes, s_nodes) = build_and_run(false);
    let t_masses = uniform_hex_nodal_masses(&m_free, &t_nodes, [0.0, 0.2], [-1.0, 1.0], [-0.1, 0.1], [1, 4, 1], rho_t);
    let s_masses = uniform_hex_nodal_masses(&m_free, &s_nodes, [-0.4, 0.0], [0.55, 0.65], [-0.05, 0.05], [16, 1, 1], rho_s);
    let m_target: f64 = t_masses.iter().map(|&(_, mn)| mn).sum();
    let m_striker: f64 = s_masses.iter().map(|&(_, mn)| mn).sum();
    let iz_target: f64 = t_masses
        .iter()
        .map(|&(lbl, mn)| {
            let p = m_free.node(lbl).unwrap().xyz;
            let (rx, ry) = (p[0] - 0.1, p[1]);
            mn * (rx * rx + ry * ry)
        })
        .sum();
    assert!((r_free.reference_points[0].mass - m_target).abs() < 1e-12);
    assert!(r_free.contacts[0].last_contact.unwrap() < 0.05, "free impact should separate before end");

    // Exact linear momentum conservation across all samples.
    let p0 = m_striker * v0;
    for p in &r_free.history.momentum {
        assert!((p[0] - p0).abs() < 1e-12 * p0, "free eccentric P_x = {} vs {p0}", p[0]);
        assert!(p[1].abs() < 1e-12 * p0 && p[2].abs() < 1e-12 * p0);
    }

    // Exact total angular momentum conservation about initial CoM O = (0.1, 0, 0).
    let lz0 = -d_arm * m_striker * v0;
    let rp_free = &r_free.reference_points[0];
    let last_free = r_free.frames.last().unwrap();
    let lz_rigid = iz_target * rp_free.angular_velocity[2]
        + m_target * (rp_free.displacement[0] * rp_free.velocity[1] - rp_free.displacement[1] * rp_free.velocity[0]);
    let lz_striker: f64 = s_masses
        .iter()
        .map(|&(lbl, mn)| {
            let idx = r_free.nodes.binary_search(&lbl).unwrap();
            let p0_n = m_free.node(lbl).unwrap().xyz;
            let u = last_free.displacement[idx];
            let v = last_free.velocity[idx];
            let (rx, ry) = (p0_n[0] + u[0] - 0.1, p0_n[1] + u[1]);
            mn * (rx * v[1] - ry * v[0])
        })
        .sum();
    let lz_end = lz_rigid + lz_striker;
    assert!((lz_end - lz0).abs() < 1e-3 * lz0.abs(), "angular momentum L_z = {lz_end:.6} vs initial {lz0:.6}");

    // Angular impulse relation on the rigid bar: ω_z ≈ -d * J_x / I_z with J_x = M_target * v_{c,x}.
    let j_x = m_target * rp_free.velocity[0];
    let wz_expected = -d_arm * j_x / iz_target;
    assert!(rp_free.angular_velocity[2] < -0.1, "expected significant spin, got {}", rp_free.angular_velocity[2]);
    assert!(
        (rp_free.angular_velocity[2] - wz_expected).abs() < 0.03 * wz_expected.abs(),
        "free eccentric ω_z = {:.6} vs -d J_x / I_z = {wz_expected:.6}",
        rp_free.angular_velocity[2]
    );
    assert!(r_free.energy.relative_error(r_free.initial_kinetic) < 2e-3);

    // Part B: fixed-pivot rigid lever at O = (0.1, 0, 0), only Rz free.
    let (_, r_piv, _, _) = build_and_run(true);
    let rp_piv = &r_piv.reference_points[0];
    for k in 0..3 {
        assert!(rp_piv.displacement[k].abs() < 1e-13, "pivot drifted on axis {k}: {}", rp_piv.displacement[k]);
    }
    // Integrate contact normal impulse ∫ F_c dt from history and verify I_z |ω_z| ≈ d ∫ F_c dt.
    let mut impulse_c = 0.0;
    for w in r_piv.history.time.windows(2).zip(r_piv.history.contact_force.windows(2)) {
        let dt = w.0[1] - w.0[0];
        impulse_c += 0.5 * dt * (w.1[0][0] + w.1[1][0]);
    }
    let wz_piv_expected = -d_arm * impulse_c / iz_target;
    assert!(
        (rp_piv.angular_velocity[2] - wz_piv_expected).abs() < 0.03 * wz_piv_expected.abs(),
        "pivoted ω_z = {:.6} vs -d ∫F_c dt / I_z = {wz_piv_expected:.6}",
        rp_piv.angular_velocity[2]
    );
    assert!(r_piv.energy.relative_error(r_piv.initial_kinetic) < 2e-3);
}

/// 4. Frictional sliding of a rigid slider over a fixed-base deformable slab under gravity:
/// - with pitch constrained at the CoM RP, verifies exact `-μ g` deceleration, stopping time
///   `v₀ / (μ g)`, stopping distance `v₀² / (2 μ g)`, friction dissipation `½ M v₀²`, and
///   exact overturning reaction torque `R_My = -μ M g h`;
/// - with pitch `Ry` free, verifies that Coulomb friction induces positive forward pitch `θ_y > 0`
///   from the overturning torque `+μ F_n h`, whereas `μ = 0` keeps zero pitch and constant speed.
#[test]
fn frictional_rigid_slider_on_deformable_slab_deceleration_and_overturning_torque() {
    let (v0, g, mu, w_slider, h_com) = (3.0_f64, 10.0_f64, 0.3_f64, 0.6_f64, 0.4_f64);
    let m_slider = w_slider * w_slider * (2.0 * h_com) * 1.0; // 0.288 kg

    let run = |friction: Friction, hold_pitch: bool, end: f64| -> ExplicitResult {
        let mut m = Model::default();
        let (slab_nodes, slab_elems) = add_hex_block(&mut m, 1, 1, [-0.5, 4.0], [-0.5, 1.5], [-0.5, 0.0], [9, 4, 1]);
        let (slider_nodes, slider_elems) = add_hex_block(&mut m, 1000, 1000, [0.0, w_slider], [0.0, w_slider], [0.0, 2.0 * h_com], [2, 2, 1]);
        m.add_set("slab", Set { nodes: slab_nodes.clone(), elements: slab_elems.clone(), ..Set::default() }).unwrap();
        m.add_set("slider", Set { nodes: slider_nodes, elements: slider_elems.clone(), ..Set::default() }).unwrap();
        let slab_base: Vec<u32> = slab_nodes.into_iter().filter(|&l| (m.node(l).unwrap().xyz[2] + 0.5).abs() < 1e-9).collect();
        m.add_set("slab_base", Set { nodes: slab_base, ..Set::default() }).unwrap();
        let slab_top = faces_where(&m, &slab_elems, |c| c[2].abs() < 1e-9);
        let slider_bot = faces_where(&m, &slider_elems, |c| c[2].abs() < 1e-9);
        m.add_set("slab_top", Set { faces: slab_top, ..Set::default() }).unwrap();
        m.add_set("slider_bot", Set { faces: slider_bot, ..Set::default() }).unwrap();

        // Zero Poisson ratio on the slab decouples horizontal friction traction from vertical slab heave.
        m.add_material("SlabMat", isotropic_material(1.0e5, 0.0, 1.0)).unwrap();
        m.add_material("SliderMat", isotropic_material(1.0e10, 0.3, 1.0)).unwrap();
        m.add_section("SlabSec", reduced_solid_section("slab", "SlabMat")).unwrap();
        m.add_section("SliderSec", reduced_solid_section("slider", "SliderMat")).unwrap();

        m.add_reference_point("SliderRP", ReferencePoint { xyz: [0.5 * w_slider, 0.5 * w_slider, h_com], label: 0 }).unwrap();
        m.add_coupling(
            "SlideRig",
            Coupling { reference_point: "SliderRP".into(), set: "slider".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() },
        )
        .unwrap();
        m.add_contact(
            "Slide",
            Contact { friction, ..Contact::new(ContactSurfaces::Pair { main: "slab_top".into(), secondary: "slider_bot".into() }) },
        )
        .unwrap();

        m.add_boundary_condition("FixSlab", BoundaryCondition::Fixed { target: Target::Set("slab_base".into()) }).unwrap();
        let ry_hold = if hold_pitch { Some(0.0) } else { None };
        m.add_boundary_condition(
            "Guide",
            BoundaryCondition::Displacement {
                target: Target::ReferencePoint("SliderRP".into()),
                values: [None, Some(0.0), None, Some(0.0), ry_hold, Some(0.0)],
            },
        )
        .unwrap();
        m.add_load("Weight", Load::Gravity { acceleration: [0.0, 0.0, -g], set: Some("slider".into()) }).unwrap();

        let mut ed = ExplicitDynamic::new(end);
        ed.dt_scale = 0.9;
        ed.max_increments = 5000;
        ed.output_interval = Some(end / 4.0);
        ed.history_interval = Some(end / 400.0);
        ed.initial_velocities = vec![InitialVelocity { set: "slider".into(), velocity: [v0, 0.0, 0.0] }];
        m.add_step(Step::new("Slide", Procedure::ExplicitDynamic(ed)), None).unwrap();
        m.set_boundary_condition_active("Slide", "FixSlab", true).unwrap();
        m.set_boundary_condition_active("Slide", "Guide", true).unwrap();
        m.set_load_active("Slide", "Weight", true).unwrap();

        let r = solve_explicit(&m, Some("Slide"), &Limits::default()).unwrap();
        assert!(r.completed, "{:?}", r.warnings);
        r
    };

    // Part A: pitch held — exact stopping kinematics, friction work, and overturning torque reaction.
    let t_stop_exact = v0 / (mu * g); // 1.0 s
    let d_stop_exact = v0 * v0 / (2.0 * mu * g); // 1.5 m
    let r_held = run(Friction::coulomb(mu), true, 1.25 * t_stop_exact);
    let rp_end = &r_held.reference_points[0];
    let dist = rp_end.displacement[0];
    let t_stop = r_held
        .history
        .time
        .iter()
        .zip(&r_held.history.reference_points)
        .find(|(_, rps)| rps[0].velocity[0] < 0.01 * v0)
        .map_or(f64::NAN, |(t, _)| *t);
    assert!((t_stop - t_stop_exact).abs() < 0.025 * t_stop_exact, "stop time {t_stop:.4} vs {t_stop_exact:.4}");
    assert!((dist - d_stop_exact).abs() < 0.025 * d_stop_exact, "stop distance {dist:.4} vs {d_stop_exact:.4}");
    let ke0 = 0.5 * m_slider * v0 * v0;
    assert!((r_held.energy.friction - ke0).abs() < 0.04 * ke0, "friction dissipation {} vs {ke0}", r_held.energy.friction);
    assert!(r_held.energy.relative_error(r_held.initial_kinetic) < 0.01);

    // Overturning reaction torque R_My about CoM during steady sliding must match -μ M g h.
    let want_rmy = -mu * m_slider * g * h_com; // -0.3456 N·m
    let steady_rmy: Vec<f64> = r_held
        .history
        .time
        .iter()
        .zip(&r_held.history.reference_points)
        .filter(|(t, _)| **t >= 0.15 && **t <= 0.75)
        .map(|(_, rps)| rps[0].reaction[4])
        .collect();
    let mean_rmy = steady_rmy.iter().sum::<f64>() / steady_rmy.len() as f64;
    assert!((mean_rmy - want_rmy).abs() < 0.08 * want_rmy.abs(), "mean overturning torque reaction R_My = {mean_rmy:.4} vs {want_rmy:.4}");

    // Part B: pitch Ry free — friction induces positive mean forward pitch θ_y > 0 while frictionless stays flat.
    let r_pitch = run(Friction::coulomb(mu), false, 0.4);
    let r_free = run(Friction::NONE, false, 0.4);
    let vx_want = v0 - mu * g * 0.4; // 1.8 m/s
    assert!(
        (r_pitch.reference_points[0].velocity[0] - vx_want).abs() < 0.04 * v0,
        "free-pitch velocity {} vs {vx_want}",
        r_pitch.reference_points[0].velocity[0]
    );
    let pitch_samples: Vec<f64> = r_pitch
        .history
        .time
        .iter()
        .zip(&r_pitch.history.reference_points)
        .filter(|(t, _)| **t >= 0.1)
        .map(|(_, rps)| rps[0].displacement[4])
        .collect();
    let mean_pitch = pitch_samples.iter().sum::<f64>() / pitch_samples.len() as f64;
    assert!(mean_pitch > 2.0e-4, "expected positive mean forward pitch θ_y > 2e-4, got {mean_pitch:.4e}");
    assert!(r_pitch.energy.relative_error(r_pitch.initial_kinetic) < 0.01);
    assert!((r_free.reference_points[0].velocity[0] - v0).abs() < 0.01 * v0);
    let free_pitch_samples: Vec<f64> =
        r_free.history.time.iter().zip(&r_free.history.reference_points).filter(|(t, _)| **t >= 0.1).map(|(_, rps)| rps[0].displacement[4]).collect();
    let mean_free_pitch = free_pitch_samples.iter().sum::<f64>() / free_pitch_samples.len() as f64;
    assert!(mean_free_pitch.abs() < 1e-5, "frictionless slider should not pitch: {mean_free_pitch:.4e}");
}

/// 5. Rigid-to-rigid contact refusals (naming the contact), initial-penetration adjustment on the
///    deformable surface without distorting rigid bodies (plus refusal on unadjustable rigid overlaps),
///    and bit-for-bit multi-thread determinism (`threads: 1` vs `threads: 4`).
#[test]
fn rigid_contact_refusals_initial_penetration_and_thread_determinism() {
    let two_rigid_cubes = |with_unrelated_deformable: bool| -> Model {
        let mut m = Model::default();
        let (n1, e1) = add_hex_block(&mut m, 1, 1, [0.0, 1.0], [0.0, 1.0], [0.0, 1.0], [1, 1, 1]);
        let (n2, e2) = add_hex_block(&mut m, 100, 100, [0.0, 1.0], [0.0, 1.0], [1.0, 2.0], [1, 1, 1]);
        m.add_set("b1", Set { nodes: n1, elements: e1.clone(), ..Set::default() }).unwrap();
        m.add_set("b2", Set { nodes: n2, elements: e2.clone(), ..Set::default() }).unwrap();
        let f1 = faces_where(&m, &e1, |c| (c[2] - 1.0).abs() < 1e-9);
        let f2 = faces_where(&m, &e2, |c| (c[2] - 1.0).abs() < 1e-9);
        let mut both_faces = f1.clone();
        both_faces.extend(&f2);
        m.add_set("f1", Set { faces: f1, ..Set::default() }).unwrap();
        m.add_set("f2", Set { faces: f2, ..Set::default() }).unwrap();
        m.add_set("rig_faces", Set { faces: both_faces, ..Set::default() }).unwrap();
        m.add_material("Mat", isotropic_material(1.0e6, 0.3, 100.0)).unwrap();
        m.add_section("S1", reduced_solid_section("b1", "Mat")).unwrap();
        m.add_section("S2", reduced_solid_section("b2", "Mat")).unwrap();
        m.add_reference_point("RP1", ReferencePoint { xyz: [0.5, 0.5, 0.5], label: 0 }).unwrap();
        m.add_reference_point("RP2", ReferencePoint { xyz: [0.5, 0.5, 1.5], label: 0 }).unwrap();
        m.add_coupling("C1", Coupling { reference_point: "RP1".into(), set: "b1".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() }).unwrap();
        m.add_coupling("C2", Coupling { reference_point: "RP2".into(), set: "b2".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() }).unwrap();
        if with_unrelated_deformable {
            let (n3, e3) = add_hex_block(&mut m, 200, 200, [5.0, 6.0], [0.0, 1.0], [0.0, 1.0], [1, 1, 1]);
            m.add_set("def", Set { nodes: n3, elements: e3, ..Set::default() }).unwrap();
            m.add_section("S3", reduced_solid_section("def", "Mat")).unwrap();
        }
        let mut ed = ExplicitDynamic::new(0.01);
        ed.output_interval = Some(0.01);
        ed.history_interval = Some(0.01);
        m.add_step(Step::new("Run", Procedure::ExplicitDynamic(ed)), None).unwrap();
        m
    };

    // 5a. Rigid-to-rigid Pair (no deformable parts in model).
    {
        let mut m = two_rigid_cubes(false);
        m.add_contact("RigPair", Contact::new(ContactSurfaces::Pair { main: "f1".into(), secondary: "f2".into() })).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("rigid-to-rigid") && e.to_string().contains("RigPair"), "{e}");
    }

    // 5b. Rigid-to-rigid Pair (even with an unrelated deformable block elsewhere in the model).
    {
        let mut m = two_rigid_cubes(true);
        m.add_contact("RigPair2", Contact::new(ContactSurfaces::Pair { main: "f1".into(), secondary: "f2".into() })).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("rigid-to-rigid") && e.to_string().contains("RigPair2"), "{e}");
    }

    // 5c. Rigid-only General { surface: None }.
    {
        let mut m = two_rigid_cubes(false);
        m.add_contact("RigGen", Contact::new(ContactSurfaces::General { surface: None })).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("rigid-to-rigid") && e.to_string().contains("RigGen"), "{e}");
    }

    // 5d. Rigid-only General { surface: Some("rig_faces") } with an unrelated deformable part.
    {
        let mut m = two_rigid_cubes(true);
        m.add_contact("RigGenNamed", Contact::new(ContactSurfaces::General { surface: Some("rig_faces".into()) })).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::NotSupported(_)) && e.to_string().contains("rigid-to-rigid") && e.to_string().contains("RigGenNamed"), "{e}");
    }

    // 5e. Initial penetration: deformable block overlaps fixed rigid wall by 0.005 — adjusted cleanly
    // on the deformable side regardless of pair order, and refused under InitialPenetration::Refuse.
    for (swap_order, mode) in [(false, InitialPenetration::Adjust), (true, InitialPenetration::Adjust), (false, InitialPenetration::Refuse)] {
        let mut m = Model::default();
        let (wn, we) = add_hex_block(&mut m, 1, 1, [-0.5, 0.0], [-0.2, 1.2], [-0.2, 1.2], [1, 1, 1]);
        // Deformable block starts at x = -0.005 (overlapping the rigid wall at x = 0).
        let (dn, de) = add_hex_block(&mut m, 100, 100, [-0.005, 1.0], [0.0, 1.0], [0.0, 1.0], [2, 1, 1]);
        m.add_set("wall", Set { nodes: wn, elements: we.clone(), ..Set::default() }).unwrap();
        m.add_set("block", Set { nodes: dn, elements: de.clone(), ..Set::default() }).unwrap();
        let wf = faces_where(&m, &we, |c| c[0].abs() < 1e-9);
        let bf = faces_where(&m, &de, |c| (c[0] + 0.005).abs() < 1e-9);
        m.add_set("wf", Set { faces: wf, ..Set::default() }).unwrap();
        m.add_set("bf", Set { faces: bf, ..Set::default() }).unwrap();
        m.add_material("Mat", isotropic_material(1.0e4, 0.3, 1.0)).unwrap();
        m.add_section("WS", reduced_solid_section("wall", "Mat")).unwrap();
        m.add_section("BS", reduced_solid_section("block", "Mat")).unwrap();
        m.add_reference_point("WRP", ReferencePoint { xyz: [-0.25, 0.5, 0.5], label: 0 }).unwrap();
        m.add_coupling("WR", Coupling { reference_point: "WRP".into(), set: "wall".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
            .unwrap();
        m.add_boundary_condition("FixW", BoundaryCondition::Fixed { target: Target::ReferencePoint("WRP".into()) }).unwrap();
        let surfaces = if swap_order {
            ContactSurfaces::Pair { main: "bf".into(), secondary: "wf".into() }
        } else {
            ContactSurfaces::Pair { main: "wf".into(), secondary: "bf".into() }
        };
        m.add_contact("Overlap", Contact { initial_penetration: mode, ..Contact::new(surfaces) }).unwrap();
        let mut ed = ExplicitDynamic::new(0.005);
        ed.output_interval = Some(0.005);
        ed.history_interval = Some(0.005);
        m.add_step(Step::new("Run", Procedure::ExplicitDynamic(ed)), None).unwrap();
        m.set_boundary_condition_active("Run", "FixW", true).unwrap();

        let res = solve_explicit(&m, Some("Run"), &Limits::default());
        match mode {
            InitialPenetration::Adjust => {
                let r = res.unwrap();
                assert!(r.completed);
                assert_eq!(r.contacts[0].adjusted.len(), 4, "swap={swap_order}: all 4 overlapping deformable nodes should adjust");
                assert!(r.contacts[0].adjusted.iter().all(|a| a.node >= 100), "rigid wall nodes must not be moved");
            }
            InitialPenetration::Refuse => {
                let e = res.unwrap_err();
                assert!(matches!(e, Error::Invalid(_)) && e.to_string().contains("Overlap"), "{e}");
            }
        }
    }

    // 5f. Rigid indenter poking strictly into the interior of a larger deformable face (so no
    // deformable node lies inside the rigid body) is refused cleanly instead of distorting the rigid body.
    {
        let mut m = Model::default();
        let (pn, pe) = add_hex_block(&mut m, 1, 1, [0.4, 0.6], [0.4, 0.6], [-0.01, 0.5], [1, 1, 1]);
        let (sn, se) = add_hex_block(&mut m, 100, 100, [0.0, 1.0], [0.0, 1.0], [-0.5, 0.0], [1, 1, 1]);
        m.add_set("punch", Set { nodes: pn, elements: pe.clone(), ..Set::default() }).unwrap();
        m.add_set("slab", Set { nodes: sn, elements: se.clone(), ..Set::default() }).unwrap();
        let pf = faces_where(&m, &pe, |c| (c[2] + 0.01).abs() < 1e-9);
        let sf = faces_where(&m, &se, |c| c[2].abs() < 1e-9);
        m.add_set("pf", Set { faces: pf, ..Set::default() }).unwrap();
        m.add_set("sf", Set { faces: sf, ..Set::default() }).unwrap();
        m.add_material("Mat", isotropic_material(1.0e4, 0.3, 1.0)).unwrap();
        m.add_section("PS", reduced_solid_section("punch", "Mat")).unwrap();
        m.add_section("SS", reduced_solid_section("slab", "Mat")).unwrap();
        m.add_reference_point("PRP", ReferencePoint { xyz: [0.5, 0.5, 0.25], label: 0 }).unwrap();
        m.add_coupling("PR", Coupling { reference_point: "PRP".into(), set: "punch".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
            .unwrap();
        m.add_contact("Poke", Contact::new(ContactSurfaces::Pair { main: "sf".into(), secondary: "pf".into() })).unwrap();
        m.add_step(Step::new("Run", Procedure::ExplicitDynamic(ExplicitDynamic::new(0.005))), None).unwrap();
        let e = solve_explicit(&m, Some("Run"), &Limits::default()).unwrap_err();
        assert!(matches!(e, Error::Invalid(_)) && e.to_string().contains("Poke") && e.to_string().contains("rigid-body node"), "{e}");
    }

    // 5g. Bit-for-bit determinism across thread counts (1 vs 4 threads) on frictional rigid-deformable contact.
    {
        let mut m = Model::default();
        let (slab_nodes, slab_elems) = add_hex_block(&mut m, 1, 1, [0.0, 1.0], [0.0, 1.0], [-0.4, 0.0], [6, 6, 2]);
        let (rig_nodes, rig_elems) = add_hex_block(&mut m, 1000, 1000, [0.1, 0.7], [0.1, 0.7], [0.0, 0.3], [4, 4, 1]);
        m.add_set("slab", Set { nodes: slab_nodes.clone(), elements: slab_elems.clone(), ..Set::default() }).unwrap();
        m.add_set("rig", Set { nodes: rig_nodes, elements: rig_elems.clone(), ..Set::default() }).unwrap();
        let base: Vec<u32> = slab_nodes.into_iter().filter(|&l| (m.node(l).unwrap().xyz[2] + 0.4).abs() < 1e-9).collect();
        m.add_set("base", Set { nodes: base, ..Set::default() }).unwrap();
        m.add_set("slab_top", Set { faces: faces_where(&m, &slab_elems, |c| c[2].abs() < 1e-9), ..Set::default() }).unwrap();
        m.add_set("rig_bot", Set { faces: faces_where(&m, &rig_elems, |c| c[2].abs() < 1e-9), ..Set::default() }).unwrap();
        m.add_material("Mat", isotropic_material(1.0e4, 0.3, 1.0)).unwrap();
        m.add_section("SlabS", reduced_solid_section("slab", "Mat")).unwrap();
        m.add_section("RigS", reduced_solid_section("rig", "Mat")).unwrap();
        m.add_reference_point("RigRP", ReferencePoint { xyz: [0.4, 0.4, 0.15], label: 0 }).unwrap();
        m.add_coupling("RigC", Coupling { reference_point: "RigRP".into(), set: "rig".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
            .unwrap();
        m.add_contact(
            "Impact",
            Contact {
                friction: Friction::coulomb(0.25),
                ..Contact::new(ContactSurfaces::Pair { main: "slab_top".into(), secondary: "rig_bot".into() })
            },
        )
        .unwrap();
        m.add_boundary_condition("Fix", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
        let mut ed = ExplicitDynamic::new(0.015);
        ed.output_interval = Some(0.015);
        ed.history_interval = Some(0.003);
        ed.initial_velocities = vec![InitialVelocity { set: "rig".into(), velocity: [0.4, 0.1, -0.5] }];
        m.add_step(Step::new("Run", Procedure::ExplicitDynamic(ed)), None).unwrap();
        m.set_boundary_condition_active("Run", "Fix", true).unwrap();

        let r1 = fieldcraft_parallel::with_threads(1, || solve_explicit(&m, Some("Run"), &Limits::default()).unwrap());
        let r4 = fieldcraft_parallel::with_threads(4, || solve_explicit(&m, Some("Run"), &Limits::default()).unwrap());
        assert!(r1.completed);
        assert!(r1.contacts[0].peak_force > 0.0);
        assert!(r1.energy.friction > 0.0);
        assert_eq!(r1, r4, "rigid-deformable frictional contact must be bit-identical across thread counts");
    }
}
