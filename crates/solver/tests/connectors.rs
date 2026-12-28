//! Closed-form analytical verification of mechanical connectors: Hinge, Slider, Rigid,
//! Cylindrical, Spherical, Planar, and Bushing across static, modal frequency, nonlinear,
//! and multi-threaded execution.

use fieldcraft_model::{
    BeamProfile, BeamTheory, BoundaryCondition, Connector, ConnectorKind, Distribution, Elastic, ElementKind, Formulation, Load, Mass, Material,
    Model, NonlinearStatic, PointMass, Procedure, ReferencePoint, Section, SectionKind, Set, Step, Target,
};
use fieldcraft_solver::{FrequencyOptions, Limits, MassKind, StaticResult, solve_frequency, solve_nonlinear, solve_static};

fn rp(name: &str) -> Target {
    Target::ReferencePoint(name.into())
}

fn at(r: &StaticResult, label: u32) -> usize {
    r.nodes.binary_search(&label).unwrap()
}

fn beam_model(nodes: &[(u32, [f64; 3])], elems: &[(u32, [u32; 2])], young: f64, poisson: f64, radius: f64, procedure: Procedure) -> Model {
    let mut m = Model::default();
    for &(l, xyz) in nodes {
        m.set_node(l, xyz).unwrap();
    }
    let mut el_labels = Vec::new();
    for &(el, ns) in elems {
        m.set_element(el, ElementKind::Beam2, ns.to_vec()).unwrap();
        el_labels.push(el);
    }
    m.add_set("beams", Set { elements: el_labels, ..Set::default() }).unwrap();
    m.add_material("steel", Material { elastic: Some(Elastic::Isotropic { young, poisson }), density: Some(7850.0), ..Material::default() }).unwrap();
    m.add_section(
        "beam",
        Section {
            set: "beams".into(),
            material: "steel".into(),
            kind: SectionKind::Beam { profile: BeamProfile::Circle { radius }, orientation: [0.0, 0.0, 1.0] },
            formulation: Formulation { beam_theory: BeamTheory::EulerBernoulli, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    m.add_step(Step::new("Step", procedure), None).unwrap();
    m
}

/// Two Euler–Bernoulli spans in line joined by a `Hinge` about Z (a Gerber beam):
/// span 1 from x = 0 (fixed) to x = L (node 2), hinge from node 2 to node 3 (both at x = L),
/// span 2 from x = L (node 3) to x = 2L (node 5, pinned uy = 0), mid-span point load P at x = 1.5L (node 4).
///
/// Closed-form statics on span 2 gives V_hinge = P/2, R_end = P/2, ZERO bending moment at the hinge,
/// and exact deflection at the hinge u_y(L) = (P/2) L^3 / (3 E I).
#[test]
fn hinge_between_two_beams_transmits_shear_zero_bending_moment() {
    let (e, nu, r, l, p) = (2.1e11, 0.3, 0.02_f64, 1.0, -1000.0);
    let iy = std::f64::consts::PI * r.powi(4) / 4.0;
    let nodes = [(1, [0.0, 0.0, 0.0]), (2, [l, 0.0, 0.0]), (3, [l, 0.0, 0.0]), (4, [1.5 * l, 0.0, 0.0]), (5, [2.0 * l, 0.0, 0.0])];
    let elems = [(1, [1, 2]), (2, [3, 4]), (3, [4, 5])];
    let mut m = beam_model(&nodes, &elems, e, nu, r, Procedure::Static {});
    m.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_set("hinge_a", Set { nodes: vec![2], ..Set::default() }).unwrap();
    m.add_set("hinge_b", Set { nodes: vec![3], ..Set::default() }).unwrap();
    m.add_set("mid", Set { nodes: vec![4], ..Set::default() }).unwrap();
    m.add_set("end", Set { nodes: vec![5], ..Set::default() }).unwrap();

    m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.set_boundary_condition_active("Step", "fix", true).unwrap();
    m.add_boundary_condition(
        "pin",
        BoundaryCondition::Displacement { target: Target::Set("end".into()), values: [None, Some(0.0), Some(0.0), Some(0.0), None, None] },
    )
    .unwrap();
    m.set_boundary_condition_active("Step", "pin", true).unwrap();

    m.add_connector(
        "hinge",
        Connector {
            kind: ConnectorKind::Hinge,
            first: Target::Set("hinge_a".into()),
            second: Some(Target::Set("hinge_b".into())),
            axis: Some([0.0, 0.0, 1.0]),
            axis2: None,
            stiffness: None,
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    m.add_load("load", Load::Force { target: Target::Set("mid".into()), vector: [0.0, p, 0.0], distribution: Distribution::Total }).unwrap();
    m.set_load_active("Step", "load", true).unwrap();

    let res = solve_static(&m, Some("Step"), &Limits::default()).unwrap();
    let v_hinge = p / 2.0;
    let w_hinge_exact = v_hinge * l.powi(3) / (3.0 * e * iy);
    let i2 = at(&res, 2);
    let i3 = at(&res, 3);
    assert!((res.displacement[i2][1] - w_hinge_exact).abs() < 1e-10, "hinge deflection: {} vs {w_hinge_exact}", res.displacement[i2][1]);
    assert!((res.displacement[i3][1] - res.displacement[i2][1]).abs() < 1e-14, "hinge ends separated");
    // Slope jumps across the hinge while rotations about local X and Y remain locked.
    assert!((res.rotation[i3][0] - res.rotation[i2][0]).abs() < 1e-14);
    assert!((res.rotation[i3][1] - res.rotation[i2][1]).abs() < 1e-14);
    assert!((res.rotation[i3][2] - res.rotation[i2][2]).abs() > 1e-4, "hinge did not swing cleanly");
    // Reaction moment at clamped root x = 0 equals L * V_hinge (hinge carries zero bending moment).
    let root_mz = res.reaction_moment[at(&res, 1)][2];
    assert!((root_mz - (-l * v_hinge)).abs() < 1e-7, "root moment {root_mz} implies non-zero hinge moment");
    // Beam 1 tip bending moment (end 2 of element 1, index 5 = M_z) is zero.
    let beam1 = res.beams.iter().find(|b| b.label == 1).unwrap();
    assert!(beam1.forces.ends[1][5].abs() < 1e-7, "non-zero moment at hinge: {}", beam1.forces.ends[1][5]);
}

/// Non-coincident `Hinge` from `first` at `x = L` to `second` at `x = 2L` (`r = [L, 0, 0]`):
/// `first` carries the rigid arm to the pivot at `second` (`u_b = u_a + θ_a × r`), so span 1 sees
/// both hinge shear `V = P/2` and lever-arm moment `M = V L`, while span 2 has zero bending moment
/// at the pivot `x = 2L`.
#[test]
fn offset_hinge_pivots_at_second_end_with_lever_arm_equilibrium() {
    let (e, nu, r, l, p): (f64, f64, f64, f64, f64) = (2.1e11, 0.3, 0.02, 1.0, -1000.0);
    let iy = std::f64::consts::PI * r.powi(4) / 4.0;
    let nodes = [(1, [0.0, 0.0, 0.0]), (2, [l, 0.0, 0.0]), (3, [2.0 * l, 0.0, 0.0]), (4, [2.5 * l, 0.0, 0.0]), (5, [3.0 * l, 0.0, 0.0])];
    let elems = [(1, [1, 2]), (2, [3, 4]), (3, [4, 5])];
    let mut m = beam_model(&nodes, &elems, e, nu, r, Procedure::Static {});
    m.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_set("hinge_a", Set { nodes: vec![2], ..Set::default() }).unwrap();
    m.add_set("hinge_b", Set { nodes: vec![3], ..Set::default() }).unwrap();
    m.add_set("mid", Set { nodes: vec![4], ..Set::default() }).unwrap();
    m.add_set("end", Set { nodes: vec![5], ..Set::default() }).unwrap();

    m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    m.set_boundary_condition_active("Step", "fix", true).unwrap();
    m.add_boundary_condition(
        "pin",
        BoundaryCondition::Displacement { target: Target::Set("end".into()), values: [None, Some(0.0), Some(0.0), Some(0.0), None, None] },
    )
    .unwrap();
    m.set_boundary_condition_active("Step", "pin", true).unwrap();
    m.add_connector(
        "hinge",
        Connector {
            kind: ConnectorKind::Hinge,
            first: Target::Set("hinge_a".into()),
            second: Some(Target::Set("hinge_b".into())),
            axis: Some([0.0, 0.0, 1.0]),
            axis2: None,
            stiffness: None,
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    m.add_load("load", Load::Force { target: Target::Set("mid".into()), vector: [0.0, p, 0.0], distribution: Distribution::Total }).unwrap();
    m.set_load_active("Step", "load", true).unwrap();

    let res = solve_static(&m, Some("Step"), &Limits::default()).unwrap();
    let v = p / 2.0;
    let w2_exact = 5.0 * v * l.powi(3) / (6.0 * e * iy);
    let th2_exact = 3.0 * v * l.powi(2) / (2.0 * e * iy);
    let w3_exact = 7.0 * v * l.powi(3) / (3.0 * e * iy);
    let i1 = at(&res, 1);
    let i2 = at(&res, 2);
    let i3 = at(&res, 3);
    assert!((res.displacement[i2][1] - w2_exact).abs() < 1e-10, "w2: {} vs {w2_exact}", res.displacement[i2][1]);
    assert!((res.rotation[i2][2] - th2_exact).abs() < 1e-10, "th2: {} vs {th2_exact}", res.rotation[i2][2]);
    assert!((res.displacement[i3][1] - w3_exact).abs() < 1e-10, "w3: {} vs {w3_exact}", res.displacement[i3][1]);
    assert!((res.rotation[i3][2] - res.rotation[i2][2]).abs() > 1e-4, "hinge rotation did not release");
    assert!((res.reaction_moment[i1][2] - (-2.0 * l * v)).abs() < 1e-7, "root moment: {}", res.reaction_moment[i1][2]);
    let beam2 = res.beams.iter().find(|b| b.label == 2).unwrap();
    assert!(beam2.forces.ends[0][5].abs() < 1e-7, "moment at offset hinge pivot: {}", beam2.forces.ends[0][5]);
}

/// A `Slider` connector along an arbitrary inclined unit axis `e1` lets the body slide freely
/// along `e1` (matching `F · e1 / k1`) while strictly locking transverse displacement and rotation.
#[test]
fn slider_slides_freely_along_inclined_axis() {
    let mut m = Model::default();
    m.add_reference_point("base", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    m.add_reference_point("carriage", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 2 }).unwrap();
    m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: rp("base") }).unwrap();
    let k_slide = 2500.0;
    let axis = [1.0, 2.0, 2.0];
    let len = (1.0f64 + 4.0 + 4.0).sqrt();
    let e1 = axis.map(|c| c / len);
    m.add_connector(
        "slide",
        Connector {
            kind: ConnectorKind::Slider,
            first: rp("base"),
            second: Some(rp("carriage")),
            axis: Some(axis),
            axis2: None,
            stiffness: Some([k_slide, 0.0, 0.0, 0.0, 0.0, 0.0]),
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    let f = [300.0, -150.0, 400.0];
    m.add_load("push", Load::Force { target: rp("carriage"), vector: f, distribution: Distribution::Total }).unwrap();
    m.add_load("twist", Load::Moment { target: rp("carriage"), vector: [10.0, 20.0, 30.0], distribution: Distribution::Total }).unwrap();
    let mut step = Step::new("Step", Procedure::Static {});
    step.boundary_conditions.insert("fix".into());
    step.loads.insert("push".into());
    step.loads.insert("twist".into());
    m.add_step(step, None).unwrap();

    let res = solve_static(&m, Some("Step"), &Limits::default()).unwrap();
    let u = res.reference_points[1].displacement;
    let u_tr = [u[0], u[1], u[2]];
    let f_par = f[0] * e1[0] + f[1] * e1[1] + f[2] * e1[2];
    let u_par = u_tr[0] * e1[0] + u_tr[1] * e1[1] + u_tr[2] * e1[2];
    let u_par_exact = f_par / k_slide;
    assert!((u_par - u_par_exact).abs() < 1e-12, "axial slide: {u_par} vs {u_par_exact}");
    let perp_norm = ((0..3).map(|k| (u_tr[k] - u_par * e1[k]).powi(2)).sum::<f64>()).sqrt();
    assert!(perp_norm < 1e-12, "slider drifted perpendicular to axis: {perp_norm}");
    let rot_norm = (u[3] * u[3] + u[4] * u[4] + u[5] * u[5]).sqrt();
    assert!(rot_norm < 1e-12, "slider rotated unexpectedly: {rot_norm}");
    assert!((res.applied_total[0] + res.reaction_total[0]).abs() < 1e-9);
}

/// A `Rigid` connector spanning lever arm `r = [L, 0, 0]` from fixed RP `a` to cantilevered beam
/// root RP `b` transmits full force and lever-arm moment `r × F` without relative deformation.
#[test]
fn rigid_connector_transmits_lever_arm_moment() {
    let (e, nu, r_beam, l) = (2.0e11, 0.3, 0.025_f64, 1.5);
    let iy = std::f64::consts::PI * r_beam.powi(4) / 4.0;
    let mut m = beam_model(&[(10, [l, 0.0, 0.0]), (11, [2.0 * l, 0.0, 0.0])], &[(1, [10, 11])], e, nu, r_beam, Procedure::Static {});
    m.add_reference_point("ground_rp", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 100 }).unwrap();
    m.add_set("b_root", Set { nodes: vec![10], ..Set::default() }).unwrap();
    m.add_set("b_tip", Set { nodes: vec![11], ..Set::default() }).unwrap();
    m.add_boundary_condition("hold", BoundaryCondition::Fixed { target: rp("ground_rp") }).unwrap();
    m.set_boundary_condition_active("Step", "hold", true).unwrap();
    m.add_connector("rig", Connector::rigid(rp("ground_rp"), Some(Target::Set("b_root".into())))).unwrap();

    let f_y = -600.0;
    m.add_load("tip_load", Load::Force { target: Target::Set("b_tip".into()), vector: [0.0, f_y, 0.0], distribution: Distribution::Total }).unwrap();
    m.set_load_active("Step", "tip_load", true).unwrap();

    let res = solve_static(&m, Some("Step"), &Limits::default()).unwrap();
    let tip = at(&res, 11);
    let tip_exact = f_y * l.powi(3) / (3.0 * e * iy);
    assert!((res.displacement[tip][1] - tip_exact).abs() < 1e-11, "cantilever tip {} vs {tip_exact}", res.displacement[tip][1]);
    // Ground RP carries F_y = -(-600) = +600 and M_z = -2 L F_y = +1800 N*m.
    let rp_r = res.reference_points[0].reaction;
    assert!((rp_r[1] - (-f_y)).abs() < 1e-8);
    assert!((rp_r[5] - (-2.0 * l * f_y)).abs() < 1e-8, "lever arm reaction moment: {} vs {}", rp_r[5], -2.0 * l * f_y);
}

/// `Cylindrical`, `Spherical` and `Planar` connectors constrain their exact locked DOFs while
/// allowing free-DOF springs to respond analytically.
#[test]
fn cylindrical_spherical_and_planar_match_exact_dof_masks() {
    for (kind, free_k, load_f, load_m, check_fn) in [
        (
            ConnectorKind::Cylindrical,
            [1000.0, 0.0, 0.0, 200.0, 0.0, 0.0],
            [50.0, 99.0, -77.0],
            [40.0, 33.0, -22.0],
            (|u: [f64; 6]| {
                assert!((u[0] - 0.05).abs() < 1e-12);
                assert!(u[1].abs() < 1e-12 && u[2].abs() < 1e-12);
                assert!((u[3] - 0.2).abs() < 1e-12);
                assert!(u[4].abs() < 1e-12 && u[5].abs() < 1e-12);
            }) as fn([f64; 6]),
        ),
        (ConnectorKind::Spherical, [0.0, 0.0, 0.0, 100.0, 200.0, 400.0], [500.0, -300.0, 200.0], [10.0, -40.0, 80.0], |u: [f64; 6]| {
            assert!(u[0].abs() < 1e-12 && u[1].abs() < 1e-12 && u[2].abs() < 1e-12);
            assert!((u[3] - 0.1).abs() < 1e-12);
            assert!((u[4] - (-0.2)).abs() < 1e-12);
            assert!((u[5] - 0.2).abs() < 1e-12);
        }),
        (ConnectorKind::Planar, [0.0, 500.0, 1000.0, 250.0, 0.0, 0.0], [999.0, 25.0, -50.0], [50.0, 88.0, -66.0], |u: [f64; 6]| {
            assert!(u[0].abs() < 1e-12);
            assert!((u[1] - 0.05).abs() < 1e-12);
            assert!((u[2] - (-0.05)).abs() < 1e-12);
            assert!((u[3] - 0.2).abs() < 1e-12);
            assert!(u[4].abs() < 1e-12 && u[5].abs() < 1e-12);
        }),
    ] {
        let mut m = Model::default();
        m.add_reference_point("a", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        m.add_reference_point("b", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 2 }).unwrap();
        m.add_boundary_condition("hold", BoundaryCondition::Fixed { target: rp("a") }).unwrap();
        m.add_connector(
            "joint",
            Connector {
                kind,
                first: rp("a"),
                second: Some(rp("b")),
                axis: None,
                axis2: None,
                stiffness: Some(free_k),
                stiffness_matrix: None,
                damping: None,
                stops: Vec::new(),
            },
        )
        .unwrap();
        m.add_load("f", Load::Force { target: rp("b"), vector: load_f, distribution: Distribution::Total }).unwrap();
        m.add_load("m", Load::Moment { target: rp("b"), vector: load_m, distribution: Distribution::Total }).unwrap();
        let mut step = Step::new("Step", Procedure::Static {});
        step.boundary_conditions.insert("hold".into());
        step.loads.insert("f".into());
        step.loads.insert("m".into());
        m.add_step(step, None).unwrap();

        let res = solve_static(&m, Some("Step"), &Limits::default()).unwrap();
        check_fn(res.reference_points[1].displacement);
    }
}

/// Grounded anisotropic `Bushing` in rotated axes with mass + inertia: verifies exact static
/// displacement/rotation, force balance without imbalance warnings, ignored-damping warning,
/// natural frequencies `ω = √(k / m)` in modal analysis, nonlinear step compatibility, and
/// thread-count determinism.
#[test]
fn bushing_static_modal_nonlinear_and_thread_determinism() {
    let mut m = Model::default();
    m.add_reference_point("body", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    let k = [1000.0, 4000.0, 9000.0, 160.0, 250.0, 360.0];
    let c = [10.0, 20.0, 30.0, 1.0, 2.0, 3.0];
    m.add_connector(
        "mount",
        Connector {
            kind: ConnectorKind::Bushing,
            first: rp("body"),
            second: None,
            axis: Some([1.0, 1.0, 0.0]),
            axis2: Some([0.0, 0.0, 1.0]),
            stiffness: Some(k),
            stiffness_matrix: None,
            damping: Some(c),
            stops: Vec::new(),
        },
    )
    .unwrap();
    m.add_mass("pm", PointMass { target: rp("body"), mass: Some(Mass::Isotropic(2.0)), inertia: Some([0.5, 0.5, 0.5, 0.0, 0.0, 0.0]) }).unwrap();

    let s = std::f64::consts::FRAC_1_SQRT_2;
    // Frame from axis=[1,1,0], axis2=[0,0,1]: e1=[s,s,0], e2=[0,0,1], e3=[s,-s,0].
    let f_g = [s * 100.0 + s * 900.0, s * 100.0 - s * 900.0, 400.0];
    let m_g = [s * 16.0 + s * 36.0, s * 16.0 - s * 36.0, 25.0];
    m.add_load("f", Load::Force { target: rp("body"), vector: f_g, distribution: Distribution::Total }).unwrap();
    m.add_load("m", Load::Moment { target: rp("body"), vector: m_g, distribution: Distribution::Total }).unwrap();

    let mut static_step = Step::new("Static", Procedure::Static {});
    static_step.loads.insert("f".into());
    static_step.loads.insert("m".into());
    m.add_step(static_step, None).unwrap();
    m.add_step(Step::new("Freq", Procedure::Frequency { modes: 6, min_hz: None, max_hz: None }), None).unwrap();
    let mut nl_step = Step::new("NL", Procedure::NonlinearStatic(NonlinearStatic::default()));
    nl_step.loads.insert("f".into());
    nl_step.loads.insert("m".into());
    m.add_step(nl_step, None).unwrap();

    let r1 = fieldcraft_parallel::with_threads(1, || solve_static(&m, Some("Static"), &Limits::default()).unwrap());
    let r4 = fieldcraft_parallel::with_threads(4, || solve_static(&m, Some("Static"), &Limits::default()).unwrap());
    assert_eq!(r1, r4, "static solution differed across thread counts");
    assert!(!r1.warnings.iter().any(|w| w.contains("differ by")), "unexpected force imbalance: {:?}", r1.warnings);
    assert!(r1.warnings.iter().any(|w| w.contains("connector damping") && w.contains("this step ignores it")), "{:?}", r1.warnings);

    // Local displacements u_1 = 100/1000 = 0.1 along e1, u_2 = 400/4000 = 0.1 along e2 (=Z), u_3 = 900/9000 = 0.1 along e3.
    let u = r1.reference_points[0].displacement;
    let u_e1 = u[0] * s + u[1] * s;
    let u_e2 = u[2];
    let u_e3 = u[0] * s - u[1] * s;
    assert!((u_e1 - 0.1).abs() < 1e-12 && (u_e2 - 0.1).abs() < 1e-12 && (u_e3 - 0.1).abs() < 1e-12);
    let r_e1 = u[3] * s + u[4] * s;
    let r_e2 = u[5];
    let r_e3 = u[3] * s - u[4] * s;
    assert!((r_e1 - 0.1).abs() < 1e-12 && (r_e2 - 0.1).abs() < 1e-12 && (r_e3 - 0.1).abs() < 1e-12);

    // Frequency check: ω^2 = k/m (translations) and k_r/I (rotations).
    let opts = FrequencyOptions { mass: MassKind::Lumped, shift: None };
    let freq1 = fieldcraft_parallel::with_threads(1, || solve_frequency(&m, Some("Freq"), &opts, &Limits::default()).unwrap());
    let freq4 = fieldcraft_parallel::with_threads(4, || solve_frequency(&m, Some("Freq"), &opts, &Limits::default()).unwrap());
    assert_eq!(freq1, freq4, "frequency solution differed across thread counts");
    let mut expected_lam = [160.0 / 0.5, 250.0 / 0.5, 1000.0 / 2.0, 360.0 / 0.5, 4000.0 / 2.0, 9000.0 / 2.0];
    expected_lam.sort_by(f64::total_cmp);
    assert_eq!(freq1.modes.len(), expected_lam.len(), "expected all 6 bushing modes");
    for (mode, lam_exp) in freq1.modes.iter().zip(expected_lam) {
        assert!((mode.eigenvalue - lam_exp).abs() / lam_exp < 1e-10, "eigenvalue {} vs {lam_exp}", mode.eigenvalue);
    }

    // Nonlinear static matches linear static on this linear bushing.
    let nl = solve_nonlinear(&m, Some("NL"), &Limits::default()).unwrap();
    for (a, b) in nl.reference_points[0].displacement.iter().zip(u) {
        assert!((a - b).abs() < 1e-12, "nonlinear displacement {a} vs linear {b}");
    }
}

/// A non-coincident `Spherical` connector (`r = [L, 0, 0]`) places the ball pivot at `second`
/// and carries the rigid arm on `first`'s rotations: prescribing `θ_z` on RP `first` drives a
/// solid `Tet4` node `second` (which has no rotational DOFs) by `u_b = θ_a × r`.
#[test]
fn offset_spherical_pivots_at_second_end_on_first_rotations() {
    let mut m = Model::default();
    m.set_node(1, [2.0, 0.0, 0.0]).unwrap();
    m.set_node(2, [3.0, 0.0, 0.0]).unwrap();
    m.set_node(3, [2.0, 1.0, 0.0]).unwrap();
    m.set_node(4, [2.0, 0.0, 1.0]).unwrap();
    m.set_node(5, [3.0, 1.0, 1.0]).unwrap();
    m.set_element(1, ElementKind::Tet4, vec![1, 2, 3, 4]).unwrap();
    m.set_element(2, ElementKind::Tet4, vec![2, 3, 4, 5]).unwrap();
    m.add_set("solid", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
    m.add_set("tip", Set { nodes: vec![1], ..Set::default() }).unwrap();
    m.add_set("base", Set { nodes: vec![2, 3, 4], ..Set::default() }).unwrap();
    m.add_material("steel", Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), ..Material::default() }).unwrap();
    m.add_section(
        "solid",
        Section {
            set: "solid".into(),
            material: "steel".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    m.add_reference_point("arm", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 10 }).unwrap();

    m.add_boundary_condition("fix_base", BoundaryCondition::Fixed { target: Target::Set("base".into()) }).unwrap();
    m.add_boundary_condition(
        "spin_arm",
        BoundaryCondition::Displacement { target: rp("arm"), values: [Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.01)] },
    )
    .unwrap();
    m.add_connector(
        "ball",
        Connector {
            kind: ConnectorKind::Spherical,
            first: rp("arm"),
            second: Some(Target::Set("tip".into())),
            axis: None,
            axis2: None,
            stiffness: None,
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    let mut step = Step::new("Step", Procedure::Static {});
    step.boundary_conditions.insert("fix_base".into());
    step.boundary_conditions.insert("spin_arm".into());
    m.add_step(step, None).unwrap();

    let res = solve_static(&m, Some("Step"), &Limits::default()).unwrap();
    let i1 = at(&res, 1);
    assert!(res.displacement[i1][0].abs() < 1e-12, "ux = {}", res.displacement[i1][0]);
    assert!((res.displacement[i1][1] - 0.02).abs() < 1e-12, "uy = {}", res.displacement[i1][1]);
    assert!(res.displacement[i1][2].abs() < 1e-12, "uz = {}", res.displacement[i1][2]);
}

/// An offset `Slider` (`first` at origin, `second` at `[0, L, 0]`, sliding along `X`) stays
/// strain-free under rigid-body rotation `θ_z` about `first`, and translates `F_x / k1` when loaded.
#[test]
fn offset_slider_spring_is_invariant_under_rigid_body_rotation() {
    let mut m = Model::default();
    let l = 1.5;
    let k_slide = 2000.0;
    m.add_reference_point("base", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    m.add_reference_point("carriage", ReferencePoint { xyz: [0.0, l, 0.0], label: 2 }).unwrap();
    m.add_connector(
        "slide",
        Connector {
            kind: ConnectorKind::Slider,
            first: rp("base"),
            second: Some(rp("carriage")),
            axis: Some([1.0, 0.0, 0.0]),
            axis2: None,
            stiffness: Some([k_slide, 0.0, 0.0, 0.0, 0.0, 0.0]),
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    let theta = 0.04;
    m.add_boundary_condition(
        "spin_base",
        BoundaryCondition::Displacement { target: rp("base"), values: [Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(theta)] },
    )
    .unwrap();
    let mut step = Step::new("Rotate", Procedure::Static {});
    step.boundary_conditions.insert("spin_base".into());
    m.add_step(step, None).unwrap();

    let res = solve_static(&m, Some("Rotate"), &Limits::default()).unwrap();
    let u_b = res.reference_points[1].displacement;
    assert!((u_b[0] - (-l * theta)).abs() < 1e-12, "u_bx = {}", u_b[0]);
    assert!(u_b[1].abs() < 1e-12 && u_b[2].abs() < 1e-12, "{u_b:?}");
    assert!((u_b[5] - theta).abs() < 1e-12, "rz_b = {}", u_b[5]);
    assert!(
        res.reference_points[0].reaction.iter().all(|v| v.abs() < 1e-10),
        "rigid rotation must produce zero reaction: {:?}",
        res.reference_points[0].reaction
    );
}

/// Grounded `Rigid` connector at `A` (`[0, 0, 0]`) joined by a two-point `Rigid` connector to `B`
/// (`[1, 0, 0]`, root of a cantilever beam to `[2, 0, 0]`) with `+10 N Y` at `B` reports the full
/// reaction force and lever-arm moment at `A` and zero reaction at the free endpoint `B`.
#[test]
fn grounded_connector_reports_reaction_at_grounded_endpoint() {
    let mut m = beam_model(&[(10, [1.0, 0.0, 0.0]), (11, [2.0, 0.0, 0.0])], &[(1, [10, 11])], 2.0e11, 0.3, 0.025, Procedure::Static {});
    m.add_reference_point("A", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 100 }).unwrap();
    m.add_set("b_root", Set { nodes: vec![10], ..Set::default() }).unwrap();
    m.add_connector("ground_a", Connector::rigid(rp("A"), None)).unwrap();
    m.add_connector("link_ab", Connector::rigid(rp("A"), Some(Target::Set("b_root".into())))).unwrap();
    m.add_load("fy", Load::Force { target: Target::Set("b_root".into()), vector: [0.0, 10.0, 0.0], distribution: Distribution::Total }).unwrap();
    m.set_load_active("Step", "fy", true).unwrap();

    let res = solve_static(&m, Some("Step"), &Limits::default()).unwrap();
    assert!((res.reference_points[0].reaction[1] - (-10.0)).abs() < 1e-12, "{:?}", res.reference_points[0].reaction);
    assert!((res.reference_points[0].reaction[5] - (-10.0)).abs() < 1e-12, "{:?}", res.reference_points[0].reaction);
    let b = at(&res, 10);
    assert!(res.reaction[b].iter().all(|v| v.abs() < 1e-12), "{:?}", res.reaction[b]);
    assert!(res.reaction_moment[b].iter().all(|v| v.abs() < 1e-12), "{:?}", res.reaction_moment[b]);
    assert!((res.reaction_total[1] - (-10.0)).abs() < 1e-12);
    assert!(!res.warnings.iter().any(|w| w.contains("differ by")), "{:?}", res.warnings);
}

/// Grounded `Planar` connector at `A` (inclined normal `n = [1, 1, 0]/sqrt(2)`) + coincident rigid
/// link `A -> B`: `B_y` equals the free DOF `A_y` (not eliminated), and `solve_static` recovers the
/// full plane-normal reaction force at `A` with zero reaction at `B`.
#[test]
fn grounded_inclined_planar_connector_recovers_full_normal_reaction_through_rigid_link() {
    let mut m = Model::default();
    m.add_reference_point("A", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    m.add_reference_point("B", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 2 }).unwrap();
    m.add_connector(
        "plane_a",
        Connector {
            kind: ConnectorKind::Planar,
            first: rp("A"),
            second: None,
            axis: Some([1.0, 1.0, 0.0]),
            axis2: None,
            // Positive stiffness on the plane's 3 free DOFs (u2, u3, ur1) prevents rigid-body singularity.
            stiffness: Some([0.0, 1000.0, 1000.0, 500.0, 0.0, 0.0]),
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    m.add_connector("link_ab", Connector::rigid(rp("A"), Some(rp("B")))).unwrap();
    m.add_load("fn", Load::Force { target: rp("B"), vector: [100.0, 100.0, 0.0], distribution: Distribution::Total }).unwrap();
    let mut step = Step::new("Step", Procedure::Static {});
    step.loads.insert("fn".into());
    m.add_step(step, None).unwrap();

    let res = solve_static(&m, Some("Step"), &Limits::default()).unwrap();
    let ra = res.reference_points[0].reaction;
    let rb = res.reference_points[1].reaction;
    assert!((ra[0] - (-100.0)).abs() < 1e-10, "R_x at A: {ra:?}");
    assert!((ra[1] - (-100.0)).abs() < 1e-10, "R_y at A: {ra:?}");
    assert!(ra[2].abs() < 1e-10 && ra[3].abs() < 1e-10 && ra[4].abs() < 1e-10 && ra[5].abs() < 1e-10, "{ra:?}");
    assert!(rb.iter().all(|v| v.abs() < 1e-10), "free endpoint B must have zero reaction: {rb:?}");
    assert!((res.reaction_total[0] - (-100.0)).abs() < 1e-10 && (res.reaction_total[1] - (-100.0)).abs() < 1e-10);
    assert!(!res.warnings.iter().any(|w| w.contains("differ by")), "{:?}", res.warnings);
}

/// A two-point `Bushing` whose endpoints are separated is cleanly refused by the native solver
/// rather than introducing unbalanced lever-arm moments.
#[test]
fn separated_two_point_bushing_is_refused() {
    let mut m = Model::default();
    m.add_reference_point("A", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    m.add_reference_point("B", ReferencePoint { xyz: [1.0, 0.0, 0.0], label: 2 }).unwrap();
    m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: rp("A") }).unwrap();
    m.add_connector(
        "bush",
        Connector {
            kind: ConnectorKind::Bushing,
            first: rp("A"),
            second: Some(rp("B")),
            axis: None,
            axis2: None,
            stiffness: Some([1000.0, 1000.0, 1000.0, 100.0, 100.0, 100.0]),
            stiffness_matrix: None,
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();
    let mut step = Step::new("Step", Procedure::Static {});
    step.boundary_conditions.insert("fix".into());
    m.add_step(step, None).unwrap();

    let err = solve_static(&m, Some("Step"), &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("coincident endpoints"), "unexpected error: {err}");
}
