//! Closed-form analytical verification of mechanical connectors: Hinge, Slider, Rigid,
//! Cylindrical, Spherical, Planar, and Bushing across static, modal frequency, nonlinear,
//! and multi-threaded execution.

use fieldcraft_model::{
    ArcLength, BeamProfile, BeamTheory, BoundaryCondition, Connector, ConnectorKind, ConnectorStop, Distribution, Elastic, ElementKind, Formulation,
    Harmonic, ImplicitDynamic, Load, Mass, Material, Model, NonlinearStatic, PointMass, Procedure, ReferencePoint, Section, SectionKind, Set, Step,
    Target,
};
use fieldcraft_solver::{
    FrequencyOptions, HarmonicOptions, ImplicitDynamicOptions, Limits, MassKind, StaticResult, solve_buckle, solve_frequency, solve_harmonic,
    solve_implicit_dynamic, solve_nonlinear, solve_static,
};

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

/// Full 6×6 symmetric coupled stiffness matrix on a grounded bearing in rotated local axes:
/// radial-tilt coupling `k_c` couples `u2` with `ur3` and `u3` with `ur2`, recovering exact
/// closed-form `u = K⁻¹ F` and zero force-balance warning.
#[test]
fn coupled_6x6_bearing_matrix_matches_exact_hand_solution() {
    let mut m = Model::default();
    m.add_reference_point("bearing", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();

    // Local frame: axis = [0, 1, 0], axis2 = [0, 0, 1] -> e1 = Y, e2 = Z, e3 = X.
    let (kx, kr, k_t, k_r, kc) = (1.0e6, 2.0e6, 5.0e2, 8.0e2, 2.0e4);
    // 2×2 block [[kr, kc], [kc, k_r]]: det = 2e6 * 800 - 4e8 = 1.2e9 > 0.
    let mut mat = [[0.0; 6]; 6];
    mat[0][0] = kx;
    mat[1][1] = kr;
    mat[2][2] = kr;
    mat[3][3] = k_t;
    mat[4][4] = k_r;
    mat[5][5] = k_r;
    mat[1][5] = kc;
    mat[5][1] = kc;
    mat[2][4] = -kc;
    mat[4][2] = -kc;

    m.add_connector(
        "bearing",
        Connector {
            kind: ConnectorKind::Bushing,
            first: rp("bearing"),
            second: None,
            axis: Some([0.0, 1.0, 0.0]),
            axis2: Some([0.0, 0.0, 1.0]),
            stiffness: None,
            stiffness_matrix: Some(mat),
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();

    // Pure radial force along local e2 (= global Z): F_2 = 1200 N, M = 0.
    // Coupled 2×2 system: [kr * u_2 + kc * θ_3 = F_2, kc * u_2 + k_r * θ_3 = 0]
    // => det = kr * k_r - kc^2 = 1.2e9, u_2 = F_2 * k_r / det, θ_3 = -F_2 * kc / det.
    let f2 = 1200.0;
    m.add_load("radial", Load::Force { target: rp("bearing"), vector: [0.0, 0.0, f2], distribution: Distribution::Total }).unwrap();
    let mut step = Step::new("Static", Procedure::Static {});
    step.loads.insert("radial".into());
    m.add_step(step, None).unwrap();

    let res = solve_static(&m, Some("Static"), &Limits::default()).unwrap();
    assert!(!res.warnings.iter().any(|w| w.contains("differ by")), "imbalance warning: {:?}", res.warnings);

    let det = kr * k_r - kc * kc;
    let u2_exact = f2 * k_r / det; // local e2 = global Z
    let r3_exact = -f2 * kc / det; // local e3 = global X
    let u = res.reference_points[0].displacement;
    assert!(u[0].abs() < 1e-12 && u[1].abs() < 1e-12, "unexpected u_x/u_y: {u:?}");
    assert!((u[2] - u2_exact).abs() < 1e-12, "u_z = {} vs {u2_exact}", u[2]);
    assert!((u[3] - r3_exact).abs() < 1e-12, "r_x = {} vs {r3_exact}", u[3]);
    assert!(u[4].abs() < 1e-12 && u[5].abs() < 1e-12, "unexpected r_y/r_z: {u:?}");
}

/// Coupled two-point `Cylindrical` joint with off-diagonal `u1`-`ur1` coupling (helical / screw
/// stiffness) and lever-arm offset `r = [0, L, 0]`: matches exact hand solution `u = K⁻¹ F`.
#[test]
fn coupled_6x6_offset_cylindrical_joint_matches_exact_solution() {
    let mut m = Model::default();
    let l = 0.5;
    m.add_reference_point("base", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    m.add_reference_point("nut", ReferencePoint { xyz: [0.0, l, 0.0], label: 2 }).unwrap();
    m.add_boundary_condition("hold", BoundaryCondition::Fixed { target: rp("base") }).unwrap();

    // Free DOFs of Cylindrical along X: u1 (0) and ur1 (3).
    let (k_ax, k_tor, k_c) = (1.0e4, 4.0e2, 1.0e3);
    let mut mat = [[0.0; 6]; 6];
    mat[0][0] = k_ax;
    mat[3][3] = k_tor;
    mat[0][3] = k_c;
    mat[3][0] = k_c;

    m.add_connector(
        "screw",
        Connector {
            kind: ConnectorKind::Cylindrical,
            first: rp("base"),
            second: Some(rp("nut")),
            axis: Some([1.0, 0.0, 0.0]),
            axis2: None,
            stiffness: None,
            stiffness_matrix: Some(mat),
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();

    let fx = 600.0;
    m.add_load("pull", Load::Force { target: rp("nut"), vector: [fx, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    let mut step = Step::new("Static", Procedure::Static {});
    step.boundary_conditions.insert("hold".into());
    step.loads.insert("pull".into());
    m.add_step(step, None).unwrap();

    let res = solve_static(&m, Some("Static"), &Limits::default()).unwrap();
    let det = k_ax * k_tor - k_c * k_c;
    let u1_exact = fx * k_tor / det;
    let r1_exact = -fx * k_c / det;
    let u_nut = res.reference_points[1].displacement;
    assert!((u_nut[0] - u1_exact).abs() < 1e-12, "ux = {} vs {u1_exact}", u_nut[0]);
    assert!(u_nut[1].abs() < 1e-12 && u_nut[2].abs() < 1e-12, "{u_nut:?}");
    assert!((u_nut[3] - r1_exact).abs() < 1e-12, "rx = {} vs {r1_exact}", u_nut[3]);
    assert!(u_nut[4].abs() < 1e-12 && u_nut[5].abs() < 1e-12, "{u_nut:?}");
}

/// Coupled offset `Planar` joint where `first` rotates freely under an eccentric load and `second`
/// is fixed at offset `r = [0, L, 0]`, verifying the `-theta_first × r` lever arm in
/// `connector_terms` against exact closed-form `u = K⁻¹ F`.
#[test]
fn coupled_6x6_offset_planar_joint_with_rotating_first_end_matches_hand_solution() {
    let mut m = Model::default();
    let l = 0.5;
    m.add_reference_point("arm", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    m.add_reference_point("hub", ReferencePoint { xyz: [0.0, l, 0.0], label: 2 }).unwrap();
    m.add_boundary_condition("hold", BoundaryCondition::Fixed { target: rp("hub") }).unwrap();

    // Planar along X: free DOFs are u2 (1), u3 (2), ur1 (3). Couple u3 (2) with ur1 (3).
    let (k2, k3, kr1, kc) = (2.0e3, 4.0e3, 8.0e2, 5.0e2);
    let mut mat = [[0.0; 6]; 6];
    mat[1][1] = k2;
    mat[2][2] = k3;
    mat[3][3] = kr1;
    mat[2][3] = kc;
    mat[3][2] = kc;

    m.add_connector(
        "pivot",
        Connector {
            kind: ConnectorKind::Planar,
            first: rp("arm"),
            second: Some(rp("hub")),
            axis: Some([1.0, 0.0, 0.0]),
            axis2: None,
            stiffness: None,
            stiffness_matrix: Some(mat),
            damping: None,
            stops: Vec::new(),
        },
    )
    .unwrap();

    let fz = 100.0;
    m.add_load("lift", Load::Force { target: rp("arm"), vector: [0.0, 0.0, fz], distribution: Distribution::Total }).unwrap();
    let mut step = Step::new("Static", Procedure::Static {});
    step.boundary_conditions.insert("hold".into());
    step.loads.insert("lift".into());
    m.add_step(step, None).unwrap();

    let res = solve_static(&m, Some("Static"), &Limits::default()).unwrap();
    assert!(!res.warnings.iter().any(|w| w.contains("differ by")), "imbalance warning: {:?}", res.warnings);

    // q2 = -uz - L * rx, q3 = -rx; [k3, kc; kc, kr1] [q2; q3] = [-fz; fz * L].
    let det = k3 * kr1 - kc * kc;
    let q2_exact = (-fz * kr1 - kc * fz * l) / det;
    let q3_exact = (k3 * fz * l + kc * fz) / det;
    let rx_exact = -q3_exact;
    let uz_exact = -q2_exact - l * rx_exact;

    let u_arm = res.reference_points[0].displacement;
    assert!(u_arm[0].abs() < 1e-12 && u_arm[1].abs() < 1e-12, "{u_arm:?}");
    assert!((u_arm[2] - uz_exact).abs() < 1e-12, "uz = {} vs {uz_exact}", u_arm[2]);
    assert!((u_arm[3] - rx_exact).abs() < 1e-12, "rx = {} vs {rx_exact}", u_arm[3]);
    assert!(u_arm[4].abs() < 1e-12 && u_arm[5].abs() < 1e-12, "{u_arm:?}");
}

/// Asymmetric clearance stops on an inclined `Slider` in `nonlinear_static`: zero stop stiffness
/// inside `[-0.01, +0.02]`, upper stop `5e4` past `+0.02`, lower stop past `-0.01` under reversed
/// chained step (`continues_from`), matching closed-form piecewise-linear equilibrium at every
/// increment without oscillation.
#[test]
fn slider_stops_match_closed_form_piecewise_linear_response_and_continue() {
    let mut m = Model::default();
    m.add_reference_point("base", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    m.add_reference_point("carriage", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 2 }).unwrap();
    m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: rp("base") }).unwrap();

    let k0 = 1000.0;
    let k_stop = 5.0e4;
    let lo = -0.01;
    let hi = 0.02;
    let inv_s2 = std::f64::consts::FRAC_1_SQRT_2;
    m.add_connector(
        "slide",
        Connector {
            kind: ConnectorKind::Slider,
            first: rp("base"),
            second: Some(rp("carriage")),
            axis: Some([1.0, 1.0, 0.0]),
            axis2: None,
            stiffness: Some([k0, 0.0, 0.0, 0.0, 0.0, 0.0]),
            stiffness_matrix: None,
            damping: None,
            stops: vec![ConnectorStop { component: 1, min: Some(lo), max: Some(hi), stiffness: k_stop }],
        },
    )
    .unwrap();

    // Load 1 along local e1: F = 100 N -> at λ = 0.15 (inside clearance): q = 15/1000 = 0.015;
    // at λ = 1.0 (past +0.02): q = (100 + k_stop * hi)/(k0 + k_stop).
    let f_push = 100.0;
    m.add_load("push", Load::Force { target: rp("carriage"), vector: [f_push * inv_s2, f_push * inv_s2, 0.0], distribution: Distribution::Total })
        .unwrap();
    let mut step1 = Step::new(
        "Push",
        Procedure::NonlinearStatic(NonlinearStatic {
            initial_increment: 0.25,
            min_increment: 1e-4,
            max_increment: 0.25,
            ..NonlinearStatic::default()
        }),
    );
    step1.boundary_conditions.insert("fix".into());
    step1.loads.insert("push".into());
    m.add_step(step1, None).unwrap();

    // Step 2 pulls hard into negative clearance: F = -80 N along e1 -> q = (-80 + k_stop * lo)/(k0 + k_stop).
    let f_pull = -80.0;
    m.add_load("pull", Load::Force { target: rp("carriage"), vector: [f_pull * inv_s2, f_pull * inv_s2, 0.0], distribution: Distribution::Total })
        .unwrap();
    let mut step2 = Step::new(
        "Pull",
        Procedure::NonlinearStatic(NonlinearStatic {
            continues_from: Some("Push".into()),
            initial_increment: 0.5,
            min_increment: 1e-4,
            max_increment: 0.5,
            ..NonlinearStatic::default()
        }),
    );
    step2.boundary_conditions.insert("fix".into());
    step2.loads.insert("pull".into());
    m.add_step(step2, None).unwrap();

    let res1 = solve_nonlinear(&m, Some("Push"), &Limits::default()).unwrap();
    let exact_q = |f: f64| -> f64 {
        if f > k0 * hi {
            (f + k_stop * hi) / (k0 + k_stop)
        } else if f < k0 * lo {
            (f + k_stop * lo) / (k0 + k_stop)
        } else {
            f / k0
        }
    };
    let nl1 = res1.nonlinear.as_ref().unwrap();
    assert!(nl1.frames.len() >= 4, "{:?}", nl1.frames);
    for frame in &nl1.frames {
        let u = frame.reference_points[1].displacement;
        let q = u[0] * inv_s2 + u[1] * inv_s2;
        let q_want = exact_q(frame.load_factor * f_push);
        assert!((q - q_want).abs() < 1e-11, "Push λ={}: q={q} vs {q_want}", frame.load_factor);
    }

    // Step with small increment so λ = 0.1 lands inside open clearance (F = 10 N -> q = 0.01 < 0.02).
    let mut step_open = Step::new(
        "OpenCheck",
        Procedure::NonlinearStatic(NonlinearStatic { initial_increment: 0.1, min_increment: 1e-4, max_increment: 0.1, ..NonlinearStatic::default() }),
    );
    step_open.boundary_conditions.insert("fix".into());
    step_open.loads.insert("push".into());
    m.add_step(step_open, None).unwrap();
    let res_open = solve_nonlinear(&m, Some("OpenCheck"), &Limits::default()).unwrap();
    let frame1 = &res_open.nonlinear.as_ref().unwrap().frames[1];
    let q_open = (frame1.reference_points[1].displacement[0] + frame1.reference_points[1].displacement[1]) * inv_s2;
    assert!((frame1.load_factor - 0.1).abs() < 1e-12 && (q_open - 0.01).abs() < 1e-12, "open frame: λ={}, q={q_open}", frame1.load_factor);

    // Chained step 2 reverses all the way from +upper stop through open gap into lower stop.
    let res2 = solve_nonlinear(&m, Some("Pull"), &Limits::default()).unwrap();
    let u_end2 = res2.reference_points[1].displacement;
    let q_end2 = (u_end2[0] + u_end2[1]) * inv_s2;
    let q_pull_want = exact_q(f_pull);
    assert!((q_end2 - q_pull_want).abs() < 1e-11, "Pull end: q={q_end2} vs {q_pull_want}");
}

/// Stiff translational and rotational stops (`k_stop / k_0 = 1e6`) on a grounded bushing
/// converge without chattering, carry the stop reaction through `ground_force` without imbalance
/// warnings, and refuse cleanly when the iteration cap is exhausted.
#[test]
fn stiff_translational_and_rotational_bushing_stops_and_iteration_cap() {
    let mut m = Model::default();
    m.add_reference_point("body", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();

    let (k0, kr0) = (1.0e2, 10.0);
    let (ks, krs) = (1.0e8, 1.0e7);
    let (u_max, r_max) = (0.005, 0.01);
    m.add_connector(
        "mount",
        Connector {
            kind: ConnectorKind::Bushing,
            first: rp("body"),
            second: None,
            axis: None,
            axis2: None,
            stiffness: Some([k0, k0, k0, kr0, kr0, kr0]),
            stiffness_matrix: None,
            damping: None,
            stops: vec![
                ConnectorStop { component: 1, min: Some(-u_max), max: Some(u_max), stiffness: ks },
                ConnectorStop { component: 6, min: Some(-r_max), max: Some(r_max), stiffness: krs },
            ],
        },
    )
    .unwrap();

    let (fx, mz) = (500.0, 20.0);
    m.add_load("f", Load::Force { target: rp("body"), vector: [fx, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    m.add_load("t", Load::Moment { target: rp("body"), vector: [0.0, 0.0, mz], distribution: Distribution::Total }).unwrap();

    let mut step = Step::new("StopEngage", Procedure::NonlinearStatic(NonlinearStatic::default()));
    step.loads.insert("f".into());
    step.loads.insert("t".into());
    m.add_step(step, None).unwrap();

    let res = solve_nonlinear(&m, Some("StopEngage"), &Limits::default()).unwrap();
    assert!(!res.warnings.iter().any(|w| w.contains("differ by")), "force balance warning: {:?}", res.warnings);

    let ux_want = (fx + ks * u_max) / (k0 + ks);
    let rz_want = (mz + krs * r_max) / (kr0 + krs);
    let u = res.reference_points[0].displacement;
    assert!((u[0] - ux_want).abs() < 1e-12, "ux = {} vs {ux_want}", u[0]);
    assert!((u[5] - rz_want).abs() < 1e-12, "rz = {} vs {rz_want}", u[5]);

    // Exhausted iteration cap (max_iterations = 1) stops cleanly reporting the configured limit.
    let mut cap_step = Step::new(
        "TightCap",
        Procedure::NonlinearStatic(NonlinearStatic {
            initial_increment: 0.5,
            min_increment: 0.5,
            max_increment: 0.5,
            max_iterations: 1,
            ..NonlinearStatic::default()
        }),
    );
    cap_step.loads.insert("f".into());
    cap_step.loads.insert("t".into());
    m.add_step(cap_step, None).unwrap();
    let cap_err = solve_nonlinear(&m, Some("TightCap"), &Limits::default()).unwrap_err().to_string();
    assert!(cap_err.contains("1 iterations") || cap_err.contains("max_iterations 1"), "{cap_err}");
}

/// Connector stops are refused with a clear actionable message naming the connector in all
/// unsupported analyses (`static`, `frequency`, `buckle`, `harmonic`, `implicit_dynamic`, and
/// `nonlinear_static` with arc-length control).
#[test]
fn unsupported_steps_refuse_connector_stops_with_actionable_message() {
    let mut m = Model::default();
    m.add_reference_point("rp", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    m.add_mass("pm", PointMass { target: rp("rp"), mass: Some(Mass::Isotropic(1.0)), inertia: Some([0.1, 0.1, 0.1, 0.0, 0.0, 0.0]) }).unwrap();
    m.add_connector(
        "bumper",
        Connector {
            kind: ConnectorKind::Bushing,
            first: rp("rp"),
            second: None,
            axis: None,
            axis2: None,
            stiffness: Some([100.0; 6]),
            stiffness_matrix: None,
            damping: None,
            stops: vec![ConnectorStop { component: 1, min: Some(-0.01), max: Some(0.01), stiffness: 1e5 }],
        },
    )
    .unwrap();
    m.add_load("f", Load::Force { target: rp("rp"), vector: [10.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();

    let mut s_lin = Step::new("LinStatic", Procedure::Static {});
    s_lin.loads.insert("f".into());
    m.add_step(s_lin, None).unwrap();
    let mut s_ctd = Step::new("Coupled", Procedure::CoupledTemperatureDisplacement {});
    s_ctd.loads.insert("f".into());
    m.add_step(s_ctd, None).unwrap();
    m.add_step(Step::new("Freq", Procedure::Frequency { modes: 1, min_hz: None, max_hz: None }), None).unwrap();
    let mut s_buck = Step::new("Buck", Procedure::Buckle { modes: 1, shift: None });
    s_buck.loads.insert("f".into());
    m.add_step(s_buck, None).unwrap();
    let mut s_harm = Step::new("Harm", Procedure::Harmonic(Harmonic::new(1.0, 10.0, 2)));
    s_harm.loads.insert("f".into());
    m.add_step(s_harm, None).unwrap();
    let mut s_dyn = Step::new("Dyn", Procedure::ImplicitDynamic(ImplicitDynamic::new(0.1, 0.05)));
    s_dyn.loads.insert("f".into());
    m.add_step(s_dyn, None).unwrap();
    let mut s_arc =
        Step::new("Arc", Procedure::NonlinearStatic(NonlinearStatic { arc_length: Some(ArcLength::default()), ..NonlinearStatic::default() }));
    s_arc.loads.insert("f".into());
    m.add_step(s_arc, None).unwrap();

    let err_lin = solve_static(&m, Some("LinStatic"), &Limits::default()).unwrap_err().to_string();
    assert!(err_lin.contains("bumper") && err_lin.contains("nonlinear_static"), "{err_lin}");
    let err_ctd = solve_static(&m, Some("Coupled"), &Limits::default()).unwrap_err().to_string();
    assert!(err_ctd.contains("bumper") && err_ctd.contains("coupled temperature–displacement"), "{err_ctd}");

    for err in [
        solve_frequency(&m, Some("Freq"), &FrequencyOptions::default(), &Limits::default()).unwrap_err().to_string(),
        solve_buckle(&m, Some("Buck"), &Limits::default()).unwrap_err().to_string(),
        solve_harmonic(&m, Some("Harm"), &HarmonicOptions::default(), &Limits::default()).unwrap_err().to_string(),
        solve_implicit_dynamic(&m, Some("Dyn"), &ImplicitDynamicOptions::default(), &Limits::default()).unwrap_err().to_string(),
        solve_nonlinear(&m, Some("Arc"), &Limits::default()).unwrap_err().to_string(),
    ] {
        assert!(err.contains("bumper") && err.contains("stops"), "{err}");
    }
}

/// Zero-clearance `[0, 0]` stop, exact grazing at `F = k0 * max`, and combined coupled `6x6`
/// `stiffness_matrix` + clearance `stops` with `line_search: true` match closed-form solutions.
#[test]
fn zero_clearance_grazing_and_coupled_matrix_with_stops_match_closed_form() {
    // 1. Zero-clearance slider [0, 0] under positive and chained negative reversal.
    let mut m_zero = Model::default();
    m_zero.add_reference_point("rp", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    let (k0, k_stop) = (500.0, 2.0e4);
    m_zero
        .add_connector(
            "zero_gap",
            Connector {
                kind: ConnectorKind::Slider,
                first: rp("rp"),
                second: None,
                axis: None,
                axis2: None,
                stiffness: Some([k0, 0.0, 0.0, 0.0, 0.0, 0.0]),
                stiffness_matrix: None,
                damping: None,
                stops: vec![ConnectorStop { component: 1, min: Some(0.0), max: Some(0.0), stiffness: k_stop }],
            },
        )
        .unwrap();
    m_zero.add_load("pos", Load::Force { target: rp("rp"), vector: [50.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    m_zero.add_load("neg", Load::Force { target: rp("rp"), vector: [-30.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    let mut s1 = Step::new("Pos", Procedure::NonlinearStatic(NonlinearStatic::default()));
    s1.loads.insert("pos".into());
    m_zero.add_step(s1, None).unwrap();
    let mut s2 = Step::new("Neg", Procedure::NonlinearStatic(NonlinearStatic { continues_from: Some("Pos".into()), ..NonlinearStatic::default() }));
    s2.loads.insert("neg".into());
    m_zero.add_step(s2, None).unwrap();

    let r1 = solve_nonlinear(&m_zero, Some("Pos"), &Limits::default()).unwrap();
    let r2 = solve_nonlinear(&m_zero, Some("Neg"), &Limits::default()).unwrap();
    assert!((r1.reference_points[0].displacement[0] - 50.0 / (k0 + k_stop)).abs() < 1e-12);
    assert!((r2.reference_points[0].displacement[0] - (-30.0 / (k0 + k_stop))).abs() < 1e-12);

    // 2. Coupled 6x6 bushing + upper clearance stop + line_search = true, plus exact grazing check.
    let mut m_coupled = Model::default();
    m_coupled.add_reference_point("rp", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
    let (k1, k6, k16, u_max, ks) = (1000.0, 500.0, 200.0, 0.01, 5.0e4);
    let mut mat = [[0.0; 6]; 6];
    for (i, row) in mat.iter_mut().enumerate() {
        row[i] = 1000.0;
    }
    mat[0][0] = k1;
    mat[5][5] = k6;
    mat[0][5] = k16;
    mat[5][0] = k16;
    m_coupled
        .add_connector(
            "coupled_stop",
            Connector {
                kind: ConnectorKind::Bushing,
                first: rp("rp"),
                second: None,
                axis: None,
                axis2: None,
                stiffness: None,
                stiffness_matrix: Some(mat),
                damping: None,
                stops: vec![ConnectorStop { component: 1, min: None, max: Some(u_max), stiffness: ks }],
            },
        )
        .unwrap();

    // Grazing load where q_x == u_max exactly (zero stop force): k_eff_open * u_max = (k1 - k16^2/k6) * u_max.
    let k_open = k1 - k16 * k16 / k6;
    m_coupled.add_load("graze", Load::Force { target: rp("rp"), vector: [k_open * u_max, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    let mut s_graze = Step::new("Graze", Procedure::NonlinearStatic(NonlinearStatic::default()));
    s_graze.loads.insert("graze".into());
    m_coupled.add_step(s_graze, None).unwrap();
    let r_graze = solve_nonlinear(&m_coupled, Some("Graze"), &Limits::default()).unwrap();
    let ug = r_graze.reference_points[0].displacement;
    assert!((ug[0] - u_max).abs() < 1e-12 && (ug[5] + (k16 / k6) * u_max).abs() < 1e-12, "{ug:?}");

    // Engaged load past u_max with line_search enabled.
    let f_over = 50.0;
    m_coupled.add_load("over", Load::Force { target: rp("rp"), vector: [f_over, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    let mut s_over = Step::new("Over", Procedure::NonlinearStatic(NonlinearStatic { line_search: true, ..NonlinearStatic::default() }));
    s_over.loads.insert("over".into());
    m_coupled.add_step(s_over, None).unwrap();
    let r_over = solve_nonlinear(&m_coupled, Some("Over"), &Limits::default()).unwrap();
    let uo = r_over.reference_points[0].displacement;
    let ux_want = (f_over + ks * u_max) / (k1 + ks - k16 * k16 / k6);
    let rz_want = -(k16 / k6) * ux_want;
    assert!((uo[0] - ux_want).abs() < 1e-12 && (uo[5] - rz_want).abs() < 1e-12, "{uo:?}");
}

/// Zero-gap `[0, 0]` and one-sided-at-`0` travel stops produce identical dimensionless response
/// across six orders of magnitude in model length scale (0.1 mm vs 100 m), proving no hardcoded
/// `1.0` length scale enters stop evaluation or grazing bands.
#[test]
fn zero_gap_and_one_sided_zero_stops_are_scale_invariant_across_six_orders() {
    let run_zero_gap = |scale: f64| {
        let mut m = Model::default();
        m.add_reference_point("base", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        m.add_reference_point("carriage", ReferencePoint { xyz: [scale, 0.0, 0.0], label: 2 }).unwrap();
        m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: rp("base") }).unwrap();
        let (k0, k_stop) = (100.0 / scale, 5.0e4 / scale);
        m.add_connector(
            "zero_gap",
            Connector {
                kind: ConnectorKind::Slider,
                first: rp("base"),
                second: Some(rp("carriage")),
                axis: Some([1.0, 0.0, 0.0]),
                axis2: None,
                stiffness: Some([k0, 0.0, 0.0, 0.0, 0.0, 0.0]),
                stiffness_matrix: None,
                damping: None,
                stops: vec![ConnectorStop { component: 1, min: Some(0.0), max: Some(0.0), stiffness: k_stop }],
            },
        )
        .unwrap();
        m.add_load("pos", Load::Force { target: rp("carriage"), vector: [50.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
        m.add_load("neg", Load::Force { target: rp("carriage"), vector: [-30.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
        let mut s1 = Step::new("Pos", Procedure::NonlinearStatic(NonlinearStatic::default()));
        s1.boundary_conditions.insert("fix".into());
        s1.loads.insert("pos".into());
        m.add_step(s1, None).unwrap();
        let mut s2 =
            Step::new("Neg", Procedure::NonlinearStatic(NonlinearStatic { continues_from: Some("Pos".into()), ..NonlinearStatic::default() }));
        s2.boundary_conditions.insert("fix".into());
        s2.loads.insert("neg".into());
        m.add_step(s2, None).unwrap();

        let r1 = solve_nonlinear(&m, Some("Pos"), &Limits::default()).unwrap();
        let r2 = solve_nonlinear(&m, Some("Neg"), &Limits::default()).unwrap();
        let nl1 = r1.nonlinear.as_ref().unwrap();
        let nl2 = r2.nonlinear.as_ref().unwrap();
        (r1.reference_points[1].displacement[0] / scale, r2.reference_points[1].displacement[0] / scale, nl1.iterations, nl2.iterations)
    };

    let (u1_small, u2_small, it1_small, it2_small) = run_zero_gap(1.0e-4);
    let (u1_large, u2_large, it1_large, it2_large) = run_zero_gap(1.0e2);
    let u1_exact = 50.0 / (100.0 + 5.0e4);
    let u2_exact = -30.0 / (100.0 + 5.0e4);
    assert!((u1_small - u1_exact).abs() < 1e-12 && (u1_large - u1_exact).abs() < 1e-12);
    assert!((u2_small - u2_exact).abs() < 1e-12 && (u2_large - u2_exact).abs() < 1e-12);
    assert!((u1_small - u1_large).abs() < 1e-12, "zero-gap pos mismatch: {u1_small} vs {u1_large}");
    assert!((u2_small - u2_large).abs() < 1e-12, "zero-gap neg mismatch: {u2_small} vs {u2_large}");
    assert_eq!((it1_small, it2_small), (it1_large, it2_large), "iteration counts must be scale-invariant");

    // One-sided stop at 0 (open for q <= 0, stiff for q > 0) across 0.1 mm (1e-4 m) and 100 m (1e2 m).
    let run_one_sided = |scale: f64| {
        let mut m = Model::default();
        m.add_reference_point("base", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        m.add_reference_point("carriage", ReferencePoint { xyz: [scale, 0.0, 0.0], label: 2 }).unwrap();
        m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: rp("base") }).unwrap();
        let (k0, k_stop) = (100.0 / scale, 5.0e4 / scale);
        m.add_connector(
            "wall",
            Connector {
                kind: ConnectorKind::Slider,
                first: rp("base"),
                second: Some(rp("carriage")),
                axis: Some([1.0, 0.0, 0.0]),
                axis2: None,
                stiffness: Some([k0, 0.0, 0.0, 0.0, 0.0, 0.0]),
                stiffness_matrix: None,
                damping: None,
                stops: vec![ConnectorStop { component: 1, min: None, max: Some(0.0), stiffness: k_stop }],
            },
        )
        .unwrap();
        m.add_load("open", Load::Force { target: rp("carriage"), vector: [-20.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
        m.add_load("hit", Load::Force { target: rp("carriage"), vector: [80.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
        m.add_load("release", Load::Force { target: rp("carriage"), vector: [-10.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();

        let mut s1 = Step::new("Open", Procedure::NonlinearStatic(NonlinearStatic::default()));
        s1.boundary_conditions.insert("fix".into());
        s1.loads.insert("open".into());
        m.add_step(s1, None).unwrap();
        let mut s2 =
            Step::new("Hit", Procedure::NonlinearStatic(NonlinearStatic { continues_from: Some("Open".into()), ..NonlinearStatic::default() }));
        s2.boundary_conditions.insert("fix".into());
        s2.loads.insert("hit".into());
        m.add_step(s2, None).unwrap();
        let mut s3 =
            Step::new("Release", Procedure::NonlinearStatic(NonlinearStatic { continues_from: Some("Hit".into()), ..NonlinearStatic::default() }));
        s3.boundary_conditions.insert("fix".into());
        s3.loads.insert("release".into());
        m.add_step(s3, None).unwrap();

        let r1 = solve_nonlinear(&m, Some("Open"), &Limits::default()).unwrap();
        let r2 = solve_nonlinear(&m, Some("Hit"), &Limits::default()).unwrap();
        let r3 = solve_nonlinear(&m, Some("Release"), &Limits::default()).unwrap();
        (
            [
                r1.reference_points[1].displacement[0] / scale,
                r2.reference_points[1].displacement[0] / scale,
                r3.reference_points[1].displacement[0] / scale,
            ],
            [r1.nonlinear.as_ref().unwrap().iterations, r2.nonlinear.as_ref().unwrap().iterations, r3.nonlinear.as_ref().unwrap().iterations],
        )
    };

    let (u_small, it_small) = run_one_sided(1.0e-4);
    let (u_large, it_large) = run_one_sided(1.0e2);
    let u_want = [-20.0 / 100.0, 80.0 / (100.0 + 5.0e4), -10.0 / 100.0];
    for i in 0..3 {
        assert!((u_small[i] - u_want[i]).abs() < 1e-12 && (u_large[i] - u_want[i]).abs() < 1e-12);
        assert!((u_small[i] - u_large[i]).abs() < 1e-12, "one-sided step {i} mismatch: {} vs {}", u_small[i], u_large[i]);
    }
    assert_eq!(it_small, it_large, "one-sided stop iteration counts must be scale-invariant");
}

/// RP-only models with zero geometric span (`span == 0`) remain strictly unit-invariant across
/// length factor `L = 1e-3` vs `L = 1e3` (coupled 6×6 bushing + translational and rotational
/// stops, purely translational slider + stop, and purely rotational hinge + stop), proving no
/// arbitrary `1.0 m` characteristic length enters nonlinear convergence scaling.
#[test]
fn rp_only_coupled_connector_and_stops_are_unit_invariant_without_geometric_span() {
    // 1. Coincident RP-only coupled 6x6 bushing with simultaneous translational & rotational stops.
    let run_coupled = |l: f64| {
        let mut m = Model::default();
        m.add_reference_point("base", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        m.add_reference_point("journal", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 2 }).unwrap();
        m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: rp("base") }).unwrap();
        let (k1, k2, k3) = (1000.0 / l, 2000.0 / l, 2000.0 / l);
        let (kr1, kr2, kr3) = (500.0 * l, 800.0 * l, 800.0 * l);
        let kc = 200.0;
        let mut mat = [[0.0; 6]; 6];
        mat[0][0] = k1;
        mat[1][1] = k2;
        mat[2][2] = k3;
        mat[3][3] = kr1;
        mat[4][4] = kr2;
        mat[5][5] = kr3;
        mat[0][5] = kc;
        mat[5][0] = kc;
        let (u_max, r_min, ks, krs) = (0.02 * l, -0.005, 5.0e4 / l, 2.0e4 * l);
        m.add_connector(
            "bearing",
            Connector {
                kind: ConnectorKind::Bushing,
                first: rp("base"),
                second: Some(rp("journal")),
                axis: None,
                axis2: None,
                stiffness: None,
                stiffness_matrix: Some(mat),
                damping: None,
                stops: vec![
                    ConnectorStop { component: 1, min: Some(-0.01 * l), max: Some(u_max), stiffness: ks },
                    ConnectorStop { component: 6, min: Some(r_min), max: Some(0.05), stiffness: krs },
                ],
            },
        )
        .unwrap();
        m.add_load("push", Load::Force { target: rp("journal"), vector: [1200.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
        let mut step = Step::new(
            "Load",
            Procedure::NonlinearStatic(NonlinearStatic { initial_increment: 0.25, max_increment: 0.25, ..NonlinearStatic::default() }),
        );
        step.boundary_conditions.insert("fix".into());
        step.loads.insert("push".into());
        m.add_step(step, None).unwrap();

        let res = solve_nonlinear(&m, Some("Load"), &Limits::default()).unwrap();
        assert!(!res.warnings.iter().any(|w| w.contains("differ by")), "{:?}", res.warnings);
        let u = res.reference_points[1].displacement;
        let r = res.reference_points[0].reaction;
        let nl = res.nonlinear.as_ref().unwrap();
        ([u[0] / l, u[1] / l, u[2] / l, u[3], u[4], u[5]], [r[0], r[1], r[2], r[3] / l, r[4] / l, r[5] / l], nl.increments.len(), nl.iterations)
    };

    let (u_small, r_small, inc_s, it_s) = run_coupled(1.0e-3);
    let (u_large, r_large, inc_l, it_l) = run_coupled(1.0e3);
    // Exact coupled dual-stop equilibrium in dimensionless coordinates (L = 1).
    let (a11, a12, a22) = (1000.0 + 5.0e4, 200.0, 800.0 + 2.0e4);
    let (rhs1, rhs2) = (1200.0 + 5.0e4 * 0.02, 2.0e4 * (-0.005));
    let det = a11 * a22 - a12 * a12;
    let ux_dimless = (rhs1 * a22 - a12 * rhs2) / det;
    let rz_exact = (-a12 * rhs1 + a11 * rhs2) / det;
    assert!((u_small[0] - ux_dimless).abs() < 1e-11 && (u_small[5] - rz_exact).abs() < 1e-11, "{u_small:?}");
    for i in 0..6 {
        assert!((u_small[i] - u_large[i]).abs() < 1e-11, "coupled disp[{i}]: {} vs {}", u_small[i], u_large[i]);
        assert!((r_small[i] - r_large[i]).abs() < 1e-9, "coupled react[{i}]: {} vs {}", r_small[i], r_large[i]);
    }
    assert_eq!((inc_s, it_s), (inc_l, it_l), "coupled RP-only convergence history must be unit-invariant");

    // 2. Purely translational zero-span RP-only slider + stop (`self.length == None`).
    let run_slider = |l: f64| {
        let mut m = Model::default();
        m.add_reference_point("rp", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        let (k0, ks, b) = (100.0 / l, 9900.0 / l, 0.002 * l);
        m.add_connector(
            "slide",
            Connector {
                kind: ConnectorKind::Slider,
                first: rp("rp"),
                second: None,
                axis: None,
                axis2: None,
                stiffness: Some([k0, 0.0, 0.0, 0.0, 0.0, 0.0]),
                stiffness_matrix: None,
                damping: None,
                stops: vec![ConnectorStop { component: 1, min: Some(-0.001 * l), max: Some(b), stiffness: ks }],
            },
        )
        .unwrap();
        m.add_load("f", Load::Force { target: rp("rp"), vector: [12.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
        let mut step = Step::new("Load", Procedure::NonlinearStatic(NonlinearStatic::default()));
        step.loads.insert("f".into());
        m.add_step(step, None).unwrap();
        let res = solve_nonlinear(&m, Some("Load"), &Limits::default()).unwrap();
        let nl = res.nonlinear.as_ref().unwrap();
        (res.reference_points[0].displacement[0] / l, nl.increments.len(), nl.iterations)
    };
    let (su_s, sinc_s, sit_s) = run_slider(1.0e-3);
    let (su_l, sinc_l, sit_l) = run_slider(1.0e3);
    let su_exact = (12.0 + 9900.0 * 0.002) / (100.0 + 9900.0);
    assert!((su_s - su_exact).abs() < 1e-12 && (su_s - su_l).abs() < 1e-12);
    assert_eq!((sinc_s, sit_s), (sinc_l, sit_l));

    // 3. Purely rotational zero-span RP-only hinge + rotational stop (`self.length == None`).
    let run_hinge = |l: f64| {
        let mut m = Model::default();
        m.add_reference_point("rp", ReferencePoint { xyz: [0.0, 0.0, 0.0], label: 1 }).unwrap();
        let (kr0, krs, th_max) = (50.0 * l, 4950.0 * l, 0.1);
        m.add_connector(
            "hinge",
            Connector {
                kind: ConnectorKind::Hinge,
                first: rp("rp"),
                second: None,
                axis: Some([1.0, 0.0, 0.0]),
                axis2: None,
                stiffness: Some([0.0, 0.0, 0.0, kr0, 0.0, 0.0]),
                stiffness_matrix: None,
                damping: None,
                stops: vec![ConnectorStop { component: 4, min: Some(-0.05), max: Some(th_max), stiffness: krs }],
            },
        )
        .unwrap();
        m.add_load("m", Load::Moment { target: rp("rp"), vector: [100.0 * l, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
        let mut step = Step::new("Twist", Procedure::NonlinearStatic(NonlinearStatic::default()));
        step.loads.insert("m".into());
        m.add_step(step, None).unwrap();
        let res = solve_nonlinear(&m, Some("Twist"), &Limits::default()).unwrap();
        let nl = res.nonlinear.as_ref().unwrap();
        (res.reference_points[0].displacement[3], nl.increments.len(), nl.iterations)
    };
    let (hu_s, hinc_s, hit_s) = run_hinge(1.0e-3);
    let (hu_l, hinc_l, hit_l) = run_hinge(1.0e3);
    let hu_exact = (100.0 + 4950.0 * 0.1) / (50.0 + 4950.0);
    assert!((hu_s - hu_exact).abs() < 1e-12 && (hu_s - hu_l).abs() < 1e-12);
    assert_eq!((hinc_s, hit_s), (hinc_l, hit_l));
}
