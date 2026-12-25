#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use super::*;
use crate::analysis::reduction;
use fieldcraft_model::{Contact, ContactSurfaces, Elastic, ElementFace, ElementKind, Formulation, Material, Section, Set, Target};

/// Two original unit hexes, the lower one fixed, the upper one's lateral motion fixed and its
/// top displaced. Four free vertical degrees of freedom make a small real contact problem.
fn blocks() -> Model {
    let mut model = Model::default();
    let corners = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]];
    for b in 0..2u32 {
        for (i, p) in corners.iter().enumerate() {
            model.set_node(8 * b + i as u32 + 1, [p[0], p[1], p[2] + b as f64]).unwrap();
        }
        model.set_element(b + 1, ElementKind::Hex8, (8 * b + 1..=8 * b + 8).collect()).unwrap();
    }
    model.add_set("all", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
    model.add_set("base", Set { nodes: (1..=8).collect(), ..Set::default() }).unwrap();
    model.add_set("upper", Set { nodes: (9..=16).collect(), ..Set::default() }).unwrap();
    model.add_set("top", Set { nodes: (13..=16).collect(), ..Set::default() }).unwrap();
    model.add_set("main", Set { faces: vec![ElementFace { element: 1, face: 2 }], ..Set::default() }).unwrap();
    model.add_set("secondary", Set { faces: vec![ElementFace { element: 2, face: 1 }], ..Set::default() }).unwrap();
    model.add_material("Elastic", Material { elastic: Some(Elastic::Isotropic { young: 1000., poisson: 0. }), ..Material::default() }).unwrap();
    model
        .add_section(
            "Solid",
            Section {
                set: "all".into(),
                material: "Elastic".into(),
                kind: SectionKind::Solid {},
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
    model
        .add_step(Step::new("Step", Procedure::NonlinearStatic(NonlinearStatic { nonlinear_geometry: false, ..NonlinearStatic::default() })), None)
        .unwrap();
    for (name, values) in [
        ("base", [Some(0.), Some(0.), Some(0.), None, None, None]),
        ("upper", [Some(0.), Some(0.), None, None, None, None]),
        ("top", [None, None, Some(-0.01), None, None, None]),
    ] {
        model.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values }).unwrap();
        model.set_boundary_condition_active("Step", name, true).unwrap();
    }
    model.add_contact("Interface", Contact::new(ContactSurfaces::Pair { main: "main".into(), secondary: "secondary".into() })).unwrap();
    model
}

/// Test-only assembly of the normal Run, with no production hook or policy override. This
/// small linear-elastic case needs no thermal, follower, plastic or rotational setup.
fn with_run<T>(model: &Model, f: impl FnOnce(&mut Run<'_>) -> T) -> T {
    let limits = Limits::default();
    let resolved = model.resolve().unwrap();
    let step = model.step("Step").unwrap();
    let Procedure::NonlinearStatic(settings) = &step.procedure else { panic!("test step") };
    let mesh = Mesh::new(model, &resolved, limits.max_dofs).unwrap();
    let graph = pattern(&mesh);
    let mut warnings = Vec::new();
    let setup = Setup { model, resolved: &resolved, mesh: &mesh, step, sector: None };
    let red = reduction(&setup, true, &graph, budget(&limits, &mesh, &graph, 1), &mut warnings).unwrap();
    let kinds: Vec<_> = mesh.elements.iter().map(|e| e.kernel().unwrap().dofs().node).collect();
    let neq = red.neq();
    let pres_max = red.largest_prescribed();
    let dead = loads(model, &resolved, &mesh, step, &red.active).unwrap();
    let element_dofs: Vec<Vec<usize>> = mesh.elements.iter().zip(&kinds).map(|(e, k)| mesh.layout.element_dofs(&e.nodes, *k).unwrap()).collect();
    let materials: Vec<MaterialModel> = mesh.elements.iter().map(|e| MaterialModel::from_elasticity(&e.d, None)).collect();
    let (mesh_tangent, nonlinear_elements) = assemble_linear_stiffness(&mesh, false, &materials, &element_dofs, &kinds, &graph).unwrap();
    let problem = Problem {
        mesh: &mesh,
        red,
        couplings: FiniteCouplings::default(),
        u0: Vec::new(),
        committed0: vec![Vec::new(); mesh.elements.len()],
        contact0: Vec::new(),
        dead_start: vec![0.0; mesh.dofs()],
        dead_end: dead,
        released_free: Vec::new(),
        scheduled: Vec::new(),
        followers: Vec::new(),
        springs: None,
        mesh_tangent,
        nonlinear_elements,
        finite: false,
        element_dofs,
        element_kinds: kinds,
        materials,
        prev_temps: None,
        field: None,
        graph,
        contacts: Interface::all(model, &resolved, &mesh, settings, |_| (0.0, 1.0), &mut warnings).unwrap(),
    };
    let mut run = Run {
        problem,
        settings,
        limits: &limits,
        force_scale: 0.,
        force_floor: None,
        moment_scale: 0.,
        length: 6f64.sqrt(),
        prescribed: (pres_max, 0.),
        rotation: vec![false; mesh.dofs()],
        rotation_eq: vec![false; neq],
        iterations: 0,
        factor_entries: 0,
        committed: vec![Vec::new(); mesh.elements.len()],
        couplings_committed: CouplingState::identity(0),
        undeformed: None,
        contact: Vec::new(),
        reference: vec![0.; mesh.dofs()],
        band: 0.,
        augmentations: 0,
        augmentation: 0,
        converged_scale: 0.,
        converged_moment: 0.,
    };
    run.contact = run.problem.contacts.iter().map(Interface::committed).collect();
    f(&mut run)
}

fn st(q: &[f64]) -> NonlinearState {
    NonlinearState { q: q.to_vec(), couplings: CouplingState::identity(0) }
}

fn solve_increment(
    run: &mut Run<'_>,
    q: &[f64],
    from: f64,
    lambda: f64,
    predictor: Option<&[f64]>,
) -> std::result::Result<(Converged, usize), Failure> {
    let mut iterations = Vec::new();
    run.augmentation = 0;
    let size = (lambda - from).abs();
    let s0 = st(q);
    let pred = predictor.map(st);
    let c = run.increment(&s0, pred.as_ref(), None, lambda, size, &mut iterations)?;
    let mut augmentations = 0;
    let c = run.augment(c, &s0, lambda, size, &mut iterations, &mut augmentations, &mut Vec::new())?;
    Ok((c, augmentations))
}

fn succeeded<T>(result: std::result::Result<T, Failure>) -> T {
    match result {
        Ok(x) => x,
        Err(Failure::Cutback(s)) => panic!("cutback: {s}"),
        Err(Failure::Fatal(e)) => panic!("fatal: {e}"),
    }
}

fn tangent_error(run: &mut Run<'_>, q: &[f64], lambda: f64) -> f64 {
    let e = succeeded(run.state(&st(q), lambda, true));
    assert!(e.contact.iter().all(|c| c.pressure.iter().all(|p| *p == 0.)), "the control must be open");
    let [k] = run.problem.red.reduce([e.tangent.as_ref().unwrap()]).unwrap();
    let mut exact = vec![0.; q.len()];
    k.mul(&vec![1.; q.len()], &mut exact);
    let h = 1e-7;
    let a = succeeded(run.state(&st(&q.iter().map(|x| x - h).collect::<Vec<_>>()), lambda, false));
    let b = succeeded(run.state(&st(&q.iter().map(|x| x + h).collect::<Vec<_>>()), lambda, false));
    let difference: Vec<_> = b.internal.iter().zip(&a.internal).map(|(b, a)| (b - a) / (2. * h)).collect();
    let numeric = run.problem.red.restrict(&difference);
    exact.iter().zip(numeric).map(|(a, b)| (a - b).abs()).fold(0., f64::max)
}

#[test]
fn a_committed_contact_increment_does_not_carry_its_chatter_band_into_the_next() {
    for seeded in [false, true] {
        with_run(&blocks(), |run| {
            assert_eq!(run.rotation_eq.len(), 4);
            // Controlled entry to exactly the retry state left by active-set chatter; this avoids
            // relying on platform rounding to create a small naturally chattering contact patch.
            if seeded {
                run.band = contact::ENGAGED_BAND;
                let failed = run.increment(&st(&[0.; 4]), None, None, -0.05, 0.05, &mut Vec::new());
                assert!(matches!(failed, Err(Failure::Cutback(_))), "exercise an actual failed retry");
                assert_eq!(run.band, contact::ENGAGED_BAND, "a failed retry must not clear the band");
            }
            let first = succeeded(solve_increment(run, &[0.; 4], 0., 0.5, None));
            assert!(first.1 > 0, "exercise the actual Uzawa loop");
            assert_eq!(run.band, if seeded { contact::ENGAGED_BAND } else { 0. }, "retries and augmentations retain the band");
            let open = vec![0.0005; 4];
            let stale_error = tangent_error(run, &open, -0.05);
            if seeded {
                assert!(stale_error > 100., "prove the open state's stale-band tangent mismatch: {stale_error:e}");
            } else {
                assert!(stale_error < 1e-5);
            }
            let q = first.0.state.q.clone();
            run.commit_increment(&first.0.state, 0.5, &first.0.evaluation);
            let error = tangent_error(run, &open, -0.05);
            eprintln!("after accepted increment: band {} near-open tangent error {error:e}", run.band);
            let (predictor, _) = succeeded(run.tangent_predictor(&first.0.state, 0.5, -0.05)).unwrap();
            let second = succeeded(solve_increment(run, &q, 0.5, -0.05, Some(&predictor.q)));
            assert!(error < 1e-5, "a later open contact has a force-inconsistent tangent: {error:e}");
            assert!(second.0.evaluation.contact.iter().all(|c| c.pressure.iter().all(|p| p.abs() < 1e-8)));
            assert!(second.0.state.q.iter().all(|x| (*x - 0.0005).abs() < 1e-8), "{:?}", second.0.state.q);
        });
    }
}

fn frictional_fit() -> Model {
    use fieldcraft_model::{Friction, InitialPenetration, Interference};
    let mut model = blocks();
    let mut pair = model.contact("Interface").unwrap().clone();
    pair.initial_penetration = InitialPenetration::Interference(Interference::Length(0.01));
    pair.friction = Friction::coulomb(0.2);
    model.replace_contact("Interface", pair).unwrap();
    model
}

#[test]
fn sliding_grip_uses_the_steps_force_tolerance() {
    let mut model = frictional_fit();
    let mut step = model.step("Step").unwrap().clone();
    let Procedure::NonlinearStatic(settings) = &mut step.procedure else { panic!("test step") };
    settings.tolerances.force = 1e-4;
    model.replace_step(step).unwrap();
    with_run(&model, |run| {
        let grip = run.problem.contacts[0].sliding_grip;
        assert!((grip - 0.01).abs() <= f64::EPSILON, "expected the square root of the step tolerance, got {grip}");
    });
}

/// Press the blocks together by interference alone and shear the upper one far enough to
/// slide. The extra stiffness belongs to the Newton direction, never to the converged fit.
#[test]
fn sliding_grip_does_not_change_the_converged_fit() {
    let mut model = frictional_fit();
    for (name, values) in [("upper", [None, Some(0.), None, None, None, None]), ("top", [Some(0.008), None, Some(0.), None, None, None])] {
        model.replace_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values }).unwrap();
    }
    // Restrain one edge of the contact face and let the opposite edge slip.
    model.add_set("edge", Set { nodes: vec![9, 12], ..Set::default() }).unwrap();
    model
        .add_boundary_condition(
            "edge",
            BoundaryCondition::Displacement { target: Target::Set("edge".into()), values: [Some(0.), None, None, None, None, None] },
        )
        .unwrap();
    model.set_boundary_condition_active("Step", "edge", true).unwrap();
    let solve = |factor| {
        with_run(&model, |run| {
            let interface = &mut run.problem.contacts[0];
            assert!(interface.sliding_grip > 0.);
            interface.sliding_grip *= factor;
            let (c, _) = succeeded(solve_increment(run, &[0.; 6], 0., 1., None));
            let state = &c.evaluation.contact[0];
            assert!(state.pressure.iter().zip(&state.slipping).any(|(p, slip)| *p > 0. && *slip));
            (state.pressure.clone(), c.state.q, run.settings.tolerances)
        })
    };
    let (p, q, tol) = solve(1.);
    let (other_p, other_q, _) = solve(0.1);
    for (a, b, tolerance) in [(&p, &other_p, tol.force), (&q, &other_q, tol.displacement)] {
        let scale = a.iter().fold(0.0_f64, |max, x| max.max(x.abs()));
        assert!(a.iter().zip(b).all(|(x, y)| (x - y).abs() <= tolerance * scale), "{a:?} against {b:?}");
    }
}
