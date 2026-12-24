use super::*;
use fieldcraft_model::{Elastic, Formulation, Material, NonlinearStatic, Procedure, Section, SectionKind, Set, Step};

fn cubes(finite: bool, friction: Friction) -> (Mesh, Interface) {
    let mut model = Model::default();
    let cube = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]];
    for block in 0..2 {
        for (i, x) in cube.iter().enumerate() {
            model.set_node(8 * block + i as u32 + 1, [x[0], x[1], x[2] + f64::from(block)]).unwrap();
        }
        model.set_element(block + 1, ElementKind::Hex8, (1..=8).map(|i| i + 8 * block).collect()).unwrap();
    }
    model.add_set("all", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
    model.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 1000., poisson: 0.0 }), ..Material::default() }).unwrap();
    model
        .add_section(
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
    let top = ElementKind::Hex8.faces().iter().position(|face| face.iter().all(|i| cube[*i][2] == 1.0)).unwrap();
    model.add_set("main", Set { faces: vec![ElementFace { element: 1, face: top as u8 + 1 }], ..Set::default() }).unwrap();
    model.add_set("secondary", Set { faces: (1..=6).map(|face| ElementFace { element: 2, face }).collect(), ..Set::default() }).unwrap();
    let mut contact = Contact::new(ContactSurfaces::Pair { main: "main".into(), secondary: "secondary".into() });
    contact.friction = friction;
    model.add_contact("Interface", contact).unwrap();
    model.add_step(Step::new("Step", Procedure::NonlinearStatic(NonlinearStatic::default())), None).unwrap();
    let resolved = model.resolve().unwrap();
    let mesh = Mesh::new(&model, &resolved, crate::Limits::default().max_dofs).unwrap();
    let mut warnings = Vec::new();
    let interface = Interface::all(&model, &resolved, &mesh, finite, &mut warnings).unwrap().remove(0);
    assert!(warnings.is_empty(), "{warnings:?}");
    (mesh, interface)
}

fn tilted(mesh: &Mesh) -> Vec<f64> {
    let mut u = vec![0.0; mesh.dofs()];
    for (i, x) in mesh.xyz.iter().enumerate().filter(|(i, _)| mesh.labels[*i] >= 9) {
        let dofs = translations(mesh, i).unwrap();
        u[dofs[0]] = 0.001;
        u[dofs[2]] = -0.02 + 0.005 * x[0];
    }
    u
}

#[test]
fn small_sliding_nodes_take_the_reference_pair_normal() {
    let (mesh, interface) = cubes(false, Friction::NONE);
    let u = tilted(&mesh);
    let reference = vec![0.0; mesh.dofs()];
    let mut internal = reference.clone();
    let mut blocks = Vec::new();
    let state = interface.evaluate(&mesh, &u, &reference, &interface.committed(), 0.0, true, &mut internal, &mut blocks).unwrap();
    let result = interface.result(&mesh, &state, 0);
    assert!(result.normal_force > 0.0 && !blocks.is_empty());
    assert_eq!(result.normal_force, result.force[2]);
    for (i, node) in interface.nodes.iter().enumerate() {
        if mesh.labels[*node] <= 12 {
            // The corners of the bottom face too: the uncontacted sides do not tilt them.
            assert_eq!(state.normal[i], [0.0, 0.0, -1.0]);
        } else {
            assert_eq!(state.normal[i], [0.0; 3]);
            assert_eq!(result.pressure[i], 0.0);
        }
    }
}

#[test]
fn finite_sliding_nodes_take_the_current_overlap_normal() {
    let (mesh, interface) = cubes(true, Friction::NONE);
    let u = tilted(&mesh);
    let reference = vec![0.0; mesh.dofs()];
    let mut internal = reference.clone();
    let state = interface.evaluate(&mesh, &u, &reference, &interface.committed(), 0.0, false, &mut internal, &mut Vec::new()).unwrap();
    let direction = unit([0.005, 0.0, -1.0]).unwrap();
    for (i, support) in state.support.iter().enumerate().filter(|(_, a)| **a > 0.0) {
        assert!(support.is_finite());
        assert!((dot(state.normal[i], direction) - 1.0).abs() < 1e-12);
        assert_ne!(state.normal[i], [0.0, 0.0, -1.0]);
    }
}

#[test]
fn normalization_counts_each_paired_face_once_and_excludes_unpaired_scales() {
    for finite in [false, true] {
        let (mesh, mut interface) = cubes(finite, Friction::NONE);
        let zero = vec![0.0; mesh.dofs()];
        let mut pairs = interface.pairs(&mesh, &zero).unwrap();
        let (_, _, corners) = interface.sums(&pairs);
        for (face, found) in interface.secondary.iter_mut().zip(&pairs) {
            if found.is_empty() {
                // An unrelated thin, stiff side must not set the contact's penalty or tolerance.
                face.stiffness *= 100.0;
                face.thickness *= 0.01;
            }
        }
        let scales = interface.normalization(&pairs, &corners);
        for (i, node) in interface.nodes.iter().enumerate() {
            if mesh.labels[*node] <= 12 {
                assert!((scales.area[i] - 0.25).abs() < 1e-12);
                assert!((scales.penalty[i] - 15000.0).abs() < 1e-8);
                assert!((scales.thickness[i] - 1.0).abs() < 1e-12);
            } else {
                assert_eq!(scales.area[i], 0.0);
                assert_eq!(scales.penalty[i], 0.0);
            }
        }
        // More main-face segments on the same secondary face must not multiply its area.
        for (found, again) in pairs.iter_mut().zip(interface.pairs(&mesh, &zero).unwrap()) {
            found.extend(again);
        }
        assert_eq!(interface.normalization(&pairs, &corners), scales);
    }
}

#[test]
fn finite_sliding_normalization_follows_later_contact_and_separation() {
    let (mesh, interface) = cubes(true, Friction::coulomb(0.3));
    let reference = vec![0.0; mesh.dofs()];
    // The upper cube slid clear of the main face (no overlap, so no pair) or pressed onto it.
    let moved = |side: f64, height| {
        let mut u = reference.clone();
        for (i, _) in mesh.xyz.iter().enumerate().filter(|(i, _)| mesh.labels[*i] >= 9) {
            let dofs = translations(&mesh, i).unwrap();
            (u[dofs[0]], u[dofs[2]]) = (side, height);
        }
        u
    };
    let mut committed = interface.committed();
    for (side, height) in [(3.0, 0.0), (0.0, -0.02), (3.0, 0.0)] {
        let u = moved(side, height);
        let mut internal = reference.clone();
        let mut blocks = Vec::new();
        let state = interface.evaluate(&mesh, &u, &reference, &committed, 0.0, true, &mut internal, &mut blocks).unwrap();
        assert!(internal.iter().all(|f| f.is_finite()));
        assert!(blocks.iter().flat_map(|(_, data)| data).all(|v| v.is_finite()));
        assert!(interface.augmentation_error(&committed.multipliers, &state).is_finite());
        if side > 0.0 {
            assert!(state.gap.iter().all(Option::is_none));
            assert!(state.pressure.iter().all(|p| *p == 0.0));
            assert!(state.slip.iter().flatten().all(|s| *s == 0.0));
            assert!(blocks.is_empty());
            if committed.multipliers.iter().any(|p| *p > 0.0) {
                assert!(interface.augmentation_error(&committed.multipliers, &state) > GAP_TOLERANCE);
            }
        } else {
            for g in state.gap.iter().flatten() {
                assert!((g + 0.02).abs() < 1e-12);
            }
            assert!(state.pressure.iter().any(|p| *p > 0.0));
            committed.multipliers.clone_from(&state.pressure);
        }
    }
}

#[test]
fn supports_weight_the_normal_and_missing_or_cancelling_supports_have_no_direction() {
    for scale in [1e-200, 1.0, 1e200] {
        let found = |normal: Vec3, area: f64| {
            let mut support = [0.0; FACE_NODES];
            support[0] = area;
            Found { main: 0, gap: [0.0; FACE_NODES], support, normal: support.map(|a| normal.map(|n| a * n)) }
        };
        let pairs = vec![vec![found([1., 0., 0.], scale), found([0., 1., 0.], 3.0 * scale)]];
        let n = normals(&pairs, &[vec![0]], &[4.0 * scale, 0.0]);
        let direction = unit([1., 3., 0.]).unwrap();
        assert!((dot(n[0], direction) - 1.0).abs() < 1e-12);
        assert_eq!(n[1], [0.0; 3]);
        let opposing = vec![vec![found([1., 0., 0.], scale), found([-1., 0., 0.], scale)]];
        assert_eq!(normals(&opposing, &[vec![0]], &[2.0 * scale]), vec![[0.0; 3]]);
        assert_eq!(normals(&pairs, &[vec![0]], &[0.0]), vec![[0.0; 3]]);
    }
    let (mesh, interface) = cubes(false, Friction::coulomb(0.3));
    let u = tilted(&mesh);
    let reference = vec![0.0; mesh.dofs()];
    let mut internal = reference.clone();
    let mut state = interface.evaluate(&mesh, &u, &reference, &interface.committed(), 0.0, true, &mut internal, &mut Vec::new()).unwrap();
    // A cancelling support sum has no direction. Preserve the full physical force
    // as finite shear rather than manufacturing a normal or dividing by zero.
    state.normal.fill([0.0; 3]);
    let result = interface.result(&mesh, &state, 0);
    assert_eq!(result.normal_force, 0.0);
    assert!(result.pressure.iter().all(|p| *p == 0.0));
    assert!(result.shear.iter().flatten().all(|v| v.is_finite()));
    assert!(result.force.iter().any(|f| *f != 0.0));
}

/// Two quad4 blocks of a generalized plane strain section, 0.7 thick about (0.4, 0.3): the upper one, narrower than the
/// lower one, faces it with its bottom edge.
fn sections() -> (Mesh, Interface) {
    let mut model = Model::default();
    for (block, x) in [[[0., 0.], [1., 0.], [1., 1.], [0., 1.]], [[0.2, 1.], [0.8, 1.], [0.8, 2.], [0.2, 2.]]].iter().enumerate() {
        let first = 4 * block as u32 + 1;
        for (i, p) in x.iter().enumerate() {
            model.set_node(first + i as u32, [p[0], p[1], 0.0]).unwrap();
        }
        model.set_element(block as u32 + 1, ElementKind::Quad4, (first..first + 4).collect()).unwrap();
    }
    model.add_set("all", Set { elements: vec![1, 2], ..Set::default() }).unwrap();
    model.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young: 1000., poisson: 0.3 }), ..Material::default() }).unwrap();
    model.add_reference_point("RP", fieldcraft_model::ReferencePoint { xyz: [0.4, 0.3, 0.0], label: 0 }).unwrap();
    let section = Section {
        set: "all".into(),
        material: "Mat".into(),
        kind: SectionKind::GeneralizedPlaneStrain { thickness: 0.7 },
        formulation: Formulation::default(),
        reference_point: Some("RP".into()),
    };
    model.add_section("slab", section).unwrap();
    model.add_set("main", Set { edges: vec![ElementEdge { element: 1, edge: 3 }], ..Set::default() }).unwrap();
    model.add_set("secondary", Set { edges: vec![ElementEdge { element: 2, edge: 1 }], ..Set::default() }).unwrap();
    model.add_contact("Interface", Contact::new(ContactSurfaces::Pair { main: "main".into(), secondary: "secondary".into() })).unwrap();
    model.add_step(Step::new("Step", Procedure::NonlinearStatic(NonlinearStatic::default())), None).unwrap();
    let resolved = model.resolve().unwrap();
    let mesh = Mesh::new(&model, &resolved, crate::Limits::default().max_dofs).unwrap();
    let interface = Interface::all(&model, &resolved, &mesh, true, &mut Vec::new()).unwrap().remove(0);
    (mesh, interface)
}

/// The upper block pressed in askew by about 0.02, the planes moved by `q`.
fn pressed(mesh: &Mesh, q: [f64; 3]) -> Vec<f64> {
    let mut u = vec![0.0; mesh.dofs()];
    for (i, x) in mesh.xyz.iter().enumerate().filter(|(i, _)| mesh.labels[*i] >= 5) {
        let dofs = translations(mesh, i).unwrap();
        u[dofs[0]] = 0.01 + 0.02 * (x[1] - 1.0);
        u[dofs[1]] = -0.02 + 0.01 * (x[0] - 0.2);
    }
    let planes = mesh.elements[0].reference_dofs(&mesh.layout).unwrap().unwrap();
    for (d, v) in planes.iter().zip(q) {
        u[*d] = v;
    }
    u
}

/// The contact of generalized plane strain sections: the pressure acts on the current length of the fibres, and the tangent
/// is the derivative of the forces over the corners and the planes' motion together.
#[test]
fn contact_between_planes_weighs_the_current_fibres() {
    let (mesh, interface) = sections();
    let q = [0.2, 0.15, -0.1];
    let u = pressed(&mesh, q);
    let forces = |u: &[f64]| {
        let mut internal = vec![0.0; u.len()];
        let state = interface.evaluate(&mesh, u, u, &interface.committed(), 0.0, false, &mut internal, &mut Vec::new()).unwrap();
        (internal, state)
    };
    let (mut internal, mut blocks) = (vec![0.0; u.len()], Vec::new());
    let state = interface.evaluate(&mesh, &u, &u, &interface.committed(), 0.0, true, &mut internal, &mut blocks).unwrap();
    assert!(state.pressure.iter().all(|p| *p > 0.0), "both corners press: {:?}", state.pressure);
    let plain = forces(&u).0;
    let largest = plain.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    assert!(
        internal.iter().zip(&plain).all(|(a, b)| (a - b).abs() < 1e-13 * largest),
        "the forces with and without the tangent: {internal:?} {plain:?}"
    );

    // The support is the overlap's length times the mean fibre: the fibre is linear along the straight edge.
    let xs = Interface::corners(&mesh, &u, &interface.secondary[0]);
    let mid = [0.5 * (xs[0][0] + xs[1][0]), 0.5 * (xs[0][1] + xs[1][1])];
    let length = norm(sub(xs[1], xs[0]));
    let want = length * (0.7 + q[0] + q[1] * (mid[1] - 0.3) - q[2] * (mid[0] - 0.4));
    let support: f64 = state.support.iter().sum();
    assert!((support - want).abs() < 1e-13, "{support} vs {want}");

    let mut stiffness = vec![vec![0.0; u.len()]; u.len()];
    for (slots, data) in &blocks {
        let (dofs, data) = over_unknowns(&mesh, slots, data).unwrap();
        for (r, i) in dofs.iter().enumerate() {
            for (c, j) in dofs.iter().enumerate() {
                stiffness[*i][*j] += data[r * dofs.len() + c];
            }
        }
    }
    let scale = stiffness.iter().flatten().fold(0.0f64, |m, v| m.max(v.abs()));
    let planes = mesh.elements[0].reference_dofs(&mesh.layout).unwrap().unwrap();
    assert!(planes.iter().all(|d| stiffness[*d].iter().any(|v| v.abs() > 1e-6 * scale)), "the planes are coupled to the corners");
    let h = 1e-6;
    for j in 0..u.len() {
        let shifted = |s: f64| {
            let mut v = u.clone();
            v[j] += s;
            forces(&v).0
        };
        let (plus, minus) = (shifted(h), shifted(-h));
        for (i, row) in stiffness.iter().enumerate() {
            let numeric = (plus[i] - minus[i]) / (2.0 * h);
            assert!((numeric - row[j]).abs() < 1e-7 * scale, "{i} {j}: {numeric} vs {}", row[j]);
        }
    }
}

/// Planes that meet over a contact edge are an element error, which cuts the increment back.
#[test]
fn planes_that_meet_at_a_contact_are_degenerate() {
    let (mesh, interface) = sections();
    let u = pressed(&mesh, [-0.8, 0.0, 0.0]);
    let e = interface.evaluate(&mesh, &u, &u, &interface.committed(), 0.0, false, &mut vec![0.0; u.len()], &mut Vec::new()).unwrap_err();
    assert!(matches!(e, Error::Element { label: 2, source: fieldcraft_fem::Error::Degenerate(_) }), "{e}");
}
