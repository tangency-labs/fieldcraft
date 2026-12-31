use super::*;
use fieldcraft_model::{Elastic, Formulation, Material, NonlinearStatic, Procedure, Section, SectionKind, Set, Step};

/// Two unit cubes, the upper one `gap` above the lower one and `aside` along x.
fn apart(gap: f64, aside: f64, finite: bool, friction: Friction) -> (Mesh, Interface) {
    let mut model = Model::default();
    let cube = [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 1.], [1., 1., 1.], [0., 1., 1.]];
    for block in 0..2 {
        for (i, x) in cube.iter().enumerate() {
            model.set_node(8 * block + i as u32 + 1, [x[0] + f64::from(block) * aside, x[1], x[2] + f64::from(block) * (1.0 + gap)]).unwrap();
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
    assert!(gap < 0.0 || warnings.is_empty(), "{warnings:?}");
    (mesh, interface)
}

fn cubes(finite: bool, friction: Friction) -> (Mesh, Interface) {
    apart(0.0, 0.0, finite, friction)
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
    let state = interface.evaluate(&mesh, &u, &reference, &interface.committed(), 0.0, false, true, &mut internal, &mut blocks).unwrap();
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
    let state = interface.evaluate(&mesh, &u, &reference, &interface.committed(), 0.0, false, false, &mut internal, &mut Vec::new()).unwrap();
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
        let state = interface.evaluate(&mesh, &u, &reference, &committed, 0.0, false, true, &mut internal, &mut blocks).unwrap();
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
    let mut state = interface.evaluate(&mesh, &u, &reference, &interface.committed(), 0.0, false, true, &mut internal, &mut Vec::new()).unwrap();
    // A cancelling support sum has no direction. Preserve the full physical force
    // as finite shear rather than manufacturing a normal or dividing by zero.
    state.normal.fill([0.0; 3]);
    let result = interface.result(&mesh, &state, 0);
    assert_eq!(result.normal_force, 0.0);
    assert!(result.pressure.iter().all(|p| *p == 0.0));
    assert!(result.shear.iter().flatten().all(|v| v.is_finite()));
    assert!(result.force.iter().any(|f| *f != 0.0));
}

/// A start gap of round-off is taken out over the area in contact: a face that slides half off
/// its main face still only touches, everywhere it is covered.
#[test]
fn a_start_gap_taken_out_scales_with_the_overlap() {
    let (mesh, interface) = apart(1e-6, 0.0, true, Friction::NONE);
    let reference = vec![0.0; mesh.dofs()];
    let moved = |x: f64, z: f64| {
        let mut u = reference.clone();
        for i in (0..mesh.xyz.len()).filter(|i| mesh.labels[*i] >= 9) {
            let dofs = translations(&mesh, i).unwrap();
            u[dofs[0]] = x;
            u[dofs[2]] = z;
        }
        interface.evaluate(&mesh, &u, &reference, &interface.committed(), 0.0, false, false, &mut reference.clone(), &mut Vec::new()).unwrap()
    };
    for x in [0.0, 0.5] {
        let (touching, pressed) = (moved(x, 0.0), moved(x, -1e-3));
        assert!(touching.gap.iter().flatten().count() >= 4);
        assert!(touching.gap.iter().flatten().all(|g| g.abs() < 1e-12), "slid by {x}: {:?}", touching.gap);
        assert!(pressed.nodal_force.iter().map(|f| f[2]).sum::<f64>().abs() > 0.0);
    }
}

/// A gap too large to be round-off stays one where the faces hardly overlap, though the weighted
/// gap there is small over the faces' whole area.
#[test]
fn a_real_gap_over_a_sliver_of_overlap_is_kept() {
    let (mesh, mut interface) = apart(1e-3, 0.9999, true, Friction::NONE);
    assert!(interface.offset.iter().all(|o| *o == 0.0), "{:?}", interface.offset);
    let (gaps, support, _) = interface.sums(&interface.pairs(&mesh, &vec![0.0; mesh.dofs()]).unwrap());
    let open: Vec<f64> = gaps.iter().zip(&support).filter_map(|(g, a)| Some((*g)? / a)).collect();
    assert!(!open.is_empty() && open.iter().all(|g| (g - 1e-3).abs() < 1e-9), "{open:?}");
    // Nor does it hold the block where an increment starts, and the error names the contact.
    let zero = vec![0.0; mesh.dofs()];
    let mut blocks = Blocks::new();
    let state = interface.evaluate(&mesh, &zero, &zero, &interface.committed(), 0.0, true, true, &mut zero.clone(), &mut blocks).unwrap();
    assert!(blocks.is_empty() && !state.touches() && interface.loose(&state).is_some_and(|m| m.contains("open at the start")));
    // As deep an overlap over the sliver is one too: adjusted with a warning, or refused.
    let sunk: Vec<f64> = (0..mesh.xyz.len()).map(|i| if mesh.labels[i] >= 9 { mesh.xyz[i][2] - 2e-3 } else { mesh.xyz[i][2] }).collect();
    let mut mesh = mesh;
    mesh.xyz.iter_mut().zip(sunk).for_each(|(x, z)| x[2] = z);
    let mut warnings = Vec::new();
    interface = interface.overclosure(&mesh, InitialPenetration::Adjust, &mut warnings).unwrap();
    assert!(warnings.iter().any(|w| w.contains("start inside the main surface")), "{warnings:?}");
    interface.offset.fill(0.0);
    assert!(interface.overclosure(&mesh, InitialPenetration::Refuse, &mut warnings).is_err());
}

/// Far from the origin, where coordinates are coarse, an overlap that matters for the elements'
/// size is still adjusted with a warning or refused. A node that carries pressure touches, whatever
/// gap the augmentation has left it.
#[test]
fn an_overlap_far_from_the_origin_is_not_round_off() {
    let (mut mesh, mut interface) = apart(-5e-4, 0.0, true, Friction::NONE);
    mesh.xyz.iter_mut().for_each(|x| x[0] += 1e6);
    interface.offset.fill(0.0);
    let zero = vec![0.0; mesh.dofs()];
    let mut state =
        interface.evaluate(&mesh, &zero, &zero, &interface.committed(), 0.0, false, false, &mut zero.clone(), &mut Blocks::new()).unwrap();
    assert!(state.pressure.iter().any(|p| *p > 0.0));
    state.gap.iter_mut().flatten().for_each(|g| *g = 1.0);
    assert!(state.touches());
    let mut warnings = Vec::new();
    interface = interface.overclosure(&mesh, InitialPenetration::Adjust, &mut warnings).unwrap();
    assert!(warnings.iter().any(|w| w.contains("start inside the main surface")), "{warnings:?}");
    interface.offset.fill(0.0);
    assert!(interface.overclosure(&mesh, InitialPenetration::Refuse, &mut warnings).is_err());
}
