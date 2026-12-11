use super::*;

fn x_coordinates(points: &Points, vertices: &[u32]) -> Vec<f64> {
    vertices.iter().map(|&v| points.at(v).unwrap()[0]).collect()
}

#[test]
fn a_partial_ridge_shares_its_finer_subdivision_with_the_long_ridge() {
    let mut points = Points::default();
    for p in [[0., 0., 0.], [1., 0., 0.], [2., 0., 0.], [0., 1e-12, 0.], [1., 1e-12, 0.]] {
        points.insert(p).unwrap();
    }
    let mut ridges = Ridges::default();
    ridges.register(&[0, 2], 1., [1, 2]).unwrap();
    ridges.register(&[1, 0], 0.5, [3, 1]).unwrap();
    ridges.register(&[3, 4], 0.2, [4, 5]).unwrap();
    ridges.reconcile(&points, BTreeSet::new()).unwrap();
    let splits = ridges.divide(&mut points, 100, None).unwrap();
    let long = &ridges.0[&[0, 2]].divided;
    let short = &ridges.0[&[0, 1]].divided;
    assert_eq!(x_coordinates(&points, long), [0., 0.5, 1., 2.]);
    assert_eq!(&long[..3], short);
    assert_eq!(splits[&[0, 2]], *long);
}

#[test]
fn exact_slots_reserve_a_distinct_match_for_each_existing_vertex() {
    let mut points = Points::default();
    for x in [0., 4., 5., 16.] {
        points.insert([x, 0., 0.]).unwrap();
    }
    let mut exact = Prescription { label: "Seed".into(), minimum: false, biased: false, fractions: vec![0., 0.25, 0.5, 0.75, 1.], tolerance: 3. };
    let (vs, slots) = exact.fit(&points, &[0, 1, 2, 3]).unwrap();
    assert_eq!(vs.iter().map(|p| p[0]).collect::<Vec<_>>(), [0., 4., 5., 12., 16.]);
    assert_eq!(slots, [0, 1, 2, 4]);
    exact.tolerance = 2.;
    assert!(exact.fit(&points, &[0, 1, 2, 3]).is_err());
}

fn split_seed_fixture(part: (SeedConstraint, usize), whole: Option<(SeedConstraint, usize)>) -> Result<Vec<f64>> {
    let mut points = Points::default();
    for p in [[0., 0., 0.], [8., 0., 0.], [16., 0., 0.], [16., 16., 0.], [0., 16., 0.]] {
        points.insert(p)?;
    }
    let left = [[0, 1, 4], [1, 3, 4], [1, 2, 3]];
    let right = left.map(|[a, b, c]| [a, c, b]);
    let mut ridges = Ridges::default();
    let patch = Patch::new(&points, &left, &right, 32., [1, 2], &mut ridges, &BTreeSet::new())?;
    ridges.reconcile(&points, BTreeSet::new())?;
    for (name, end, (constraint, count)) in std::iter::once(("Half", 8., part)).chain(whole.map(|p| ("Whole", 16., p))) {
        let seed = EdgeSeed { name: name.into(), points: vec![[end, 0., 0.], [0., 0., 0.]], tolerance: 0., count, constraint, bias: None };
        patch.seed(&points, &mut ridges, &seed, "Interface", 100, &mut 0)?;
    }
    ridges.divide(&mut points, 100, None)?;
    Ok(x_coordinates(&points, &ridges.0[&[0, 2]].divided))
}

#[test]
fn split_collinear_cad_seeds_preserve_compatible_exact_and_minimum_subchains() {
    use SeedConstraint::{Exact, Min};
    assert_eq!(split_seed_fixture((Exact, 2), None).unwrap(), [0., 4., 8., 16.]);
    assert_eq!(split_seed_fixture((Exact, 2), Some((Exact, 4))).unwrap(), [0., 4., 8., 12., 16.]);
    let conflict = split_seed_fixture((Exact, 3), Some((Exact, 4))).unwrap_err().to_string();
    assert!(conflict.contains("Half") && conflict.contains("Whole"), "{conflict}");
    assert_eq!(split_seed_fixture((Min, 2), Some((Exact, 4))).unwrap(), [0., 4., 8., 12., 16.]);
    assert!(split_seed_fixture((Min, 3), Some((Exact, 4))).is_err());
    let extended = split_seed_fixture((Exact, 1), Some((Min, 4))).unwrap();
    assert_eq!(extended.len(), 5);
    assert_eq!(&extended[..2], &[0., 8.]);
}

#[test]
fn rounded_oblique_faces_need_identical_vertices() {
    let p = [[0.0, 0.0, 0.1], [1.0, 0.0, 0.2], [1.0, 1.0, 0.4], [0.0, 1.0, 0.3]];
    let mut points = Points::default();
    for q in p {
        points.insert(q).unwrap();
    }
    let left = [[0, 1, 3], [1, 2, 3]];
    let right = [[0, 2, 1], [0, 3, 2]];
    let [a, b, c, d] = p.map(|q| Point3::try_from(q).unwrap());
    assert!(!orient3d(&a, &b, &d, &c).is_zero());
    assert!(Patch::new(&points, &left, &right, 2.0, [1, 2], &mut Ridges::default(), &BTreeSet::new()).is_ok());

    let shifted = p.map(|mut q| {
        q[2] = q[2].next_up();
        points.insert(q).unwrap()
    });
    let across_gap = right.map(|tri| tri.map(|v| shifted[v as usize]));
    assert!(Patch::new(&points, &left, &across_gap, 2.0, [1, 2], &mut Ridges::default(), &BTreeSet::new()).is_err());
    let far = points.insert([1.0, 1.0, 0.401]).unwrap();
    let warp = |tri: Tri| tri.map(|v| if v == 2 { far } else { v });
    assert!(Patch::new(&points, &left.map(warp), &right.map(warp), 2.0, [1, 2], &mut Ridges::default(), &BTreeSet::new()).is_err());
}

#[test]
fn a_rim_alias_applies_to_every_overlapping_ridge_and_to_seed_endpoints() {
    let mut points = Points::default();
    let u = (2.0_f64 / 3.0).next_down();
    let v = 2.0_f64 / 3.0;
    for x in [0.0, u, v, 1.0, 2.0] {
        points.insert([x, 0.0, 0.0]).unwrap();
    }
    let mut ridges = Ridges::default();
    ridges.register(&[0, 1, 4], 2.0, [1, 2]).unwrap();
    ridges.register(&[4, 2, 0], 2.0, [2, 1]).unwrap();
    ridges.register(&[0, 3], 2.0, [3, 1]).unwrap();
    ridges.register(&[3, 0], 2.0, [3, 2]).unwrap();
    let aliases = ridges.reconcile(&points, BTreeSet::new()).unwrap();
    assert_eq!(aliases.get(&(2, 2)), Some(&1));

    let b = points.insert([0.0, 1.0, 0.0]).unwrap();
    let frame = Frame::new(&points, [0, 4, b]).unwrap();
    let patch = Patch { frame, loops: vec![vec![[0, 4]]], size: 2.0 };
    for x in [u, v] {
        let seed = EdgeSeed {
            name: format!("seed at {x}"),
            points: vec![[0.0; 3], [x, 0.0, 0.0]],
            tolerance: v - u,
            count: 1,
            bias: None,
            constraint: SeedConstraint::Exact,
        };
        assert_eq!(patch.seed(&points, &mut ridges, &seed, "AB", 100, &mut 0).unwrap(), ([0, 4], [0, 1]));
    }
    ridges.divide(&mut points, 100, None).unwrap();
    assert_eq!(&ridges.0[&[0, 4]].divided[..3], &ridges.0[&[0, 3]].divided);
    assert_eq!(ridges.chain([0, 4], [0, 1], &mut { usize::MAX }).unwrap(), [0, 1]);
    let mut budget = 3;
    assert_eq!(ridges.chain([0, 4], [0, 1], &mut budget).unwrap(), [0, 1]);
    assert!(ridges.chain([0, 4], [0, 1], &mut budget).unwrap_err().is_limit());
}

#[test]
fn minimum_rim_bias_survives_sizing_and_curved_prescriptions_are_explicitly_refused() {
    let mut points = Points::default();
    for q in [[0., 0., 0.], [8., 0., 0.], [0., 1., 0.]] {
        points.insert(q).unwrap();
    }
    let mut ridges = Ridges::default();
    let patch = Patch::new(&points, &[[0, 1, 2]], &[[0, 2, 1]], 4.0, [1, 2], &mut ridges, &BTreeSet::new()).unwrap();
    ridges.reconcile(&points, BTreeSet::new()).unwrap();
    let mut seed = EdgeSeed {
        name: "Rim".into(),
        points: vec![[0.0; 3], [4.0, -0.5, 0.0], [8.0, 0.0, 0.0]],
        tolerance: 1.0,
        count: 2,
        bias: Some(fieldcraft_model::Bias { ratio: 3.0, toward: BiasToward::Start }),
        constraint: SeedConstraint::Min,
    };
    let error = patch.seed(&points, &mut ridges, &seed, "Rim", 100, &mut 0).unwrap_err().to_string();
    assert!(error.contains("curved trim edge"), "{error}");
    seed.points.remove(1);
    patch.seed(&points, &mut ridges, &seed, "Rim", 100, &mut 0).unwrap();
    ridges.divide(&mut points, 100, None).unwrap();
    assert_eq!(x_coordinates(&points, &ridges.chain([0, 1], [0, 1], &mut { usize::MAX }).unwrap()), [0.0, 2.0, 8.0]);
    ridges.divide(&mut points, 100, Some(&crate::size::UniformSize(1.0))).unwrap();
    let graded = x_coordinates(&points, &ridges.chain([0, 1], [0, 1], &mut { usize::MAX }).unwrap());
    assert!(graded.len() >= 9 && graded.contains(&2.0), "{graded:?}");
    let spatial = |p: [f64; 3]| if p[0] < 0.75 { 0.125 } else { 1.0 };
    ridges.divide(&mut points, 100, Some(&spatial)).unwrap();
    let fine = x_coordinates(&points, &ridges.chain([0, 1], [0, 1], &mut { usize::MAX }).unwrap());
    assert!(fine.contains(&2.0) && fine[1] < 0.25, "{fine:?}");
}

#[test]
fn three_incident_regions_share_one_rounded_midpoint() {
    let mut points = Points::default();
    for x in [0.0, 2.0, 1.0_f64.next_down(), 1.0, 1.0_f64.next_up()] {
        points.insert([x, 0.0, 0.0]).unwrap();
    }
    let mut ridges = Ridges::default();
    for (sample, sides) in [(2, [1, 2]), (3, [2, 3]), (4, [3, 1])] {
        ridges.register(&[0, sample, 1], 2.0, sides).unwrap();
    }
    let aliases = ridges.reconcile(&points, BTreeSet::new()).unwrap();
    assert_eq!(aliases, BTreeMap::from([((2, 3), 2), ((3, 4), 2)]));
    ridges.divide(&mut points, 25, None).unwrap();
    assert_eq!(ridges.chain([0, 1], [0, 1], &mut { usize::MAX }).unwrap(), [0, 2, 1]);
}

#[test]
fn only_an_unprotected_roundoff_sample_on_a_known_opposite_edge_can_be_collapsed() {
    let mut points = Points::default();
    for q in [[0., 0., 0.], [3., 1., 0.], [0., 3., 0.], [1., 1. / 3., 0.], [1., 0.34, 0.]] {
        points.insert(q).unwrap();
    }
    let right = [[0, 2, 1]];
    let patch = |sample, protected| Patch::new(&points, &[[0, sample, 2], [sample, 1, 2]], &right, 4.0, [1, 2], &mut Ridges::default(), &protected);
    assert!(patch(3, BTreeSet::new()).is_ok());
    assert!(patch(3, BTreeSet::from([3])).is_err());
    assert!(patch(4, BTreeSet::new()).is_err());
}

#[test]
fn heavily_shared_subdivisions_are_bounded_before_expanding_ridge_copies() {
    let mut points = Points::default();
    for x in [0., 1., 2., 3., 4., 5.] {
        points.insert([x, 0., 0.]).unwrap();
    }
    let mut ridges = Ridges::default();
    for end in 1..=5 {
        ridges.register(&[0, end], if end == 1 { 0.01 } else { 8.0 }, [1, 2]).unwrap();
    }
    ridges.reconcile(&points, BTreeSet::new()).unwrap();
    let error = ridges.divide(&mut points, 40, None).unwrap_err().to_string();
    assert!(error.contains("expanded material rim subdivisions"), "{error}");
}

#[test]
fn planar_patch_checks_its_remaining_interior_point_budget_while_refining() {
    let boundary = vec![vec![[0., 0.], [1., 0.], [1., 1.], [0., 1.]]];
    let size = crate::size::UniformSize(0.2);
    let options = QuadOptions::default();
    let error = free_tri_mesh_with_budget(&boundary, &size, &options, 0).unwrap_err().to_string();
    assert!(error.contains("max_points during patch triangulation"), "{error}");
}
