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
    let patch = Patch::new(&points, [&left, &right], [None; 2], 32., [1, 2], &mut ridges, &BTreeSet::new())?;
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
fn rounded_oblique_faces_need_matching_facets_only_without_cad_support() {
    let p = [[0.0, 0.0, 0.1], [1.0, 0.0, 0.2], [1.0, 1.0, 0.4], [0.0, 1.0, 0.3]];
    let mut points = Points::default();
    for q in p {
        points.insert(q).unwrap();
    }
    let left = [[0, 1, 3], [1, 2, 3]];
    let right = [[0, 2, 1], [0, 3, 2]];
    let [a, b, c, d] = p.map(|q| Point3::try_from(q).unwrap());
    assert!(!orient3d(&a, &b, &d, &c).is_zero());
    assert!(crate::predicates::orient3d_filter(&a, &b, &d, &c).is_none());
    // With no CAD support, changing the diagonal opens a gap despite identical vertex sets.
    assert!(Patch::new(&points, [&left, &right], [None; 2], 2.0, [1, 2], &mut Ridges::default(), &BTreeSet::new()).is_err());
    let matching = [[3, 2, 1], [1, 0, 3]];
    assert!(Patch::new(&points, [&left, &matching], [None; 2], 2.0, [1, 2], &mut Ridges::default(), &BTreeSet::new()).is_ok());

    // Both planes contain the same trim, with different origins and opposite normals.
    let planes = [
        Some(AnalyticSurface::Plane { point: p[0], normal: [-0.1, -0.2, 1.] }),
        Some(AnalyticSurface::Plane { point: p[2], normal: [0.1, 0.2, -1.] }),
    ];
    let mut ridges = Ridges::default();
    let patch = Patch::new(&points, [&left, &right], planes, 0.2, [1, 2], &mut ridges, &BTreeSet::new()).unwrap();
    assert!(matches!(patch.support, Support::Plane(_)));
    ridges.reconcile(&points, BTreeSet::new()).unwrap();
    ridges.divide(&mut points, 500, None).unwrap();
    let first_interior = points.xyz.len();
    let tris = patch.triangulate(&mut points, &ridges, 500, None).unwrap();
    assert!(tris.len() > 2);
    assert!(points.xyz.len() > first_interior);
    for &[x, y, z] in &points.xyz[first_interior..] {
        assert!((z - (0.1 + 0.1 * x + 0.2 * y)).abs() <= f64::EPSILON);
    }
    let wrong = Some(AnalyticSurface::Plane { point: p[2], normal: [0.1, 0.3, -1.] });
    assert!(Patch::new(&points, [&left, &right], [planes[0], wrong], 2., [1, 2], &mut Ridges::default(), &BTreeSet::new()).is_err());

    // Even a one-ULP gap is a distinct 3D trim despite identical projections.
    let shifted = p.map(|mut q| {
        q[2] = q[2].next_up();
        points.insert(q).unwrap()
    });
    let across_gap = matching.map(|tri| tri.map(|v| shifted[v as usize]));
    assert!(Patch::new(&points, [&left, &across_gap], [None; 2], 2.0, [1, 2], &mut Ridges::default(), &BTreeSet::new()).is_err());
    assert!(Patch::new(&points, [&left, &across_gap], planes, 2., [1, 2], &mut Ridges::default(), &BTreeSet::new()).is_err());
    let far = points.insert([1.0, 1.0, 0.401]).unwrap();
    let warp = |tri: Tri| tri.map(|v| if v == 2 { far } else { v });
    assert!(Patch::new(&points, [&left.map(warp), &right.map(warp)], [None; 2], 2.0, [1, 2], &mut Ridges::default(), &BTreeSet::new()).is_err());
    let folded = Patch::new(&points, [&left.map(warp), &matching.map(warp)], [None; 2], 2.0, [1, 2], &mut Ridges::default(), &BTreeSet::new());
    assert!(folded.err().unwrap().to_string().contains("fold"));
    assert!(Patch::new(&points, [&left.map(warp), &right.map(warp)], planes, 2., [1, 2], &mut Ridges::default(), &BTreeSet::new()).is_err());
}

#[test]
fn a_large_translation_parallel_to_a_cad_plane_cannot_hide_a_fold() {
    let x = 2.0_f64.powi(45);
    let mut points = Points::default();
    for q in [[x, 0., 0.], [x + 1., 0., 0.], [x + 1., 1., 1. / 256.], [x, 1., 0.]] {
        points.insert(q).unwrap();
    }
    let plane = Some(AnalyticSurface::Plane { point: [x, 0., 0.], normal: [0., 0., 1.] });
    let left = [[0, 1, 3], [1, 2, 3]];
    let right = left.map(|[a, b, c]| [b, a, c]);
    let folded = Patch::new(&points, [&left, &right], [plane; 2], 2., [1, 2], &mut Ridges::default(), &BTreeSet::new());
    assert!(folded.err().unwrap().to_string().contains("fold"));
}

#[test]
fn a_narrow_first_facet_does_not_set_the_patch_slopes() {
    let mut points = Points::default();
    for q in [[0., 0., 0.1], [1., 0., 0.2], [1., 1., 0.4], [0., 1., 0.3], [0.5, 0.0001, 0.15002_f64.next_up()]] {
        points.insert(q).unwrap();
    }
    let mut left = [[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]];
    let right = left.map(|[a, b, c]| [b, a, c]);
    // Extrapolating the small height error from the first facet amplifies it by 10,000.
    let needle = Frame::new(&points, left[0], None).unwrap();
    assert!(needle.check_heights(&points, &left).is_err());
    for _ in 0..left.len() {
        let patch = Patch::new(&points, [&left, &right], [None; 2], 2., [1, 2], &mut Ridges::default(), &BTreeSet::new()).unwrap();
        assert!(matches!(patch.support, Support::Facets(_)));
        left.rotate_left(1);
    }
}

#[test]
fn off_plane_refinement_preserves_the_shared_diagonal_and_lifts_on_each_facet() {
    // The lower half is flat. The upper half rises by one unit roundoff at y - x = 1.
    let mut points = Points::default();
    let height = f64::EPSILON / 2.0;
    for p in [[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., height]] {
        points.insert(p).unwrap();
    }
    let left = [[0, 1, 2], [0, 2, 3]];
    let right = [[0, 3, 2], [0, 2, 1]];
    let mut ridges = Ridges::default();
    let patch = Patch::new(&points, [&left, &right], [None; 2], 0.2, [1, 2], &mut ridges, &BTreeSet::new()).unwrap();
    ridges.reconcile(&points, BTreeSet::new()).unwrap();
    ridges.divide(&mut points, 500, None).unwrap();
    assert!(matches!(patch.triangulate(&mut points, &ridges, 1, None), Err(Error::Limit(_))));
    // Rim nodes come from 3D edge interpolation. Only new interior nodes use the facet lift.
    let first_interior = points.xyz.len();
    let tris = patch.triangulate(&mut points, &ridges, 500, None).unwrap();
    for t in tris {
        let xyz = t.map(|v| points.at(v).unwrap());
        assert!(xyz.iter().all(|p| p[0] <= p[1]) || xyz.iter().all(|p| p[0] >= p[1]));
    }
    let interior = &points.xyz[first_interior..];
    assert!(interior.iter().any(|p| p[0] < p[1]));
    assert!(interior.iter().any(|p| p[0] > p[1]));
    for &[x, y, z] in interior {
        assert_eq!(z, height * (y - x).max(0.0));
    }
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
    let frame = Frame::new(&points, [0, 4, b], None).unwrap();
    let patch = Patch { support: Support::Plane(frame), loops: vec![vec![[0, 4]]], size: 2.0 };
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
    assert_eq!(ridges.0[&[0, 4]].seed_positions.len(), 2);
    assert_eq!(ridges.chain([0, 4], [1, 0], &mut { usize::MAX }).unwrap(), [1, 0]);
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
    let patch = Patch::new(&points, [&[[0, 1, 2]], &[[0, 2, 1]]], [None; 2], 4.0, [1, 2], &mut ridges, &BTreeSet::new()).unwrap();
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
    assert_eq!(ridges.0[&[0, 1]].divided, [0, 2, 1]);
}

#[test]
fn only_an_unprotected_roundoff_sample_on_a_known_opposite_edge_can_be_collapsed() {
    let mut points = Points::default();
    for q in [[0., 0., 0.], [3., 1., 0.], [0., 3., 0.], [1., 1. / 3., 0.], [1., 0.34, 0.]] {
        points.insert(q).unwrap();
    }
    let right = [[0, 2, 1]];
    let patch = |sample, protected| {
        Patch::new(&points, [&[[0, sample, 2], [sample, 1, 2]], &right], [None; 2], 4.0, [1, 2], &mut Ridges::default(), &protected)
    };
    assert!(patch(3, BTreeSet::new()).is_ok());
    assert!(patch(3, BTreeSet::from([3])).is_err());
    assert!(patch(4, BTreeSet::new()).is_err());
}

#[test]
fn independently_rounded_samples_need_straight_spans_on_both_sides() {
    let mut points = Points::default();
    let y: f64 = 1. / 3.;
    for q in [[0., 0., 0.], [3., 1., 0.], [0., 3., 0.], [1., y, 0.], [1., y.next_up(), 0.], [1., 0.34, 0.]] {
        points.insert(q).unwrap();
    }
    let planes = [1., -1.].map(|z| Some(AnalyticSurface::Plane { point: [0.; 3], normal: [0., 0., z] }));
    let patch = |sample, protected| {
        Patch::new(&points, [&[[0, 3, 2], [3, 1, 2]], &[[2, sample, 0], [2, 1, sample]]], planes, 4.0, [1, 2], &mut Ridges::default(), &protected)
    };
    assert!(patch(4, BTreeSet::new()).is_ok());
    assert!(patch(4, BTreeSet::from([4])).is_err());
    assert!(patch(5, BTreeSet::new()).is_err());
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
