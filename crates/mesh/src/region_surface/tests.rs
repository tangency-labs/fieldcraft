use super::*;
use crate::cdt::tests::cube;

const FACES: [u32; 12] = [0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5];

fn box_mesh(origin: [f64; 3], sizes: [f64; 3]) -> (Vec<[f64; 3]>, Vec<Tri>, Vec<u32>) {
    let (points, mut ts) = cube();
    for (i, t) in ts.iter_mut().enumerate() {
        if [0, 3, 4].contains(&FACES[i]) {
            t.swap(1, 2);
        }
    }
    let xyz = points.iter().map(|p| std::array::from_fn(|k| origin[k] + p[k] * sizes[k])).collect();
    (xyz, ts, FACES.to_vec())
}

fn prepare((xyz, ts, tags): (Vec<[f64; 3]>, Vec<Tri>, Vec<u32>)) -> BoundarySurface {
    BoundarySurface::new(&xyz, &ts, &tags, &Default::default()).unwrap()
}

fn run(a: &BoundarySurface, b: &BoundarySurface, size: f64) -> Result<RegionSurface> {
    let regions =
        [RegionInput { analytic: &[], name: "Left", surface: a, size: 0.8 }, RegionInput { analytic: &[], name: "Right", surface: b, size }];
    assemble(&regions, &[FacePair { name: "Bond", regions: [1, 2], tags: [5, 4] }], 10_000)
}

#[test]
fn opposite_diagonals_and_different_rim_samples_share_one_sized_patch() {
    let a = prepare(box_mesh([0.; 3], [1.; 3]));
    let (mut pts, mut ts, mut tags) = box_mesh([1., 0., 0.], [1.; 3]);
    // The second face has the opposite diagonal and an extra midpoint on its bottom edge.
    ts[8] = [0, 4, 2];
    ts[9] = [2, 4, 6];
    pts.push([1., 0.5, 0.]);
    let splits = [([0, 2], vec![0, 8, 2])].into();
    let mut new = Vec::new();
    let mut new_tags = Vec::new();
    for (t, f) in ts.drain(..).zip(tags.drain(..)) {
        let sub = patch::split_triangle(t, &splits).unwrap();
        new_tags.extend(std::iter::repeat_n(f, sub.len()));
        new.extend(sub);
    }
    let b = prepare((pts, new, new_tags));
    let fine = run(&a, &b, 0.26).unwrap();
    let coarse = run(&a, &b, 0.8).unwrap();
    assert!(fine.pair_facets[0].len() > coarse.pair_facets[0].len());
    for (f, &tri) in fine.triangles.iter().enumerate() {
        let pair = fine.sides[f];
        for (i, &r) in pair.iter().enumerate() {
            if r == 0 {
                assert_eq!(fine.local_triangles[f][i], None);
                continue;
            }
            let surface = &fine.surfaces[(r - 1) as usize];
            let j = fine.local_triangles[f][i].unwrap() as usize;
            let xyz = surface.triangles()[j].map(|v| surface.points()[v as usize]);
            let p = tri.map(|v| fine.points[v as usize]);
            assert_eq!(xyz, if i == 0 { p } else { [p[0], p[2], p[1]] });
            if pair[1] != 0 {
                assert_eq!(surface.tri_face()[j], [5, 4][i]);
            }
        }
    }
    assert!(fine.points.contains(&[1., 0.5, 0.]));
    assert!(fine.surfaces.iter().all(|s| (s.volume() - 1.).abs() < 1e-12));
}

#[test]
fn gap_partial_coverage_and_duplicate_pairs_name_the_interface() {
    let a = prepare(box_mesh([0.; 3], [1.; 3]));
    for start in [[1.0f64.next_up(), 0., 0.], [1.001, 0., 0.], [1., 0.2, 0.], [0.9, 0., 0.]] {
        let b = prepare(box_mesh(start, [1.; 3]));
        let why = run(&a, &b, 1.).err().unwrap().to_string();
        assert!(why.contains("Left") && why.contains("Right") && why.contains("Bond"), "{why}");
    }
    let b = prepare(box_mesh([1., 0., 0.], [1.; 3]));
    let regions =
        [RegionInput { analytic: &[], name: "Left", surface: &a, size: 1. }, RegionInput { analytic: &[], name: "Right", surface: &b, size: 1. }];
    let pair = |name| FacePair { name, regions: [1, 2], tags: [5, 4] };
    assert!(assemble(&regions, &[pair("Bond"), pair("Other")], 100).is_err());
    assert!(assemble(&regions, &[pair("Bond")], 1).is_err());
}

#[test]
fn all_six_faces_of_an_inclusion_keep_both_region_tags() {
    let (mut p, mut ts, mut tags) = box_mesh([-1.; 3], [3.; 3]);
    let (inner, skin, faces) = box_mesh([0.; 3], [1.; 3]);
    let offset = p.len() as u32;
    p.extend_from_slice(&inner);
    ts.extend(skin.iter().map(|&[a, b, c]| [a + offset, c + offset, b + offset]));
    tags.extend(faces.iter().map(|&f| f + 6));
    let matrix = prepare((p, ts, tags));
    let insert = prepare((inner, skin, faces));
    let regions = [
        RegionInput { analytic: &[], name: "Matrix", surface: &matrix, size: 1. },
        RegionInput { analytic: &[], name: "Insert", surface: &insert, size: 0.45 },
    ];
    let names = ["bottom", "top", "front", "back", "left", "right"];
    let interfaces: Vec<_> = names.iter().enumerate().map(|(i, name)| FacePair { name, regions: [1, 2], tags: [6 + i as u32, i as u32] }).collect();
    let joint = assemble(&regions, &interfaces, 10_000).unwrap();
    assert!(joint.pair_facets.iter().all(|fs| !fs.is_empty()));
    assert_eq!(joint.surfaces[0].shells().len(), 2);
    assert!((joint.surfaces[0].volume() - 26.).abs() < 1e-12);
    assert!((joint.surfaces[1].volume() - 1.).abs() < 1e-12);
    assert!(assemble(&regions, &interfaces[..5], 10_000).is_err());
}

#[test]
fn the_two_sides_honor_one_exact_rim_count_and_refuse_conflicts() {
    use crate::seeds::EdgeSeed;
    let a = prepare(box_mesh([0.; 3], [1.; 3]));
    let b = prepare(box_mesh([1., 0., 0.], [1.; 3]));
    let regions =
        [RegionInput { analytic: &[], name: "Left", surface: &a, size: 0.5 }, RegionInput { analytic: &[], name: "Right", surface: &b, size: 0.4 }];
    let pairs = [FacePair { name: "Joint", regions: [1, 2], tags: [5, 4] }];
    let seed = EdgeSeed {
        name: "Left rim".into(),
        points: vec![[1., 0., 0.], [1., 1., 0.]],
        tolerance: 1e-12,
        count: 4,
        bias: None,
        constraint: fieldcraft_model::SeedConstraint::Exact,
    };
    let mut reversed = seed.clone();
    reversed.points.reverse();
    reversed.name = "Right rim".into();
    let surface = assemble_seeded(&regions, &pairs, 1000, &[(0, &seed), (0, &reversed)]).unwrap();
    let mut rim: Vec<_> = surface.points.iter().filter(|p| p[0] == 1. && p[2] == 0.).map(|p| p[1]).collect();
    rim.sort_by(f64::total_cmp);
    assert_eq!(rim, [0., 0.25, 0.5, 0.75, 1.]);
    reversed.count += 1;
    let why = assemble_seeded(&regions, &pairs, 1000, &[(0, &seed), (0, &reversed)]).err().unwrap().to_string();
    assert!(why.contains("Left rim") && why.contains("Right rim") && why.contains("Joint"), "{why}");
}

#[test]
fn patch_coverage_compares_the_hole_loop_too() {
    // Drop y to exercise a vertical ring and an oppositely oriented face with the same area
    // and outer square but a different hole.
    let mut pts = Points::default();
    for [u, v] in [[0., 0.], [4., 0.], [4., 4.], [0., 4.], [1., 1.], [2., 1.], [2., 2.], [1., 2.], [1.5, 1.], [2.5, 1.], [2.5, 2.], [1.5, 2.]] {
        pts.insert([u, 1., v]).unwrap();
    }
    let ring = |base: u32| -> Vec<Tri> {
        (0..4)
            .flat_map(|i| {
                let j = (i + 1) % 4;
                [[i, j, base + j], [i, base + j, base + i]]
            })
            .collect()
    };
    let a = ring(4);
    let inverse = |ts: Vec<Tri>| ts.into_iter().map(|[a, b, c]| [a, c, b]).collect::<Vec<_>>();
    let mut ridges = patch::Ridges::default();
    let patch = patch::Patch::new(&pts, [&a, &inverse(ring(4))], [None; 2], 0.9, [1, 2], &mut ridges, &BTreeSet::new()).unwrap();
    ridges.divide(&mut pts, 500, None).unwrap();
    let tris = patch.triangulate(&mut pts, &ridges, 500, None).unwrap();
    let area: f64 = tris
        .iter()
        .map(|&t| {
            let [a, b, c] = t.map(|v| pts.at(v).unwrap());
            crate::vec3::norm(crate::vec3::cross(crate::vec3::sub(b, a), crate::vec3::sub(c, a))) * 0.5
        })
        .sum();
    assert!((area - 15.).abs() < 1e-12);
    assert!(patch::Patch::new(&pts, [&a, &inverse(ring(8))], [None; 2], 0.9, [1, 2], &mut patch::Ridges::default(), &BTreeSet::new()).is_err());
}

#[test]
fn roundoff_in_two_rim_samples_keeps_one_node_on_both_closed_shells() {
    let fraction = 2.0 / 3.0_f64;
    let sample = |origin: f64, segment: Edge, t: f64| {
        let (mut pts, tris, tags) = box_mesh([origin, 0., 0.], [1.; 3]);
        let id = pts.len() as u32;
        pts.push([1., t, 0.]);
        let cuts = [(segment, vec![segment[0], id, segment[1]])].into();
        let mut split = Vec::new();
        let mut faces = Vec::new();
        for (tri, tag) in tris.into_iter().zip(tags) {
            let parts = patch::split_triangle(tri, &cuts).unwrap();
            faces.extend(std::iter::repeat_n(tag, parts.len()));
            split.extend(parts);
        }
        prepare((pts, split, faces))
    };
    let a = sample(0., [1, 3], fraction);
    let b = sample(1., [0, 2], fraction.next_up());
    let joint = run(&a, &b, 0.8).unwrap();
    let expected = [1., fraction, 0.];
    for s in &joint.surfaces {
        assert!(s.points().contains(&expected));
        assert!(!s.points().contains(&[1., fraction.next_up(), 0.]));
        assert!((s.volume() - 1.).abs() < 1e-12);
    }
    assert_eq!(joint.points.iter().filter(|&&p| p == expected).count(), 1);
}

#[test]
fn roundoff_reconciliation_preserves_distinct_samples_of_one_native_chain() {
    let t = 1.0 / 3.0_f64;
    let mut points = Points::default();
    for x in [0., t, t.next_up(), 1.] {
        points.insert([x, 0., 0.]).unwrap();
    }
    let mut ridges = patch::Ridges::default();
    ridges.register(&[0, 1, 2, 3], 1., [1, 2]).unwrap();
    ridges.register(&[3, 2, 0], 1., [2, 1]).unwrap();
    assert!(ridges.reconcile(&points, BTreeSet::new()).unwrap().is_empty());
}
