use super::super::{ShellInput, ShellKind, ShellOptions, ShellReport, shell_mesh, shell_quality};
use super::*;

/// The flat square of side `n`, one face.
fn flat(n: f64) -> Tessellation {
    Tessellation::of_faces(vec![[0.0, 0.0, 0.0], [n, 0.0, 0.0], [n, n, 0.0], [0.0, n, 0.0]], vec![[0, 1, 2], [0, 2, 3]], vec![0, 0], vec![None])
}

fn mesh_of(points: Vec<P>, quads: Vec<[u32; 4]>) -> ShellMesh {
    ShellMesh {
        points,
        triangles: Vec::new(),
        tri_face: Vec::new(),
        quad_face: vec![0; quads.len()],
        quads,
        curves: Vec::new(),
        curve_edges: Vec::new(),
        tri_mids: Vec::new(),
        quad_mids: Vec::new(),
        report: ShellReport::default(),
    }
}

/// The unit-cell grid of `n` × `n` quadrilaterals; node (i, j) is `j (n + 1) + i`.
fn grid(n: u32) -> (Vec<P>, Vec<[u32; 4]>) {
    let points = (0..=n).flat_map(|j| (0..=n).map(move |i| [f64::from(i), f64::from(j), 0.0])).collect();
    let id = |i: u32, j: u32| j * (n + 1) + i;
    let quads = (0..n).flat_map(|j| (0..n).map(move |i| [id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)])).collect();
    (points, quads)
}

/// The smallest corner scaled Jacobian.
fn worst(m: &ShellMesh) -> f64 {
    shell_quality(m, 1.0).unwrap().scaled_jacobian.unwrap().min
}

/// Cleans `m` on the flat square of side `n`: the result has every vertex inside regular and
/// `quads` quadrilaterals, is no worse, is the same twice, and keeps the boundary's nodes.
fn cleaned_to_regular(m: ShellMesh, n: f64, quads: usize) {
    let target = flat(n);
    let out = clean(m.clone(), &target, 1000).unwrap();
    let r = out.report.cleanup.unwrap();
    assert!(r.operations > 0 && r.irregular_before > 0 && r.irregular_after == 0 && !r.stopped, "{r:?}");
    let q = shell_quality(&out, 1.0).unwrap();
    assert_eq!((out.quads.len(), q.regular_vertices), (quads, q.interior_vertices));
    assert!(worst(&out) >= worst(&m), "{} then {}", worst(&m), worst(&out));
    let rim = |m: &ShellMesh| -> Vec<P> {
        let on = |x: f64| x == 0.0 || x == n;
        m.points.iter().copied().filter(|p| on(p[0]) || on(p[1])).collect()
    };
    assert_eq!(rim(&out), rim(&m));
    assert_eq!(clean(m, &target, 1000).unwrap(), out);
}

/// Without vertices inside, the quadrangulations of a polygon of 2m + 2 sides number
/// C(3m, m) / (2m + 1); each pattern fills its polygon, every edge inside used once each way.
#[test]
fn the_patterns_are_all_the_quadrangulations() {
    for (sides, count) in [(4, 1), (6, 3), (8, 12), (10, 55), (12, 273)] {
        assert_eq!(patterns(sides, 0).len(), count, "{sides} sides");
    }
    // One vertex inside a hexagon with three quadrilaterals: joined to every other corner.
    assert_eq!(patterns(6, 1).len(), 2);
    assert!(patterns(5, 0).is_empty() && patterns(14, 0).is_empty() && patterns(4, 1).is_empty());
    for (sides, inner) in [(8, 1), (10, 1), (10, 2)] {
        let list = patterns(sides, inner);
        let distinct: BTreeSet<Vec<[u8; 4]>> = list
            .iter()
            .map(|p| {
                assert_eq!((p.quads.len(), p.degree.len()), (sides / 2 + inner - 1, sides + inner));
                let edges: Vec<(u8, u8)> = p.quads.iter().flat_map(|q| (0..4).map(|k| (q[k], q[(k + 1) % 4]))).collect();
                let set: BTreeSet<(u8, u8)> = edges.iter().copied().collect();
                assert_eq!(set.len(), edges.len(), "{p:?}");
                let rim: BTreeSet<(u8, u8)> = set.iter().copied().filter(|&(a, b)| !set.contains(&(b, a))).collect();
                assert_eq!(rim, (0..sides as u8).map(|k| (k, (k + 1) % sides as u8)).collect::<BTreeSet<_>>(), "{p:?}");
                let mut quads = p.quads.clone();
                quads.sort_unstable();
                quads
            })
            .collect();
        assert!(!list.is_empty() && distinct.len() == list.len());
    }
}

/// A regular grid is left bit for bit.
#[test]
fn a_regular_grid_is_left_alone() {
    let (points, quads) = grid(4);
    let m = mesh_of(points, quads);
    let out = clean(m.clone(), &flat(4.0), 1000).unwrap();
    let square = Some(1.0);
    assert_eq!(out.report.cleanup, Some(CleanupReport { passes: 1, worst_before: square, worst_after: square, ..CleanupReport::default() }));
    assert_eq!((out.points, out.quads), (m.points, m.quads));
}

/// Two cells with their shared edge turned (two valence-5 and two valence-3 vertices) get it back.
#[test]
fn a_turned_diagonal_is_swapped_back() {
    let (mut points, mut quads) = grid(6);
    let id = |i: u32, j: u32| j * 7 + i;
    // The cells (2, 2) and (3, 2), split by (2, 2)–(4, 3) in place of (3, 2)–(3, 3), whose
    // ends bulge so that the two are convex.
    points[id(3, 2) as usize][1] -= 0.3;
    points[id(3, 3) as usize][1] += 0.3;
    quads[2 * 6 + 2] = [id(2, 2), id(3, 2), id(4, 2), id(4, 3)];
    quads[2 * 6 + 3] = [id(2, 2), id(4, 3), id(3, 3), id(2, 3)];
    let m = mesh_of(points, quads);
    // At the element cap there is no room for more: the swap, of the same count, is still made.
    let full = clean(m.clone(), &flat(6.0), 36).unwrap();
    assert_eq!((full.quads.len(), full.report.cleanup.unwrap().irregular_after), (36, 0));
    cleaned_to_regular(m, 6.0, 36);
}

/// A vertex opened into two of valence 3 with a quadrilateral between them is closed again.
#[test]
fn two_valence_three_vertices_merge() {
    let (mut points, mut quads) = grid(6);
    let id = |i: u32, j: u32| j * 7 + i;
    let (low, up) = (id(3, 3), points.len() as u32);
    points[low as usize][1] -= 0.35;
    points.push([3.0, 3.35, 0.0]);
    for e in [3 * 6 + 2, 3 * 6 + 3] {
        quads[e] = quads[e].map(|v| if v == low { up } else { v });
    }
    quads.push([id(2, 3), low, id(4, 3), up]);
    cleaned_to_regular(mesh_of(points, quads), 6.0, 36);
}

/// A doublet (a vertex with two quadrilaterals, whose corners there cannot both turn left) is
/// collapsed.
#[test]
fn a_doublet_collapses() {
    let (mut points, mut quads) = grid(4);
    let id = |i: u32, j: u32| j * 5 + i;
    let m = points.len() as u32;
    points.push([1.5, 1.5, 0.0]);
    quads[4 + 1] = [id(1, 1), id(2, 1), id(2, 2), m];
    quads.push([id(1, 1), m, id(2, 2), id(1, 2)]);
    cleaned_to_regular(mesh_of(points, quads), 4.0, 16);
}

/// No operation crosses an edge on a curve: the turned diagonal stays when it is one.
#[test]
fn an_edge_on_a_curve_stays() {
    let (mut points, mut quads) = grid(2);
    points[1][1] = -0.3;
    points[4][1] = 1.3;
    quads[0] = [0, 1, 2, 5];
    quads[1] = [0, 5, 4, 3];
    let mut m = mesh_of(points, quads);
    m.curve_edges = vec![(0, 4, 0), (1, 1, 0)];
    let out = clean(m.clone(), &flat(2.0), 1000).unwrap();
    let edge = |q: &[u32; 4]| (0..4).any(|k| key(q[k], q[(k + 1) % 4]) == (0, 5));
    assert_eq!(out.quads.iter().filter(|q| edge(q)).count(), 2);
    assert_eq!(out.curve_edges.len(), 2);
}

/// Two faces of the shell mesher, a pentagon and a rectangle on one of its sides, all-quad and
/// quad-dominant, at three sizes: with the cleanup no more vertices are irregular, over them all
/// fewer, and the worst element is no worse; the curves keep their element edges and the mesh
/// conforms; every run gives the same.
#[test]
fn a_shell_mesh_is_never_worse() {
    let positions = vec![[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [4.0, 3.0, 0.0], [2.0, 5.0, 0.0], [0.0, 3.0, 0.0], [4.0, 0.0, -2.0], [0.0, 0.0, -2.0]];
    let triangles = vec![[0, 1, 2], [0, 2, 3], [0, 3, 4], [1, 0, 6], [1, 6, 5]];
    let input = ShellInput {
        positions: &positions,
        triangles: &triangles,
        tri_face: &[0, 0, 0, 1, 1],
        weld_distance: 1e-9, // unit-factors: a distance between points, not a conversion
        analytic: &[],
        imprint_distance: 1e-6, // unit-factors: a distance between points, not a conversion
    };
    let mut removed = 0;
    for (kind, size) in [ShellKind::Quad4, ShellKind::QuadDominant].into_iter().flat_map(|k| [0.3, 0.4, 0.55].map(|s| (k, s))) {
        let options = ShellOptions { size, kind, ..ShellOptions::default() };
        let plain = shell_mesh(&input, &options).unwrap();
        let options = ShellOptions { cleanup: true, ..options };
        let m = shell_mesh(&input, &options).unwrap();
        let r = m.report.cleanup.unwrap();
        let (a, b) = (shell_quality(&plain, size).unwrap(), shell_quality(&m, size).unwrap());
        assert!(plain.report.cleanup.is_none() && r.irregular_after <= r.irregular_before, "{kind:?}: {r:?}");
        removed += r.irregular_before - r.irregular_after;
        assert!(r.worst_after.unwrap() >= r.worst_before.unwrap(), "{kind:?}: {r:?}");
        assert_eq!(r.irregular_before, a.interior_vertices - a.regular_vertices);
        assert_eq!(r.irregular_after, b.interior_vertices - b.regular_vertices);
        assert!(b.scaled_jacobian.unwrap().min >= a.scaled_jacobian.unwrap().min - 1e-12, "{kind:?}: {r:?}");
        assert_eq!(m.triangles.len(), plain.triangles.len());
        assert_eq!(m.curve_edges.len(), plain.curve_edges.len());
        assert_eq!((m.report.free_edges, b.edges + 1), (plain.report.free_edges, m.points.len() + m.quads.len() + m.triangles.len()));
        assert_eq!(shell_mesh(&input, &options).unwrap(), m);
    }
    assert!(removed > 0);
}

/// The cleanup is of quadrilaterals.
#[test]
fn triangles_alone_are_refused() {
    let options = ShellOptions { cleanup: true, ..ShellOptions::default() };
    assert!(matches!(options.check_method(), Err(Error::Invalid(_))));
}
