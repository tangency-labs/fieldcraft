use super::*;

/// A soup of faces: positions, triangles, faces.
#[derive(Default)]
struct Soup {
    positions: Vec<P>,
    triangles: Vec<[u32; 3]>,
    tri_face: Vec<u32>,
}

impl Soup {
    /// A parallelogram from `o` along `u` and `v`, `n` × `m` cells of two triangles, on `face`.
    fn patch(&mut self, o: P, u: P, v: P, n: usize, m: usize, face: u32) {
        let base = self.positions.len() as u32;
        for j in 0..=m {
            for i in 0..=n {
                let (s, t) = (i as f64 / n as f64, j as f64 / m as f64);
                self.positions.push(add(o, add(scale(u, s), scale(v, t))));
            }
        }
        let id = |i: usize, j: usize| base + (j * (n + 1) + i) as u32;
        for j in 0..m {
            for i in 0..n {
                self.triangles.push([id(i, j), id(i + 1, j), id(i + 1, j + 1)]);
                self.triangles.push([id(i, j), id(i + 1, j + 1), id(i, j + 1)]);
                self.tri_face.extend([face, face]);
            }
        }
    }

    /// An open cylinder about Z of radius `r` and height `h`, `n` facets round, on `face`.
    fn cylinder(&mut self, r: f64, h: f64, n: usize, face: u32) {
        let base = self.positions.len() as u32;
        for k in 0..n {
            let a = std::f64::consts::TAU * k as f64 / n as f64;
            self.positions.push([r * a.cos(), r * a.sin(), 0.0]);
            self.positions.push([r * a.cos(), r * a.sin(), h]);
        }
        for k in 0..n as u32 {
            let (a0, a1) = (base + 2 * k, base + 2 * k + 1);
            let (b0, b1) = (base + 2 * ((k + 1) % n as u32), base + 2 * ((k + 1) % n as u32) + 1);
            self.triangles.push([a0, b0, b1]);
            self.triangles.push([a0, b1, a1]);
            self.tri_face.extend([face, face]);
        }
    }

    fn mesh(&self, analytic: &[Option<AnalyticSurface>], size: f64) -> Result<ShellMesh> {
        let input = ShellInput {
            positions: &self.positions,
            triangles: &self.triangles,
            tri_face: &self.tri_face,
            weld_distance: 1e-9,
            analytic,
            imprint_distance: 1e-6,
        };
        shell_mesh(&input, &ShellOptions { size, ..ShellOptions::default() })
    }
}

fn area(m: &ShellMesh) -> f64 {
    m.triangles.iter().map(|t| 0.5 * norm(normal(m.points[t[0] as usize], m.points[t[1] as usize], m.points[t[2] as usize]))).sum()
}

/// Edge → number of triangles.
fn edge_uses(m: &ShellMesh) -> std::collections::BTreeMap<(u32, u32), usize> {
    let mut uses = std::collections::BTreeMap::new();
    for t in &m.triangles {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *uses.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    uses
}

#[test]
fn a_flat_square_gets_triangles_of_the_size() {
    let mut s = Soup::default();
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1, 1, 0);
    let m = s.mesh(&[None], 0.1).unwrap();
    assert!((area(&m) - 1.0).abs() < 1e-9, "area {}", area(&m));
    // About 1 / (√3/4 · 0.01) ≈ 231 triangles.
    assert!((150..=350).contains(&m.triangles.len()), "{} triangles", m.triangles.len());
    assert!(m.report.min_angle > 25.0, "{:?}", m.report);
    assert_eq!(m.report.curves, 4, "{:?}", m.report);
    assert_eq!(m.report.corners, 4);
    // Every edge length near the size.
    for ((a, b), _) in edge_uses(&m) {
        let l = dist(m.points[a as usize], m.points[b as usize]);
        assert!((0.05..=0.14).contains(&l), "edge {l}");
    }
    // The corners stay.
    for c in [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]] {
        assert!(m.points.contains(&c), "corner {c:?} lost");
    }
    // Every triangle still faces +Z.
    for t in &m.triangles {
        assert!(normal(m.points[t[0] as usize], m.points[t[1] as usize], m.points[t[2] as usize])[2] > 0.0);
    }
    // The boundary edges are the curve edges, each on one of the four sides.
    let free = edge_uses(&m).values().filter(|u| **u == 1).count();
    assert_eq!(free, m.curve_edges.len());
    assert_eq!(free, m.report.free_edges);
}

#[test]
fn a_cylinder_lands_on_its_exact_surface() {
    let mut s = Soup::default();
    s.cylinder(1.0, 2.0, 24, 0);
    let cyl = AnalyticSurface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 1.0 };
    let m = s.mesh(&[Some(cyl)], 0.15).unwrap();
    // Nodes off the rims are on the cylinder; rim nodes on the facet polylines (within the
    // chord's sagitta).
    let sagitta = 1.0 - (std::f64::consts::PI / 24.0).cos();
    for p in &m.points {
        let r = (p[0] * p[0] + p[1] * p[1]).sqrt();
        let on_rim = p[2].abs() < 1e-12 || (p[2] - 2.0).abs() < 1e-12;
        if on_rim {
            assert!(r <= 1.0 + 1e-12 && r >= 1.0 - sagitta - 1e-12, "rim node at r {r}");
        } else {
            assert!((r - 1.0).abs() < 1e-9, "node at r {r}");
        }
    }
    // Two rims, as closed curves, and no seam.
    assert_eq!(m.report.curves, 2, "{:?}", m.report);
    assert!(m.curves.iter().all(|c| c.closed));
    let uses = edge_uses(&m);
    let free = uses.values().filter(|u| **u == 1).count();
    assert_eq!(free, m.curve_edges.len());
    assert!(uses.values().all(|u| *u <= 2));
    assert!(m.report.min_angle > 20.0, "{:?}", m.report);
}

#[test]
fn faces_meeting_at_an_edge_share_their_nodes() {
    // An L: a floor and a wall on two faces (two bodies), the wall's own copy of the shared edge.
    let mut s = Soup::default();
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 3, 3, 0);
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], 5, 2, 1);
    let m = s.mesh(&[None, None], 0.1).unwrap();
    let uses = edge_uses(&m);
    // Along y = 0, z = 0 every edge has one triangle of each face.
    let on_hinge = |a: u32, b: u32| [a, b].iter().all(|&v| m.points[v as usize][1].abs() < 1e-12 && m.points[v as usize][2].abs() < 1e-12);
    let hinge: Vec<_> = uses.iter().filter(|((a, b), _)| on_hinge(*a, *b)).collect();
    assert!(hinge.len() >= 7, "{} hinge edges", hinge.len());
    assert!(hinge.iter().all(|(_, u)| **u == 2), "{hinge:?}");
    // The two faces' areas are kept.
    let face_area = |f: u32| -> f64 {
        m.triangles
            .iter()
            .zip(&m.tri_face)
            .filter(|(_, g)| **g == f)
            .map(|(t, _)| 0.5 * norm(normal(m.points[t[0] as usize], m.points[t[1] as usize], m.points[t[2] as usize])))
            .sum()
    };
    assert!((face_area(0) - 1.0).abs() < 1e-9 && (face_area(1) - 1.0).abs() < 1e-9);
}

#[test]
fn a_junction_of_three_sheets_stays_conforming() {
    let mut s = Soup::default();
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 2, 2, 0);
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0], 3, 3, 1);
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], 4, 1, 2);
    let m = s.mesh(&[None, None, None], 0.12).unwrap();
    let uses = edge_uses(&m);
    let junction = uses.values().filter(|u| **u == 3).count();
    assert!(junction >= 7, "{junction} junction edges");
    assert!(uses.values().all(|u| *u <= 3));
    assert!(m.report.junction_edges > 0);
}

/// The elements in each connected piece of `m`, largest first.
fn pieces(m: &ShellMesh) -> Vec<usize> {
    let mut parent: Vec<usize> = (0..m.points.len()).collect();
    fn root(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    for t in &m.triangles {
        for k in 1..3 {
            let (a, b) = (root(&mut parent, t[0] as usize), root(&mut parent, t[k] as usize));
            parent[a] = b;
        }
    }
    let mut count = std::collections::BTreeMap::new();
    for t in &m.triangles {
        *count.entry(root(&mut parent, t[0] as usize)).or_insert(0) += 1;
    }
    let mut v: Vec<usize> = count.into_values().collect();
    v.sort_unstable_by(|a, b| b.cmp(a));
    v
}

#[test]
fn an_edge_ending_inside_another_face_is_imprinted_on_it() {
    // A floor and a fin standing on it whose foot crosses the floor's triangles anywhere: the
    // fin's free edge at z = 0 lies inside the floor, not on its edges.
    let mut s = Soup::default();
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 3, 3, 0);
    s.patch([0.13, 0.41, 0.0], [0.71, 0.0, 0.0], [0.0, 0.0, 0.5], 4, 2, 1);
    let unjoined = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &[None, None],
        imprint_distance: 0.0,
    };
    let apart = shell_mesh(&unjoined, &ShellOptions { size: 0.08, ..Default::default() }).unwrap();
    assert_eq!(pieces(&apart).len(), 2);
    let m = s.mesh(&[None, None], 0.08).unwrap();
    assert_eq!(pieces(&m).len(), 1, "{:?}", m.report);
    assert!(m.report.imprinted.edges >= 4 && m.report.imprinted.left == 0, "{:?}", m.report.imprinted);
    // The foot is a junction along its whole length: edges on y = 0.41, z = 0 have three
    // triangles.
    let uses = edge_uses(&m);
    let foot: f64 = uses
        .iter()
        .filter(|((a, b), n)| {
            **n == 3 && [a, b].iter().all(|&&v| m.points[v as usize][2].abs() < 1e-12 && (m.points[v as usize][1] - 0.41).abs() < 1e-12)
        })
        .map(|((a, b), _)| dist(m.points[*a as usize], m.points[*b as usize]))
        .sum();
    assert!((foot - 0.71).abs() < 1e-9, "junction length {foot}");
    // The floor keeps its area.
    let floor: f64 = m
        .triangles
        .iter()
        .zip(&m.tri_face)
        .filter(|(_, f)| **f == 0)
        .map(|(t, _)| 0.5 * norm(normal(m.points[t[0] as usize], m.points[t[1] as usize], m.points[t[2] as usize])))
        .sum();
    assert!((floor - 1.0).abs() < 1e-9, "floor {floor}");
}

#[test]
fn the_same_input_gives_the_same_mesh() {
    let mut s = Soup::default();
    s.cylinder(1.0, 1.0, 16, 0);
    s.patch([-1.5, -1.5, 1.0], [3.0, 0.0, 0.0], [0.0, 3.0, 0.0], 2, 2, 1);
    let a = s.mesh(&[None, None], 0.2).unwrap();
    let b = s.mesh(&[None, None], 0.2).unwrap();
    assert_eq!(a, b);
}

#[test]
fn the_thread_count_does_not_change_the_mesh() {
    let mut s = Soup::default();
    s.cylinder(1.0, 2.0, 32, 0);
    s.patch([-1.5, -1.5, 0.0], [3.0, 0.0, 0.0], [0.0, 3.0, 0.0], 3, 3, 1);
    let one = fieldcraft_parallel::with_threads(1, || s.mesh(&[None, None], 0.05).unwrap());
    let four = fieldcraft_parallel::with_threads(4, || s.mesh(&[None, None], 0.05).unwrap());
    assert!(one.triangles.len() > 4 * GRAIN, "too small to spread over threads");
    assert_eq!(one, four);
}

#[test]
fn hostile_input_is_refused() {
    let mut s = Soup::default();
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1, 1, 0);
    for size in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(s.mesh(&[None], size).is_err(), "size {size}");
    }
    // Too many elements for the cap.
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 0.0,
        analytic: &[],
        imprint_distance: 0.0,
    };
    assert!(matches!(
        shell_mesh(&input, &ShellOptions { size: 1e-4, max_elements: 1000, ..Default::default() }),
        Err(Error::Limit(_) | Error::Measured(..))
    ));
    // A bad coordinate, a bad index, mismatched tags.
    let mut bad = s.positions.clone();
    bad[0][1] = f64::NAN;
    let input = ShellInput { positions: &bad, ..input };
    assert!(shell_mesh(&input, &ShellOptions::default()).is_err());
    let tris = [[0, 1, 99]];
    let input = ShellInput { positions: &s.positions, triangles: &tris, tri_face: &[0], weld_distance: 0.0, analytic: &[], imprint_distance: 0.0 };
    assert!(shell_mesh(&input, &ShellOptions::default()).is_err());
    let input = ShellInput { tri_face: &[], ..input };
    assert!(shell_mesh(&input, &ShellOptions::default()).is_err());
    // Degenerate triangles only.
    let flat = [[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
    let input = ShellInput { positions: &flat, triangles: &[[0, 1, 2]], tri_face: &[0], weld_distance: 0.0, analytic: &[], imprint_distance: 0.0 };
    assert!(shell_mesh(&input, &ShellOptions::default()).is_err());
    // Analytic data that is not finite is ignored, not trusted.
    let nan = AnalyticSurface::Cylinder { origin: [f64::NAN; 3], axis: [0.0, 0.0, 1.0], radius: 1.0 };
    let m = s.mesh(&[Some(nan)], 0.2).unwrap();
    assert!(m.points.iter().flatten().all(|c| c.is_finite()));
}

#[test]
fn imprinting_takes_unevenly_tessellated_faces() {
    // A floor 100 across in two triangles and a fin 0.71 long in 4096 standing inside it: an index
    // sized by the mean edge would list each floor triangle in millions of cells.
    let mut s = Soup::default();
    s.patch([-50.0, -50.0, 0.0], [100.0, 0.0, 0.0], [0.0, 100.0, 0.0], 1, 1, 0);
    s.patch([0.13, 0.41, 0.0], [0.71, 0.0, 0.0], [0.0, 0.0, 0.5], 64, 32, 1);
    let (mut points, mut tris, mut face) = (s.positions.clone(), s.triangles.clone(), s.tri_face.clone());
    let r = imprint::imprint(&mut points, &mut tris, &mut face, 1e-6, 1_000_000).unwrap();
    assert_eq!((r.vertices, r.edges, r.left), (65, 64, 0), "{r:?}");
    // The floor keeps its area and every triangle its facing.
    let area: f64 = tris
        .iter()
        .zip(&face)
        .filter(|(_, f)| **f == 0)
        .map(|(t, _)| 0.5 * normal(points[t[0] as usize], points[t[1] as usize], points[t[2] as usize])[2])
        .sum();
    assert!((area - 1e4).abs() < 1e-6, "floor {area}");
}

#[test]
fn the_fold_limits_are_one_angle() {
    assert!((libm::cos(FOLD_ANGLE.to_radians()) - FOLD_COSINE).abs() < 1e-15);
    assert!((imprint::off_plane() - libm::sin(FOLD_ANGLE.to_radians())).abs() < 1e-15);
}

#[test]
fn the_caps_reached_are_reported() {
    // One pass cannot bring a 1 × 1 square down to 0.01: the splits stop at their cap.
    let mut s = Soup::default();
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1, 1, 0);
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &[None],
        imprint_distance: 0.0,
    };
    let m = shell_mesh(&input, &ShellOptions { size: 0.01, passes: 1, ..Default::default() }).unwrap();
    assert!(m.report.stopped.any(), "{:?}", m.report.stopped);
    let done = s.mesh(&[None], 0.25).unwrap();
    assert!(!done.report.stopped.split, "{:?}", done.report.stopped);
}

/// An edge between two corners that the curve map does not know has no curve, even where a curve
/// ends at both corners.
#[test]
fn an_unknown_edge_between_corners_has_no_curve() {
    let target = Tessellation::of_faces(vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], vec![[0, 1, 2]], vec![0], vec![None]);
    let mut w = work(vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], vec![[0, 1, 2]], &target, 1.0);
    w.curves.push(Curve { faces: vec![0], points: vec![[0.0; 3], [1.0, 0.0, 0.0]], closed: false });
    w.corner_curves.insert(0, vec![0]);
    w.corner_curves.insert(1, vec![0]);
    assert_eq!(w.edge_curve(0, 1), None);
    w.curve_of.insert((0, 1), 0);
    assert_eq!(w.edge_curve(0, 1), Some(0));
}

/// A working mesh of `tris` on `points`, every triangle on face 0, projected onto `target`.
pub(super) fn work<'a>(points: Vec<P>, tris: Vec<[u32; 3]>, target: &'a Tessellation, size: f64) -> Work<'a> {
    let n = points.len();
    Work {
        points,
        place: vec![Place::Corner; n],
        face: vec![0; tris.len()],
        tris,
        curves: Vec::new(),
        segments: Vec::new(),
        corner_curves: Default::default(),
        curve_of: Default::default(),
        target,
        size,
        lengths: GradedSize::new(size, &[], &[], [0.0; 3], [1.0; 3], fieldcraft_model::sizes::DEFAULT_GROWTH),
        exact: None,
        held: Default::default(),
        held_chains: Default::default(),
        held_chain: Default::default(),
        fixed: Default::default(),
        halve: true,
        max_elements: 1000,
        refined: Default::default(),
        report: ShellReport::default(),
    }
}

#[test]
fn a_triangle_turned_over_or_flat_or_off_its_face_is_refused() {
    let square = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
    let target = Tessellation::of_faces(square.clone(), vec![[0, 1, 2], [0, 2, 3]], vec![0, 0], vec![None]);
    // Facing as the face: accepted.
    assert!(work(square.clone(), vec![[0, 1, 2], [0, 2, 3]], &target, 1.0).check_facing().is_ok());
    // One turned over.
    let e = work(square.clone(), vec![[0, 1, 2], [0, 3, 2]], &target, 1.0).check_facing().unwrap_err().to_string();
    assert!(e.contains("turned over"), "{e}");
    // One with no area.
    let mut flat = square.clone();
    flat.push([0.5, 0.0, 0.0]);
    let e = work(flat, vec![[0, 2, 3], [0, 4, 1]], &target, 1.0).check_facing().unwrap_err().to_string();
    assert!(e.contains("no area"), "{e}");
    // One on a face the target does not have: no normal to check it against.
    let mut w = work(square, vec![[0, 1, 2]], &target, 1.0);
    w.face = vec![7];
    let e = w.check_facing().unwrap_err().to_string();
    assert!(e.contains("no normal"), "{e}");
}

#[test]
fn a_split_whose_projected_midpoint_would_fold_keeps_it_on_the_chord() {
    // A thin triangle whose long edge a–b lies on a curve bulging past the opposite vertex x (a
    // hole's rim seen from a sliver beside it): the midpoint projected onto the curve,
    // (0.5, 0.5), would turn the half a, m, x over, so the split keeps (1, 0) on the chord.
    let (a, b, x) = ([0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [1.0, 0.1, 0.0]);
    let target = Tessellation::of_faces(vec![a, b, x], vec![[0, 1, 2]], vec![0], vec![None]);
    let mut w = work(vec![a, b, x], vec![[0, 1, 2]], &target, 1.0);
    w.place[2] = Place::Face(0);
    w.curves = vec![Curve { faces: vec![0], points: vec![a, [1.0, 1.0, 0.0], b], closed: false }];
    w.segments = w.curves.iter().map(Segments::new).collect();
    w.corner_curves = [(0, vec![0]), (1, vec![0])].into_iter().collect();
    // a–b chained into curve 0, as `classify` records it.
    w.curve_of.insert((0, 1), 0);
    w.split().unwrap();
    assert_eq!(w.report.splits, 1);
    assert_eq!(w.points[3], [1.0, 0.0, 0.0]);
    assert_eq!(w.place[3], Place::Curve(0));
    assert!(w.check_facing().is_ok());
}

#[test]
fn imprinting_many_vertices_into_one_coarse_triangle_walks_a_few_triangles_each() {
    // 2001 foot vertices inside one floor triangle: each is found by a short walk from the last,
    // not by comparing every triangle split before it.
    let mut s = Soup::default();
    s.patch([-50.0, -50.0, 0.0], [100.0, 0.0, 0.0], [0.0, 100.0, 0.0], 1, 1, 0);
    s.patch([-40.0, -45.0, 0.0], [80.0, 0.0, 0.0], [0.0, 0.0, 0.5], 2000, 1, 1);
    let (mut points, mut tris, mut face) = (s.positions.clone(), s.triangles.clone(), s.tri_face.clone());
    imprint::LOCATED.with(|c| c.set(0));
    let r = imprint::imprint(&mut points, &mut tris, &mut face, 1e-6, 1_000_000).unwrap();
    assert_eq!((r.vertices, r.edges, r.left), (2001, 2000, 0), "{r:?}");
    // Comparing every triangle split before each vertex would look at millions (2001 vertices
    // times up to ~6000 splits); short walks look at a few per vertex.
    let looked = imprint::LOCATED.with(std::cell::Cell::get);
    assert!(looked < 20 * 2001, "{looked} triangles looked at");
}

/// A planar `n` × `n` grid of unit squares as a quad shell mesh on face 0.
fn grid(n: usize) -> ShellMesh {
    let id = |i: usize, j: usize| (j * (n + 1) + i) as u32;
    let points = (0..=n).flat_map(|j| (0..=n).map(move |i| [i as f64, j as f64, 0.0])).collect();
    let quads: Vec<[u32; 4]> = (0..n).flat_map(|j| (0..n).map(move |i| [id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)])).collect();
    let quad_face = vec![0; quads.len()];
    ShellMesh { points, quads, quad_face, ..ShellMesh::default() }
}

/// Nearest-rank percentiles, the mean in order, NaN left out, nothing to spread.
#[test]
fn spreads_take_nearest_rank_percentiles() {
    let hundred: Vec<f64> = (1..=100).rev().map(f64::from).collect();
    let s = Spread::of(hundred).unwrap();
    assert_eq!((s.count, s.min, s.max, s.mean, s.percentiles), (100, 1.0, 100.0, 50.5, [1.0, 5.0, 50.0, 95.0, 99.0]));
    let s = Spread::of(vec![3.0, f64::NAN, 1.0, 2.0]).unwrap();
    assert_eq!((s.count, s.mean, s.percentiles), (3, 2.0, [1.0, 1.0, 2.0, 3.0, 3.0]));
    assert_eq!(Spread::of(Vec::new()), None);
    assert_eq!(Spread::of(vec![f64::NAN]), None);
}

/// A grid of unit squares is perfect: right corners, scaled Jacobian and η 1, no warp, every
/// interior vertex regular (d4 = 1), and τ = 1 at size 1. Edges half or twice the size give
/// δ = −1/2 each, τ = e^(−1/2). A curve between two faces takes its vertices out of the interior;
/// two triangles in place of a quadrilateral make the vertices they touch irregular.
#[test]
fn a_grid_of_squares_measures_perfect() {
    let mesh = grid(3);
    let q = shell_quality(&mesh, 1.0).unwrap();
    assert_eq!((q.quads, q.triangles, q.edges, q.interior_vertices, q.regular_vertices), (9, 0, 24, 4, 4));
    assert_eq!(q.d4, Some(1.0));
    assert!((q.efficiency.unwrap() - 1.0).abs() < 1e-15);
    let a = q.corner_angle.unwrap();
    assert_eq!(a.count, 36);
    assert!((a.min - 90.0).abs() < 1e-12 && (a.max - 90.0).abs() < 1e-12, "{a:?}");
    let (sj, warp, eta) = (q.scaled_jacobian.unwrap(), q.warp.unwrap(), q.eta.unwrap());
    assert!((sj.min - 1.0).abs() < 1e-12 && warp.max.abs() < 1e-12 && (eta.min - 1.0).abs() < 1e-12, "{sj:?} {warp:?} {eta:?}");
    for size in [2.0, 0.5] {
        let tau = shell_quality(&mesh, size).unwrap().efficiency.unwrap();
        assert!((tau - (-0.5f64).exp()).abs() < 1e-15, "{size}: {tau}");
    }

    // The left column on another face: the vertices at x = 1 are on the curve between them.
    let mut two_faces = grid(3);
    for (k, f) in two_faces.quad_face.iter_mut().enumerate() {
        *f = u32::from(k % 3 == 0);
    }
    let q = shell_quality(&two_faces, 1.0).unwrap();
    assert_eq!((q.interior_vertices, q.regular_vertices), (2, 2));

    // The corner square as two triangles (45°, 45°, 90°): its interior vertex (1, 1) is irregular.
    let mut mixed = grid(3);
    let [a, b, c, d] = mixed.quads.remove(0);
    mixed.quad_face.remove(0);
    mixed.triangles = vec![[a, b, c], [a, c, d]];
    mixed.tri_face = vec![0, 0];
    let q = shell_quality(&mixed, 1.0).unwrap();
    assert_eq!((q.quads, q.triangles, q.edges, q.interior_vertices, q.regular_vertices), (8, 2, 25, 4, 3));
    assert_eq!(q.d4, Some(0.75));
    assert!((q.corner_angle.unwrap().min - 45.0).abs() < 1e-12);
    assert_eq!(q.scaled_jacobian.unwrap().count, 8);

    // A triangle mesh has no quadrilateral measures and no d4.
    let tris = ShellMesh { triangles: mixed.triangles.clone(), tri_face: vec![0, 0], points: mixed.points.clone(), ..ShellMesh::default() };
    let q = shell_quality(&tris, 1.0).unwrap();
    assert_eq!((q.scaled_jacobian, q.warp, q.eta, q.d4), (None, None, None, None));
    assert_eq!(q.interior_vertices, 0);

    // Hostile input is an error, not a panic.
    assert!(shell_quality(&mesh, 0.0).is_err() && shell_quality(&mesh, f64::NAN).is_err());
    let mut broken = grid(1);
    broken.quads[0][2] = 99;
    assert!(shell_quality(&broken, 1.0).is_err());
    assert_eq!(shell_quality(&ShellMesh::default(), 1.0).unwrap().efficiency, None);
}

/// A warped grid: lifting the middle vertex of a 2 × 2 grid by h warps its four squares alike,
/// each by the closed form of `quality`'s lifted square (60° at h = 1); η sees the corners, the
/// spread every quadrilateral.
#[test]
fn warped_quadrilaterals_are_measured() {
    let mut mesh = grid(2);
    mesh.points[4][2] = 1.0;
    let q = shell_quality(&mesh, 1.0).unwrap();
    let warp = q.warp.unwrap();
    assert_eq!(warp.count, 4);
    assert!((warp.min - 60.0).abs() < 1e-9 && (warp.max - 60.0).abs() < 1e-9, "{warp:?}");
    assert!(q.eta.unwrap().max < 1.0);
}

/// A concave quadrilateral's reflex corner is measured inside it: (0, 0), (2, 0), (0.5, 0.5),
/// (0, 2) has corners 90°, 18.43°, 360° − 126.87° = 233.13° and 18.43°, which add up to 360°, and η
/// is 0 (the reflex corner is 143° from a right angle).
#[test]
fn a_reflex_corner_is_measured_inside_the_quadrilateral() {
    let mesh = ShellMesh {
        points: vec![[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 2.0, 0.0]],
        quads: vec![[0, 1, 2, 3]],
        quad_face: vec![0],
        ..ShellMesh::default()
    };
    let q = shell_quality(&mesh, 1.0).unwrap();
    let a = q.corner_angle.unwrap();
    assert!((a.max - (360.0 - 2.0 * 63.434_948_822_922_01)).abs() < 1e-9, "{a:?}");
    assert!((a.mean * 4.0 - 360.0).abs() < 1e-9, "{a:?}");
    assert_eq!(q.eta.unwrap().max, 0.0);
}

/// A cylinder narrower than the element size keeps a curvature angle's elements round it, none
/// spanning across it (quadrilaterals made at twice the size once wrapped half-way round it).
#[test]
fn a_narrow_cylinder_keeps_its_elements_round_it() {
    let mut s = Soup::default();
    s.cylinder(1.0, 4.0, 48, 0);
    let cyl = AnalyticSurface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 1.0 };
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &[Some(cyl)],
        imprint_distance: 1e-6,
    };
    let m = shell_mesh(&input, &ShellOptions { size: 1.5, kind: ShellKind::Quad4, ..ShellOptions::default() }).unwrap();
    // The remesh keeps an edge up to 4/3 of its target length (Botsch and Kobbelt's split rule),
    // so the elements round the rim turn by up to 4/3 of the curvature angle each.
    let least = (std::f64::consts::TAU / (4.0 / 3.0 * crate::tet::DEFAULT_CURVATURE_ANGLE)).floor() as usize;
    let rim = m.points.iter().filter(|p| p[2].abs() < 1e-12).count();
    assert!(rim >= least, "{rim} nodes round the rim, fewer than {least}");
    // No quadrilateral edge turns by more than twice the angle about the axis.
    for (i, q) in m.quads.iter().enumerate() {
        for k in 0..4 {
            let (a, b) = (m.points[q[k] as usize], m.points[q[(k + 1) % 4] as usize]);
            let turn = (a[0] * b[0] + a[1] * b[1]).clamp(-1.0, 1.0).acos();
            let length = crate::vec3::dist(a, b);
            assert!(
                turn <= 2.0 * crate::tet::DEFAULT_CURVATURE_ANGLE,
                "an edge turns {turn} rad: quad {i} {q:?} on face {:?}, from {a:?} to {b:?}, {length} long against a size of 1.5; {:?}",
                m.quad_face.get(i),
                m.report
            );
        }
    }
}

/// The triangles beside a narrow cylinder standing on a floor grow from its curvature's length
/// by at most the growth rate, not in one row to the size.
#[test]
fn the_length_grows_away_from_a_curved_face() {
    let mut s = Soup::default();
    s.patch([-10.0, -10.0, 0.0], [20.0, 0.0, 0.0], [0.0, 20.0, 0.0], 8, 8, 0);
    s.cylinder(1.0, 4.0, 48, 1);
    let cyl = AnalyticSurface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 1.0 };
    let size = 2.0;
    let m = s.mesh(&[None, Some(cyl)], size).unwrap();
    let growth = fieldcraft_model::sizes::DEFAULT_GROWTH;
    for (t, _) in m.triangles.iter().zip(&m.tri_face).filter(|(_, f)| **f == 0) {
        let c = t.iter().fold([0.0; 3], |c, &v| add(c, scale(m.points[v as usize], 1.0 / 3.0)));
        let d = ((c[0] * c[0] + c[1] * c[1]).sqrt() - 1.0).abs();
        let asked = size.min(crate::tet::DEFAULT_CURVATURE_ANGLE + growth * d);
        let longest = (0..3).map(|k| dist(m.points[t[k] as usize], m.points[t[(k + 1) % 3] as usize])).fold(0.0, f64::max);
        // The remesh splits above 4/3 of the length and reads it on a background grid.
        assert!(longest <= 2.0 * asked, "an edge of {longest} at {d} from the rim, {asked} asked");
    }
}

/// A triangle beside a coarse arc whose midpoint goes onto the arc splits into quadrilaterals
/// that all turn left (p9's bolt-hole rim folded with the corners' mean as the centre).
#[test]
fn a_split_beside_a_curved_edge_keeps_its_quadrilaterals_in_order() {
    let (a, b, c) = ([110.415, 5.115, 0.0], [108.087, 3.730, 0.0], [105.727, 7.529, 0.0]);
    // The arc's midpoint of c–a, on the rim of radius 5 about (110, 10).
    let ca = [107.789, 5.609, 0.0];
    let (ab, bc) = (mid(a, b), mid(b, c));
    let n = [0.0, 0.0, -1.0];
    let (wc, wm) = super::quad::centre_weights(3).unwrap();
    let z = add(scale(add(add(a, b), c), wc), scale(add(add(ab, bc), ca), wm));
    for q in [[a, ab, z, ca], [b, bc, z, ab], [c, ca, z, bc]] {
        for i in 0..4 {
            let turn = crate::predicates::corner_turn_sign(q[(i + 3) % 4], q[i], q[(i + 1) % 4], n).unwrap();
            assert_eq!(turn, crate::predicates::Sign::Positive, "{q:?} at {i}");
        }
    }
    // The chords' midpoints give the corners' mean, for triangles and quadrilaterals.
    let mean = scale(add(add(a, b), c), 1.0 / 3.0);
    let chord = add(scale(add(add(a, b), c), wc), scale(add(add(ab, bc), mid(c, a)), wm));
    assert!(dist(chord, mean) < 1e-12);
    let (wc, wm) = super::quad::centre_weights(4).unwrap();
    assert!((wc + wm - 0.25).abs() < 1e-12);
}

/// A four-sided plate between a fine fillet and a freely meshed face keeps their shared edge at
/// the size: the fillet's count would split it far below its length field, so the plate is not
/// a grid that carries the count to the free mesh (which fanned from it).
#[test]
fn a_fine_side_does_not_carry_its_count_across_a_grid() {
    let mut s = Soup::default();
    s.patch([0.0; 3], [40.0, 0.0, 0.0], [0.0, 10.0, 0.0], 20, 5, 0);
    // A quarter round of radius 1 along x below the plate's edge y = 0, tangent to it.
    let base = s.positions.len() as u32;
    let (n, m) = (20usize, 6usize);
    for j in 0..=m {
        let t = std::f64::consts::FRAC_PI_2 * j as f64 / m as f64;
        for i in 0..=n {
            s.positions.push([40.0 * i as f64 / n as f64, -t.sin(), t.cos() - 1.0]);
        }
    }
    let id = |i: usize, j: usize| base + (j * (n + 1) + i) as u32;
    for j in 0..m {
        for i in 0..n {
            s.triangles.push([id(i, j), id(i + 1, j + 1), id(i + 1, j)]);
            s.triangles.push([id(i, j), id(i, j + 1), id(i + 1, j + 1)]);
            s.tri_face.extend([1, 1]);
        }
    }
    // A triangle beyond the plate's far edge y = 10, on the plate's top row of nodes.
    let apex = s.positions.len() as u32;
    s.positions.push([20.0, 30.0, 0.0]);
    for i in 0..20u32 {
        s.triangles.push([5 * 21 + i, 5 * 21 + i + 1, apex]);
        s.tri_face.push(2);
    }
    let round = AnalyticSurface::Cylinder { origin: [0.0, 0.0, -1.0], axis: [1.0, 0.0, 0.0], radius: 1.0 };
    let plane = AnalyticSurface::Plane { normal: [0.0, 0.0, 1.0], point: [0.0; 3] };
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &[Some(plane), Some(round), Some(plane)],
        imprint_distance: 1e-6,
    };
    let size = 2.0;
    let m = shell_mesh(&input, &ShellOptions { size, kind: ShellKind::Quad4, ..ShellOptions::default() }).unwrap();
    // The far edge's remesh edges are at least 4/5 of the remesh length (twice the size); the
    // quadrilaterals halve them.
    let most = 2 * (40.0 / (COLLAPSE_BELOW * 2.0 * size)).floor() as usize + 1;
    let far = m.points.iter().filter(|p| (p[1] - 10.0).abs() < 1e-9 && p[2].abs() < 1e-9 && (0.0..=40.0).contains(&p[0])).count();
    assert!(far <= most, "{far} nodes on the far edge, at most {most}");
}

/// A chain shorter than an element may take the one node a grid beside it needs; a long one
/// no more edges than keep each above the collapse length.
#[test]
fn a_short_chain_may_take_one_more_edge() {
    let points = vec![[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [0.5, 1.0, 0.0], [10.0, 0.0, 0.0]];
    let target = Tessellation::of_faces(points.clone(), vec![[0, 1, 2]], vec![0], vec![None]);
    let w = work(points, vec![[0, 1, 2]], &target, 1.0);
    assert_eq!(w.most_edges(&[0, 1]), 2);
    assert_eq!(w.most_edges(&[0, 3]), (10.0 / COLLAPSE_BELOW).floor() as usize);
}

/// The all-quad mesh of `s` at `size`.
fn quads_of(s: &Soup, size: f64) -> ShellMesh {
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &[],
        imprint_distance: 1e-6,
    };
    shell_mesh(&input, &ShellOptions { size, kind: ShellKind::Quad4, ..ShellOptions::default() }).unwrap()
}

/// Quadrilateral edge → number of quadrilaterals.
fn quad_edge_uses(m: &ShellMesh) -> std::collections::BTreeMap<(u32, u32), usize> {
    let mut uses = std::collections::BTreeMap::new();
    for q in &m.quads {
        for k in 0..4 {
            let (a, b) = (q[k], q[(k + 1) % 4]);
            *uses.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    uses
}

/// A 10 × 6 rectangle in two triangles maps to a regular grid: every corner 90°.
#[test]
fn a_rectangle_maps_to_a_regular_grid() {
    let mut s = Soup::default();
    s.patch([0.0; 3], [10.0, 0.0, 0.0], [0.0, 6.0, 0.0], 1, 1, 0);
    let m = quads_of(&s, 1.0);
    assert_eq!(m.report.mapped, 1, "{:?}", m.report);
    assert!(m.triangles.is_empty() && !m.quads.is_empty());
    for q in &m.quads {
        for a in crate::quality::shape::quad_corner_angles(q.map(|v| m.points[v as usize])) {
            assert!((a - 90.0).abs() < 1e-6, "{a}");
        }
    }
    // Every node is an element's, and the quadrilaterals make a disk (V = 1 + F + B/2).
    let used: std::collections::BTreeSet<u32> = m.quads.iter().flatten().copied().collect();
    assert_eq!(used.len(), m.points.len());
    let free = quad_edge_uses(&m).values().filter(|&&n| n == 1).count();
    assert_eq!(m.points.len(), 1 + m.quads.len() + free / 2);
}

/// Two rectangles in an L (the larger one's top side is the shared edge and a free one) both
/// map, and the mesh conforms along the shared edge.
#[test]
fn an_l_of_two_rectangles_maps_both_and_conforms() {
    let mut s = Soup::default();
    s.patch([0.0; 3], [2.0, 0.0, 0.0], [0.0, 1.0, 0.0], 2, 1, 0);
    s.patch([0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1, 1, 1);
    let m = quads_of(&s, 0.25);
    assert_eq!(m.report.mapped, 2, "{:?}", m.report);
    let uses = quad_edge_uses(&m);
    assert!(uses.values().all(|&n| n <= 2), "{uses:?}");
    // The free edges run round the L's outline only (8 long): a seam left open along the
    // shared edge would add its length twice.
    let outline: f64 = uses.iter().filter(|(_, n)| **n == 1).map(|((a, b), _)| dist(m.points[*a as usize], m.points[*b as usize])).sum();
    assert!((outline - 8.0).abs() < 1e-9, "{outline}");
}

/// A pentagon has five corners: no mapped grid, all quadrilaterals all the same.
#[test]
fn a_face_with_five_corners_is_not_mapped() {
    let s = Soup {
        positions: vec![[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [4.0, 3.0, 0.0], [2.0, 5.0, 0.0], [0.0, 3.0, 0.0]],
        triangles: vec![[0, 1, 2], [0, 2, 3], [0, 3, 4]],
        tri_face: vec![0, 0, 0],
    };
    let m = quads_of(&s, 0.5);
    assert_eq!(m.report.mapped, 0, "{:?}", m.report);
    assert!(m.triangles.is_empty() && !m.quads.is_empty());
}

/// One planar face (face 0, z = 0) made of the cells `cells` (column, row) of the lattice of
/// `xs` and `ys`, two triangles each.
fn lattice_face(xs: &[f64], ys: &[f64], cells: &[(usize, usize)]) -> Soup {
    let mut s = Soup::default();
    for &y in ys {
        for &x in xs {
            s.positions.push([x, y, 0.0]);
        }
    }
    let id = |i: usize, j: usize| (j * xs.len() + i) as u32;
    for &(i, j) in cells {
        s.triangles.push([id(i, j), id(i + 1, j), id(i + 1, j + 1)]);
        s.triangles.push([id(i, j), id(i + 1, j + 1), id(i, j + 1)]);
        s.tri_face.extend([0, 0]);
    }
    s
}

/// The all-quad mesh of the planar face `s` (face 0 on the plane z = 0) at `size`.
fn plane_quads(s: &Soup, size: f64) -> ShellMesh {
    let analytic = [Some(AnalyticSurface::Plane { normal: [0.0, 0.0, 1.0], point: [0.0; 3] })];
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &analytic,
        imprint_distance: 1e-6,
    };
    shell_mesh(&input, &ShellOptions { size, kind: ShellKind::Quad4, ..ShellOptions::default() }).unwrap()
}

/// Every corner of every quadrilateral of `m` is a right angle.
fn all_right_angles(m: &ShellMesh) {
    assert!(m.triangles.is_empty() && !m.quads.is_empty());
    for q in &m.quads {
        for a in crate::quality::shape::quad_corner_angles(q.map(|v| m.points[v as usize])) {
            assert!((a - 90.0).abs() < 1e-6, "{a} in {:?}", q.map(|v| m.points[v as usize]));
        }
    }
}

/// An L-shaped plate (six corners, one re-entrant) is submapped: every corner 90°.
#[test]
fn an_l_shaped_face_is_submapped_with_right_angles() {
    let s = lattice_face(&[0.0, 2.0, 4.0], &[0.0, 2.0, 4.0], &[(0, 0), (1, 0), (0, 1)]);
    let m = plane_quads(&s, 0.5);
    assert_eq!((m.report.mapped, m.report.submapped), (0, 1), "{:?}", m.report);
    all_right_angles(&m);
    // A disk of quadrilaterals: V = 1 + F + B/2.
    let free = quad_edge_uses(&m).values().filter(|&&n| n == 1).count();
    assert_eq!(m.points.len(), 1 + m.quads.len() + free / 2);
}

/// A frame beside an L whose notch's lattice lines hold nodes on their shared side after the
/// frame took its own lattice is submapped too: its lattice is taken again through them (a
/// tray's rim beside the wall the rib meets).
#[test]
fn a_node_held_by_a_later_lattice_is_taken_into_the_frame() {
    let xs = [0.0, 2.0, 4.0, 6.0, 8.0, 10.0];
    let ys = [0.0, 1.0, 3.0, 4.0, 6.0, 8.0];
    // The frame (face 0): y 0–4 round a hole x 2–8, y 1–3; the L (face 1): y 4–8 but its notch
    // x 4–6, y 6–8.
    let frame: Vec<(usize, usize)> = (0..3).flat_map(|j| (0..5).map(move |i| (i, j))).filter(|&(i, j)| !(j == 1 && (1..4).contains(&i))).collect();
    let l: Vec<(usize, usize)> = (3..5).flat_map(|j| (0..5).map(move |i| (i, j))).filter(|&(i, j)| !(j == 4 && i == 2)).collect();
    let cells: Vec<(usize, usize)> = frame.iter().chain(&l).copied().collect();
    let mut s = lattice_face(&xs, &ys, &cells);
    s.tri_face = cells.iter().flat_map(|&(_, j)| if j < 3 { [0, 0] } else { [1, 1] }).collect();
    let plane = Some(AnalyticSurface::Plane { normal: [0.0, 0.0, 1.0], point: [0.0; 3] });
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &[plane, plane],
        imprint_distance: 1e-6,
    };
    let m = shell_mesh(&input, &ShellOptions { size: 0.5, kind: ShellKind::Quad4, ..ShellOptions::default() }).unwrap();
    assert_eq!(m.report.submapped, 2, "{:?}", m.report);
    all_right_angles(&m);
}

/// A submapped L whose node on one side is off the line of the node facing it still makes its
/// grid: the lattice line between them leans, every corner turning left (a strip whose nodes
/// facing each other did not lie level once was paved).
#[test]
fn a_submapped_line_leans_between_nodes_off_level() {
    let s = lattice_face(&[0.0, 1.0, 2.0, 3.0, 4.0], &[0.0, 1.0, 2.0, 3.0], &[(0, 0), (1, 0), (2, 0), (3, 0), (0, 1), (1, 1), (0, 2), (1, 2)]);
    let plane = Some(AnalyticSurface::Plane { normal: [0.0, 0.0, 1.0], point: [0.0; 3] });
    let target = Tessellation::of_faces(s.positions.clone(), s.triangles.clone(), s.tri_face.clone(), vec![plane]);
    let mut w = work(s.positions.clone(), s.triangles.clone(), &target, 1.0);
    w.classify(DEFAULT_CORNER_ANGLE).unwrap();
    // The node (3, 1) on the L's inner side y = 1 slides along it, off the line of (3, 0).
    w.points[8] = [3.3, 1.0, 0.0];
    let cos_corner = DEFAULT_CORNER_ANGLE.to_radians().cos();
    let tris: Vec<usize> = (0..w.tris.len()).collect();
    let r = w.rectilinear(0, &tris, cos_corner).unwrap();
    let edges = edge_list(&w.tris);
    let mut curve_of = std::collections::BTreeMap::new();
    for (a, b, range) in edge_groups(&edges) {
        if w.is_curve_edge(&edges[range]) {
            curve_of.insert((a, b), w.edge_curve(a, b));
        }
    }
    let grid = w.submapped_grid(&r, &curve_of, &mut std::collections::BTreeMap::new()).unwrap().unwrap();
    let n = [0.0, 0.0, 1.0];
    for (q, _) in &grid {
        let c = q.map(|v| w.points[v as usize]);
        for k in 0..4 {
            assert_eq!(crate::predicates::corner_turn_sign(c[(k + 3) % 4], c[k], c[(k + 1) % 4], n).unwrap(), crate::predicates::Sign::Positive);
        }
    }
}

/// A C-shaped plate (eight corners, two re-entrant, as a bracket's end face) is submapped too.
#[test]
fn a_c_shaped_face_is_submapped_with_right_angles() {
    let s = lattice_face(&[0.0, 2.0, 6.0], &[0.0, 2.0, 4.0, 6.0], &[(0, 0), (0, 1), (0, 2), (1, 0), (1, 2)]);
    let m = plane_quads(&s, 0.5);
    assert_eq!((m.report.mapped, m.report.submapped), (0, 1), "{:?}", m.report);
    all_right_angles(&m);
}

/// A square plate with a square hole (four corners on each loop) is submapped: every corner 90°.
#[test]
fn a_plate_with_a_rectangular_hole_is_submapped_with_right_angles() {
    let all: Vec<(usize, usize)> = (0..3).flat_map(|j| (0..3).map(move |i| (i, j))).filter(|&c| c != (1, 1)).collect();
    let s = lattice_face(&[0.0, 2.0, 4.0, 6.0], &[0.0, 2.0, 4.0, 6.0], &all);
    let m = plane_quads(&s, 0.5);
    assert_eq!(m.report.submapped, 1, "{:?}", m.report);
    all_right_angles(&m);
}

/// A 10 × 10 plate with a round hole of radius 2 in its middle (32 triangles round it).
fn plate_with_round_hole() -> Soup {
    let (c, r, n) = ([5.0, 5.0], 2.0, 32usize);
    let mut s = Soup::default();
    for k in 0..n {
        let a = std::f64::consts::TAU * k as f64 / n as f64;
        let d = [a.cos(), a.sin()];
        let out = 5.0 / d[0].abs().max(d[1].abs());
        s.positions.push([c[0] + out * d[0], c[1] + out * d[1], 0.0]);
        s.positions.push([c[0] + r * d[0], c[1] + r * d[1], 0.0]);
    }
    for k in 0..n as u32 {
        let (b0, a0) = (2 * k, 2 * k + 1);
        let (b1, a1) = (2 * ((k + 1) % n as u32), 2 * ((k + 1) % n as u32) + 1);
        s.triangles.push([b0, b1, a1]);
        s.triangles.push([b0, a1, a0]);
        s.tri_face.extend([0, 0]);
    }
    s
}

/// The plate with a round hole is an O-grid of four blocks round the hole, no corner under 45°
/// (the blocks' corners at the plate's corners).
#[test]
fn a_plate_with_a_round_hole_is_an_o_grid() {
    let m = plane_quads(&plate_with_round_hole(), 0.5);
    assert_eq!(m.report.o_grids, 1, "{:?}", m.report);
    assert!(m.triangles.is_empty() && !m.quads.is_empty());
    let (least, worst) = m
        .quads
        .iter()
        .enumerate()
        .flat_map(|(i, q)| {
            let corners = q.map(|v| m.points[v as usize]);
            crate::quality::shape::quad_corner_angles(corners).into_iter().zip(corners).map(move |(angle, at)| (angle, (i, *q, at)))
        })
        .fold((f64::INFINITY, None), |(least, worst), (angle, it)| if angle < least { (angle, Some(it)) } else { (least, worst) });
    assert!(least > 45.0 - 1e-6, "{least}° at corner (quad, nodes, position) {worst:?}; {:?}", m.report);
}

/// Coarse, the hole's polygon turns by more than the corner angle at every node, and the cuts'
/// held nodes are corners: it is still the round hole of an O-grid.
#[test]
#[ignore = "known failure: at size 1.2 the plate's hole is meshed free, no O-grid (#1504)"]
fn known_failure_a_coarse_round_hole_is_still_an_o_grid() {
    let m = plane_quads(&plate_with_round_hole(), 1.2);
    assert_eq!(m.report.o_grids, 1, "{:?}", m.report);
    assert!(m.triangles.is_empty() && !m.quads.is_empty());
}

/// A square face whose boundary edges are held keeps exactly the nodes given on it: quad-dominant
/// as given, all-quad with each edge's given midpoint between them.
#[test]
fn held_edges_keep_the_nodes_given_on_them() {
    let xs: Vec<f64> = (0..=6).map(f64::from).collect();
    let cells: Vec<(usize, usize)> = (0..6).flat_map(|j| (0..6).map(move |i| (i, j))).collect();
    let s = lattice_face(&xs, &xs, &cells);
    let plane = [Some(AnalyticSurface::Plane { normal: [0.0, 0.0, 1.0], point: [0.0; 3] })];
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &plane,
        imprint_distance: 1e-6,
    };
    // The square's 24 boundary edges.
    let mut rim: Vec<[P; 2]> = Vec::new();
    for k in 0..6 {
        let (a, b) = (k as f64, k as f64 + 1.0);
        rim.extend([[[a, 0.0, 0.0], [b, 0.0, 0.0]], [[6.0, a, 0.0], [6.0, b, 0.0]], [[b, 6.0, 0.0], [a, 6.0, 0.0]], [[0.0, b, 0.0], [0.0, a, 0.0]]]);
    }
    let on_bottom = |m: &ShellMesh| {
        let mut x: Vec<f64> = m.points.iter().filter(|p| p[1] == 0.0).map(|p| p[0]).collect();
        x.sort_by(f64::total_cmp);
        x
    };
    let held = |mid: bool| {
        rim.iter()
            .map(|e| HeldCurve { nodes: e.to_vec(), mids: if mid { vec![mid_point(e[0], e[1])] } else { Vec::new() }, geometry: e.to_vec() })
            .collect::<Vec<_>>()
    };
    // Coarser than the held edges: the remesh would merge them.
    let dominant =
        shell_mesh(&input, &ShellOptions { size: 1.5, kind: ShellKind::QuadDominant, held: held(false), ..ShellOptions::default() }).unwrap();
    assert_eq!(on_bottom(&dominant), xs);
    assert!(!dominant.quads.is_empty());
    let all = shell_mesh(&input, &ShellOptions { size: 1.5, kind: ShellKind::Quad4, held: held(true), ..ShellOptions::default() }).unwrap();
    assert_eq!(on_bottom(&all), (0..=12).map(|k| f64::from(k) / 2.0).collect::<Vec<_>>());
    assert!(all.triangles.is_empty());
    // An end that is not a point of the surface is refused.
    let off = vec![HeldCurve { nodes: vec![[0.5, 0.0, 0.0], [1.0, 0.0, 0.0]], mids: Vec::new(), geometry: vec![[0.5, 0.0, 0.0], [1.0, 0.0, 0.0]] }];
    assert!(shell_mesh(&input, &ShellOptions { size: 1.5, kind: ShellKind::QuadDominant, held: off, ..ShellOptions::default() }).is_err());
}

fn mid_point(a: P, b: P) -> P {
    [0, 1, 2].map(|k| 0.5 * (a[k] + b[k]))
}

/// The elements `recombine` makes of `tris` on the plane z = 0 (`halve`: for the all-quad split),
/// the number of pairs and the points.
fn recombined_as(points: Vec<P>, tris: Vec<[u32; 3]>, halve: bool) -> (Vec<Vec<u32>>, usize, Vec<P>) {
    let target = Tessellation::of_faces(points.clone(), tris.clone(), vec![0; tris.len()], vec![None]);
    let mut w = work(points.clone(), tris, &target, 1.0);
    w.halve = halve;
    let edges = edge_list(&w.tris);
    let groups = edge_groups(&edges);
    let (elements, count) = w.recombine(&edges, &groups, &Default::default(), &Default::default()).unwrap();
    (elements.into_iter().map(|e| e.corners).collect(), count, points)
}

/// [`recombined_as`] for a quad-dominant mesh.
fn recombined(points: Vec<P>, tris: Vec<[u32; 3]>) -> (Vec<Vec<u32>>, usize, Vec<P>) {
    recombined_as(points, tris, false)
}

/// Two triangles whose quadrilateral has a 171° corner stay triangles for the all-quad split too,
/// which would keep that corner (p4's all-quad shell once fell to a scaled Jacobian of 0.13).
#[test]
fn a_pair_with_a_nearly_straight_corner_is_not_recombined_for_the_split() {
    let points = vec![[0.0; 3], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [1.0, 0.6, 0.0]];
    let tris = vec![[0, 1, 3], [1, 2, 3]];
    for halve in [false, true] {
        let (elements, count, _) = recombined_as(points.clone(), tris.clone(), halve);
        assert_eq!((count, elements.len()), (0, 2), "halve {halve}");
    }
}

/// A pair on a circle whose corner there is 149.5° between its chords: the split pushes the
/// two midpoints beside it onto the arc and opens that corner to 164.75°, and the corner sits on
/// two pieces of one arc, straight once the edges follow it ([`Work::flat_ear`]): neither the
/// all-quad split nor quad-dominant takes the quadrilateral (p4's worst element).
#[test]
fn a_pair_whose_split_opens_a_corner_on_a_convex_curve_is_not_recombined_for_the_split() {
    let at = |deg: f64| [deg.to_radians().cos(), deg.to_radians().sin(), 0.0];
    let step = 30.5;
    let points = vec![at(90.0 - step), at(90.0), at(90.0 + step), [0.0, 0.2, 0.0]];
    let tris = vec![[0, 1, 3], [1, 2, 3]];
    let target = Tessellation::of_faces(points.clone(), tris.clone(), vec![0; 2], vec![None]);
    for halve in [false, true] {
        let mut w = work(points.clone(), tris.clone(), &target, 1.0);
        w.halve = halve;
        w.curves = vec![Curve { faces: vec![0], points: (0..=180).map(|k| at(30.0 + 120.0 * f64::from(k) / 180.0)).collect(), closed: false }];
        for v in 0..3 {
            w.place[v] = Place::Curve(0);
        }
        let curve_of: std::collections::BTreeMap<(u32, u32), Option<u32>> = [((0, 1), Some(0)), ((1, 2), Some(0))].into_iter().collect();
        let edges = edge_list(&w.tris);
        let groups = edge_groups(&edges);
        let (_, count) = w.recombine(&edges, &groups, &Default::default(), &curve_of).unwrap();
        assert_eq!(count, 0, "halve {halve}");
    }
}

/// A strip of four triangles whose middle pair makes a square and whose end pairs make poorer
/// quadrilaterals: best-first pairing takes the square and leaves two triangles; the matching
/// makes two quadrilaterals.
#[test]
fn recombination_pairs_every_triangle_a_strip_allows() {
    let (p0, p1, p2, q0, q1, q2) = ([-1.0, 0.5, 0.0], [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.5, 0.0]);
    let points = vec![p0, p1, p2, q0, q1, q2];
    let tris = vec![[0, 1, 3], [1, 4, 3], [1, 2, 4], [2, 5, 4]];
    let (elements, count, _) = recombined(points, tris);
    assert_eq!(count, 2);
    assert!(elements.iter().all(|e| e.len() == 4), "{elements:?}");
}

/// A jittered 8 × 8 grid, each cell cut along either diagonal: every triangle is paired, and the
/// pairing's total η is at least the cells' own.
#[test]
fn recombination_of_a_jittered_grid_is_all_quad_and_at_least_as_good_as_its_cells() {
    let n = 8usize;
    let mut seed = 0x2545_f491_4f6c_dd1du64;
    let mut next = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % 2001) as f64 / 1000.0 - 1.0
    };
    let id = |i: usize, j: usize| (j * (n + 1) + i) as u32;
    let mut points = Vec::new();
    for j in 0..=n {
        for i in 0..=n {
            let inside = i > 0 && i < n && j > 0 && j < n;
            let (dx, dy) = if inside { (0.12 * next(), 0.12 * next()) } else { (0.0, 0.0) };
            points.push([i as f64 + dx, j as f64 + dy, 0.0]);
        }
    }
    let (mut tris, mut cells) = (Vec::new(), Vec::new());
    for j in 0..n {
        for i in 0..n {
            let (a, b, c, d) = (id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1));
            if next() < 0.0 {
                tris.extend([[a, b, c], [a, c, d]]);
            } else {
                tris.extend([[a, b, d], [b, c, d]]);
            }
            cells.push([a, b, c, d]);
        }
    }
    let (elements, count, points) = recombined(points, tris);
    assert_eq!(count, n * n);
    assert!(elements.iter().all(|e| e.len() == 4));
    let eta = |q: [u32; 4]| crate::quality::shape::quad_eta(q.map(|v| points[v as usize]));
    let got: f64 = elements.iter().map(|e| eta([e[0], e[1], e[2], e[3]])).sum();
    let cells: f64 = cells.iter().map(|&q| eta(q)).sum();
    // The weights are η to 2⁻²⁰ per pair.
    assert!(got >= cells - (n * n) as f64 / f64::from(1u32 << 20), "{got} < {cells}");
}

/// `n` points on the circle about (5, 5) of radius `r`, counterclockwise.
fn circle(r: f64, n: usize) -> Vec<P> {
    (0..n)
        .map(|k| {
            let a = std::f64::consts::TAU * k as f64 / n as f64;
            [5.0 + r * a.cos(), 5.0 + r * a.sin(), 0.0]
        })
        .collect()
}

/// A disk of radius 3 about (5, 5): a fan of 32 triangles round its centre.
fn disk() -> Soup {
    let mut s = Soup { positions: circle(3.0, 32), ..Soup::default() };
    s.positions.push([5.0, 5.0, 0.0]);
    for k in 0..32u32 {
        s.triangles.push([32, k, (k + 1) % 32]);
        s.tri_face.push(0);
    }
    s
}

/// An annulus between radii 2 and 5 about (5, 5), 32 triangle pairs round it.
fn annulus() -> Soup {
    let (outer, inner) = (circle(5.0, 32), circle(2.0, 32));
    let mut s = Soup::default();
    for k in 0..32 {
        s.positions.extend([outer[k], inner[k]]);
    }
    for k in 0..32u32 {
        let (o0, i0, o1, i1) = (2 * k, 2 * k + 1, 2 * ((k + 1) % 32), 2 * ((k + 1) % 32) + 1);
        s.triangles.extend([[o0, o1, i1], [o0, i1, i0]]);
        s.tri_face.extend([0, 0]);
    }
    s
}

/// The smallest corner angle of `m`'s quadrilaterals.
fn least_corner(m: &ShellMesh) -> f64 {
    m.quads.iter().flat_map(|q| crate::quality::shape::quad_corner_angles(q.map(|v| m.points[v as usize]))).fold(f64::INFINITY, f64::min)
}

/// A disk is a butterfly: all quadrilaterals, the square's corners at 135° in the blocks round
/// it, no corner far under 45°.
#[test]
fn a_disk_is_a_butterfly() {
    for size in [0.5, 1.2] {
        let m = plane_quads(&disk(), size);
        assert_eq!(m.report.o_grids, 1, "size {size}: {:?}", m.report);
        assert!(m.triangles.is_empty() && !m.quads.is_empty());
        assert!(least_corner(&m) > 40.0, "size {size}: {}", least_corner(&m));
    }
    let analytic = [Some(AnalyticSurface::Plane { normal: [0.0, 0.0, 1.0], point: [0.0; 3] })];
    let s = disk();
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &analytic,
        imprint_distance: 1e-6,
    };
    let m = shell_mesh(&input, &ShellOptions { size: 0.5, kind: ShellKind::QuadDominant, ..ShellOptions::default() }).unwrap();
    assert_eq!(m.report.o_grids, 1, "{:?}", m.report);
    assert!(m.triangles.is_empty());
}

/// An annulus (a round outline round a round hole) is a ring of four mapped blocks.
#[test]
fn an_annulus_is_a_mapped_ring() {
    let m = plane_quads(&annulus(), 0.5);
    assert_eq!(m.report.o_grids, 1, "{:?}", m.report);
    assert!(m.triangles.is_empty() && !m.quads.is_empty());
    assert!(least_corner(&m) > 45.0, "{}", least_corner(&m));
}

/// An annulus about (5, 5) between `outer` nodes at radius `r_out` and `inner` at `r_in`, the
/// rings stitched by angle.
fn stitched_annulus(r_out: f64, outer: usize, r_in: f64, inner: usize) -> Soup {
    let mut s = Soup { positions: circle(r_out, outer), ..Soup::default() };
    s.positions.extend(circle(r_in, inner));
    let angle = |k: usize, n: usize| k as f64 / n as f64;
    let (mut i, mut j) = (0usize, 0usize);
    while i < outer || j < inner {
        let (o0, o1) = (i % outer, (i + 1) % outer);
        let (n0, n1) = (outer + j % inner, outer + (j + 1) % inner);
        // Advance on the ring whose next node comes first round the circle.
        if j >= inner || (i < outer && angle(i + 1, outer) <= angle(j + 1, inner)) {
            s.triangles.push([o0 as u32, o1 as u32, n0 as u32]);
            i += 1;
        } else {
            s.triangles.push([o0 as u32, n1 as u32, n0 as u32]);
            j += 1;
        }
        s.tri_face.push(0);
    }
    s
}

/// A flange's face (p4's): a rim round a bore a third its radius, tessellated finely enough that
/// both read as circles (an octagon turns 45° at every node: eight corners), the mesh's size
/// giving about 27 nodes on the rim and 8 on the bore. The ring is
/// kept, each block stepping its count down to the bore by transition templates: all
/// quadrilaterals, none poor, and the bore's nodes evenly spaced (no node left beside another).
#[test]
fn a_flange_face_is_a_ring_stepping_down_to_its_bore() {
    let s = stitched_annulus(10.0, 108, 3.0, 32);
    let m = plane_quads(&s, 1.16);
    assert_eq!(m.report.o_grids, 1, "{:?}", m.report);
    assert!(m.triangles.is_empty() && !m.quads.is_empty());
    let worst = m.quads.iter().map(|q| crate::quality::shape::quad_scaled_jacobian(q.map(|v| m.points[v as usize]))).fold(f64::INFINITY, f64::min);
    assert!(worst > 0.3, "{worst}");
    // The bore's element edges: no sliver beside a split.
    let bore: Vec<f64> = quad_edge_uses(&m)
        .into_iter()
        .filter(|&(_, n)| n == 1)
        .map(|((a, b), _)| (m.points[a as usize], m.points[b as usize]))
        .filter(|(a, b)| (dist(*a, [5.0, 5.0, 0.0]) - 3.0).abs() < 0.1 && (dist(*b, [5.0, 5.0, 0.0]) - 3.0).abs() < 0.1)
        .map(|(a, b)| dist(a, b))
        .collect();
    let (lo, hi) = bore.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), &l| (lo.min(l), hi.max(l)));
    assert!(!bore.is_empty() && lo >= 0.5 * hi, "bore edges {lo} to {hi}");
}

/// An open tube (one face between two circles) is a band of four mapped blocks along its wall:
/// all quadrilaterals, every corner near a right angle.
#[test]
fn a_tube_wall_is_a_mapped_band() {
    let mut s = Soup::default();
    s.cylinder(3.0, 4.0, 24, 0);
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &[None],
        imprint_distance: 1e-6,
    };
    let m = shell_mesh(&input, &ShellOptions { size: 0.6, kind: ShellKind::Quad4, ..ShellOptions::default() }).unwrap();
    assert_eq!(m.report.o_grids, 1, "{:?}", m.report);
    assert!(m.triangles.is_empty() && !m.quads.is_empty());
    assert!(least_corner(&m) > 60.0, "{}", least_corner(&m));
}

/// p4's flange as three faces: its top (a rim round a bore a third its radius), its bore wall and
/// the hub's end (a rim of twice the bore's radius round it), tessellated finely enough that the
/// circles read as circles. Both ends are rings stepping to the
/// bore; the bore wall is a band whose rims take one count, its nodes facing each other.
#[test]
fn a_flange_bore_wall_between_two_rings_is_a_mapped_band() {
    let mut s = Soup::default();
    let lift = |pts: Vec<P>, z: f64| pts.into_iter().map(|p| [p[0], p[1], z]).collect::<Vec<_>>();
    let (top_rim, bore_top, bore_bottom, hub_rim) = (0u32, 108u32, 140u32, 172u32);
    s.positions.extend(lift(circle(10.0, 108), 0.0));
    s.positions.extend(lift(circle(3.0, 32), 0.0));
    s.positions.extend(lift(circle(3.0, 32), -4.0));
    s.positions.extend(lift(circle(6.0, 64), -4.0));
    // An annulus between `outer` (n_o nodes from o) and `inner` (n_i from i), stitched by angle,
    // facing up or down.
    let mut stitch = |o: u32, n_o: usize, i0: u32, n_i: usize, up: bool, face: u32| {
        let (mut i, mut j) = (0usize, 0usize);
        while i < n_o || j < n_i {
            let (o0, o1) = (o + (i % n_o) as u32, o + ((i + 1) % n_o) as u32);
            let (n0, n1) = (i0 + (j % n_i) as u32, i0 + ((j + 1) % n_i) as u32);
            let t = if j >= n_i || (i < n_o && (i + 1) as f64 / n_o as f64 <= (j + 1) as f64 / n_i as f64) {
                i += 1;
                [o0, o1, n0]
            } else {
                j += 1;
                [o0, n1, n0]
            };
            s.triangles.push(if up { t } else { [t[0], t[2], t[1]] });
            s.tri_face.push(face);
        }
    };
    stitch(top_rim, 108, bore_top, 32, true, 0);
    stitch(hub_rim, 64, bore_bottom, 32, false, 1);
    // The bore wall, facing the axis.
    for k in 0..32u32 {
        let (t0, t1, b0, b1) = (bore_top + k, bore_top + (k + 1) % 32, bore_bottom + k, bore_bottom + (k + 1) % 32);
        s.triangles.extend([[t0, b1, b0], [t0, t1, b1]]);
        s.tri_face.extend([2, 2]);
    }
    let analytic = [
        Some(AnalyticSurface::Plane { normal: [0.0, 0.0, 1.0], point: [0.0; 3] }),
        Some(AnalyticSurface::Plane { normal: [0.0, 0.0, -1.0], point: [0.0, 0.0, -4.0] }),
        None,
    ];
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &analytic,
        imprint_distance: 1e-6,
    };
    let m = shell_mesh(&input, &ShellOptions { size: 1.16, kind: ShellKind::Quad4, ..ShellOptions::default() }).unwrap();
    // Both rings and the band hold the same four nodes on each bore circle: none is left out.
    assert!(m.report.left_out.is_empty(), "{:?}", m.report.left_out);
    assert_eq!(m.report.o_grids, 3, "{:?}", m.report);
    assert!(m.triangles.is_empty());
    let wall = m
        .quads
        .iter()
        .zip(&m.quad_face)
        .filter(|(_, f)| **f == 2)
        .map(|(q, _)| crate::quality::shape::quad_scaled_jacobian(q.map(|v| m.points[v as usize])))
        .fold(f64::INFINITY, f64::min);
    assert!(wall > 0.7, "the bore wall's worst scaled Jacobian {wall}");
}

/// p9's bolt hole: a 20 × 20 plate with a hole of radius 5 half a unit from two of its sides,
/// and the hole's wall below it. Whatever rings and bands the planner keeps, the mesh is made:
/// a ring or band whose grid, or whose free neighbour's elements, would turn over is left out
/// (with its reason) and the faces keep the mesh they had.
#[test]
fn a_bolt_hole_near_a_plate_corner_meshes() {
    let (c, r, n) = ([14.5, 14.5], 5.0, 24usize);
    let mut s = Soup::default();
    // The plate's outline, 10 points a side, by angle about the hole's centre.
    let mut outline: Vec<(f64, P)> = Vec::new();
    for k in 0..40 {
        let t = (k % 10) as f64 * 2.0;
        let p = match k / 10 {
            0 => [t, 0.0, 0.0],
            1 => [20.0, t, 0.0],
            2 => [20.0 - t, 20.0, 0.0],
            _ => [0.0, 20.0 - t, 0.0],
        };
        outline.push((libm::atan2(p[1] - c[1], p[0] - c[0]).rem_euclid(std::f64::consts::TAU), p));
    }
    outline.sort_by(|a, b| a.0.total_cmp(&b.0));
    let ring = |z: f64| -> Vec<(f64, P)> {
        (0..n)
            .map(|k| {
                let a = std::f64::consts::TAU * k as f64 / n as f64;
                (a, [c[0] + r * a.cos(), c[1] + r * a.sin(), z])
            })
            .collect()
    };
    let (top, bottom) = (ring(0.0), ring(-5.0));
    let no = outline.len();
    s.positions.extend(outline.iter().map(|x| x.1));
    s.positions.extend(top.iter().map(|x| x.1));
    s.positions.extend(bottom.iter().map(|x| x.1));
    let (o, t0, b0) = (0u32, no as u32, (no + n) as u32);
    // The plate, stitched by angle between its outline and the hole.
    let (mut i, mut j) = (0usize, 0usize);
    let angle = |list: &[(f64, P)], k: usize| if k < list.len() { list[k].0 } else { list[k - list.len()].0 + std::f64::consts::TAU };
    while i < no || j < n {
        let (o0, o1) = (o + (i % no) as u32, o + ((i + 1) % no) as u32);
        let (n0, n1) = (t0 + (j % n) as u32, t0 + ((j + 1) % n) as u32);
        if j >= n || (i < no && angle(&outline, i + 1) <= angle(&top, j + 1)) {
            s.triangles.push([o0, o1, n0]);
            i += 1;
        } else {
            s.triangles.push([o0, n1, n0]);
            j += 1;
        }
        s.tri_face.push(0);
    }
    // The hole's wall, facing the axis.
    for k in 0..n as u32 {
        let (a0, a1, d0, d1) = (t0 + k, t0 + (k + 1) % n as u32, b0 + k, b0 + (k + 1) % n as u32);
        s.triangles.extend([[a0, d1, d0], [a0, a1, d1]]);
        s.tri_face.extend([1, 1]);
    }
    let analytic = [Some(AnalyticSurface::Plane { normal: [0.0, 0.0, 1.0], point: [0.0; 3] }), None];
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &analytic,
        imprint_distance: 1e-6,
    };
    let m = shell_mesh(&input, &ShellOptions { size: 1.0, kind: ShellKind::Quad4, ..ShellOptions::default() }).unwrap();
    assert!(m.triangles.is_empty() && !m.quads.is_empty(), "{:?}", m.report);
}

/// A four-sided face with a coarse held arc side is mapped: the arc's nodes are not corners.
#[test]
fn a_held_arc_side_is_no_corner() {
    use crate::quad::{QuadOptions, free_tri_mesh};
    use crate::size::UniformSize;
    let s = 2.0 * std::f64::consts::FRAC_1_SQRT_2;
    let bottom = [[-4.0, -4.0], [0.0, -4.0], [4.0, -4.0]];
    let right = [[4.0, -4.0], [(4.0 + s) / 2.0, (-4.0 - s) / 2.0], [s, -s]];
    let arc = [[s, -s], [0.0, -2.0], [-s, -s]];
    let left = [[-s, -s], [(-4.0 - s) / 2.0, (-4.0 - s) / 2.0], [-4.0, -4.0]];
    let loop8: Vec<[f64; 2]> = [&bottom[..2], &right[..2], &arc[..2], &left[..2]].concat();
    let soup = free_tri_mesh(&[loop8], &UniformSize(8.0), &QuadOptions::default()).unwrap();
    let lift = |q: [f64; 2]| [q[0], q[1], 0.0];
    let positions: Vec<P> = soup.nodes.iter().map(|&q| lift(q)).collect();
    let tri_face = vec![0u32; soup.triangles.len()];
    let analytic = [Some(AnalyticSurface::Plane { normal: [0.0, 0.0, 1.0], point: [0.0; 3] })];
    let input = ShellInput {
        positions: &positions,
        triangles: &soup.triangles,
        tri_face: &tri_face,
        weld_distance: 0.0,
        analytic: &analytic,
        imprint_distance: 0.0,
    };
    // The arc's geometry: 17 points on the circle of radius 2 from -45° to -135°, its ends its nodes.
    let mut arc_geometry: Vec<P> = (0..=16)
        .map(|k| {
            let a = (-45.0 - 90.0 * f64::from(k) / 16.0_f64).to_radians();
            [2.0 * a.cos(), 2.0 * a.sin(), 0.0]
        })
        .collect();
    arc_geometry[0] = lift(arc[0]);
    arc_geometry[16] = lift(arc[2]);
    let on_circle = |deg: f64| [2.0 * deg.to_radians().cos(), 2.0 * deg.to_radians().sin(), 0.0];
    let side = |nodes: &[[f64; 2]; 3], geometry: Vec<P>, mids: Vec<P>| HeldCurve { nodes: nodes.iter().map(|&q| lift(q)).collect(), mids, geometry };
    let straight = |nodes: &[[f64; 2]; 3]| nodes.iter().map(|&q| lift(q)).collect::<Vec<P>>();
    let held = |quad: bool| {
        let mids = |nodes: &[[f64; 2]; 3]| if quad { (0..2).map(|k| lift(mid2(nodes[k], nodes[k + 1]))).collect() } else { Vec::new() };
        vec![
            side(&bottom, straight(&bottom), mids(&bottom)),
            side(&right, straight(&right), mids(&right)),
            side(&arc, arc_geometry.clone(), if quad { vec![on_circle(-67.5), on_circle(-112.5)] } else { Vec::new() }),
            side(&left, straight(&left), mids(&left)),
        ]
    };
    let all: Vec<P> = [bottom, right, arc, left].iter().flatten().map(|&q| lift(q)).collect();
    let dominant =
        shell_mesh(&input, &ShellOptions { size: 2.0, kind: ShellKind::QuadDominant, held: held(false), ..ShellOptions::default() }).unwrap();
    assert_eq!(dominant.report.mapped, 1, "{:?}", dominant.report);
    assert_eq!(dominant.quads.len(), 4);
    assert!(dominant.triangles.is_empty());
    assert!(all.iter().all(|p| dominant.points.contains(p)));
    let quads = shell_mesh(&input, &ShellOptions { size: 2.0, kind: ShellKind::Quad4, held: held(true), ..ShellOptions::default() }).unwrap();
    assert_eq!(quads.quads.len(), 16, "{:?}", quads.report);
    assert_eq!(quads.points.iter().filter(|p| (norm(**p) - 2.0).abs() < 1e-9).count(), 5);
}

fn mid2(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]
}

/// A unit square of 2 × 2 quadrilaterals on face 0, its bottom side on curve 0, with the middle
/// node at `centre` and the bottom side's at `(foot, 0)`; its adjacency as `smooth_quads` makes it.
struct Grid2 {
    points: Vec<P>,
    quads: Vec<[u32; 4]>,
}

impl Grid2 {
    fn new(centre: [f64; 2], foot: f64) -> Grid2 {
        let mut points: Vec<P> = (0..9).map(|i| [0.5 * f64::from(i % 3), 0.5 * f64::from(i / 3), 0.0]).collect();
        points[4] = [centre[0], centre[1], 0.0];
        points[1] = [foot, 0.0, 0.0];
        Grid2 { points, quads: vec![[0, 1, 4, 3], [1, 2, 5, 4], [3, 4, 7, 6], [4, 5, 8, 7]] }
    }

    /// The worst corners improved above `floor`, the node `free` alone free to move.
    fn improved(&self, free: u32, floor: f64) -> (Vec<P>, ShellReport) {
        let corners = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
        let target = Tessellation::of_faces(corners, vec![[0, 1, 2], [0, 2, 3]], vec![0, 0], vec![None]);
        let mut w = work(self.points.clone(), Vec::new(), &target, 0.5);
        w.curves = vec![Curve { faces: vec![0], points: vec![[0.0; 3], [1.0, 0.0, 0.0]], closed: false }];
        w.place[free as usize] = if free == 1 { Place::Curve(0) } else { Place::Face(0) };
        let edges = [(0, 1), (1, 2), (3, 4), (4, 5), (6, 7), (7, 8), (0, 3), (3, 6), (1, 4), (4, 7), (2, 5), (5, 8)];
        let nbr = Rows::build(9, || edges.iter().flat_map(|&(a, b)| [(a, b), (b, a)]));
        let along = Rows::build(9, || [(1, 0), (1, 2)].into_iter());
        let around = Rows::build(9, || self.quads.iter().enumerate().flat_map(|(e, q)| q.map(|v| (v, e as u32))));
        w.improve_worst(&self.quads, &[0; 4], &[false; 9], &nbr, &along, &around, 10, floor).unwrap();
        (w.points, w.report)
    }
}

/// Quad-dominant, field-aligned options (option D of #1353).
fn field_method(size: f64) -> ShellOptions {
    ShellOptions { size, kind: ShellKind::QuadDominant, method: QuadMethod::Field, ..ShellOptions::default() }
}

impl Soup {
    fn mesh_with(&self, analytic: &[Option<AnalyticSurface>], options: &ShellOptions) -> Result<ShellMesh> {
        let input = ShellInput {
            positions: &self.positions,
            triangles: &self.triangles,
            tri_face: &self.tri_face,
            weld_distance: 1e-9,
            analytic,
            imprint_distance: 1e-6,
        };
        shell_mesh(&input, options)
    }
}

/// Edge → number of elements, either kind.
fn element_edge_uses(m: &ShellMesh) -> std::collections::BTreeMap<(u32, u32), usize> {
    let mut uses = std::collections::BTreeMap::new();
    for e in m.quads.iter().map(|q| q.to_vec()).chain(m.triangles.iter().map(|t| t.to_vec())) {
        for k in 0..e.len() {
            let (a, b) = (e[k], e[(k + 1) % e.len()]);
            *uses.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    uses
}

/// The corner angles (degrees) of the quadrilaterals.
fn quad_angles(m: &ShellMesh) -> Vec<f64> {
    let mut out = Vec::new();
    for q in &m.quads {
        let x = q.map(|v| m.points[v as usize]);
        for k in 0..4 {
            out.push(crate::vec3::angle_deg(sub(x[(k + 1) % 4], x[k]), sub(x[(k + 3) % 4], x[k])));
        }
    }
    out
}

#[test]
fn the_field_method_meshes_a_square_plate_as_a_grid() {
    // Sides of 8 sizes: the remesher halves them to the size, and the lattice through the
    // corners lands on their nodes.
    let mut s = Soup::default();
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1, 1, 0);
    let m = s.mesh_with(&[None], &field_method(0.125)).unwrap();
    let l = m.report.lattice.clone().unwrap();
    assert_eq!((l.faces, l.fallback_faces, l.singular_triangles), (1, 0, 0), "{l:?}");
    assert_eq!((m.quads.len(), m.triangles.len()), (64, 0), "{l:?}");
    assert!(quad_angles(&m).iter().all(|a| (a - 90.0).abs() < 1e-6), "{:?}", m.report);
    // The 32 boundary edges, each on its side's curve.
    assert_eq!(m.curve_edges.len(), 32);
    assert_eq!(m.quad_face, vec![0; 64]);
}

/// 80 × 120 at 2.5: 32 × 48 cells and nothing else. The remesher alone divides the long sides into
/// 40 segments, which the lattice's 48 rows cannot meet.
#[test]
fn a_rectangle_the_size_divides_is_all_quadrilaterals() {
    let mut s = Soup::default();
    s.patch([0.0; 3], [80.0, 0.0, 0.0], [0.0, 120.0, 0.0], 1, 1, 0);
    let m = s.mesh_with(&[None], &field_method(2.5)).unwrap();
    assert_eq!((m.quads.len(), m.triangles.len(), m.points.len()), (32 * 48, 0, 33 * 49), "{:?}", m.report);
    assert_eq!(m.report.undivided_curves, 0);
    assert!(quad_angles(&m).iter().all(|a| (a - 90.0).abs() < 1e-3), "{:?}", m.report);
}

#[test]
fn the_field_method_keeps_the_curve_nodes_and_conforms_across_faces() {
    // An L of two faces on a hinge at y = 0, z = 0.
    let mut s = Soup::default();
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 3, 3, 0);
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], 5, 2, 1);
    let m = s.mesh_with(&[None, None], &field_method(0.1)).unwrap();
    let l = m.report.lattice.clone().unwrap();
    assert_eq!((l.faces, l.fallback_faces), (2, 0), "{l:?}");
    assert!(m.quads.len() > 2 * m.triangles.len(), "{l:?}");
    // Every curve is divided evenly into segments of the size.
    for &(e, k, _) in &m.curve_edges {
        let (e, k) = (e as usize, k as usize - 1);
        let c = m.quads.get(e).map_or_else(|| m.triangles[e - m.quads.len()].to_vec(), |q| q.to_vec());
        let l = dist(m.points[c[k] as usize], m.points[c[(k + 1) % c.len()] as usize]);
        assert!((l - 0.1).abs() < 1e-3, "a curve segment of {l}");
    }
    // Along the hinge every edge has one element of each face; no edge has more than two.
    let uses = element_edge_uses(&m);
    let on_hinge = |a: u32, b: u32| [a, b].iter().all(|&v| m.points[v as usize][1].abs() < 1e-12 && m.points[v as usize][2].abs() < 1e-12);
    let hinge: Vec<_> = uses.iter().filter(|((a, b), _)| on_hinge(*a, *b)).collect();
    assert!(hinge.len() >= 7 && hinge.iter().all(|(_, u)| **u == 2), "{hinge:?}");
    assert!(uses.values().all(|u| *u <= 2));
    assert_eq!(uses.values().filter(|u| **u == 1).count(), m.report.free_edges);
    // Every curve edge is tagged: the outline's once, the hinge's once per side.
    assert_eq!(m.curve_edges.len(), m.report.free_edges + 2 * hinge.len());
}

#[test]
fn the_field_method_follows_a_curved_face() {
    // Half a cylinder of radius 1 and length 2 (one face, a disc to the chart): rows along the
    // axis and round it.
    let mut s = Soup::default();
    let n = 24;
    for k in 0..=n {
        let a = std::f64::consts::PI * k as f64 / n as f64;
        s.positions.push([a.cos(), a.sin(), 0.0]);
        s.positions.push([a.cos(), a.sin(), 2.0]);
    }
    for k in 0..n as u32 {
        let (a0, a1, b0, b1) = (2 * k, 2 * k + 1, 2 * k + 2, 2 * k + 3);
        s.triangles.push([a0, b0, b1]);
        s.triangles.push([a0, b1, a1]);
        s.tri_face.extend([0, 0]);
    }
    let cyl = AnalyticSurface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 1.0 };
    let m = s.mesh_with(&[Some(cyl)], &field_method(0.2)).unwrap();
    let l = m.report.lattice.clone().unwrap();
    assert_eq!((l.faces, l.fallback_faces), (1, 0), "{l:?}");
    assert!(l.lattice_points > 0 && m.quads.len() > 2 * m.triangles.len(), "{l:?}");
    for p in &m.points {
        let r = (p[0] * p[0] + p[1] * p[1]).sqrt();
        assert!(r <= 1.0 + 1e-9, "node at r {r}");
    }
    // Most corners are near square: the rows follow the axis and the circumference.
    let angles = quad_angles(&m);
    let square = angles.iter().filter(|a| (*a - 90.0).abs() < 10.0).count();
    assert!(square * 10 >= angles.len() * 8, "{square} of {} corners within 10° of square", angles.len());
}

#[test]
fn a_face_the_chart_cannot_flatten_keeps_its_triangles_paired() {
    // A whole tube between two rims: no chart, so the size's triangles are paired instead.
    let mut s = Soup::default();
    s.cylinder(1.0, 2.0, 24, 0);
    let cyl = AnalyticSurface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 1.0 };
    let m = s.mesh_with(&[Some(cyl)], &field_method(0.2)).unwrap();
    let l = m.report.lattice.clone().unwrap();
    assert_eq!((l.faces, l.fallback_faces, l.lattice_points), (0, 1, 0), "{l:?}");
    assert!(!m.quads.is_empty());
    let uses = element_edge_uses(&m);
    assert!(uses.values().all(|u| *u <= 2));
    assert_eq!(uses.values().filter(|u| **u == 1).count(), m.curve_edges.len());
}

#[test]
fn the_field_method_keeps_a_node_faces_share_at_a_point() {
    // A plate, and a fin standing on its middle node by one corner: no curve joins them.
    let mut s = Soup::default();
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 2, 2, 0);
    let middle = [0.5, 0.5, 0.0];
    let base = s.positions.len() as u32;
    s.positions.extend([middle, [0.8, 0.5, 0.3], [0.2, 0.5, 0.3]]);
    s.triangles.push([base, base + 1, base + 2]);
    s.tri_face.push(1);
    let m = s.mesh_with(&[None, None], &field_method(0.125)).unwrap();
    let at: Vec<u32> = (0..m.points.len() as u32).filter(|&v| crate::vec3::dist(m.points[v as usize], middle) < 1e-9).collect();
    assert_eq!(at.len(), 1, "the plate and the fin came apart: {at:?}");
    let quads = m.quads.iter().map(|q| q.as_slice()).zip(&m.quad_face);
    let triangles = m.triangles.iter().map(|t| t.as_slice()).zip(&m.tri_face);
    let faces: std::collections::BTreeSet<u32> = quads.chain(triangles).filter(|(e, _)| e.contains(&at[0])).map(|(_, f)| *f).collect();
    assert_eq!(faces.into_iter().collect::<Vec<_>>(), [0, 1]);
    // The plate kept its own triangles, paired.
    let l = m.report.lattice.unwrap();
    assert!(l.fallback_faces >= 1 && !m.quads.is_empty(), "{l:?}");
}

#[test]
fn the_field_method_gives_the_same_mesh_on_any_run_and_thread_count() {
    let mut s = Soup::default();
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 3, 3, 0);
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], 5, 2, 1);
    let run = || s.mesh_with(&[None, None], &field_method(0.02)).unwrap();
    let one = fieldcraft_parallel::with_threads(1, run);
    assert!(one.points.len() > 4 * GRAIN, "too small to spread over threads");
    assert_eq!(one, fieldcraft_parallel::with_threads(1, run));
    assert_eq!(one, fieldcraft_parallel::with_threads(4, run));
}

#[test]
fn the_field_method_is_refused_where_it_does_not_apply() {
    let mut s = Soup::default();
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1, 1, 0);
    let tri3 = ShellOptions { kind: ShellKind::Tri3, ..field_method(0.1) };
    assert!(matches!(s.mesh_with(&[None], &tri3), Err(Error::Invalid(_))));
    let all_quad = ShellOptions { kind: ShellKind::Quad4, ..field_method(0.1) };
    assert!(matches!(s.mesh_with(&[None], &all_quad), Err(Error::Unsupported(_))));
    // The fast method's quad4 meshes are all quadrilaterals.
    let fast = ShellOptions { size: 0.1, kind: ShellKind::Quad4, ..ShellOptions::default() };
    let m = s.mesh_with(&[None], &fast).unwrap();
    assert!(m.triangles.is_empty() && m.report.lattice.is_none());
    // The GPU backend smooths the field method's fields only, and needs a registered device (the
    // mesh crate's tests register none): both refused before the remesh.
    let gpu = field::FieldBackend::Device;
    assert!(matches!(s.mesh_with(&[None], &ShellOptions { backend: gpu, ..fast }), Err(Error::Invalid(_))));
    let out = s.mesh_with(&[None], &ShellOptions { backend: gpu, ..field_method(0.1) });
    assert!(matches!(&out, Err(Error::Unsupported(m)) if m.contains("no field device")), "{out:?}");
    // On the CPU the report names no device.
    let m = s.mesh_with(&[None], &field_method(0.1)).unwrap();
    let l = m.report.lattice.unwrap();
    assert_eq!((l.device, l.device_levels), (None, 0));
}

#[test]
fn tri3_meshes_have_no_field_report() {
    let mut s = Soup::default();
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 3, 3, 0);
    let plain = s.mesh(&[None], 0.1).unwrap();
    assert!(plain.triangles.len() > 1 && plain.quads.is_empty());
    assert!(plain.report.lattice.is_none());
}

#[test]
fn the_field_method_stays_within_the_element_limit() {
    // One triangle smaller than the size, one element allowed: the mesh is that triangle (the
    // fields' three vertices are no elements).
    let one = Soup { positions: vec![[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], triangles: vec![[0, 1, 2]], tri_face: vec![0] };
    let m = one.mesh_with(&[None], &ShellOptions { max_elements: 1, ..field_method(10.0) }).unwrap();
    assert_eq!((m.quads.len(), m.triangles.len()), (0, 1), "{:?}", m.report);
    // A 40-sided disc of 38 triangles, every side a curve of its own, 38 elements allowed: a node
    // added inside would pass the limit, so there is none, and the triangles outside the disc that
    // its triangulation works with do not count.
    let n = 40u32;
    let mut disc = Soup::default();
    for k in 0..n {
        let a = std::f64::consts::TAU * f64::from(k) / f64::from(n);
        disc.positions.push([a.cos(), a.sin(), 0.0]);
    }
    disc.triangles.extend((1..n - 1).map(|k| [0, k, k + 1]));
    disc.tri_face = vec![0; disc.triangles.len()];
    let options = ShellOptions { max_elements: 38, passes: 0, corner_angle: 1.0, ..field_method(2.0) };
    let m = disc.mesh_with(&[None], &options).unwrap();
    assert_eq!(2 * m.quads.len() + m.triangles.len(), 38, "{:?}", m.report);
    assert_eq!(m.points.len(), 40);
}

#[test]
fn a_point_far_beyond_the_grid_s_index_range_is_looked_up() {
    // 2^27 / 2^-40 is past the largest index: the cubes saturate and the item is still found.
    let mut g = lattice::Grid::new(2f64.powi(-40));
    for x in [2f64.powi(27), -(2f64.powi(27))] {
        let p = [x, 0.0, x];
        assert!(g.insert_box(p, p, 7));
        assert!(g.near(p).any(|k| k == 7));
    }
}

#[test]
fn a_poor_corner_is_brought_to_the_best_place() {
    // The middle node towards a corner: at (0.7, 0.7) its patch is valid with a corner of about
    // 157°, at (0.9, 0.9) one corner is turned over. By symmetry the best place is the middle.
    for c in [0.7, 0.9] {
        let (p, r) = Grid2::new([c, c], 0.5).improved(4, 0.5);
        assert!(dist(p[4], [0.5, 0.5, 0.0]) < 1e-2, "from {c}: {:?}", p[4]);
        assert!(r.optimized > 0 && !r.stopped.quality, "{r:?}");
    }
    // A node on a curve slides along it only.
    let (p, _) = Grid2::new([0.5, 0.5], 0.9).improved(1, 1.0);
    assert!((p[1][0] - 0.5).abs() < 1e-2 && p[1][1] == 0.0 && p[1][2] == 0.0, "{:?}", p[1]);
    // A patch above the floor stays as it is.
    let g = Grid2::new([0.55, 0.5], 0.5);
    let (p, r) = g.improved(4, 0.5);
    assert_eq!((p, r.optimized), (g.points, 0));
}

#[test]
fn a_boundary_edge_many_sizes_long_is_registered_along_its_whole_length() {
    let mut g = lattice::Grid::new(1.0);
    let (a, b) = ([0.0; 3], [100.0, 100.0, 0.0]);
    let mut room = 200;
    assert!(g.insert_segment(a, b, 7, &mut room).unwrap());
    for i in 0..=100 {
        let x = f64::from(i);
        assert!(g.near([x, x, 0.0]).any(|k| k == 7), "{x}");
    }
    assert!(!g.near([50.0, 0.0, 0.0]).any(|k| k == 7));
    // 142 pieces of the room are gone: the same again does not fit.
    assert_eq!(room, 58);
    assert!(!g.insert_segment(a, b, 8, &mut room).unwrap());
}

#[test]
fn the_field_method_fills_a_face_whose_sides_are_many_sizes_long() {
    // No remeshing passes: the face starts as two triangles with sides 80 sizes long, which the
    // field method's curve division splits into segments of the size before the lattice
    // (`a_boundary_edge_many_sizes_long_is_registered_along_its_whole_length` covers a long
    // segment in the boundary index itself).
    let positions = vec![[0.0, 0.0, 0.0], [80.0, 0.0, 0.0], [80.0, 4.0, 0.0], [0.0, 4.0, 0.0]];
    let strip = Soup { positions, triangles: vec![[0, 1, 2], [0, 2, 3]], tri_face: vec![0, 0] };
    let m = strip.mesh_with(&[None], &ShellOptions { passes: 0, ..field_method(1.0) }).unwrap();
    let l = m.report.lattice.clone().unwrap();
    assert_eq!((l.faces, l.fallback_faces), (1, 0), "{l:?}");
    assert!(m.quads.len() + m.triangles.len() > 20, "{l:?}");
}

#[test]
fn a_cancelled_command_stops_the_pairing_and_the_checks() {
    let square = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
    let target = Tessellation::of_faces(square.clone(), vec![[0, 1, 2], [0, 2, 3]], vec![0, 0], vec![None]);
    let mut w = work(square, vec![[0, 1, 2], [0, 2, 3]], &target, 1.0);
    let edges = edge_list(&w.tris);
    let progress = fieldcraft_model::progress::Progress::new();
    progress.cancel();
    fieldcraft_model::progress::scoped(Some(progress), || {
        let cancelled = |r: Result<()>| assert!(matches!(r, Err(Error::Model(fieldcraft_model::Error::Cancelled))), "{r:?}");
        cancelled(w.pair_triangles(&edges, &edge_groups(&edges), |_| true).map(|_| ()));
        cancelled(w.check_facing());
        cancelled(w.measure([[0u32, 1, 2].as_slice()].into_iter()));
    });
}

#[test]
fn triangles_wound_alike_along_their_edge_are_not_paired() {
    let points = vec![[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 2.0, 0.0], [1.0, 0.875, 0.0]];
    let plate = vec![[-1.0, -1.0, 0.0], [3.0, -1.0, 0.0], [3.0, 3.0, 0.0], [-1.0, 3.0, 0.0]];
    let target = Tessellation::of_faces(plate, vec![[0, 1, 2], [0, 2, 3]], vec![0, 0], vec![None]);
    let pairs = |second: [u32; 3]| {
        let w = work(points.clone(), vec![[0, 1, 2], second], &target, 1.0);
        let edges = edge_list(&w.tris);
        w.pair_triangles(&edges, &edge_groups(&edges), |_| true).unwrap().0.into_iter().map(|(a, b, q, _)| (a, b, q)).collect::<Vec<_>>()
    };
    // The second runs 1 → 0 along the shared edge: a pair that keeps both windings.
    assert_eq!(pairs([1, 0, 3]), vec![(0, 1, [0, 3, 1, 2])]);
    // Both run 0 → 1: the same quadrilateral would turn the second over.
    assert!(pairs([0, 1, 3]).is_empty());
}

/// A lens whose upper arc, coarsened to one edge between its corners, has its midpoint nearer the
/// lower arc: every curve edge is tagged with the arc it came from.
#[test]
fn each_curve_edge_keeps_its_own_arc_between_two_corners() {
    let (h_up, h_down, n) = (0.5, 0.1, 16);
    let mut s = Soup::default();
    s.positions.push([-1.0, 0.0, 0.0]);
    for i in 1..n {
        let x = -1.0 + 2.0 * i as f64 / n as f64;
        s.positions.push([x, h_up * (1.0 - x * x), 0.0]);
    }
    s.positions.push([1.0, 0.0, 0.0]);
    let below = s.positions.len() as u32;
    s.positions.push([0.0, -h_down, 0.0]);
    for i in 0..n as u32 {
        s.triangles.push([below, i + 1, i]);
        s.tri_face.push(0);
    }
    let m = s.mesh(&[None], 4.0).unwrap();
    // Which arc each curve is: the upper one's points lie above the x axis.
    let upper = |c: u32| m.curves[c as usize].points.iter().map(|p| p[1]).fold(f64::NEG_INFINITY, f64::max) > 0.25;
    let mut between_corners = 0;
    for &(t, k, c) in &m.curve_edges {
        let tri = m.triangles[t as usize];
        let (a, b, x) = (tri[k as usize - 1], tri[k as usize % 3], tri[(k as usize + 1) % 3]);
        let (pa, pb, px) = (m.points[a as usize], m.points[b as usize], m.points[x as usize]);
        // The face lies below an edge of the upper arc and above one of the lower.
        let side = (pb[0] - pa[0]) * (px[1] - pa[1]) - (pb[1] - pa[1]) * (px[0] - pa[0]);
        let face_below = (side < 0.0) == (pb[0] > pa[0]);
        assert_eq!(upper(c), face_below, "edge {pa:?}–{pb:?} tagged with the {} arc", if upper(c) { "upper" } else { "lower" });
        if pa[0].abs() == 1.0 && pb[0].abs() == 1.0 {
            between_corners += 1;
        }
    }
    assert_eq!(between_corners, 1, "{:?}", m.curve_edges);
}

/// Closing 199 T-junctions that would pass the element cap is refused from inside the weld's
/// repair, naming the cap.
#[test]
fn closing_t_junctions_stops_at_the_element_cap() {
    let mut s = Soup::default();
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1, 1, 0);
    s.patch([1.0, 0.0, 0.0], [0.01, 0.0, 0.0], [0.0, 1.0, 0.0], 1, 200, 1);
    assert_eq!(s.triangles.len(), 402);
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &[],
        imprint_distance: 0.0,
    };
    match shell_mesh(&input, &ShellOptions { size: 1.0, max_elements: 500, ..Default::default() }) {
        Err(Error::Limit(m)) => assert!(m.contains("T-junctions") && m.contains("500"), "{m}"),
        other => panic!("{other:?}"),
    }
    // With room for them the junctions close and the faces mesh.
    assert!(shell_mesh(&input, &ShellOptions { size: 0.2, ..Default::default() }).is_ok());
}

impl Soup {
    /// A square plate of half side `half` about the origin with a round hole of radius `r`: `n`
    /// rays from the hole (a multiple of 8, so rays reach the corners) and `m` rings out to the
    /// sides, on `face`.
    fn plate_with_hole(&mut self, half: f64, r: f64, n: usize, m: usize, face: u32) {
        let base = self.positions.len() as u32;
        for k in 0..n {
            let a = std::f64::consts::TAU * k as f64 / n as f64;
            let (c, s) = (a.cos(), a.sin());
            let side = half / c.abs().max(s.abs());
            for j in 0..=m {
                let rho = r + (side - r) * j as f64 / m as f64;
                self.positions.push([rho * c, rho * s, 0.0]);
            }
        }
        let id = |k: usize, j: usize| base + ((k % n) * (m + 1) + j) as u32;
        for k in 0..n {
            for j in 0..m {
                self.triangles.push([id(k, j), id(k + 1, j + 1), id(k + 1, j)]);
                self.triangles.push([id(k, j), id(k, j + 1), id(k + 1, j + 1)]);
                self.tri_face.extend([face, face]);
            }
        }
    }
}

/// The triangles of `m` that share an edge with another triangle of the same face.
fn triangles_side_by_side(m: &ShellMesh) -> usize {
    let edges = edge_list(&m.triangles);
    let mut beside = std::collections::BTreeSet::new();
    for (_, _, r) in edge_groups(&edges) {
        if let Some(&[(_, _, t1), (_, _, t2)]) = edges.get(r)
            && m.tri_face[t1 as usize] == m.tri_face[t2 as usize]
        {
            beside.extend([t1, t2]);
        }
    }
    beside.len()
}

/// A hole whose circumference is 32 sizes (a multiple of 4: the rows round it can stay regular),
/// 15 sizes from the sides: every triangle left has one of the causes a step of the method can
/// leave (a singularity of the fields, a Steiner point or a merged lattice point), none has no
/// cause and none shares an edge with another (#1498). #1486 also wants them only in the rings
/// round the hole, which #1498 still tracks.
#[test]
fn a_plate_with_a_hole_has_triangles_only_where_a_step_of_the_method_leaves_them() {
    let r = 16.0 / std::f64::consts::PI;
    let mut s = Soup::default();
    s.plate_with_hole(20.0, r, 64, 8, 0);
    let m = s.mesh_with(&[None], &field_method(1.0)).unwrap();
    let l = m.report.lattice.clone().unwrap();
    assert_eq!((l.faces, l.fallback_faces), (1, 0), "{l:?}");
    let left = l.leftover;
    assert_eq!(left.singular + left.steiner + left.merged + left.adjacent + left.other, m.triangles.len(), "{l:?}");
    assert_eq!((left.adjacent, left.other), (0, 0), "{l:?}");
    // None side by side (#1498): the pairs the paths could not join are joined by moving a node.
    assert_eq!(triangles_side_by_side(&m), 0, "{} triangles: {l:?}", m.triangles.len());
    // #1486 wants none away from the hole's rings; some still are, each next to a singularity of
    // the fields (#1498), so no place is asserted.
    // Most of the plate is quadrilaterals, and the same on 1 and 4 threads.
    assert!(m.quads.len() > 20 * m.triangles.len(), "{} quads, {} triangles: {l:?}", m.quads.len(), m.triangles.len());
    let run = || s.mesh_with(&[None], &field_method(1.0)).unwrap();
    assert_eq!(fieldcraft_parallel::with_threads(1, run), fieldcraft_parallel::with_threads(4, run));
}

/// Two halves of a unit square are the best pair, and a triangle on either side has only them as
/// neighbours: greedy pairing takes the square and strands both. The path through it pairs them
/// (#1486). A 34° rhombus elsewhere is the worst quadrilateral, below the two new ones (sin 39°).
#[test]
fn triangles_greedy_pairing_strands_are_paired_along_a_path() {
    let (c, s) = (34f64.to_radians().cos(), 34f64.to_radians().sin());
    let points = vec![
        [-1.0, 0.2, 0.0],
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.8, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
        [10.0, 0.0, 0.0],
        [11.0, 0.0, 0.0],
        [11.0 + c, s, 0.0],
        [10.0 + c, s, 0.0],
    ];
    let tris = vec![[0, 1, 4], [1, 5, 4], [1, 2, 5], [3, 5, 2], [6, 7, 8], [6, 8, 9]];
    let target = Tessellation::of_faces(points.clone(), tris.clone(), vec![0; 6], vec![None]);
    let mut w = work(points, tris, &target, 1.0);
    let (pairing, done) = greedy_then_repaired(&mut w, [false, true, true, false, true, true]);
    assert_eq!((done.pairs, done.flips, done.stopped), (1, 0, false));
    let pairs: Vec<(u32, u32)> = pairing.pairs().iter().map(|&(a, b, _)| (a, b)).collect();
    assert_eq!(pairs, [(0, 1), (2, 3), (4, 5)]);
    assert_eq!(pairing.used(), [true; 6]);
    // Without the rhombus the square is the worst quadrilateral, so the path would lower it: kept
    // as it is.
    let points = vec![[-1.0, 0.2, 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.8, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]];
    let tris = vec![[0, 1, 4], [1, 5, 4], [1, 2, 5], [3, 5, 2]];
    let target = Tessellation::of_faces(points.clone(), tris.clone(), vec![0; 4], vec![None]);
    let mut w = work(points, tris, &target, 1.0);
    let (pairing, done) = greedy_then_repaired(&mut w, [false, true, true, false]);
    assert_eq!(done.pairs, 0);
    assert_eq!(pairing.used(), [false, true, true, false]);
}

/// A 2 × 2 grid of cells, each two triangles, whose middle node is pulled towards a corner: the
/// cell at that corner has a 157° corner there (quality sin 157° < 0.5), so greedy pairing
/// leaves its two triangles side by side, and no path of two quadrilaterals reaches round the
/// middle node. Moving the middle node joins them, and every quadrilateral passes the floor
/// (#1498). A middle node that may not move (a corner) leaves them.
#[test]
fn two_triangles_left_side_by_side_are_joined_by_moving_a_node() {
    let mut points: Vec<P> = (0..9).map(|i| [0.5 * f64::from(i % 3), 0.5 * f64::from(i / 3), 0.0]).collect();
    points[4] = [0.3, 0.3, 0.0];
    let tris = vec![[0, 1, 4], [0, 4, 3], [1, 2, 5], [1, 5, 4], [3, 4, 7], [3, 7, 6], [4, 5, 8], [4, 8, 7]];
    let square = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
    let target = Tessellation::of_faces(square, vec![[0, 1, 2], [0, 2, 3]], vec![0, 0], vec![None]);
    let greedy = [false, false, true, true, true, true, true, true];
    for (place, joined) in [(Place::Face(0), true), (Place::Corner, false)] {
        let mut w = work(points.clone(), tris.clone(), &target, 0.5);
        w.place[4] = place;
        let edges = edge_list(&w.tris);
        let groups = edge_groups(&edges);
        let (mut pairing, floor) = w.greedy_pairing(&edges, &groups, lattice::MIN_QUAD_QUALITY).unwrap();
        assert_eq!(pairing.used(), greedy);
        let (done, nbr) = w.repair_pairing(&mut pairing, &edges, &groups, floor).unwrap();
        assert_eq!(done.pairs, 0);
        // With no tries left the pair still to try is reported, and nothing moves.
        assert_eq!(w.pair_by_moving(&mut pairing, &nbr, lattice::MIN_QUAD_QUALITY, 0).unwrap(), (0, true));
        assert_eq!((pairing.used(), &w.points), (greedy.to_vec(), &points));
        // One is all it takes: using it up is no early stop.
        let (moved, stopped) = w.pair_by_moving(&mut pairing, &nbr, lattice::MIN_QUAD_QUALITY, 1).unwrap();
        assert!(!stopped);
        if !joined {
            assert_eq!((moved, pairing.used()), (0, greedy.to_vec()));
            assert_eq!(w.points, points);
            continue;
        }
        assert_eq!(moved, 1);
        assert_eq!(pairing.used(), [true; 8]);
        assert!(dist(w.points[4], [0.3, 0.3, 0.0]) > 0.05, "{:?}", w.points[4]);
        for (t1, _, quad) in pairing.pairs() {
            let n = w.quad_normal(quad, 0).unwrap();
            assert!(w.quad_valid(quad, n).unwrap() && w.quad_quality(quad, n) >= lattice::MIN_QUAD_QUALITY, "{t1}: {quad:?}");
        }
    }
}

/// A move that lifts a poor element round the node may not let another fall below the floor
/// (#1498): each element keeps the floor or where it was, not just the worst of them.
#[test]
fn a_move_to_pair_keeps_each_element_above_the_floor() {
    // A neighbour at 0.3 raised to 0.35 and one at 0.9 lowered to 0.4: the worst rose, but the
    // second fell below the floor.
    assert!(!repair::none_drops(&[0.3, 0.9], &[0.35, 0.4], 0.5));
    assert!(repair::none_drops(&[0.3, 0.9], &[0.35, 0.6], 0.5));
    // Below the floor already, an element may stay where it was but not drop further.
    assert!(repair::none_drops(&[0.3, 0.9], &[0.3, 0.9], 0.5));
    assert!(!repair::none_drops(&[0.3, 0.9], &[0.29, 0.9], 0.5));
    assert!(!repair::none_drops(&[0.3], &[0.3, 0.9], 0.5));
}

/// `w`'s greedy pairing, which uses the triangles `greedy` says, then repaired.
fn greedy_then_repaired<const N: usize>(w: &mut Work, greedy: [bool; N]) -> (repair::Pairing, repair::Repaired) {
    let edges = edge_list(&w.tris);
    let groups = edge_groups(&edges);
    let (mut pairing, floor) = w.greedy_pairing(&edges, &groups, lattice::MIN_QUAD_QUALITY).unwrap();
    assert_eq!(pairing.used(), greedy);
    let (done, _) = w.repair_pairing(&mut pairing, &edges, &groups, floor).unwrap();
    (pairing, done)
}

/// Second order (#1354): a cylinder's tri6 and quad8 meshes have the first-order mesh's corners
/// and one mid-side node per edge, shared by the elements along it, every one on the cylinder as
/// the geometry kernel gives it ([`KernelCylinder`]), the rims' included (the first-order rim
/// nodes lie on the facets' polylines).
#[test]
fn second_order_mid_side_nodes_lie_on_the_cylinder() {
    let mut s = Soup::default();
    s.cylinder(1.0, 2.0, 24, 0);
    let analytic = [Some(AnalyticSurface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 1.0 })];
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &analytic,
        imprint_distance: 1e-6,
    };
    let kernel = KernelCylinder { far: false, reach: 2.0 * (1.0 - (std::f64::consts::PI / 24.0).cos()) };
    for kind in [ShellKind::Tri3, ShellKind::Quad4] {
        let first = shell_mesh(&input, &ShellOptions { size: 0.3, kind, ..ShellOptions::default() }).unwrap();
        let options = ShellOptions { size: 0.3, kind, order: 2, project_midside: true, ..ShellOptions::default() };
        let m = shell_mesh_on(&input, &options, Some(&kernel)).unwrap();
        assert_eq!(m.report.exact_fallbacks, 0, "{kind:?}");
        assert_eq!((&m.triangles, &m.quads), (&first.triangles, &first.quads), "{kind:?}");
        assert_eq!(m.points[..first.points.len()], first.points[..], "{kind:?}");
        assert_eq!((m.tri_mids.len(), m.quad_mids.len()), (m.triangles.len(), m.quads.len()), "{kind:?}");
        assert!(first.tri_mids.is_empty() && first.quad_mids.is_empty());
        let mut edges: std::collections::BTreeMap<(u32, u32), u32> = std::collections::BTreeMap::new();
        let tris = m.triangles.iter().zip(&m.tri_mids).map(|(c, x)| (c.to_vec(), x.to_vec()));
        let quads = m.quads.iter().zip(&m.quad_mids).map(|(c, x)| (c.to_vec(), x.to_vec()));
        for (c, mids) in tris.chain(quads) {
            for k in 0..c.len() {
                let (a, b) = (c[k], c[(k + 1) % c.len()]);
                assert_eq!(*edges.entry((a.min(b), a.max(b))).or_insert(mids[k]), mids[k], "{kind:?}: edge {a}–{b}");
            }
        }
        assert_eq!(m.points.len(), first.points.len() + edges.len(), "{kind:?}");
        for &id in edges.values() {
            let p = m.points[id as usize];
            assert!((p[0].hypot(p[1]) - 1.0).abs() < 1e-9, "{kind:?}: a mid-side node at r {}", p[0].hypot(p[1]));
            assert!(p[2] > -1e-12 && p[2] < 2.0 + 1e-12, "{kind:?}: {p:?}");
        }
        // Gently curved (a curvature angle per element): nothing to straighten.
        assert_eq!(m.report.straightened, 0, "{kind:?}: {:?}", m.report.straightened_elements);
        // Not asked to project: the same nodes, each mid-side node on its chord.
        let straight = shell_mesh(&input, &ShellOptions { size: 0.3, kind, order: 2, ..ShellOptions::default() }).unwrap();
        assert_eq!((&straight.tri_mids, &straight.quad_mids), (&m.tri_mids, &m.quad_mids), "{kind:?}");
        for (&(a, b), &id) in &edges {
            assert_eq!(straight.points[id as usize], mid(straight.points[a as usize], straight.points[b as usize]), "{kind:?}");
        }
    }
}

#[test]
fn the_element_order_is_one_or_two_and_not_with_held_curves() {
    let mut s = Soup::default();
    s.patch([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 2, 2, 0);
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &[None],
        imprint_distance: 1e-6,
    };
    for order in [0, 3] {
        assert!(matches!(shell_mesh(&input, &ShellOptions { size: 0.25, order, ..ShellOptions::default() }), Err(Error::Invalid(_))), "{order}");
    }
    let held = vec![HeldCurve { nodes: vec![[0.0; 3], [0.5, 0.0, 0.0]], mids: Vec::new(), geometry: vec![[0.0; 3], [0.5, 0.0, 0.0]] }];
    assert!(matches!(shell_mesh(&input, &ShellOptions { size: 0.25, order: 2, held, ..ShellOptions::default() }), Err(Error::Unsupported(_))));
    // A flat patch: every mid-side node on its chord, none counted as straightened.
    let m = shell_mesh(&input, &ShellOptions { size: 0.25, order: 2, ..ShellOptions::default() }).unwrap();
    assert!(m.points.iter().all(|p| p[2] == 0.0) && m.report.straightened == 0);
    for (t, x) in m.triangles.iter().zip(&m.tri_mids) {
        for k in 0..3 {
            let (a, b) = (m.points[t[k] as usize], m.points[t[(k + 1) % 3] as usize]);
            assert!(dist(m.points[x[k] as usize], mid(a, b)) < 1e-12);
        }
    }
}

/// The cylinder of radius 1 about Z from z = 0 to 2 as a geometry kernel answers for it
/// ([`ExactGeometry`]): a face's point onto the cylinder, a curve's onto the rim circle at its
/// height. With `far`, every answer is the point opposite (a search that reached the far side).
struct KernelCylinder {
    far: bool,
    reach: f64,
}

impl KernelCylinder {
    fn answer(&self, p: P, z: f64) -> Option<P> {
        let r = p[0].hypot(p[1]);
        let (x, y) = (p[0] / r, p[1] / r);
        (r > 0.0).then_some(if self.far { [-x, -y, z] } else { [x, y, z] })
    }
}

impl ExactGeometry for KernelCylinder {
    fn face_points(&self, _face: u32, points: &[P]) -> Vec<Option<P>> {
        points.iter().map(|&p| self.answer(p, p[2])).collect()
    }
    fn curve_point(&self, _curve: &Curve, p: P) -> Option<P> {
        self.answer(p, p[2].round())
    }
    fn reach(&self) -> f64 {
        self.reach
    }
}

/// With exact geometry (#1354), every mid-side node goes onto it, the rims' onto their circles
/// and the wall's onto the cylinder, where no face has a closed-form surface: without it they
/// stay on the tessellation, whose chords lie inside the circle. An answer further from the
/// tessellation than the reach is not kept, and each such node is counted.
#[test]
fn second_order_nodes_go_onto_the_exact_geometry() {
    let mut s = Soup::default();
    s.cylinder(1.0, 2.0, 24, 0);
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &[None],
        imprint_distance: 1e-6,
    };
    let sagitta = 1.0 - (std::f64::consts::PI / 24.0).cos();
    let options = ShellOptions { size: 0.3, order: 2, project_midside: true, ..ShellOptions::default() };
    let mids = |m: &ShellMesh| -> Vec<P> { m.quad_mids.iter().flatten().chain(m.tri_mids.iter().flatten()).map(|&v| m.points[v as usize]).collect() };
    let nodes = |m: &ShellMesh| m.quad_mids.iter().flatten().chain(m.tri_mids.iter().flatten()).collect::<std::collections::BTreeSet<_>>().len();
    let rims = |m: &ShellMesh| -> Vec<f64> { mids(m).into_iter().filter(|p| p[2] == 0.0 || p[2] == 2.0).map(|p| p[0].hypot(p[1])).collect() };
    let plain = shell_mesh(&input, &options).unwrap();
    assert!(rims(&plain).len() >= 20 && rims(&plain).iter().any(|r| *r < 1.0 - 1e-6), "{:?}", rims(&plain));
    assert_eq!(plain.report.exact_fallbacks, 0);
    let kernel = KernelCylinder { far: false, reach: 2.0 * sagitta };
    let exact = shell_mesh_on(&input, &options, Some(&kernel)).unwrap();
    assert_eq!((exact.report.exact_fallbacks, exact.report.straightened), (0, 0));
    assert_eq!(rims(&exact).len(), rims(&plain).len());
    assert!(mids(&exact).iter().all(|p| (p[0].hypot(p[1]) - 1.0).abs() < 1e-12), "{:?}", rims(&exact));
    // Answers past the reach are not kept: every node as without the kernel, each counted.
    let far = shell_mesh_on(&input, &options, Some(&KernelCylinder { far: true, ..kernel })).unwrap();
    assert_eq!(far.points, plain.points);
    assert_eq!(far.report.exact_fallbacks, nodes(&far));
    // No reach to keep any answer: the same.
    let none = shell_mesh_on(&input, &options, Some(&KernelCylinder { far: false, reach: 0.0 })).unwrap();
    assert_eq!((&none.points, none.report.exact_fallbacks), (&plain.points, nodes(&none)));
    // Quad-dominant: the triangles' curve edges are kept with the quadrilaterals', numbered after
    // them, so every rim node of either goes onto the circle.
    let mixed = shell_mesh_on(&input, &ShellOptions { kind: ShellKind::QuadDominant, ..options.clone() }, Some(&kernel)).unwrap();
    assert!(!mixed.quads.is_empty());
    let elements: Vec<Vec<u32>> = mixed.quads.iter().map(|q| q.to_vec()).chain(mixed.triangles.iter().map(|t| t.to_vec())).collect();
    for &(e, k, c) in &mixed.curve_edges {
        let el = &elements[e as usize];
        let (a, b) = (el[usize::from(k) - 1], el[usize::from(k) % el.len()]);
        // On the curve's polyline: a remeshed node lies on its segments, between its points.
        let on = |v: u32| {
            let p = mixed.points[v as usize];
            dist(Segments::new(&mixed.curves[c as usize]).nearest(&mixed.curves[c as usize], p), p) < 1e-9
        };
        assert!(on(a) && on(b), "element {e} edge {k} is not on curve {c}");
    }
    assert!(!rims(&mixed).is_empty() && rims(&mixed).iter().all(|r| (r - 1.0).abs() < 1e-12), "{:?}", rims(&mixed));
}

/// Corner nodes on the exact edges (#1526): with `project_corners`, every node of the open
/// cylinder's rims (closed curves with no corner, so every node is inside one) goes onto the
/// circle the kernel gives ([`KernelCylinder`]), with either kind and at either order, and the
/// mesh is otherwise the one without it; second order, the mid-side nodes follow. Without exact
/// geometry nothing moves.
#[test]
fn corner_nodes_go_onto_the_exact_edges() {
    let mut s = Soup::default();
    s.cylinder(1.0, 2.0, 24, 0);
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &[None],
        imprint_distance: 1e-6,
    };
    let sagitta = 1.0 - (std::f64::consts::PI / 24.0).cos();
    let kernel = KernelCylinder { far: false, reach: 2.0 * sagitta };
    let on_rim = |p: &P| p[2].abs() < 1e-12 || (p[2] - 2.0).abs() < 1e-12;
    for kind in [ShellKind::Tri3, ShellKind::Quad4] {
        let options = ShellOptions { size: 0.3, kind, project_corners: true, ..ShellOptions::default() };
        let plain = shell_mesh(&input, &ShellOptions { project_corners: false, ..options.clone() }).unwrap();
        // No exact geometry: nothing to put the nodes on.
        let alone = shell_mesh(&input, &options).unwrap();
        assert_eq!((&alone.points, alone.report.corners_projected), (&plain.points, 0), "{kind:?}");
        let m = shell_mesh_on(&input, &options, Some(&kernel)).unwrap();
        let rim: Vec<usize> = (0..plain.points.len()).filter(|&v| on_rim(&plain.points[v])).collect();
        assert!(rim.len() >= 30, "{kind:?}: {} rim nodes", rim.len());
        // A node the kernel answers with its own point is not counted as moved.
        let moved = rim.iter().filter(|&&v| m.points[v] != plain.points[v]).count();
        assert!(moved >= 24, "{kind:?}: {moved} of {} rim nodes moved", rim.len());
        assert_eq!((m.report.corners_projected, m.report.corner_fallbacks, m.report.corners_kept), (moved, 0, 0), "{kind:?}");
        assert_eq!((&m.triangles, &m.quads), (&plain.triangles, &plain.quads), "{kind:?}");
        // The report's angles are the moved mesh's.
        let angles = corner_angles(&m.points, m.quads.iter().map(|q| &q[..]).chain(m.triangles.iter().map(|t| &t[..])));
        assert_eq!((m.report.min_angle, m.report.max_angle, m.report.poor), angles, "{kind:?}");
        for (v, (p, q)) in m.points.iter().zip(&plain.points).enumerate() {
            if rim.contains(&v) {
                assert!((p[0].hypot(p[1]) - 1.0).abs() < 1e-12 && dist(*p, *q) <= 2.0 * sagitta, "{kind:?}: node {v} at {p:?}");
            } else {
                assert_eq!(p, q, "{kind:?}: node {v} off the rims moved");
            }
        }
        // Second order: the corners as at first order, every rim mid-side node on the circle too.
        let second = ShellOptions { order: 2, project_midside: true, ..options.clone() };
        let m2 = shell_mesh_on(&input, &second, Some(&kernel)).unwrap();
        assert_eq!(m2.points[..m.points.len()], m.points[..], "{kind:?}");
        assert_eq!((m2.report.exact_fallbacks, m2.report.straightened), (0, 0), "{kind:?}");
        assert!(m2.points.iter().filter(|p| on_rim(p)).all(|p| (p[0].hypot(p[1]) - 1.0).abs() < 1e-12), "{kind:?}");
    }
}

/// A kernel answer past the reach is not kept, and one that would fold an element is not made
/// (#1526): the kernel answering the far side of the cylinder, the nodes stay where they were,
/// each counted as a fallback, or with a reach that takes the far side, as kept off the edge.
/// Held curves are refused.
#[test]
fn corner_nodes_stay_where_the_exact_edge_is_far_or_folds() {
    let mut s = Soup::default();
    // Tall, so that a reach across it takes in no other rim.
    s.cylinder(1.0, 5.0, 24, 0);
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &[None],
        imprint_distance: 1e-6,
    };
    let sagitta = 1.0 - (std::f64::consts::PI / 24.0).cos();
    let options = ShellOptions { size: 0.3, project_corners: true, ..ShellOptions::default() };
    let plain = shell_mesh(&input, &ShellOptions { project_corners: false, ..options.clone() }).unwrap();
    let near = shell_mesh_on(&input, &options, Some(&KernelCylinder { far: false, reach: 2.0 * sagitta })).unwrap();
    let rim = plain.points.iter().filter(|p| p[2].abs() < 1e-12 || (p[2] - 5.0).abs() < 1e-12).count();
    assert!(near.report.corners_projected > 0 && near.report.corners_projected <= rim);
    let far = shell_mesh_on(&input, &options, Some(&KernelCylinder { far: true, reach: 2.0 * sagitta })).unwrap();
    assert_eq!(far.points, plain.points);
    assert_eq!((far.report.corners_projected, far.report.corner_fallbacks, far.report.corners_kept), (0, rim, 0));
    let folding = shell_mesh_on(&input, &options, Some(&KernelCylinder { far: true, reach: 3.0 })).unwrap();
    assert_eq!(folding.points, plain.points);
    assert_eq!((folding.report.corners_projected, folding.report.corner_fallbacks, folding.report.corners_kept), (0, 0, rim));
    let held = vec![HeldCurve { nodes: vec![[1.0, 0.0, 0.0], [1.0, 0.0, 2.0]], mids: Vec::new(), geometry: vec![[1.0, 0.0, 0.0], [1.0, 0.0, 2.0]] }];
    assert!(matches!(shell_mesh(&input, &ShellOptions { held, ..options }), Err(Error::Unsupported(_))));
}

/// Two rims within the reach of each other: which one owns the kernel's answer is not known, so
/// the nodes stay on the tessellation, each counted, though every answer is nearest its own rim.
#[test]
fn corner_nodes_stay_where_a_neighbouring_edge_may_own_the_answer() {
    let mut s = Soup::default();
    s.cylinder(1.0, 1.0, 24, 0);
    let input = ShellInput {
        positions: &s.positions,
        triangles: &s.triangles,
        tri_face: &s.tri_face,
        weld_distance: 1e-9,
        analytic: &[None],
        imprint_distance: 1e-6,
    };
    let options = ShellOptions { size: 0.3, project_corners: true, ..ShellOptions::default() };
    let plain = shell_mesh(&input, &ShellOptions { project_corners: false, ..options.clone() }).unwrap();
    let rim = plain.points.iter().filter(|p| p[2].abs() < 1e-12 || (p[2] - 1.0).abs() < 1e-12).count();
    let near = shell_mesh_on(&input, &options, Some(&KernelCylinder { far: false, reach: 0.9 })).unwrap();
    assert!(near.report.corners_projected > 0 && near.report.corner_fallbacks == 0);
    let both = shell_mesh_on(&input, &options, Some(&KernelCylinder { far: false, reach: 1.1 })).unwrap();
    assert_eq!(both.points, plain.points);
    assert_eq!((both.report.corners_projected, both.report.corner_fallbacks, both.report.corners_kept), (0, rim, 0));
}

/// A kernel lifting every point it is asked for by 1 mm, or answering with the point itself.
struct Lift {
    by: f64,
}

impl ExactGeometry for Lift {
    fn face_points(&self, _face: u32, points: &[P]) -> Vec<Option<P>> {
        points.iter().map(|&p| Some(add(p, [0.0, 0.0, self.by]))).collect()
    }
    fn curve_point(&self, _curve: &Curve, p: P) -> Option<P> {
        Some(add(p, [0.0, 0.0, self.by]))
    }
    fn reach(&self) -> f64 {
        0.01
    }
}

/// A triangle of three elements round a middle node, its outline one open curve from corner `a`
/// round and back to `a` (a loop's tip, two of its element edges at one node).
fn loop_with_a_tip() -> ShellMesh {
    let (a, b, c, d) = ([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.3, 0.3, 0.0]);
    ShellMesh {
        points: vec![a, b, c, d],
        triangles: vec![[0, 1, 3], [1, 2, 3], [2, 0, 3]],
        tri_face: vec![0, 0, 0],
        quads: Vec::new(),
        quad_face: Vec::new(),
        curves: vec![Curve { faces: vec![0], points: vec![a, b, c, a], closed: false }],
        curve_edges: vec![(0, 1, 0), (1, 1, 0), (2, 1, 0)],
        tri_mids: Vec::new(),
        quad_mids: Vec::new(),
        report: ShellReport::default(),
    }
}

/// An open curve's end stays where it is, also where the curve comes back to it (#1526): of the
/// loop's three corners, the two inside it move and its tip does not. A kernel answering each
/// node with its own point moves none, and counts none as moved.
#[test]
fn a_loop_s_tip_stays_and_an_unmoved_node_is_not_counted() {
    let mut m = loop_with_a_tip();
    corners::project_corners(&mut m, &Lift { by: 1e-3 }, 1.0, false).unwrap();
    assert_eq!(m.points[0], [0.0, 0.0, 0.0]);
    assert_eq!((m.points[1][2], m.points[2][2], m.points[3][2]), (1e-3, 1e-3, 0.0));
    assert_eq!((m.report.corners_projected, m.report.corner_fallbacks, m.report.corners_kept), (2, 0, 0));
    assert_eq!((m.report.min_angle, m.report.max_angle, m.report.poor), corner_angles(&m.points, m.triangles.iter().map(|t| &t[..])));
    let mut still = loop_with_a_tip();
    corners::project_corners(&mut still, &Lift { by: 0.0 }, 1.0, false).unwrap();
    assert_eq!(still.points, loop_with_a_tip().points);
    assert_eq!((still.report.corners_projected, still.report.corner_fallbacks, still.report.corners_kept), (0, 0, 0));
}

/// Three nodes along a straight slanted edge away from the origin have an area by the rounding of their coordinates
/// alone (nodes a field mesh of size 1 put on one line): no step leaves a triangle on them.
#[test]
fn no_step_leaves_a_triangle_flat_to_the_rounding_of_its_nodes() {
    let line = [
        [7.009249915800807, 23.480257589582987, 11.480257589582987],
        [7.31416177485184, 23.02469558589265, 11.024695585892655],
        [7.517061204076129, 22.721548076928197, 10.7215480769282],
    ];
    let n = normal(line[0], line[1], line[2]);
    assert!(norm(n) > 0.0, "rounding gives it a normal");
    let u = sub(line[1], line[0]);
    // The third node off the line, on the side its rounded normal says.
    let out = cross(scale(n, 1.0 / norm(n)), scale(u, 0.5 / norm(u)));
    let off = add(line[2], out);
    let target = Tessellation::of_faces(vec![line[0], line[1], off], vec![[0, 1, 2]], vec![0], vec![None]);
    let w = work(vec![line[0], line[1], off], vec![[0, 1, 2]], &target, 1.0);
    assert!(w.keeps_triangles(2, add(line[2], scale(out, 0.1)), &[0], &[]), "a thin triangle has an area");
    assert!(!w.keeps_triangles(2, line[2], &[0], &[]), "a flat one has none");
}

/// The field method's lattice has one spacing: a control that refines the surface is refused, and
/// one that does not reach it changes nothing.
#[test]
fn the_field_method_refuses_a_refining_control() {
    let positions = [[0.0, 0.0, 0.0], [40.0, 0.0, 0.0], [40.0, 40.0, 0.0], [0.0, 40.0, 0.0]];
    let input = ShellInput {
        positions: &positions,
        triangles: &[[0, 1, 2], [0, 2, 3]],
        tri_face: &[0, 0],
        weld_distance: 1e-9,
        analytic: &[None],
        imprint_distance: 1e-6,
    };
    let options = |center: P| ShellOptions {
        size: 10.0,
        kind: ShellKind::QuadDominant,
        method: QuadMethod::Field,
        locals: vec![LocalSize { region: Region::Sphere { center, radius: 1.0 }, size: 2.0, growth: None }],
        ..ShellOptions::default()
    };
    let e = shell_mesh(&input, &options([20.0, 20.0, 0.0])).unwrap_err().to_string();
    assert!(e.contains("size controls") && e.contains("field method"), "{e}");
    assert!(shell_mesh(&input, &options([500.0, 20.0, 0.0])).is_ok());
}

/// A control refines a face where it reaches inside it, not only at its vertices: a small sphere
/// in the middle of a large two-triangle face, a box beside a triangle's middle (#1593). Coarse
/// and far controls refine nothing.
#[test]
fn a_control_inside_a_face_refines_it() {
    let points = vec![[0.0, 0.0, 0.0], [40.0, 0.0, 0.0], [40.0, 40.0, 0.0], [0.0, 40.0, 0.0]];
    let tris = vec![[0, 1, 2], [0, 2, 3]];
    let face = vec![0, 0];
    let surface = (points.as_slice(), tris.as_slice(), face.as_slice());
    let local = |region: Region, size: f64| LocalSize { region, size, growth: None };
    let sphere = |size: f64| local(Region::Sphere { center: [20.0, 20.0, 0.0], radius: 1.0 }, size);
    // Quad4 at size 4: remesh 8, lengths twice the elements'.
    let refined = |locals: &[LocalSize]| refined_faces(8.0, 2.0, 0.3, surface, locals);
    assert!(refined(&[sphere(0.5)]).contains(&0));
    let boxed = local(Region::Box { lo: [19.0, 19.0, 1.0], hi: [21.0, 21.0, 2.0] }, 0.5);
    assert!(refined(&[boxed]).contains(&0));
    let patch = local(Region::Triangles(vec![[[19.0, 19.0, 0.5], [21.0, 19.0, 0.5], [20.0, 21.0, 0.5]]]), 0.5);
    assert!(refined(&[patch]).contains(&0));
    // A control triangle through the face, every vertex of each far from the other.
    let crossing = local(Region::Triangles(vec![[[20.0, -100.0, -100.0], [20.0, -100.0, 100.0], [20.0, 140.0, 0.0]]]), 0.5);
    assert!(refined(&[crossing]).contains(&0));
    // As coarse as the remesh: nothing, whatever the distance.
    assert!(refined(&[sphere(4.0)]).is_empty());
    // Too far to ask for less: 1 + 0.6 d ≥ 8 beyond d = 11.7.
    let far = local(Region::Sphere { center: [20.0, 20.0, 13.0], radius: 1.0 }, 0.5);
    assert!(refined(std::slice::from_ref(&far)).is_empty());
    // A slower rate of its own carries it there: 1 + 0.2 d < 8 up to d = 35; a faster one carries it less far.
    assert!(refined(&[LocalSize { growth: Some(0.1), ..far }]).contains(&0));
    let near = local(Region::Sphere { center: [20.0, 20.0, 5.0], radius: 1.0 }, 0.5);
    assert!(refined(std::slice::from_ref(&near)).contains(&0));
    assert!(refined(&[LocalSize { growth: Some(2.0), ..near }]).is_empty());
}

/// A control much smaller than the background grid's cell keeps its size in the target length:
/// on a model about 1732 long the grid's cell is about 13.5, and between its nodes the grid
/// alone asks for several times the control's size (#1593).
#[test]
fn a_small_control_keeps_its_size_on_a_large_model() {
    let square = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
    let target = Tessellation::of_faces(square, vec![[0, 1, 2], [0, 2, 3]], vec![0, 0], vec![None]);
    let c = [507.4; 3];
    let locals = vec![LocalSize { region: Region::Sphere { center: c, radius: 0.1 }, size: 0.5, growth: None }];
    let mut w = work(vec![sub(c, [0.01, 0.0, 0.0]), add(c, [0.01, 0.0, 0.0])], Vec::new(), &target, 40.0);
    w.lengths = GradedSize::new(40.0, &[], &locals, [0.0; 3], [1000.0; 3], 0.3);
    assert!(w.lengths.size(c) > 2.0, "the grid alone: {}", w.lengths.size(c));
    w.exact = exact_field(40.0, 1.0, 0.3, &locals).unwrap();
    assert!((w.edge_length(0, 1) - 0.5).abs() < 1e-9, "{}", w.edge_length(0, 1));
    // No control finer than the remesh: no exact field.
    assert!(exact_field(40.0, 1.0, 0.3, &[LocalSize { size: 50.0, ..locals[0].clone() }]).unwrap().is_none());
}

/// A surface control of more triangles than are evaluated everywhere (a body control's
/// surface) keeps its size on it and grows at the rate near it, though the grid's nodes lie
/// half a cell off it (#1593).
#[test]
fn a_large_surface_control_keeps_its_size_on_a_large_model() {
    let square = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
    let target = Tessellation::of_faces(square, vec![[0, 1, 2], [0, 2, 3]], vec![0, 0], vec![None]);
    // 640 triangles on z = 507.4, half way between two layers of the grid's nodes.
    let z = 507.4;
    let mut tris = Vec::new();
    for i in 0..20 {
        for j in 0..16 {
            let (x, y) = (500.0 + f64::from(i), 500.0 + f64::from(j));
            tris.push([[x, y, z], [x + 1.0, y, z], [x + 1.0, y + 1.0, z]]);
            tris.push([[x, y, z], [x + 1.0, y + 1.0, z], [x, y + 1.0, z]]);
        }
    }
    assert!(tris.len() > EXACT_TRIANGLES);
    let locals = vec![LocalSize { region: Region::Triangles(tris), size: 0.5, growth: None }];
    let on = [510.3, 508.6, z];
    let off = [510.3, 508.6, z + 3.0];
    let mut w = work(
        vec![sub(on, [0.01, 0.0, 0.0]), add(on, [0.01, 0.0, 0.0]), sub(off, [0.01, 0.0, 0.0]), add(off, [0.01, 0.0, 0.0])],
        Vec::new(),
        &target,
        40.0,
    );
    w.lengths = GradedSize::new(40.0, &[], &locals, [0.0; 3], [1000.0; 3], 0.3);
    assert!(w.lengths.size(on) > 2.0, "the grid alone: {}", w.lengths.size(on));
    w.exact = exact_field(40.0, 1.0, 0.3, &locals).unwrap();
    assert!((w.edge_length(0, 1) - 0.5).abs() < 1e-9, "{}", w.edge_length(0, 1));
    // Three off it: 0.5 + 0.3 × 3.
    assert!((w.edge_length(2, 3) - 1.4).abs() < 1e-9, "{}", w.edge_length(2, 3));
}

/// A control on the plane x = y through a large model, as few long triangles (each across much of
/// the model) or many small ones: its size on the plane, and its growth from it as far as it
/// refines, well past the background grid's cell (#1593).
#[test]
fn a_large_surface_control_grows_at_its_rate_as_far_as_it_reaches() {
    // `n` × `m` rectangles over 0 ≤ x, z ≤ 1000.
    let plane = |n: u32, m: u32| {
        let at = |i: u32, j: u32| [1000.0 * f64::from(i) / f64::from(n), 1000.0 * f64::from(i) / f64::from(n), 1000.0 * f64::from(j) / f64::from(m)];
        let quads = (0..n).flat_map(move |i| (0..m).map(move |j| (i, j)));
        quads.flat_map(|(i, j)| [[at(i, j), at(i + 1, j), at(i + 1, j + 1)], [at(i, j), at(i + 1, j + 1), at(i, j + 1)]]).collect::<Vec<_>>()
    };
    for tris in [plane(20, 16), plane(1, 2500)] {
        assert!(tris.len() > EXACT_TRIANGLES);
        let locals = [LocalSize { region: Region::Triangles(tris), size: 0.5, growth: None }];
        let field = exact_field(40.0, 1.0, 0.3, &locals).unwrap().unwrap();
        for off in [0.0, 3.0, 30.0, 130.0] {
            let d = off / std::f64::consts::SQRT_2;
            let h = field.size([507.4 + d, 507.4 - d, 500.3]);
            assert!((h - (0.5 + 0.3 * off)).abs() < 1e-9, "{off} off: {h}");
        }
        // It asks for 40 at 131.67: nothing beyond.
        assert_eq!(field.size([507.4 + 100.0, 507.4 - 100.0, 500.3]), f64::INFINITY);
    }
}

/// A size that is no length is refused on a surface of any number of triangles.
#[test]
fn a_surface_control_with_a_bad_size_is_refused() {
    let tri = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    for count in [1, EXACT_TRIANGLES + 1] {
        for size in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let locals = [LocalSize { region: Region::Triangles(vec![tri; count]), size, growth: None }];
            assert!(exact_field(40.0, 1.0, 0.3, &locals).is_err(), "{size} on {count} triangles");
        }
    }
}

/// Long thin triangles in one plane whose edges cross at the smallest angles are zero apart
/// however long they are, and lifted off each other as far apart as the lift (#1593).
#[test]
fn nearly_parallel_edges_that_cross_are_found() {
    for l in [1e4, 1e8] {
        let t = [[-l, -1.0, 0.0], [l, 1.0, 0.0], [l, 0.9, 0.0]];
        let u = [[-l, 1.0, 0.0], [l, -1.0, 0.0], [l, -0.9, 0.0]];
        assert_eq!(triangle_distance(&t, &u), 0.0, "{l}");
        assert_eq!(triangle_distance(&u, &t), 0.0, "{l}");
    }
    // The lifted pair at a length whose cross products are exact.
    let l = f64::from(1 << 26);
    let d = segment_distance([-l, -1.0, 0.0], [l, 1.0, 0.0], [-l, 1.0, 0.25], [l, -1.0, 0.25]);
    assert!((d - 0.25).abs() < 1e-12, "{d}");
    // Coplanar but apart, and on one line, are no crossing.
    assert!(!exact::coplanar_crossing([[0.0; 3], [1.0, 0.0, 0.0]], [[0.0, 1.0, 0.0], [1.0, 1.0, 0.0]]));
    assert!(!exact::coplanar_crossing([[0.0; 3], [1.0, 0.0, 0.0]], [[2.0, 0.0, 0.0], [3.0, 0.0, 0.0]]));
}

/// The distances that decide which faces a control refines are exact: a box's edge beside a
/// triangle's edge, a triangle through a box with every vertex outside, two triangles whose
/// edges pass over each other (#1593).
#[test]
fn control_distances_see_edges_and_crossings() {
    let boxed = Region::Box { lo: [0.0; 3], hi: [1.0; 3] };
    // An edge across the box's vertical edge at (1, 1), 0.01 off it, the triangle beyond.
    let off = 0.01 / std::f64::consts::SQRT_2;
    let beside = [[6.0 + off, -4.0 + off, 0.5], [-4.0 + off, 6.0 + off, 0.5], [10.0, 10.0, 0.5]];
    let d = region_to_triangle(&boxed, &beside, 1.0);
    assert!((d - 0.01).abs() < 1e-9, "{d}");
    let through = [[-5.0, -5.0, 0.5], [10.0, -5.0, 0.5], [-5.0, 10.0, 0.5]];
    assert_eq!(region_to_triangle(&boxed, &through, 1.0), 0.0);
    // Parallel planes 0.1 apart; the vertices are 16 or more from the other triangle.
    let face = [[-100.0, 0.0, 0.0], [100.0, 0.0, 0.0], [50.0, 1.0, 0.0]];
    let control = Region::Triangles(vec![[[0.0, -100.0, 0.1], [0.0, 100.0, 0.1], [50.0, -50.0, 0.1]]]);
    let d = region_to_triangle(&control, &face, 1.0);
    assert!((d - 0.1).abs() < 1e-9, "{d}");
    assert!((segment_distance([0.0; 3], [2.0, 0.0, 0.0], [1.0, -1.0, 1.0], [1.0, 1.0, 1.0]) - 1.0).abs() < 1e-12);
}

/// A small control at a corner of a large triangle refines it, though every edge's midpoint is
/// far from it: the exact controls are read at the edges' ends too (#1593).
#[test]
fn a_control_at_a_corner_refines_the_edges_from_it() {
    let h = 40.0 * 3f64.sqrt() / 2.0;
    let positions = vec![[0.0, 0.0, 0.0], [40.0, 0.0, 0.0], [20.0, h, 0.0]];
    let input =
        ShellInput { positions: &positions, triangles: &[[0, 1, 2]], tri_face: &[0], weld_distance: 1e-9, analytic: &[None], imprint_distance: 0.0 };
    let locals = vec![LocalSize { region: Region::Sphere { center: [0.0; 3], radius: 0.1 }, size: 0.5, growth: None }];
    let m = shell_mesh(&input, &ShellOptions { size: 40.0, growth: 2.0, locals, ..ShellOptions::default() }).unwrap();
    let nearest = m.points.iter().map(|&p| dist(p, [0.0; 3])).filter(|&d| d > 1e-9).fold(f64::INFINITY, f64::min);
    assert!(m.triangles.len() > 1 && nearest < 2.0, "{} triangles, the nearest node {nearest} from the corner", m.triangles.len());
}

/// Triangles with no area in a large surface control do not hide the others from a query
/// (#1593): a repeated corner's closest point is that of the edge it is.
#[test]
fn triangles_without_area_do_not_disable_a_surface_control() {
    let flat = [[0.0; 3], [0.0; 3], [1.0, 1.0, 0.0]];
    let whole = [[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]];
    let tris: Vec<[P; 3]> = std::iter::repeat_n(flat, 16).chain(std::iter::repeat_n(whole, 497)).collect();
    assert!(tris.len() > EXACT_TRIANGLES);
    let field = exact_field(40.0, 1.0, 0.3, &[LocalSize { region: Region::Triangles(tris), size: 0.5, growth: None }]).unwrap().unwrap();
    let h = field.size([0.5, 0.25, 0.01]);
    assert!((h - 0.503).abs() < 1e-9, "{h}");
    assert!(dist(closest_on_any_triangle([1.0, 0.0, 0.0], &flat), [0.5, 0.5, 0.0]) < 1e-12);
}

/// A control with a growth rate of its own (#1595) grows at it, in the remesh's lengths, small region or large
/// surface, and the bound the search for hidden controls takes is the fastest rate there is.
#[test]
fn a_control_grows_at_its_own_rate() {
    let ball = |growth| LocalSize { region: Region::Sphere { center: [0.0; 3], radius: 1.0 }, size: 0.5, growth };
    let sheet = |growth| {
        let tri = [[-50.0, -50.0, 0.0], [50.0, -50.0, 0.0], [0.0, 80.0, 0.0]];
        LocalSize { region: Region::Triangles(vec![tri; EXACT_TRIANGLES + 1]), size: 0.5, growth }
    };
    // Ten from each region, at twice the elements' lengths: 1 + 2 g · 10.
    for (local, at) in [(ball(Some(0.1)), [0.0, 0.0, 11.0]), (sheet(Some(0.1)), [0.0, 0.0, 10.0])] {
        let field = exact_field(40.0, 2.0, 0.3, std::slice::from_ref(&local)).unwrap().unwrap();
        assert!((field.size(at) - 3.0).abs() < 1e-9, "{}", field.size(at));
        let shared = exact_field(40.0, 2.0, 0.3, &[LocalSize { growth: None, ..local }]).unwrap().unwrap();
        assert!((shared.size(at) - 7.0).abs() < 1e-9, "{}", shared.size(at));
        assert_eq!(shared.growth, 0.6);
    }
    for local in [ball(Some(1.0)), sheet(Some(1.0))] {
        assert_eq!(exact_field(40.0, 2.0, 0.3, &[ball(Some(0.1)), local]).unwrap().unwrap().growth, 2.0);
    }
    assert!(exact_field(40.0, 2.0, 0.3, &[sheet(Some(0.0))]).is_err());
}

/// A small control in the middle of a triangle refines it though no edge reads it (#1593): with
/// growth 2 every edge of a triangle of side 40 asks for about 31, and the middle for 8.
#[test]
fn a_control_inside_a_triangle_refines_it() {
    let h = 40.0 * 3f64.sqrt() / 2.0;
    let positions = vec![[0.0, 0.0, 0.0], [40.0, 0.0, 0.0], [20.0, h, 0.0]];
    let centre = [20.0, h / 3.0, 0.0];
    let locals = vec![LocalSize { region: Region::Sphere { center: centre, radius: 0.1 }, size: 8.0, growth: None }];
    let square = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]];
    let target = Tessellation::of_faces(square, vec![[0, 1, 2], [0, 2, 3]], vec![0, 0], vec![None]);
    let mut w = work(positions.clone(), vec![[0, 1, 2]], &target, 40.0);
    let whole = [positions[0], positions[1], positions[2]];
    let free = [false; 3];
    assert_eq!(w.hides_control(whole, free), Some(false), "no controls");
    w.exact = exact_field(40.0, 1.0, 2.0, &locals).unwrap();
    assert_eq!(w.hides_control(whole, free), Some(true));
    assert_eq!(w.hides_control(whole, [true; 3]), Some(false), "nothing to split");
    // Far off its plane it asks for no less than the edges read.
    assert_eq!(w.hides_control(whole.map(|p| add(p, [0.0, 0.0, 30.0])), free), Some(false));
    // Growth so steep that the search ends first: not known, and not said to be clear.
    w.exact = exact_field(40.0, 1.0, 30.0, &[LocalSize { size: 0.5, ..locals[0].clone() }]).unwrap();
    assert_eq!(w.hides_control(whole, free), None);
    let input =
        ShellInput { positions: &positions, triangles: &[[0, 1, 2]], tri_face: &[0], weld_distance: 1e-9, analytic: &[None], imprint_distance: 0.0 };
    let mesh = |locals| shell_mesh(&input, &ShellOptions { size: 40.0, growth: 2.0, locals, ..ShellOptions::default() }).unwrap();
    assert_eq!(mesh(Vec::new()).triangles.len(), 1);
    let m = mesh(locals);
    let nearest = m.points.iter().map(|&p| dist(p, centre)).fold(f64::INFINITY, f64::min);
    assert!(m.triangles.len() > 4 && nearest < 10.0, "{} triangles, the nearest node {nearest} from the control", m.triangles.len());
}

/// A held edge, though the triangle's longest or itself too long for the control, does not keep
/// a control inside the triangle from refining it: the longest edge that may be split is split,
/// and the held one keeps its ends (#1593).
#[test]
fn a_control_beside_a_held_edge_refines_the_triangle() {
    // The size, the triangle's apex over the held edge from (0, 0) to (`end`, 0), the control.
    for (size, end, apex, centre) in [(40.0, 40.0, [20.0, 30.0, 0.0], [20.0, 12.0, 0.0]), (45.0, 30.0, [15.0, 40.0, 0.0], [15.0, 5.0, 0.0])] {
        let positions = vec![[0.0, 0.0, 0.0], [end, 0.0, 0.0], apex];
        let input = ShellInput {
            positions: &positions,
            triangles: &[[0, 1, 2]],
            tri_face: &[0],
            weld_distance: 1e-9,
            analytic: &[None],
            imprint_distance: 0.0,
        };
        let held = HeldCurve { nodes: vec![positions[0], positions[1]], geometry: vec![positions[0], positions[1]], mids: Vec::new() };
        let locals = vec![LocalSize { region: Region::Sphere { center: centre, radius: 0.1 }, size: 8.0, growth: None }];
        let m = shell_mesh(&input, &ShellOptions { size, growth: 2.0, locals, held: vec![held], ..ShellOptions::default() }).unwrap();
        assert!(m.triangles.len() > 1, "size {size}");
        let on_held = m.points.iter().filter(|p| p[1].abs() < 1e-9).count();
        assert_eq!(on_held, 2, "size {size}: the held edge keeps its two nodes");
    }
}
