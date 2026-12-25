use super::*;
use crate::size::UniformSize;
use crate::surface::{BoundarySurface, SurfaceOptions};
use crate::vec3::{cross, dot, sub};

/// Ear clipping of a simple planar polygon (counter-clockwise about `normal`).
fn ears(points: &[[f64; 3]], poly: &[u32]) -> Vec<[u32; 3]> {
    let p = |i: u32| points[i as usize];
    let normal = (0..poly.len()).fold([0.0; 3], |n, k| {
        let (a, b) = (p(poly[k]), p(poly[(k + 1) % poly.len()]));
        [n[0] + (a[1] - b[1]) * (a[2] + b[2]), n[1] + (a[2] - b[2]) * (a[0] + b[0]), n[2] + (a[0] - b[0]) * (a[1] + b[1])]
    });
    let turn = |a: [f64; 3], b: [f64; 3], c: [f64; 3]| dot(cross(sub(b, a), sub(c, a)), normal);
    let mut v: Vec<u32> = poly.to_vec();
    let mut out = Vec::new();
    while v.len() > 3 {
        let n = v.len();
        let k = (0..n)
            .find(|&k| {
                let (a, b, c) = (p(v[(k + n - 1) % n]), p(v[k]), p(v[(k + 1) % n]));
                turn(a, b, c) > 0.0
                    && v.iter().all(|&o| {
                        let q = p(o);
                        o == v[(k + n - 1) % n]
                            || o == v[k]
                            || o == v[(k + 1) % n]
                            || !(turn(a, b, q) >= 0.0 && turn(b, c, q) >= 0.0 && turn(c, a, q) >= 0.0)
                    })
            })
            .unwrap();
        out.push([v[(k + n - 1) % n], v[k], v[(k + 1) % n]]);
        v.remove(k);
    }
    out.push([v[0], v[1], v[2]]);
    out
}

/// A closed surface from planar polygonal faces (counter-clockwise from outside), tagged by face.
pub(crate) fn polyhedron(points: &[[f64; 3]], faces: &[Vec<u32>]) -> BoundarySurface {
    let mut tris = Vec::new();
    let mut tags = Vec::new();
    for (f, poly) in faces.iter().enumerate() {
        for t in ears(points, poly) {
            tris.push(t);
            tags.push(f as u32);
        }
    }
    BoundarySurface::new(points, &tris, &tags, &SurfaceOptions::default()).unwrap()
}

/// A prism over a counter-clockwise polygon from z0 to z1.
pub(crate) fn prism(poly: &[[f64; 2]], z0: f64, z1: f64) -> BoundarySurface {
    let n = poly.len() as u32;
    let mut pts: Vec<[f64; 3]> = poly.iter().map(|p| [p[0], p[1], z0]).collect();
    pts.extend(poly.iter().map(|p| [p[0], p[1], z1]));
    let mut faces = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
    for k in 0..n {
        let j = (k + 1) % n;
        faces.push(vec![k, j, n + j, n + k]);
    }
    polyhedron(&pts, &faces)
}

/// The mesh has no crack ([`crate::quality::conformity`]): its free faces close up, no two nodes
/// coincide, one mid-side node per element edge.
fn assert_conforming(m: &HexMesh) {
    let nodes: Vec<(u32, [f64; 3])> = m.nodes.iter().enumerate().map(|(i, p)| (i as u32, *p)).collect();
    let elements = (0..m.element_count()).filter_map(|e| Some((e as u32, m.element_kind(e), m.element(e)?)));
    let c = crate::quality::conformity(&nodes, elements, 1e-9).unwrap();
    assert!(c.is_conforming(), "{:?} {:?} {:?}", c.open_edges.first(), c.coincident.first(), c.midside_mismatches.first());
    assert_eq!(c.free_faces.len(), m.boundary.len());
}

fn check(m: &HexMesh, volume: f64) {
    assert!(m.report.gate.passed());
    assert_conforming(m);
    assert!((m.report.volume - volume).abs() < 1e-9 * volume, "{} vs {volume}", m.report.volume);
    assert!(m.report.min_scaled_jacobian > 0.0);
    // Every boundary face is tagged and the boundary faces are exactly the hex faces used once.
    assert!(!m.boundary.is_empty());
}

#[test]
fn box_extrudes_into_a_grid() {
    let s = prism(&[[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [0.0, 2.0]], 0.0, 3.0);
    let m = hex_mesh(&s, &[], &UniformSize(1.0), &HexOptions::default()).unwrap();
    check(&m, 24.0);
    assert_eq!(m.element_count(), 24, "{}", m.report.description);
    assert!((m.report.min_scaled_jacobian - 1.0).abs() < 1e-12);
    // Boundary: 2·(4·2 + 4·3 + 2·3) = 52 quads.
    assert_eq!(m.boundary.len(), 52);
}

/// A beam extrudes along its length from an end face, in detection and in the mesh alike.
#[test]
fn a_beam_extrudes_along_its_length_from_an_end_face() {
    // prism(): faces 0 and 1 the bottom and top, then the sides; faces 3 and 5 the ends at x = 40 and x = 0.
    let s = prism(&[[0.0, 0.0], [40.0, 0.0], [40.0, 10.0], [0.0, 10.0]], 0.0, 10.0);
    let plans = hex_plan(&s, &[], &UniformSize(2.5), &HexOptions::default()).unwrap();
    let extrude = plans.iter().find(|p| p.method == HexMethod::Extrude).unwrap().found.as_ref().unwrap();
    let (d, length) = extrude.direction.unwrap();
    assert!((d[0].abs() - 1.0).abs() < 1e-12 && (length - 40.0).abs() < 1e-9, "{d:?} {length}");
    assert!(!extrude.sources.is_empty() && extrude.sources.iter().all(|f| [3, 5].contains(f)), "{:?}", extrude.sources);
    let m = hex_mesh(&s, &[], &UniformSize(2.5), &HexOptions { method: HexMethod::Extrude, ..HexOptions::default() }).unwrap();
    assert!(m.report.description.to_string().contains("extruded along (1.000000,"), "{}", m.report.description);
}

/// An L prism 30 high whose legs are 60 long extrudes through its height in one level, not
/// along a leg (the longer reach) through three: fewest levels come first.
#[test]
fn an_l_prism_extrudes_through_its_fewest_levels() {
    let l = [[0.0, 0.0], [60.0, 0.0], [60.0, 10.0], [10.0, 10.0], [10.0, 60.0], [0.0, 60.0]];
    let s = prism(&l, 0.0, 30.0);
    let plans = hex_plan(&s, &[], &UniformSize(5.0), &HexOptions::default()).unwrap();
    let extrude = plans.iter().find(|p| p.method == HexMethod::Extrude).unwrap().found.as_ref().unwrap();
    let (d, length) = extrude.direction.unwrap();
    assert!((d[2].abs() - 1.0).abs() < 1e-12 && (length - 30.0).abs() < 1e-9, "{d:?} {length}");
}

/// A beam's extrusion preview counts the mesh it makes: the end face's grid on the end, times the
/// layers; a held count and bias set the layers of both.
#[test]
fn an_extrusion_preview_counts_the_mesh_it_makes() {
    let s = prism(&[[0.0, 0.0], [40.0, 0.0], [40.0, 10.0], [0.0, 10.0]], 0.0, 10.0);
    let size = UniformSize(2.5);
    let opts = HexOptions { method: HexMethod::Extrude, ..HexOptions::default() };
    let g = hex_extrude_preview(&s, &[], &size, &opts).unwrap();
    assert_eq!((g.quads.len(), g.stations.len(), g.hexes), (16, 17, 256), "a 4 × 4 end, 16 layers along 40");
    assert!((g.direction[0].abs() - 1.0).abs() < 1e-12 && (g.stations[16] - 40.0).abs() < 1e-9, "{g:?}");
    assert!(g.nodes.iter().all(|p| (p[0] - g.nodes[0][0]).abs() < 1e-9), "the grid lies on the end face");
    assert_eq!(hex_mesh(&s, &[], &size, &opts).unwrap().element_count(), g.hexes);
    let held = |layers, bias| HexOptions { hints: HexHints { layers, bias, ..HexHints::default() }, ..opts.clone() };
    let g = hex_extrude_preview(&s, &[], &size, &held(Some(5), Some(4.0))).unwrap();
    assert_eq!((g.stations.len(), g.hexes), (6, 80));
    let t: Vec<f64> = g.stations.windows(2).map(|w| w[1] - w[0]).collect();
    assert!((t[4] / t[0] - 4.0).abs() < 1e-9 && t.windows(2).all(|w| w[1] > w[0]), "the last layer four times the first: {t:?}");
    assert_eq!(hex_mesh(&s, &[], &size, &held(Some(5), Some(4.0))).unwrap().element_count(), 80);
    assert_eq!(hex_extrude_preview(&s, &[], &size, &held(None, Some(0.5))).unwrap().hexes, 256, "a bias alone keeps the size's count");
    // Held to the end at x = 40 (face 3), the extrusion starts there.
    let from_end = HexOptions { hints: HexHints { source: Some(3), ..HexHints::default() }, ..opts.clone() };
    let plans = hex_plan(&s, &[], &size, &from_end).unwrap();
    let extrude = plans.iter().find(|p| p.method == HexMethod::Extrude).unwrap().found.as_ref().unwrap();
    assert_eq!(extrude.sources, [3]);
    let g = hex_extrude_preview(&s, &[], &size, &from_end).unwrap();
    assert!(g.nodes.iter().all(|p| (p[0] - 40.0).abs() < 1e-9) && (g.direction[0] + 1.0).abs() < 1e-12, "{g:?}");
    for (layers, bias) in [(Some(0), None), (Some(MAX_LAYERS + 1), None), (None, Some(0.0)), (None, Some(f64::NAN)), (Some(4), Some(1e6))] {
        assert!(hex_extrude_preview(&s, &[], &size, &held(layers, bias)).is_err(), "{layers:?} {bias:?}");
        assert!(hex_mesh(&s, &[], &size, &held(layers, bias)).is_err(), "{layers:?} {bias:?}");
    }
}

/// An extruded L takes its section from the shell mesher on the curve counts assigned: every
/// side's count even (each other node a split's midpoint, held), the section all quadrilaterals,
/// and the mesh the section stacked.
#[test]
fn an_extruded_l_takes_its_section_from_the_shell_mesher() {
    let l = [[0.0, 0.0], [60.0, 0.0], [60.0, 10.0], [10.0, 10.0], [10.0, 60.0], [0.0, 60.0]];
    let s = prism(&l, 0.0, 30.0);
    let size = UniformSize(4.0);
    let opts = HexOptions { method: HexMethod::Extrude, ..HexOptions::default() };
    let g = hex_extrude_preview(&s, &[], &size, &opts).unwrap();
    // The nodes on the side y = 0, x 0 to 60.
    let z0 = g.nodes[0][2];
    let bottom = g.nodes.iter().filter(|p| p[1].abs() < 1e-9 && (p[2] - z0).abs() < 1e-9).count();
    assert!(bottom >= 3 && (bottom - 1) % 2 == 0, "{bottom} nodes on the side");
    let m = hex_mesh(&s, &[], &size, &opts).unwrap();
    assert_eq!(m.element_count(), g.hexes);
    assert!(m.report.min_scaled_jacobian > 0.3, "{}", m.report.min_scaled_jacobian);
}

/// An L-section whose fillet and rounded toe leave it four corners (a quarter I-beam) meshes: no grid spans it, so its
/// 2 mm web is not divided across as finely as its 30 mm flange is along (#1822).
#[test]
fn a_filleted_l_with_four_corners_extrudes() {
    let mut l = vec![[0.0, 0.0], [2.0, 0.0]];
    for (c, r, from, to) in [([8.0, 22.0], 6.0, 180.0, 90.0), ([27.0, 31.0], 3.0, -90.0, 0.0)] {
        l.extend((0..=4).map(|k| {
            let a: f64 = f64::to_radians(from + (to - from) * f64::from(k) / 4.0);
            [c[0] + r * a.cos(), c[1] + r * a.sin()]
        }));
    }
    l.extend([[30.0, 38.0], [0.0, 38.0]]);
    let s = prism(&l, 0.0, 20.0);
    let opts = HexOptions { method: HexMethod::Extrude, ..HexOptions::default() };
    let m = hex_mesh(&s, &[], &UniformSize(4.0), &opts).unwrap();
    assert!(m.report.min_scaled_jacobian > 0.2, "{}", m.report.min_scaled_jacobian);
    let foot = m.nodes.iter().filter(|p| p[1].abs() < 1e-9 && p[2].abs() < 1e-9).count();
    assert!((2..=5).contains(&foot), "{foot} nodes across the 2 mm web");
}

/// A curve shorter than an element grades its neighbours' divisions (a 0.9 mm root arc once sat beside 4 mm edges).
#[test]
fn a_short_curve_grades_its_neighbours_divisions() {
    // A 30 mm square with one corner cut by a 0.85 mm chamfer, extruded at 3 mm.
    let outline = [[0.0, 0.0], [29.4, 0.0], [30.0, 0.6], [30.0, 30.0], [0.0, 30.0]];
    let s = prism(&outline, 0.0, 6.0);
    let opts = HexOptions { method: HexMethod::Extrude, ..HexOptions::default() };
    let m = hex_mesh(&s, &[], &UniformSize(3.0), &opts).unwrap();
    // The side y = 0 at the bottom: its last piece before the chamfer is graded from the
    // chamfer's 0.85 mm (0.85 + 0.3 x gives about 1.2 mm), not the size's 3 mm.
    let mut xs: Vec<f64> = m.nodes.iter().filter(|p| p[1].abs() < 1e-9 && p[2].abs() < 1e-9).map(|p| p[0]).collect();
    xs.sort_by(f64::total_cmp);
    xs.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    let last = xs.windows(2).last().map(|w| w[1] - w[0]).unwrap();
    assert!(last < 2.0, "the piece beside the chamfer is {last} mm: {xs:?}");
    assert!(m.report.min_scaled_jacobian > 0.3, "{}", m.report.description);
}

/// A block whose side y = 0 runs straight into a quarter-round fillet of radius `r` about
/// (10, r) and straight on up x = 10 + r: the polygon, its side tags (the fillet 5) and faces.
fn filleted_block(r: f64) -> (BoundarySurface, Vec<Option<Surface>>, Vec<[f64; 3]>) {
    use std::f64::consts::FRAC_PI_2;
    let arc = 12;
    let x = 10.0 + r;
    let mut poly = vec![[0.0, 0.0]];
    let mut tags = vec![2];
    let mut fillet = Vec::new();
    for k in 0..=arc {
        let t = -FRAC_PI_2 + FRAC_PI_2 * k as f64 / arc as f64;
        fillet.push([10.0 + r * t.cos(), r + r * t.sin(), 0.0]);
    }
    for p in fillet.iter().take(arc) {
        poly.push([p[0], p[1]]);
        tags.push(5);
    }
    poly.extend([[x, r], [x, 7.0], [0.0, 7.0]]);
    tags.extend([3, 4, 6]);
    let surface = tagged_prism(&poly, &tags, 0.0, 6.0);
    let plane = |point: [f64; 3], normal: [f64; 3]| Some(Surface::Plane { point, normal });
    let faces = vec![
        plane([0.0; 3], [0.0, 0.0, -1.0]),
        plane([0.0, 0.0, 6.0], [0.0, 0.0, 1.0]),
        plane([0.0; 3], [0.0, -1.0, 0.0]),
        plane([x, 0.0, 0.0], [1.0, 0.0, 0.0]),
        plane([0.0, 7.0, 0.0], [0.0, 1.0, 0.0]),
        Some(Surface::Cylinder { origin: [10.0, r, 0.0], axis: [0.0, 0.0, 1.0], radius: r }),
        plane([0.0; 3], [-1.0, 0.0, 0.0]),
    ];
    (surface, faces, fillet)
}

/// Walls meeting tangentially are one side of an extruded section where one of them is narrower
/// than an element (#1501): a 10 mm side running straight into a quarter-round fillet of radius
/// 1.5 (2.4 mm) and straight on again holds no node at the two tangent points at 3 mm, but
/// does at 1 mm, where the fillet is wider than an element. The nodes along it lie on the
/// fillet's cylinder or the sides' planes. A seed on one of the edges keeps its ends as curve
/// ends.
#[test]
fn walls_meeting_tangentially_are_one_side_of_an_extruded_section() {
    let r = 1.5;
    let (surface, faces, _) = filleted_block(r);
    let opts = HexOptions { method: HexMethod::Extrude, ..HexOptions::default() };
    let m = hex_mesh(&surface, &faces, &UniformSize(3.0), &opts).unwrap();
    let on = |m: &HexMesh, q: [f64; 2]| m.nodes.iter().any(|p| (p[0] - q[0]).hypot(p[1] - q[1]) < 1e-9);
    assert!(!on(&m, [10.0, 0.0]) && !on(&m, [10.0 + r, r]), "a node at a tangent point");
    // The side's nodes (those within 0.25 of it; the next ones inside are farther) on the
    // fillet's cylinder or on the planes y = 0 and x = 10 + r.
    for p in &m.nodes {
        let (dx, dy) = (p[0] - 10.0, p[1] - r);
        let off = if dx > 0.0 && dy < 0.0 {
            (dx.hypot(dy) - r).abs()
        } else if p[0] <= 10.0 {
            p[1].abs()
        } else {
            (p[0] - 10.0 - r).abs()
        };
        assert!(off < 1e-9 || off > 0.25, "{p:?} is {off} off the side");
    }
    assert!(m.report.min_scaled_jacobian > 0.3, "{}", m.report.description);
    // At 1 mm the fillet is wider than an element: both tangent edges keep their lines of
    // nodes, so a set on either face ends on them.
    let fine = hex_mesh(&surface, &faces, &UniformSize(1.0), &opts).unwrap();
    assert!(on(&fine, [10.0, 0.0]) && on(&fine, [10.0 + r, r]), "a tangent edge lost its nodes at 1 mm");
    // An exact seed on the straight side's bottom edge keeps its ends: 3 divisions from (0, 0)
    // to the tangent point (10, 0).
    let seeds = vec![seed("side", vec![[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]], 3, None, fieldcraft_model::SeedConstraint::Exact)];
    let m = hex_mesh(&surface, &faces, &UniformSize(3.0), &HexOptions { seeds, ..opts }).unwrap();
    let xs = along(&m, 0, |p| p[1].abs() < 1e-9 && p[2].abs() < 1e-9);
    assert_eq!(xs.len(), 4, "{xs:?}");
    assert!(xs.last().is_some_and(|x| (x - 10.0).abs() < 1e-9), "{xs:?}");
}

/// The arc of a joined curve keeps the divisions its own turn needs (#1501): the fillet of
/// [`filleted_block`] joined to its long sides at 3 mm holds at least as many edges as its
/// quarter turn alone needs ([`super::curve_floor`]), not the share of the 13.4 mm side its
/// length would get.
#[test]
fn a_joined_curves_arc_keeps_the_edges_its_turn_needs() {
    let r = 1.5;
    let (surface, faces, fillet) = filleted_block(r);
    let opts = HexOptions { method: HexMethod::Extrude, chordal_tolerance: 0.01, ..HexOptions::default() };
    let floor = super::curve_floor(&fillet, opts.chordal_tolerance);
    assert!(floor >= 3, "{floor}");
    let m = hex_mesh(&surface, &faces, &UniformSize(3.0), &opts).unwrap();
    // The section's nodes strictly inside the fillet, on its cylinder.
    let inside = m
        .nodes
        .iter()
        .filter(|p| p[2].abs() < 1e-9 && p[0] > 10.0 + 1e-9 && p[1] < r - 1e-9 && ((p[0] - 10.0).hypot(p[1] - r) - r).abs() < 1e-9)
        .count();
    assert!(inside + 1 >= floor, "{inside} nodes inside the fillet, its turn needs {floor} edges");
}

/// A sweep held to a count of layers makes that many, and its preview counts the mesh it makes.
#[test]
fn a_sweep_held_to_its_layers_makes_them() {
    let l = [[0.0, 0.0], [6.0, 0.0], [6.0, 2.0], [2.0, 2.0], [2.0, 6.0], [0.0, 6.0]];
    let s = prism(&l, 0.0, 2.0);
    let size = UniformSize(1.0);
    let held = |layers| HexOptions { method: HexMethod::Sweep, hints: HexHints { layers, ..HexHints::default() }, ..HexOptions::default() };
    let g = hex_sweep_preview(&s, &[], &size, &held(None)).unwrap();
    assert_eq!((g.layers, g.hexes), (2, 2 * g.quads.len()), "two layers along 2 at size 1");
    let g = hex_sweep_preview(&s, &[], &size, &held(Some(5))).unwrap();
    assert_eq!((g.layers, g.hexes, g.path.len()), (5, 5 * g.quads.len(), 6));
    assert_eq!(hex_mesh(&s, &[], &size, &held(Some(5))).unwrap().element_count(), g.hexes);
    assert!(hex_sweep_preview(&s, &[], &size, &held(Some(0))).is_err());
}

/// A revolution held to a count of segments makes that many; fewer than a quarter turn each
/// allows are refused.
#[test]
fn a_revolution_held_to_its_segments_makes_them() {
    let (s, faces) = pipe(2.0, 3.0, 4.0, 32);
    let size = UniformSize(0.5);
    let held = |segments| HexOptions {
        method: HexMethod::Revolve,
        chordal_tolerance: 3.0 * (1.0 - (std::f64::consts::PI / 32.0).cos()),
        hints: HexHints { segments, ..HexHints::default() },
        ..HexOptions::default()
    };
    let g = hex_revolve_preview(&s, &faces, &size, &held(Some(24))).unwrap();
    assert_eq!((g.segments, g.hexes), (24, 24 * g.quads.len()));
    assert!(g.angles.windows(2).all(|w| w[1] > w[0] && w[1] - w[0] <= std::f64::consts::FRAC_PI_2), "{:?}", g.angles);
    assert_eq!(hex_mesh(&s, &faces, &size, &held(Some(24))).unwrap().element_count(), g.hexes);
    let e = hex_revolve_preview(&s, &faces, &size, &held(Some(3))).unwrap_err().to_string();
    assert!(e.contains("quarter turn") && e.contains("at least 4"), "{e}");
}

#[test]
fn structured_quality_raises_the_worst_valid_hexes_and_keeps_the_skin_on_its_faces() {
    let surface = prism(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], 0.0, 1.0);
    let brep = Brep::new(&surface, &[]).unwrap();
    let tree = TriangleTree::new(&surface).unwrap();
    let mut nodes: Vec<P> = (0..27).map(|i| [(i % 3) as f64 * 0.5, ((i / 3) % 3) as f64 * 0.5, (i / 9) as f64 * 0.5]).collect();
    nodes[13] = [0.28, 0.28, 0.5];
    let hexes: Vec<[u32; 8]> = [0, 1, 3, 4, 9, 10, 12, 13].map(|i| [i, i + 1, i + 4, i + 3, i + 9, i + 10, i + 13, i + 12]).to_vec();
    let before = hexes
        .iter()
        .map(|ids| {
            let q = element_quality(ElementKind::Hex8, &ids.map(|n| nodes[n as usize])).unwrap();
            assert_eq!(q.validity(), Some(crate::quality::Validity::Valid));
            q.get(Metric::ScaledJacobian).unwrap()
        })
        .fold(f64::INFINITY, f64::min);
    assert!(before < 0.3);
    for quadratic in [false, true] {
        let opts = HexOptions { quadratic, ..HexOptions::default() };
        let ctx = Ctx::new(&brep, &tree, &UniformSize(0.5), &opts).unwrap();
        let run = || {
            let raw = Raw {
                nodes: nodes.clone(),
                hexes: hexes.clone(),
                others: Vec::new(),
                description: message!["skewed cube"],
                optimize_volume: true,
                edge_mids: std::collections::HashMap::new(),
            };
            finish(&Cells::one(&ctx), raw, HexMethod::Mapped).unwrap()
        };
        let m = run();
        assert_eq!(m, run());
        check(&m, 1.0);
        assert!(m.report.min_scaled_jacobian > before + 0.1, "{}", m.report.min_scaled_jacobian);
        for b in &m.boundary {
            let f = brep.faces.iter().find(|f| f.id == b.brep_face).unwrap();
            let (p, normal) = f.plane.unwrap();
            let ids = m.element(b.element as usize).unwrap();
            for &i in m.element_kind(b.element as usize).faces()[b.face as usize - 1] {
                assert!(dot(sub(m.nodes[ids[i] as usize], p), normal).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn structured_quality_rejects_crossing_a_composite_member_seam() {
    let surface = tagged_prism(&[[0.0, 0.0], [0.4, 0.0], [2.0, 0.0], [2.0, 0.125], [0.0, 0.125]], &[2, 3, 4, 5, 6], 0.0, 1.0);
    let side = Some(Surface::Plane { point: [0.0; 3], normal: [0.0, -1.0, 0.0] });
    let faces = [None, None, side, side];
    let brep = Brep::composite(&surface, &faces).unwrap();
    assert_eq!(brep.faces.len(), 6);
    let tree = TriangleTree::new(&surface).unwrap();
    let opts = HexOptions::default();
    let ctx = Ctx::new(&brep, &tree, &UniformSize(1.0), &opts).unwrap();
    let cells = Cells::one(&ctx);

    let layer = [[0.0, 0.0], [0.7, 0.0], [2.0, 0.0], [0.0, 0.125], [1.0, 0.125], [2.0, 0.125]];
    let nodes: Vec<_> = [0.0, 1.0].into_iter().flat_map(|z| layer.map(|[x, y]| [x, y, z])).collect();
    let hexes = vec![[0, 1, 4, 3, 6, 7, 10, 9], [1, 2, 5, 4, 7, 8, 11, 10]];
    let raw = Raw {
        nodes,
        hexes: hexes.clone(),
        others: Vec::new(),
        description: message!["split prism"],
        optimize_volume: false,
        edge_mids: std::collections::HashMap::new(),
    };
    let mesh = finish(&cells, raw, HexMethod::Mapped).unwrap();
    assert!(mesh.boundary.iter().any(|b| b.element == 0 && b.face == 3 && b.brep_face == 2));
    assert!(mesh.boundary.iter().any(|b| b.element == 1 && b.face == 3 && b.brep_face == 3));

    let volume = surface.volume();
    let measure = |nodes: &[P]| {
        measure_mesh(nodes, &mesh.connectivity, mesh.kind, &mesh.others, &mesh.boundary, volume, volume * crate::quality::VOLUME_TOLERANCE)
    };
    let before = measure(&mesh.nodes).unwrap();
    assert!(before.min() < optimize::QUALITY_FLOOR);
    // Both moves straighten the internal face. The left quad on y = 0 has its centre at
    // x = 0.375 or x = 0.45, on opposite sides of the CAD seam at x = 0.4.
    for (x, preserves) in [(0.75, true), (0.9, false)] {
        let mut candidate = mesh.nodes.clone();
        candidate[1][0] = x;
        candidate[7][0] = x;
        assert!(before.improvement(measure(&candidate)).unwrap().is_some());
        assert_eq!(preserves_boundary_tags(&cells, &hexes, &mesh.boundary, &mesh.nodes, &candidate), preserves);
    }
}

/// A unit cube as two wedges (its section's two triangles stacked) finishes as a mesh of wedges:
/// valid, closed, its volume the cube's, its boundary faces tagged, triangles and quadrilaterals
/// both; hex20 is refused (there is no 15-node wedge).
#[test]
fn wedges_finish_as_elements_of_their_own() {
    let surface = prism(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], 0.0, 1.0);
    let brep = Brep::new(&surface, &[]).unwrap();
    let tree = TriangleTree::new(&surface).unwrap();
    let raw = || {
        let layer = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let nodes: Vec<P> = [0.0, 1.0].into_iter().flat_map(|z| layer.map(|[x, y]| [x, y, z])).collect();
        Raw {
            nodes,
            hexes: Vec::new(),
            others: vec![(ElementKind::Wedge6, vec![0, 1, 2, 4, 5, 6]), (ElementKind::Wedge6, vec![0, 2, 3, 4, 6, 7])],
            description: message!["two wedges"],
            optimize_volume: true,
            edge_mids: std::collections::HashMap::new(),
        }
    };
    let opts = HexOptions::default();
    let ctx = Ctx::new(&brep, &tree, &UniformSize(1.0), &opts).unwrap();
    let mesh = finish(&Cells::one(&ctx), raw(), HexMethod::Extrude).unwrap();
    assert_eq!((mesh.element_count(), mesh.hexes(), mesh.count_of(ElementKind::Wedge6)), (2, 0, 2));
    assert_eq!(mesh.element_kind(1), ElementKind::Wedge6);
    assert_eq!(mesh.element(1), Some([0, 2, 3, 4, 6, 7].as_slice()));
    assert!((mesh.report.volume - 1.0).abs() < 1e-9 && mesh.report.min_scaled_jacobian > 0.0, "{:?}", mesh.report);
    // Two triangles on each cap and four quadrilaterals on the sides.
    assert_eq!(mesh.boundary.len(), 2 * 2 + 4);
    let quadratic = HexOptions { quadratic: true, ..HexOptions::default() };
    let ctx = Ctx::new(&brep, &tree, &UniformSize(1.0), &quadratic).unwrap();
    assert!(finish(&Cells::one(&ctx), raw(), HexMethod::Extrude).unwrap_err().to_string().contains("15-node wedge"));
}

/// A one-to-one sweep takes its source from the shell mesher: hex-only makes no wedges, both
/// fill the body, and the preview counts the elements made.
#[test]
fn a_sweep_is_hex_only_or_hex_dominant_as_asked() {
    let s = prism(&[[0.0, 0.0], [30.0, 0.0], [12.0, 20.0]], 0.0, 10.0);
    let size = UniformSize(3.0);
    for elements in [SweepElements::HexOnly, SweepElements::HexDominant] {
        let opts = HexOptions { method: HexMethod::Sweep, elements, ..HexOptions::default() };
        let m = hex_mesh(&s, &[], &size, &opts).unwrap();
        assert_eq!(m.report.method, HexMethod::Sweep);
        assert!((m.report.volume - 3000.0).abs() < 1e-6 * 3000.0, "{elements:?} {:?}", m.report);
        if elements == SweepElements::HexOnly {
            assert_eq!(m.count_of(ElementKind::Wedge6), 0);
        }
        let g = hex_sweep_preview(&s, &[], &size, &opts).unwrap();
        assert_eq!(g.hexes, m.element_count());
        assert_eq!(g.triangles.len() * g.layers, m.count_of(ElementKind::Wedge6));
    }
}

/// An extrusion holds its section's elements to what it is asked: hex-only makes no wedges, and
/// both mesh the body whole.
#[test]
fn an_extrusion_is_hex_only_or_hex_dominant_as_asked() {
    let s = prism(&[[0.0, 0.0], [30.0, 0.0], [12.0, 20.0]], 0.0, 10.0);
    let size = UniformSize(3.0);
    for elements in [SweepElements::HexOnly, SweepElements::HexDominant] {
        let opts = HexOptions { method: HexMethod::Extrude, elements, ..HexOptions::default() };
        let m = hex_mesh(&s, &[], &size, &opts).unwrap();
        assert!((m.report.volume - 3000.0).abs() < 1e-6 * 3000.0, "{elements:?} {:?}", m.report);
        assert!(m.report.min_scaled_jacobian > 0.0);
        if elements == SweepElements::HexOnly {
            assert_eq!(m.count_of(ElementKind::Wedge6), 0);
        }
        assert_eq!(hex_extrude_preview(&s, &[], &size, &opts).unwrap().hexes, m.element_count());
    }
}

#[test]
fn keeps_the_original_measurement_when_a_candidate_fails_or_does_not_improve() {
    let s = prism(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], 0.0, 1.0);
    let mesh = hex_mesh(&s, &[], &UniformSize(1.0), &HexOptions::default()).unwrap();
    let measure =
        |nodes: &[P]| measure_mesh(nodes, &mesh.connectivity, mesh.kind, &mesh.others, &mesh.boundary, 1.0, crate::quality::VOLUME_TOLERANCE);
    let before = measure(&mesh.nodes).unwrap();
    assert!(before.improvement(measure(&mesh.nodes)).unwrap().is_none());

    let mut collapsed = mesh.nodes.clone();
    collapsed.fill([0.0; 3]);
    let invalid = measure(&collapsed);
    assert!(invalid.is_err());
    assert!(before.improvement(invalid).unwrap().is_none());
    assert!(matches!(before.improvement(Err(fieldcraft_model::Error::Cancelled.into())), Err(Error::Model(fieldcraft_model::Error::Cancelled))));
}

/// Finer near the face x = 4: 0.25 within 0.5 of it, 1 elsewhere.
struct FineAtEnd;

impl crate::size::SizeField for FineAtEnd {
    fn size(&self, p: [f64; 3]) -> f64 {
        if p[0] > 3.5 { 0.25 } else { 1.0 }
    }
}

/// A layer spans the whole cross-section, so the layers follow a size field that is fine near
/// one side face only, wherever the surface lists its points: the 4 × 4 × 3 box (extruded along
/// z, its largest faces' normal) with its points in their own order and rotated so a corner on
/// the fine side comes first extrudes in the same 12 layers (3 / 0.25) either way.
/// The layer count once followed a line through the surface's first point alone, so it changed
/// with the order the kernel listed the faces in (SolidCraft v0.40).
#[test]
fn layers_follow_the_size_field_anywhere_on_the_cross_section() {
    let poly = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
    let s = prism(&poly, 0.0, 3.0);
    let n = poly.len() as u32;
    let mut pts: Vec<[f64; 3]> = poly.iter().map(|p| [p[0], p[1], 0.0]).collect();
    pts.extend(poly.iter().map(|p| [p[0], p[1], 3.0]));
    let mut faces = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
    for k in 0..n {
        let j = (k + 1) % n;
        faces.push(vec![k, j, n + j, n + k]);
    }
    // Point k of the rotated list is point (k + 5) mod 8 of the original: the first is (4, 0, 3).
    let rotate = |v: u32| (v + 2 * n - 5) % (2 * n);
    let rotated_pts: Vec<[f64; 3]> = (0..2 * n).map(|k| pts[((k + 5) % (2 * n)) as usize]).collect();
    let rotated_faces: Vec<Vec<u32>> = faces.iter().map(|f| f.iter().map(|&v| rotate(v)).collect()).collect();
    let r = polyhedron(&rotated_pts, &rotated_faces);
    assert_eq!(r.points()[0], [4.0, 0.0, 3.0]);
    // Along z: Automatic's extrusion takes the longest reach (x or y, 4) among one-level frames.
    let opts = HexOptions {
        method: HexMethod::Extrude,
        hints: HexHints { direction: Some([0.0, 0.0, 1.0]), ..HexHints::default() },
        ..HexOptions::default()
    };
    for (what, surface) in [("listed", &s), ("rotated", &r)] {
        let m = hex_mesh(surface, &[], &FineAtEnd, &opts).unwrap();
        check(&m, 48.0);
        assert!(m.report.description.to_string().contains("12 layers"), "{what}: {}", m.report.description);
        let z = along(&m, 2, |p| p[0].abs() < 1e-9 && p[1].abs() < 1e-9);
        assert_eq!(z.len(), 13, "{what}: {} {z:?}", m.report.description);
    }
}

#[test]
fn l_shape_extrudes_with_a_free_or_mapped_section() {
    let l = [[0.0, 0.0], [6.0, 0.0], [6.0, 2.0], [2.0, 2.0], [2.0, 6.0], [0.0, 6.0]];
    let s = prism(&l, 0.0, 2.0);
    let m = hex_mesh(&s, &[], &UniformSize(1.0), &HexOptions::default()).unwrap();
    check(&m, 40.0);
}

#[test]
fn quadratic_box() {
    let s = prism(&[[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]], 0.0, 2.0);
    let m = hex_mesh(&s, &[], &UniformSize(1.0), &HexOptions { quadratic: true, ..HexOptions::default() }).unwrap();
    check(&m, 8.0);
    assert_eq!(m.kind, ElementKind::Hex20);
    // 3³ corner nodes + 3·(2·3·3) = 54 edge nodes.
    assert_eq!(m.nodes.len(), 27 + 54);
}

/// A block whose top is the curved surface z = 2 + 0.3 sin(πx/4), tessellated finely.
fn curved_block() -> BoundarySurface {
    let n = 16usize;
    let top = |x: f64| 2.0 + 0.3 * (std::f64::consts::PI * x / 4.0).sin();
    let mut pts: Vec<[f64; 3]> = vec![[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [4.0, 2.0, 0.0], [0.0, 2.0, 0.0]];
    // Top grid rows at y = 0 and y = 2: ids 4..4+n+1 and 5+n..
    for y in [0.0, 2.0] {
        for k in 0..=n {
            let x = 4.0 * k as f64 / n as f64;
            pts.push([x, y, top(x)]);
        }
    }
    let t0 = |k: usize| (4 + k) as u32;
    let t2 = |k: usize| (5 + n + k) as u32;
    let mut faces: Vec<Vec<u32>> = vec![vec![0, 3, 2, 1]];
    // y = 0 side: 0, 1, then the top edge from x = 4 back to 0.
    faces.push([0u32, 1].into_iter().chain((0..=n).rev().map(t0)).collect());
    faces.push([2u32, 3].into_iter().chain((0..=n).map(t2)).collect());
    faces.push(vec![1, 2, t2(n), t0(n)]);
    faces.push(vec![3, 0, t0(0), t2(0)]);
    // The top: strips of two triangles, one face.
    let mut tris: Vec<[u32; 3]> = Vec::new();
    let mut tags: Vec<u32> = Vec::new();
    for (f, poly) in faces.iter().enumerate() {
        for t in ears(&pts, poly) {
            tris.push(t);
            tags.push(f as u32);
        }
    }
    for k in 0..n {
        tris.push([t0(k), t0(k + 1), t2(k + 1)]);
        tris.push([t0(k), t2(k + 1), t2(k)]);
        tags.extend([5, 5]);
    }
    BoundarySurface::new(&pts, &tris, &tags, &SurfaceOptions::default()).unwrap()
}

#[test]
fn mapped_block_with_a_curved_top() {
    let s = curved_block();
    let opts = HexOptions { method: HexMethod::Mapped, ..HexOptions::default() };
    let m = hex_mesh(&s, &[], &UniformSize(0.5), &opts).unwrap();
    assert!(m.report.gate.passed());
    assert!(m.report.min_scaled_jacobian > 0.8, "{}", m.report.min_scaled_jacobian);
    assert!(m.report.description.to_string().contains("mapped block of 8 × 4 × 4"), "{}", m.report.description);
    // Top nodes lie on the tessellated top.
    let quadratic = hex_mesh(&s, &[], &UniformSize(0.5), &HexOptions { quadratic: true, ..opts }).unwrap();
    assert!(quadratic.report.gate.passed());
    assert_conforming(&quadratic);
    assert!((quadratic.report.volume - s.volume()).abs() < 1e-3 * s.volume(), "{} vs {}", quadratic.report.volume, s.volume());
}

/// A thick-walled pipe along z (radii `ri` < `ro`, height `h`, `n` segments around, `n` even):
/// eight faces, each cylinder and annulus in two halves, with their analytic surfaces.
fn pipe(ri: f64, ro: f64, h: f64, n: usize) -> (BoundarySurface, Vec<Option<Surface>>) {
    let ring = |r: f64, z: f64| -> Vec<[f64; 3]> {
        (0..n)
            .map(|k| {
                let t = std::f64::consts::TAU * k as f64 / n as f64;
                [r * t.cos(), r * t.sin(), z]
            })
            .collect()
    };
    let mut pts = Vec::new();
    for (r, z) in [(ro, 0.0), (ri, 0.0), (ro, h), (ri, h)] {
        pts.extend(ring(r, z));
    }
    let id = |ring: usize, k: usize| (ring * n + k % n) as u32;
    let (bo, bi, to, ti) = (0, 1, 2, 3);
    let mut tris: Vec<[u32; 3]> = Vec::new();
    let mut tags: Vec<u32> = Vec::new();
    // A quad as two triangles, turned to face `outward`.
    let mut quad = |q: [u32; 4], outward: [f64; 3], tag: u32| {
        let p = |i: u32| pts[i as usize];
        let n0 = cross(sub(p(q[1]), p(q[0])), sub(p(q[2]), p(q[0])));
        let q = if dot(n0, outward) < 0.0 { [q[0], q[3], q[2], q[1]] } else { q };
        tris.push([q[0], q[1], q[2]]);
        tris.push([q[0], q[2], q[3]]);
        tags.extend([tag, tag]);
    };
    for k in 0..n {
        let half = u32::from(k >= n / 2);
        let t = std::f64::consts::TAU * (k as f64 + 0.5) / n as f64;
        let radial = [t.cos(), t.sin(), 0.0];
        quad([id(bo, k), id(bo, k + 1), id(to, k + 1), id(to, k)], radial, half);
        quad([id(bi, k), id(bi, k + 1), id(ti, k + 1), id(ti, k)], [-radial[0], -radial[1], 0.0], 2 + half);
        quad([id(bo, k), id(bo, k + 1), id(bi, k + 1), id(bi, k)], [0.0, 0.0, -1.0], 4 + half);
        quad([id(to, k), id(to, k + 1), id(ti, k + 1), id(ti, k)], [0.0, 0.0, 1.0], 6 + half);
    }
    let surface = BoundarySurface::new(&pts, &tris, &tags, &SurfaceOptions::default()).unwrap();
    let cyl = |r: f64| Some(Surface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: r });
    let plane = |z: f64, nz: f64| Some(Surface::Plane { point: [0.0, 0.0, z], normal: [0.0, 0.0, nz] });
    (surface, vec![cyl(ro), cyl(ro), cyl(ri), cyl(ri), plane(0.0, -1.0), plane(0.0, -1.0), plane(h, 1.0), plane(h, 1.0)])
}

/// A solid cylinder of radius `r` and height `h` about the z axis, its side and caps each in two
/// halves (faces 0–1 the side, 2–3 the bottom, 4–5 the top), `n` facets round.
fn rod(r: f64, h: f64, n: usize) -> (BoundarySurface, Vec<Option<Surface>>) {
    let mut pts: Vec<[f64; 3]> = vec![[0.0, 0.0, 0.0], [0.0, 0.0, h]];
    for z in [0.0, h] {
        for k in 0..n {
            let t = std::f64::consts::TAU * k as f64 / n as f64;
            pts.push([r * t.cos(), r * t.sin(), z]);
        }
    }
    let id = |ring: usize, k: usize| (2 + ring * n + k % n) as u32;
    let mut tris: Vec<[u32; 3]> = Vec::new();
    let mut tags: Vec<u32> = Vec::new();
    for k in 0..n {
        let half = u32::from(k >= n / 2);
        // Counterclockwise seen from outside.
        tris.push([id(0, k), id(0, k + 1), id(1, k + 1)]);
        tris.push([id(0, k), id(1, k + 1), id(1, k)]);
        tags.extend([half, half]);
        tris.push([0, id(0, k + 1), id(0, k)]);
        tags.push(2 + half);
        tris.push([1, id(1, k), id(1, k + 1)]);
        tags.push(4 + half);
    }
    let surface = BoundarySurface::new(&pts, &tris, &tags, &SurfaceOptions::default()).unwrap();
    let cyl = Some(Surface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: r });
    let plane = |z: f64, nz: f64| Some(Surface::Plane { point: [0.0, 0.0, z], normal: [0.0, 0.0, nz] });
    (surface, vec![cyl, cyl, plane(0.0, -1.0), plane(0.0, -1.0), plane(h, 1.0), plane(h, 1.0)])
}

/// A solid cylinder revolves to its axis, the elements on the axis closed into wedges (pyramids
/// or tetrahedra from a hex-dominant section's triangles), all valid, the volume the cylinder's:
/// hex-only too, its only other elements on the axis; hex20 is refused (no 15-node wedge).
#[test]
fn a_solid_cylinder_revolves_to_its_axis() {
    let (s, faces) = rod(3.0, 4.0, 32);
    let tolerance = 3.0 * (1.0 - (std::f64::consts::PI / 32.0).cos());
    let opts = |elements| HexOptions { method: HexMethod::Revolve, elements, chordal_tolerance: tolerance, ..HexOptions::default() };
    let m = hex_mesh(&s, &faces, &UniformSize(0.5), &opts(SweepElements::HexDominant)).unwrap();
    assert_eq!(m.report.method, HexMethod::Revolve, "{}", m.report.description);
    assert!(m.report.gate.passed() && m.report.min_scaled_jacobian > 0.0);
    let exact = std::f64::consts::PI * 9.0 * 4.0;
    assert!((m.report.volume - exact).abs() < 2e-2 * exact, "{} vs {exact}", m.report.volume);
    let closing = m.count_of(ElementKind::Wedge6) + m.count_of(ElementKind::Pyramid5) + m.count_of(ElementKind::Tet4);
    assert!(closing > 0, "no element closes on the axis");
    assert!(m.report.description.to_string().contains("the axis needs wedges"), "{}", m.report.description);
    let only = hex_mesh(&s, &faces, &UniformSize(0.5), &opts(SweepElements::HexOnly)).unwrap();
    assert!(only.report.gate.passed() && (only.report.volume - exact).abs() < 2e-2 * exact);
    assert_eq!(only.element_count(), only.hexes() + only.count_of(ElementKind::Wedge6), "hex-only closes on the axis with wedges alone");
    assert!(only.count_of(ElementKind::Wedge6) > 0);
    let quadratic = HexOptions { quadratic: true, ..opts(SweepElements::HexOnly) };
    let e = hex_mesh(&s, &faces, &UniformSize(0.5), &quadratic).unwrap_err().to_string();
    assert!(e.contains("15-node wedge"), "{e}");
}

/// Every node of the boundary faces tagged with `faces` lies at `radius` from the z axis.
fn on_radius(m: &HexMesh, faces: &[u32], radius: f64) -> bool {
    m.boundary.iter().filter(|b| faces.contains(&b.brep_face)).all(|b| {
        let local = m.element_kind(b.element as usize).faces()[b.face as usize - 1];
        let e = m.element(b.element as usize).unwrap();
        local.iter().all(|&i| {
            let p = m.nodes[e[i] as usize];
            ((p[0] * p[0] + p[1] * p[1]).sqrt() - radius).abs() < 1e-9 * radius
        })
    })
}

#[test]
fn pipe_extrudes_and_revolves_with_nodes_on_the_cylinders() {
    let (s, faces) = pipe(2.0, 3.0, 4.0, 32);
    for method in [HexMethod::Auto, HexMethod::Revolve] {
        for quadratic in [false, true] {
            let opts =
                HexOptions { method, quadratic, chordal_tolerance: 3.0 * (1.0 - (std::f64::consts::PI / 32.0).cos()), ..HexOptions::default() };
            let m = hex_mesh(&s, &faces, &UniformSize(0.5), &opts).unwrap();
            let expected = if method == HexMethod::Auto { HexMethod::Extrude } else { HexMethod::Revolve };
            assert_eq!(m.report.method, expected, "{}", m.report.description);
            assert!(m.report.gate.passed());
            assert!(m.report.min_scaled_jacobian > 0.5, "{method:?} {quadratic}: {} {}", m.report.min_scaled_jacobian, m.report.description);
            assert!(on_radius(&m, &[0, 1], 3.0) && on_radius(&m, &[2, 3], 2.0), "{method:?} {quadratic}");
            let exact = std::f64::consts::PI * (9.0 - 4.0) * 4.0;
            let tolerance = if quadratic { 1e-3 } else { 2e-2 };
            assert!((m.report.volume - exact).abs() < tolerance * exact, "{method:?} {quadratic}: {} vs {exact}", m.report.volume);
            // Every boundary face is tagged with one of the pipe's faces.
            assert!(m.boundary.iter().all(|b| b.brep_face < 8));
        }
    }
}

#[test]
fn box_faces_are_tagged_and_meshes_are_deterministic() {
    let s = prism(&[[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [0.0, 2.0]], 0.0, 3.0);
    let a = hex_mesh(&s, &[], &UniformSize(1.0), &HexOptions::default()).unwrap();
    let b = hex_mesh(&s, &[], &UniformSize(1.0), &HexOptions::default()).unwrap();
    assert_eq!(a, b);
    // prism(): face 0 bottom, 1 top, then the sides along the polygon's edges.
    let count = |f: u32| a.boundary.iter().filter(|x| x.brep_face == f).count();
    assert_eq!([count(0), count(1), count(2), count(3), count(4), count(5)], [8, 8, 12, 6, 12, 6]);
    // Each boundary face lies in its B-rep face's plane.
    let plane = |f: u32| -> (usize, f64) {
        match f {
            0 => (2, 0.0),
            1 => (2, 3.0),
            2 => (1, 0.0),
            3 => (0, 4.0),
            4 => (1, 2.0),
            _ => (0, 0.0),
        }
    };
    for b in &a.boundary {
        let (axis, value) = plane(b.brep_face);
        let e = a.element(b.element as usize).unwrap();
        for &i in ElementKind::Hex8.faces()[b.face as usize - 1] {
            assert!((a.nodes[e[i] as usize][axis] - value).abs() < 1e-12, "{b:?}");
        }
    }
}

#[test]
fn an_l_prism_sweeps_one_to_one() {
    let l = [[0.0, 0.0], [6.0, 0.0], [6.0, 2.0], [2.0, 2.0], [2.0, 6.0], [0.0, 6.0]];
    let s = prism(&l, 0.0, 2.0);
    let m = hex_mesh(&s, &[], &UniformSize(1.0), &HexOptions { method: HexMethod::Sweep, ..HexOptions::default() }).unwrap();
    assert_eq!(m.report.method, HexMethod::Sweep);
    check(&m, 40.0);
}

/// A sweep's detected path runs from the source to the target through each layer's centre: an L
/// prism 2 high at size 1 has two layers, so three centres one above the other.
#[test]
fn a_sweep_path_runs_through_its_layers() {
    let l = [[0.0, 0.0], [6.0, 0.0], [6.0, 2.0], [2.0, 2.0], [2.0, 6.0], [0.0, 6.0]];
    let s = prism(&l, 0.0, 2.0);
    let plans = hex_plan(&s, &[], &UniformSize(1.0), &HexOptions::default()).unwrap();
    let sweep = plans.iter().find(|p| p.method == HexMethod::Sweep).unwrap().found.as_ref().unwrap();
    let path = &sweep.path;
    assert_eq!(path.len(), 3, "{path:?}");
    let heights: Vec<f64> = path.iter().map(|p| p[2]).collect();
    assert!((heights[0] - heights[2]).abs() > 2.0 - 1e-9 && (heights[1] - 1.0).abs() < 1e-9, "{heights:?}");
    assert!(path.iter().all(|p| (p[0] - path[0][0]).abs() < 1e-9 && (p[1] - path[0][1]).abs() < 1e-9), "{path:?}");
}

/// Hex20 meshes are conforming whichever method makes them (#260), on a curved body too: the
/// mid-side nodes put on the curved top are shared by the elements on both sides of an edge.
#[test]
fn hex20_meshes_are_conforming_by_every_method() {
    let l = [[0.0, 0.0], [6.0, 0.0], [6.0, 2.0], [2.0, 2.0], [2.0, 6.0], [0.0, 6.0]];
    let s = prism(&l, 0.0, 2.0);
    for method in [HexMethod::Extrude, HexMethod::Sweep] {
        let m = hex_mesh(&s, &[], &UniformSize(1.0), &HexOptions { method, quadratic: true, ..HexOptions::default() }).unwrap();
        assert_eq!(m.kind, ElementKind::Hex20);
        assert_conforming(&m);
    }
    let curved = curved_block();
    for method in [HexMethod::Extrude, HexMethod::Mapped] {
        let m = hex_mesh(&curved, &[], &UniformSize(0.5), &HexOptions { method, quadratic: true, ..HexOptions::default() }).unwrap();
        assert_conforming(&m);
    }
    let (pipe, faces) = pipe(1.0, 2.0, 2.0, 16);
    for method in [HexMethod::Extrude, HexMethod::Revolve] {
        let m = hex_mesh(&pipe, &faces, &UniformSize(0.5), &HexOptions { method, quadratic: true, ..HexOptions::default() }).unwrap();
        assert_conforming(&m);
    }
}

#[test]
fn unsweepable_bodies_say_why_and_hostile_input_is_an_error() {
    // A tetrahedron: every face is slanted to every other.
    let tet = polyhedron(
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        &[vec![0, 2, 1], vec![0, 1, 3], vec![1, 2, 3], vec![0, 3, 2]],
    );
    match hex_mesh(&tet, &[], &UniformSize(0.2), &HexOptions::default()) {
        Err(e) if e.kind() == Some(crate::Kind::Unsupported) => {
            let why = e.to_string();
            for m in ["extrude", "sweep", "revolve", "mapped"] {
                assert!(why.contains(m), "{why}");
            }
        }
        other => panic!("{other:?}"),
    }
    let s = prism(&[[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [0.0, 2.0]], 0.0, 3.0);
    let bad_sizes: [&dyn crate::size::SizeField; 3] = [&UniformSize(f64::NAN), &UniformSize(0.0), &UniformSize(-1.0)];
    for f in bad_sizes {
        assert!(hex_mesh(&s, &[], f, &HexOptions::default()).is_err());
    }
    assert!(matches!(hex_mesh(&s, &[], &UniformSize(1e-4), &HexOptions::default()), Err(ref e) if e.kind() == Some(crate::Kind::Limit)));
    assert!(
        matches!(hex_mesh(&s, &[], &UniformSize(0.1), &HexOptions { max_elements: 100, ..HexOptions::default() }), Err(ref e) if e.kind() == Some(crate::Kind::Limit))
    );
    assert!(hex_mesh(&s, &[], &UniformSize(1.0), &HexOptions { chordal_tolerance: f64::NAN, ..HexOptions::default() }).is_err());
    // Analytic surfaces with garbage numbers are treated as free-form, not trusted.
    let garbage = vec![Some(Surface::Cylinder { origin: [f64::NAN; 3], axis: [0.0; 3], radius: -1.0 }); 6];
    let m = hex_mesh(&s, &garbage, &UniformSize(1.0), &HexOptions::default()).unwrap();
    assert_eq!(m.element_count(), 24);
}

// ---- Conforming cells ----

/// A prism over a counter-clockwise polygon from z0 to z1 whose side from vertex k to k + 1 gets
/// tag `side_tags[k]` (bottom 0, top 1); quads of one tag make one face.
fn tagged_prism(poly: &[[f64; 2]], side_tags: &[u32], z0: f64, z1: f64) -> BoundarySurface {
    let n = poly.len();
    let mut pts: Vec<[f64; 3]> = poly.iter().map(|p| [p[0], p[1], z0]).collect();
    pts.extend(poly.iter().map(|p| [p[0], p[1], z1]));
    let mut tris = Vec::new();
    let mut tags = Vec::new();
    for t in ears(&pts, &(0..n as u32).rev().collect::<Vec<_>>()) {
        tris.push(t);
        tags.push(0);
    }
    for t in ears(&pts, &(n as u32..2 * n as u32).collect::<Vec<_>>()) {
        tris.push(t);
        tags.push(1);
    }
    for (k, &tag) in side_tags.iter().enumerate().take(n) {
        let (a, b) = (k as u32, ((k + 1) % n) as u32);
        let (c, d) = (b + n as u32, a + n as u32);
        tris.push([a, b, c]);
        tris.push([a, c, d]);
        tags.extend([tag, tag]);
    }
    BoundarySurface::new(&pts, &tris, &tags, &SurfaceOptions::default()).unwrap()
}

fn cells_of<'a>(surfaces: &'a [BoundarySurface], faces: &'a [Vec<Option<Surface>>]) -> Vec<Cell<'a>> {
    surfaces.iter().zip(faces).map(|(surface, faces)| Cell { name: "cell", surface, faces }).collect()
}

/// Boxes `[x0, x1] × [y0, y1] × [0, h]` as prisms (faces 0 bottom, 1 top, 2..6 the sides).
fn boxes(spans: &[([f64; 2], [f64; 2])], h: f64) -> Vec<BoundarySurface> {
    spans.iter().map(|(x, y)| prism(&[[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]], 0.0, h)).collect()
}

/// Every node of the mesh at a distinct position: the cells' nodes were merged.
fn distinct_positions(m: &HexMesh) -> bool {
    let mut keys: Vec<[u64; 3]> = m.nodes.iter().map(|p| p.map(|x| (x + 0.0).to_bits())).collect();
    keys.sort_unstable();
    keys.windows(2).all(|w| w[0] != w[1])
}

#[test]
fn boxes_side_by_side_conform() {
    // Two boxes sharing x = 2, then a 2 × 2 arrangement whose middle edge four cells share.
    let pairs = boxes(&[([0.0, 2.0], [0.0, 1.0]), ([2.0, 3.0], [0.0, 1.0])], 1.0);
    let none = vec![Vec::new(); 2];
    let m = hex_mesh_cells(&cells_of(&pairs, &none), &UniformSize(0.5), &HexOptions::default()).unwrap();
    assert_eq!(m.interfaces, 1);
    assert_eq!(m.blocks.iter().map(|b| b[0] * b[1] * b[2]).sum::<usize>(), m.mesh.element_count());
    assert_eq!(m.mesh.element_count(), 6 * 2 * 2);
    // One structured grid: 7 × 3 × 3 nodes, none duplicated on the interface.
    assert_eq!(m.mesh.nodes.len(), 7 * 3 * 3);
    assert!(distinct_positions(&m.mesh));
    assert!((m.mesh.report.volume - 3.0).abs() < 1e-12);
    assert!(m.mesh.report.gate.passed());
    // The boundary is the outside only: 2·(6·2 + 6·2 + 2·2) quads.
    assert_eq!(m.mesh.boundary.len(), 56);
    assert_eq!(m.element_cell.iter().filter(|&&c| c == 0).count(), 16);

    let grid = boxes(&[([0.0, 1.0], [0.0, 1.0]), ([1.0, 2.0], [0.0, 1.0]), ([0.0, 1.0], [1.0, 2.0]), ([1.0, 2.0], [1.0, 2.0])], 1.0);
    let none = vec![Vec::new(); 4];
    let a = hex_mesh_cells(&cells_of(&grid, &none), &UniformSize(0.25), &HexOptions::default()).unwrap();
    assert_eq!(a.interfaces, 4);
    assert_eq!(a.mesh.nodes.len(), 9 * 9 * 5);
    assert!(distinct_positions(&a.mesh));
    // Deterministic, and hex20 shares its mid-edge nodes across the interfaces too.
    let b = hex_mesh_cells(&cells_of(&grid, &none), &UniformSize(0.25), &HexOptions::default()).unwrap();
    assert_eq!(a, b);
    let q = hex_mesh_cells(&cells_of(&grid, &none), &UniformSize(0.25), &HexOptions { quadratic: true, ..HexOptions::default() }).unwrap();
    assert_eq!(q.mesh.kind, ElementKind::Hex20);
    // Corner nodes plus one node per lattice edge: 9·9·5 + (8·9·5)·2 + 9·9·4.
    assert_eq!(q.mesh.nodes.len(), 405 + 720 + 324);
    assert!(distinct_positions(&q.mesh));
    assert_conforming(&q.mesh);
}

#[test]
fn cells_that_do_not_meet_face_to_face_are_refused() {
    // One box against two half-height boxes: its face at x = 1 meets two faces (a T-junction).
    let t = vec![
        prism(&[[0.0, 0.0], [1.0, 0.0], [1.0, 2.0], [0.0, 2.0]], 0.0, 1.0),
        prism(&[[1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0]], 0.0, 1.0),
        prism(&[[1.0, 1.0], [2.0, 1.0], [2.0, 2.0], [1.0, 2.0]], 0.0, 1.0),
    ];
    let none = vec![Vec::new(); 3];
    match hex_mesh_cells(&cells_of(&t, &none), &UniformSize(0.5), &HexOptions::default()) {
        Err(Error::Failed(why)) => assert!(why.contains("interface") || why.contains("conform"), "{why}"),
        other => panic!("{other:?}"),
    }
    // A cell that is no logical cube says which.
    let l = vec![prism(&[[0.0, 0.0], [6.0, 0.0], [6.0, 2.0], [2.0, 2.0], [2.0, 6.0], [0.0, 6.0]], 0.0, 2.0)];
    match hex_mesh_cells(&cells_of(&l, &[Vec::new()]), &UniformSize(1.0), &HexOptions::default()) {
        Err(Error::Unsupported(why)) => assert!(why.starts_with("cell `cell`: not a logical cube"), "{why}"),
        other => panic!("{other:?}"),
    }
}

#[test]
fn hostile_cell_input_is_an_error() {
    let two = boxes(&[([0.0, 1.0], [0.0, 1.0]), ([1.0, 2.0], [0.0, 1.0])], 1.0);
    let none = vec![Vec::new(); 2];
    let cells = cells_of(&two, &none);
    assert!(hex_mesh_cells(&[], &UniformSize(1.0), &HexOptions::default()).is_err());
    for method in [HexMethod::Sweep, HexMethod::Extrude, HexMethod::Revolve, HexMethod::Swept] {
        assert!(
            matches!(hex_mesh_cells(&cells, &UniformSize(1.0), &HexOptions { method, ..HexOptions::default() }), Err(ref e) if e.kind() == Some(crate::Kind::Invalid))
        );
    }
    let bad_sizes: [&dyn crate::size::SizeField; 3] = [&UniformSize(f64::NAN), &UniformSize(0.0), &UniformSize(-1.0)];
    for f in bad_sizes {
        assert!(hex_mesh_cells(&cells, f, &HexOptions::default()).is_err());
    }
    assert!(matches!(hex_mesh_cells(&cells, &UniformSize(1e-4), &HexOptions::default()), Err(ref e) if e.kind() == Some(crate::Kind::Limit)));
    assert!(
        matches!(hex_mesh_cells(&cells, &UniformSize(0.1), &HexOptions { max_elements: 100, ..HexOptions::default() }), Err(ref e) if e.kind() == Some(crate::Kind::Limit))
    );
    assert!(hex_mesh_cells(&cells, &UniformSize(1.0), &HexOptions { chordal_tolerance: -1.0, ..HexOptions::default() }).is_err());
    // The same cell twice: two cells on the same side of every face.
    let same = [two[0].clone(), two[0].clone()];
    assert!(hex_mesh_cells(&cells_of(&same, &none), &UniformSize(0.5), &HexOptions::default()).is_err());
    // Garbage analytic surfaces are not trusted.
    let garbage = vec![vec![Some(Surface::Cylinder { origin: [f64::NAN; 3], axis: [0.0; 3], radius: -1.0 }); 6]; 2];
    let m = hex_mesh_cells(&cells_of(&two, &garbage), &UniformSize(0.5), &HexOptions::default()).unwrap();
    assert_eq!(m.mesh.element_count(), 16);
}

/// The four cells of an O-grid round a hole of radius 1 in the square [−2, 2]², height `h`: each
/// cell the hole's quarter between two diagonals and a side of the square. The hole's quarter is
/// one face (tag 5) or two halves of the cylinder (tags 5 and 6: virtual topology joins them).
fn o_grid(h: f64, arc_segments: usize, split_arcs: bool) -> (Vec<BoundarySurface>, Vec<Vec<Option<Surface>>>) {
    use std::f64::consts::FRAC_PI_4;
    let mut surfaces = Vec::new();
    let mut faces = Vec::new();
    for q in 0..4 {
        let turn = q as f64 * 2.0 * FRAC_PI_4;
        let rot = |p: [f64; 2]| [p[0] * turn.cos() - p[1] * turn.sin(), p[0] * turn.sin() + p[1] * turn.cos()];
        let mut poly = vec![rot([FRAC_PI_4.cos(), -FRAC_PI_4.sin()]), rot([2.0, -2.0]), rot([2.0, 2.0])];
        let mut tags = vec![2, 3, 4];
        for k in 0..arc_segments {
            let t = FRAC_PI_4 - 2.0 * FRAC_PI_4 * k as f64 / arc_segments as f64;
            poly.push(rot([t.cos(), t.sin()]));
            tags.push(if split_arcs && 2 * k >= arc_segments { 6 } else { 5 });
        }
        // Exact corners where the cells meet.
        let snap = |p: [f64; 2]| p.map(|x| if (x.abs() - 2.0).abs() < 1e-12 { 2.0 * x.signum() } else { x });
        let poly: Vec<[f64; 2]> = poly.into_iter().map(snap).collect();
        surfaces.push(tagged_prism(&poly, &tags, 0.0, h));
        let cyl = Some(Surface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: 1.0 });
        faces.push(vec![None, None, None, None, None, cyl, cyl]);
    }
    (surfaces, faces)
}

#[test]
fn an_o_grid_round_a_hole_conforms_with_graded_radial_lines() {
    for split_arcs in [false, true] {
        let (surfaces, faces) = o_grid(0.5, 24, split_arcs);
        let opts = HexOptions { chordal_tolerance: 1.0 - (std::f64::consts::PI / 48.0).cos(), ..HexOptions::default() };
        let m = hex_mesh_cells(&cells_of(&surfaces, &faces), &UniformSize(0.5), &opts).unwrap();
        assert_eq!(m.interfaces, 4, "{split_arcs}");
        assert!(m.mesh.report.gate.passed());
        assert!(m.mesh.report.min_scaled_jacobian > 0.3, "{}", m.mesh.report.min_scaled_jacobian);
        assert!(distinct_positions(&m.mesh));
        // A ring of quads round the hole: every block is (around) × (radial) × (through).
        let sorted = |b: [usize; 3]| {
            let mut b = b;
            b.sort_unstable();
            b
        };
        assert!(m.blocks.iter().all(|&b| sorted(b) == sorted(m.blocks[0])), "{:?}", m.blocks);
        let per_block = m.blocks[0].iter().product::<usize>();
        assert_eq!(m.mesh.element_count(), 4 * per_block);
        // Nodes on the hole lie on it.
        let hole: Vec<u32> = if split_arcs { vec![5, 6] } else { vec![5] };
        assert!(on_radius(&m.mesh, &hole, 1.0), "{split_arcs}");
        let on_hole = m.mesh.boundary.iter().filter(|b| hole.contains(&b.brep_face)).count();
        assert!(on_hole > 0);
        // Radial grading: the first spacing off the hole is smaller than the last at the square.
        let radii: std::collections::BTreeSet<u64> =
            m.mesh.nodes.iter().filter(|p| p[2] == 0.0 && p[1].abs() < 1e-12 && p[0] > 0.0).map(|p| p[0].to_bits()).collect();
        let r: Vec<f64> = radii.into_iter().map(f64::from_bits).collect();
        assert!(r.len() >= 3, "{r:?}");
        let first = r[1] - r[0];
        let last = r[r.len() - 1] - r[r.len() - 2];
        assert!(first < 0.75 * last, "{r:?}");
        // Spacing grows by at most the growth rate plus the rounding of the count.
        assert!(r.windows(3).all(|w| (w[2] - w[1]) <= 1.35 * (w[1] - w[0])), "{r:?}");
    }
}

/// A face joined from a plane and the fillet running out of it (a composite face, whose members
/// lie on different surfaces) gets its nodes on the fillet's cylinder, not on the chords of its
/// tessellation: the block's side y = 0 turns into a quarter-round fillet of radius 1 about
/// (1, 1) up to −45°, then the block's corner.
#[test]
fn a_composite_faces_nodes_lie_on_its_members_surfaces() {
    use std::f64::consts::FRAC_PI_4;
    let arc = 12;
    let mut poly = vec![[0.0, 0.0]];
    let mut tags = vec![2];
    for k in 0..arc {
        let t = -2.0 * FRAC_PI_4 + FRAC_PI_4 * k as f64 / arc as f64;
        poly.push([1.0 + t.cos(), 1.0 + t.sin()]);
        tags.push(5);
    }
    let c = [1.0 + FRAC_PI_4.cos(), 1.0 - FRAC_PI_4.sin()];
    poly.extend([c, [c[0], 1.5], [0.0, 1.5]]);
    tags.extend([3, 4, 6]);
    let surfaces = vec![tagged_prism(&poly, &tags, 0.0, 1.0)];
    let plane = |point: [f64; 3], normal: [f64; 3]| Some(Surface::Plane { point, normal });
    let faces = vec![vec![
        plane([0.0; 3], [0.0, 0.0, -1.0]),
        plane([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]),
        plane([0.0; 3], [0.0, -1.0, 0.0]),
        plane([c[0], c[1], 0.0], [1.0, 0.0, 0.0]),
        plane([0.0, 1.5, 0.0], [0.0, 1.0, 0.0]),
        Some(Surface::Cylinder { origin: [1.0, 1.0, 0.0], axis: [0.0, 0.0, 1.0], radius: 1.0 }),
        plane([0.0; 3], [-1.0, 0.0, 0.0]),
    ]];
    let sagitta = 1.0 - (FRAC_PI_4 / (2.0 * arc as f64)).cos();
    for quadratic in [false, true] {
        let opts = HexOptions { quadratic, chordal_tolerance: sagitta, ..HexOptions::default() };
        let m = hex_mesh_cells(&cells_of(&surfaces, &faces), &UniformSize(0.1), &opts).unwrap();
        // The nodes on the fillet: within the sagitta of its cylinder, inside its angles.
        let fillet: Vec<f64> = m
            .mesh
            .nodes
            .iter()
            .filter_map(|p| {
                let (dx, dy) = (p[0] - 1.0, p[1] - 1.0);
                let (r, t) = ((dx * dx + dy * dy).sqrt(), dy.atan2(dx));
                ((r - 1.0).abs() <= 2.0 * sagitta && t > -2.0 * FRAC_PI_4 + 1e-9 && t < -FRAC_PI_4 - 1e-9).then_some(r - 1.0)
            })
            .collect();
        assert!(fillet.len() >= 20, "{quadratic}: {} nodes on the fillet", fillet.len());
        let worst = fillet.iter().fold(0.0f64, |a, d| a.max(d.abs()));
        assert!(worst < 1e-9, "{quadratic}: a node {worst} off the fillet");
    }
}

fn seed(
    name: &str,
    points: Vec<[f64; 3]>,
    count: usize,
    bias: Option<fieldcraft_model::Bias>,
    constraint: fieldcraft_model::SeedConstraint,
) -> crate::seeds::EdgeSeed {
    crate::seeds::EdgeSeed { name: name.into(), points, tolerance: 0.0, count, bias, constraint }
}

/// The distinct values of coordinate `k` of the nodes `on` accepts, sorted.
fn along(m: &HexMesh, k: usize, on: impl Fn([f64; 3]) -> bool) -> Vec<f64> {
    let mut v: Vec<f64> = m.nodes.iter().filter(|p| on(**p)).map(|p| p[k]).collect();
    v.sort_by(f64::total_cmp);
    v.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    v
}

/// An L prism's outer edges on its top, each cut by the cross-section's blocks into curves, hold
/// their exact seeds: the curves' counts add up to the seed's; and a held layer count equal to an
/// exact seed along the sweep is no conflict, one that differs is refused with both.
#[test]
fn seeds_on_edges_the_blocks_cut_hold_their_counts() {
    use fieldcraft_model::SeedConstraint;
    let l = [[0.0, 0.0], [60.0, 0.0], [60.0, 10.0], [10.0, 10.0], [10.0, 60.0], [0.0, 60.0]];
    let s = prism(&l, 0.0, 30.0);
    let opts = HexOptions {
        method: HexMethod::Extrude,
        seeds: vec![
            seed("front", vec![[0.0, 0.0, 30.0], [60.0, 0.0, 30.0]], 13, None, SeedConstraint::Exact),
            seed("side", vec![[0.0, 0.0, 30.0], [0.0, 60.0, 30.0]], 13, None, SeedConstraint::Exact),
        ],
        ..HexOptions::default()
    };
    let m = hex_mesh(&s, &[], &UniformSize(5.0), &opts).unwrap();
    assert_eq!(along(&m, 0, |p| p[1].abs() < 1e-9 && (p[2] - 30.0).abs() < 1e-9).len(), 14, "{}", m.report.description);
    assert_eq!(along(&m, 1, |p| p[0].abs() < 1e-9 && (p[2] - 30.0).abs() < 1e-9).len(), 14, "{}", m.report.description);
    let up = |layers| HexOptions {
        method: HexMethod::Extrude,
        seeds: vec![seed("up", vec![[0.0, 0.0, 0.0], [0.0, 0.0, 30.0]], 8, None, SeedConstraint::Exact)],
        hints: HexHints { direction: Some([0.0, 0.0, 1.0]), layers: Some(layers), ..HexHints::default() },
        ..HexOptions::default()
    };
    let m = hex_mesh(&s, &[], &UniformSize(5.0), &up(8)).unwrap();
    assert_eq!(along(&m, 2, |p| p[0].abs() < 1e-9 && p[1].abs() < 1e-9).len(), 9);
    let e = hex_mesh(&s, &[], &UniformSize(5.0), &up(10)).unwrap_err().to_string();
    assert!(e.contains("held to 10 layers") && e.contains("to 8"), "{e}");
}

/// An exact seed coarser than the size on an L prism's long top edge holds: the side opposite
/// it in the section's blocks (the inner edge and the block cut) is spread over the seed's count
/// rather than starting from the size's larger one, which the assignment could not come down
/// from ("12 against 19").
#[test]
fn a_seed_coarser_than_the_size_holds_against_a_side_in_pieces() {
    use fieldcraft_model::SeedConstraint;
    let l = [[0.0, 0.0], [60.0, 0.0], [60.0, 10.0], [10.0, 10.0], [10.0, 60.0], [0.0, 60.0]];
    let s = prism(&l, 0.0, 30.0);
    let opts = HexOptions {
        method: HexMethod::Extrude,
        seeds: vec![seed("front", vec![[0.0, 0.0, 30.0], [60.0, 0.0, 30.0]], 12, None, SeedConstraint::Exact)],
        ..HexOptions::default()
    };
    let m = hex_mesh(&s, &[], &UniformSize(3.2), &opts).unwrap();
    assert_eq!(along(&m, 0, |p| p[1].abs() < 1e-9 && (p[2] - 30.0).abs() < 1e-9).len(), 13, "{}", m.report.description);
}

#[test]
fn seeds_give_a_swept_block_exact_counts_and_geometric_spacing() {
    use fieldcraft_model::{Bias, BiasToward, SeedConstraint};
    let s = prism(&[[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [0.0, 2.0]], 0.0, 3.0);
    let bias = Some(Bias { ratio: 4.0, toward: BiasToward::Start });
    let opts = HexOptions {
        seeds: vec![
            // Through the thickness, 7 layers small at z = 0 (the seed runs up).
            seed("thickness", vec![[0.0, 0.0, 0.0], [0.0, 0.0, 3.0]], 7, bias, SeedConstraint::Exact),
            // Along x on the top: 5 divisions, the seed runs from x = 4 to 0.
            seed("length", vec![[4.0, 2.0, 3.0], [0.0, 2.0, 3.0]], 5, None, SeedConstraint::Exact),
        ],
        ..HexOptions::default()
    };
    let m = hex_mesh(&s, &[], &UniformSize(1.0), &opts).unwrap();
    check(&m, 24.0);
    assert_eq!(m.element_count(), 5 * 2 * 7, "{}", m.report.description);
    // The nodes on the seeded edges.
    assert_eq!(along(&m, 0, |p| (p[1] - 2.0).abs() < 1e-9 && (p[2] - 3.0).abs() < 1e-9).len(), 6);
    let z = along(&m, 2, |p| p[0].abs() < 1e-9 && p[1].abs() < 1e-9);
    assert_eq!(z.len(), 8, "{z:?}");
    // Element heights grow geometrically from the bottom, the last 4 times the first.
    let dz: Vec<f64> = z.windows(2).map(|w| w[1] - w[0]).collect();
    let q = 4f64.powf(1.0 / 6.0);
    assert!(dz.windows(2).all(|w| (w[1] / w[0] - q).abs() < 1e-9), "{dz:?}");
    // Seeded the other way round: small at the top.
    let down = HexOptions { seeds: vec![seed("t", vec![[0.0, 0.0, 3.0], [0.0, 0.0, 0.0]], 7, bias, SeedConstraint::Exact)], ..opts.clone() };
    let m = hex_mesh(&s, &[], &UniformSize(1.0), &down).unwrap();
    let z = along(&m, 2, |p| p[0].abs() < 1e-9 && p[1].abs() < 1e-9);
    assert!(z[7] - z[6] < z[1] - z[0], "{z:?}");
    // The one-to-one sweep and the mapped mesher keep the same seeds.
    for method in [HexMethod::Sweep, HexMethod::Mapped] {
        let m = hex_mesh(&s, &[], &UniformSize(1.0), &HexOptions { method, ..opts.clone() }).unwrap();
        let z = along(&m, 2, |p| p[0].abs() < 1e-9 && p[1].abs() < 1e-9);
        let dz: Vec<f64> = z.windows(2).map(|w| w[1] - w[0]).collect();
        assert!(dz.len() == 7 && dz.windows(2).all(|w| (w[1] / w[0] - q).abs() < 1e-9), "{method:?} {dz:?}");
        assert_eq!(m.element_count(), 5 * 2 * 7, "{method:?}");
    }
    // A minimum raises a count; a free seed is a goal the other constraints may move (its
    // opposite edges want 4, so 6 holds and 2 would not).
    let min = HexOptions { seeds: vec![seed("x", vec![[0.0, 0.0, 0.0], [4.0, 0.0, 0.0]], 2, None, SeedConstraint::Min)], ..opts.clone() };
    let front = |p: [f64; 3]| p[1].abs() < 1e-9 && p[2].abs() < 1e-9;
    assert_eq!(along(&hex_mesh(&s, &[], &UniformSize(1.0), &min).unwrap(), 0, front).len(), 5);
    let free = HexOptions { seeds: vec![seed("x", vec![[0.0, 0.0, 0.0], [4.0, 0.0, 0.0]], 6, None, SeedConstraint::Free)], ..opts.clone() };
    assert_eq!(along(&hex_mesh(&s, &[], &UniformSize(1.0), &free).unwrap(), 0, front).len(), 7);
}

#[test]
fn conflicting_exact_seeds_are_refused_with_their_names() {
    use fieldcraft_model::SeedConstraint;
    let s = prism(&[[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [0.0, 2.0]], 0.0, 3.0);
    // Opposite edges of the mapped block (and of the swept cross-section) with different counts.
    let opts = HexOptions {
        method: HexMethod::Mapped,
        seeds: vec![
            seed("front", vec![[0.0, 0.0, 0.0], [4.0, 0.0, 0.0]], 5, None, SeedConstraint::Exact),
            seed("back", vec![[0.0, 2.0, 3.0], [4.0, 2.0, 3.0]], 3, None, SeedConstraint::Exact),
        ],
        ..HexOptions::default()
    };
    let e = hex_mesh(&s, &[], &UniformSize(1.0), &opts).unwrap_err().to_string();
    assert!(e.contains("front (5 exact)") && e.contains("back (3 exact)"), "{e}");
    let e = hex_mesh(&s, &[], &UniformSize(1.0), &HexOptions { method: HexMethod::Auto, ..opts }).unwrap_err().to_string();
    assert!(e.contains("front (5 exact)") && e.contains("back (3 exact)"), "{e}");
}

#[test]
fn a_seed_on_a_shared_edge_holds_in_every_cell() {
    use fieldcraft_model::{Bias, BiasToward, SeedConstraint};
    let pairs = boxes(&[([0.0, 2.0], [0.0, 1.0]), ([2.0, 3.0], [0.0, 1.0])], 1.0);
    let none = vec![Vec::new(); 2];
    // The edge both cells share, at x = 2, along z.
    let bias = Some(Bias { ratio: 3.0, toward: BiasToward::Both });
    let opts =
        HexOptions { seeds: vec![seed("shared", vec![[2.0, 0.0, 0.0], [2.0, 0.0, 1.0]], 6, bias, SeedConstraint::Exact)], ..HexOptions::default() };
    let m = hex_mesh_cells(&cells_of(&pairs, &none), &UniformSize(0.5), &opts).unwrap();
    assert!(m.blocks.iter().all(|b| b[2] == 6), "{:?}", m.blocks);
    assert!(distinct_positions(&m.mesh));
    let z = along(&m.mesh, 2, |p| (p[0] - 2.0).abs() < 1e-9 && p[1].abs() < 1e-9);
    assert_eq!(z.len(), 7, "{z:?}");
    // Small at both ends, symmetric.
    assert!((z[1] - z[0] - (z[6] - z[5])).abs() < 1e-9 && z[3] - z[2] > z[1] - z[0], "{z:?}");
}

/// A biased seed on one edge carries its spacing to the edges interval assignment ties to it
/// (#257): the parallel edges of a mapped block, the opposite curves of an extruded
/// cross-section's mapped region, the side edges of a sweep's linking faces, and the parallel
/// edges of every cell they reach. The grid stays a grid: every node lies on one of the seed's
/// planes.
#[test]
fn a_biased_seed_grades_the_edges_tied_to_it() {
    use fieldcraft_model::{Bias, BiasToward, SeedConstraint};
    let s = prism(&[[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [0.0, 2.0]], 0.0, 3.0);
    let bias = Some(Bias { ratio: 3.0, toward: BiasToward::Start });
    let all = |_: [f64; 3]| true;
    // Along x on the front bottom edge, small at x = 4 (the seed runs from 4 to 0).
    let x_seed = seed("x", vec![[4.0, 0.0, 0.0], [0.0, 0.0, 0.0]], 6, bias, SeedConstraint::Exact);
    for method in [HexMethod::Mapped, HexMethod::Extrude] {
        let m = hex_mesh(&s, &[], &UniformSize(1.0), &HexOptions { method, seeds: vec![x_seed.clone()], ..HexOptions::default() }).unwrap();
        let x = along(&m, 0, all);
        assert_eq!(x.len(), 7, "{method:?} {x:?}");
        assert!(x[6] - x[5] < x[1] - x[0], "{method:?} {x:?}");
    }
    // Through the thickness at x = y = 0, small at z = 0: the block mapped, and an L swept
    // (up z, the one way it sweeps).
    let l = prism(&[[0.0, 0.0], [6.0, 0.0], [6.0, 2.0], [2.0, 2.0], [2.0, 6.0], [0.0, 6.0]], 0.0, 3.0);
    let z_seed = seed("z", vec![[0.0, 0.0, 0.0], [0.0, 0.0, 3.0]], 6, bias, SeedConstraint::Exact);
    for (body, method) in [(&s, HexMethod::Mapped), (&l, HexMethod::Sweep)] {
        let m = hex_mesh(body, &[], &UniformSize(1.0), &HexOptions { method, seeds: vec![z_seed.clone()], ..HexOptions::default() }).unwrap();
        let z = along(&m, 2, all);
        assert_eq!(z.len(), 7, "{method:?} {z:?}");
        assert!(z[1] - z[0] < z[6] - z[5], "{method:?} {z:?}");
    }
    // Two cells: a seed on the far side of the first carries through their interface to the
    // far side of the second.
    let pairs = boxes(&[([0.0, 2.0], [0.0, 1.0]), ([2.0, 3.0], [0.0, 1.0])], 1.0);
    let none = vec![Vec::new(); 2];
    let opts = HexOptions { seeds: vec![seed("z", vec![[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]], 6, bias, SeedConstraint::Exact)], ..HexOptions::default() };
    let m = hex_mesh_cells(&cells_of(&pairs, &none), &UniformSize(0.5), &opts).unwrap();
    let z = along(&m.mesh, 2, all);
    assert_eq!(z.len(), 7, "{z:?}");
    assert!(z[1] - z[0] < z[6] - z[5], "{z:?}");
}

/// Cells of a slab thinner than the tessellation's chordal tolerance conform (a top face near an interface is not on the next cell's bottom).
#[test]
fn cells_of_a_slab_thinner_than_the_chordal_tolerance_conform() {
    let opts = HexOptions { chordal_tolerance: 0.1, ..HexOptions::default() };
    let pairs = boxes(&[([0.0, 2.0], [0.0, 1.0]), ([2.0, 3.0], [0.0, 1.0])], 0.01);
    let none = vec![Vec::new(); 2];
    let m = hex_mesh_cells(&cells_of(&pairs, &none), &UniformSize(0.25), &opts).unwrap();
    assert_eq!(m.interfaces, 1);
    assert_eq!(m.mesh.element_count(), 12 * 4);
    assert_conforming(&m.mesh);
    // A T-junction in the same slab is still refused.
    let t = boxes(&[([0.0, 1.0], [0.0, 2.0]), ([1.0, 2.0], [0.0, 1.0]), ([1.0, 2.0], [1.0, 2.0])], 0.01);
    let none = vec![Vec::new(); 3];
    let e = hex_mesh_cells(&cells_of(&t, &none), &UniformSize(0.25), &opts).unwrap_err().to_string();
    assert!(e.contains("interface") || e.contains("conform"), "{e}");
}

/// An exact seed on one edge decides its whole line of edges through the cells, coarser than the size field asks beside it.
#[test]
fn an_exact_seed_holds_its_line_against_the_size_field() {
    use fieldcraft_model::SeedConstraint;
    let pairs = boxes(&[([0.0, 2.0], [0.0, 1.0]), ([2.0, 3.0], [0.0, 1.0])], 1.0);
    let none = vec![Vec::new(); 2];
    // Along y on the first cell's far side: 2 divisions where the size asks for 4.
    let seeds = vec![seed("y", vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]], 2, None, SeedConstraint::Exact)];
    let m = hex_mesh_cells(&cells_of(&pairs, &none), &UniformSize(0.25), &HexOptions { seeds, ..HexOptions::default() }).unwrap();
    assert_eq!(along(&m.mesh, 1, |_| true).len(), 3);
    assert_eq!(m.mesh.element_count(), 12 * 2 * 4);
    // Two exact seeds of different counts on one line are still a conflict.
    let seeds = vec![
        seed("near", vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]], 2, None, SeedConstraint::Exact),
        seed("far", vec![[3.0, 0.0, 1.0], [3.0, 1.0, 1.0]], 3, None, SeedConstraint::Exact),
    ];
    let e = hex_mesh_cells(&cells_of(&pairs, &none), &UniformSize(0.25), &HexOptions { seeds, ..HexOptions::default() }).unwrap_err().to_string();
    assert!(e.contains("exact edge seeds") && (e.contains("near (2 exact)") || e.contains("far (3 exact)")), "{e}");
}

/// The arcs of a hole split between the cells of an O-grid are divided evenly (an arc lies on the next cell's piece of the hole).
#[test]
fn the_arcs_of_an_o_grid_are_divided_evenly() {
    let (surfaces, faces) = o_grid(0.5, 24, false);
    let opts = HexOptions { chordal_tolerance: 1.0 - (std::f64::consts::PI / 48.0).cos(), ..HexOptions::default() };
    let m = hex_mesh_cells(&cells_of(&surfaces, &faces), &UniformSize(0.5), &opts).unwrap();
    let mut angles: Vec<f64> =
        m.mesh.nodes.iter().filter(|p| p[2] == 0.0 && (p[0].hypot(p[1]) - 1.0).abs() < 1e-9).map(|p| p[1].atan2(p[0])).collect();
    angles.sort_by(f64::total_cmp);
    let steps: Vec<f64> = angles.windows(2).map(|w| w[1] - w[0]).collect();
    let (least, most) = steps.iter().fold((f64::INFINITY, 0.0f64), |(a, b), &s| (a.min(s), b.max(s)));
    assert!(steps.len() >= 31 && most - least < 1e-9, "{steps:?}");
}

/// Closed faces in one piece, as a kernel gives them that does not split them at their seams
/// (SolidCraft from v0.40): built from a grid round the z axis, `n` segments round, the seam at
/// angle 0. Triangles are turned to face away from `inside` (a point or the axis).
struct Revolved {
    pts: Vec<[f64; 3]>,
    tris: Vec<[u32; 3]>,
    tags: Vec<u32>,
}

impl Revolved {
    fn tri(&mut self, t: [u32; 3], outward: [f64; 3]) {
        let p = |i: u32| self.pts[i as usize];
        let n = cross(sub(p(t[1]), p(t[0])), sub(p(t[2]), p(t[0])));
        self.tris.push(if dot(n, outward) < 0.0 { [t[0], t[2], t[1]] } else { t });
    }

    fn surface(&self, seams: &[Vec<u32>]) -> BoundarySurface {
        let s = BoundarySurface::new(&self.pts, &self.tris, &self.tags, &SurfaceOptions::default()).unwrap();
        let seams: Vec<Vec<[f64; 3]>> = seams.iter().map(|s| s.iter().map(|&v| self.pts[v as usize]).collect()).collect();
        s.with_seams(&seams, 0.0).unwrap()
    }
}

fn angle(k: usize, n: usize) -> f64 {
    std::f64::consts::TAU * k as f64 / n as f64
}

/// A cylinder of radius `r` and height `h` along z: its side one face (tag 0) with a seam at
/// angle 0, the bottom (1) and top (2) fans round their centres. Returns the surface with and
/// without its seam marked, and the faces' surfaces.
fn seamed_cylinder(r: f64, h: f64, n: usize, m: usize) -> (BoundarySurface, BoundarySurface, Vec<Option<Surface>>) {
    let mut g = Revolved { pts: Vec::new(), tris: Vec::new(), tags: Vec::new() };
    for j in 0..=m {
        for k in 0..n {
            let t = angle(k, n);
            g.pts.push([r * t.cos(), r * t.sin(), h * j as f64 / m as f64]);
        }
    }
    let id = |j: usize, k: usize| (j * n + k % n) as u32;
    let (bottom, top) = (g.pts.len() as u32, g.pts.len() as u32 + 1);
    g.pts.push([0.0, 0.0, 0.0]);
    g.pts.push([0.0, 0.0, h]);
    for j in 0..m {
        for k in 0..n {
            let t = angle(2 * k + 1, 2 * n);
            let out = [t.cos(), t.sin(), 0.0];
            g.tri([id(j, k), id(j, k + 1), id(j + 1, k + 1)], out);
            g.tri([id(j, k), id(j + 1, k + 1), id(j + 1, k)], out);
            g.tags.extend([0, 0]);
        }
    }
    for k in 0..n {
        g.tri([bottom, id(0, k), id(0, k + 1)], [0.0, 0.0, -1.0]);
        g.tri([top, id(m, k), id(m, k + 1)], [0.0, 0.0, 1.0]);
        g.tags.extend([1, 2]);
    }
    let seam: Vec<u32> = (0..=m).map(|j| id(j, 0)).collect();
    let surfaces = vec![
        Some(Surface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: r }),
        Some(Surface::Plane { point: [0.0; 3], normal: [0.0, 0.0, -1.0] }),
        Some(Surface::Plane { point: [0.0, 0.0, h], normal: [0.0, 0.0, 1.0] }),
    ];
    (g.surface(&[seam]), g.surface(&[]), surfaces)
}

/// A tube along z (radii `ri` < `ro`, height `h`), its walls each one face with a seam at angle
/// 0 (tags 0 outer, 1 inner) and its ends annuli (2 bottom, 3 top), `n` segments round.
fn seamed_tube(ri: f64, ro: f64, h: f64, n: usize) -> (BoundarySurface, Vec<Option<Surface>>) {
    seamed_tube_numbered(ri, ro, h, n, false)
}

/// [`seamed_tube`], its vertices numbered inner rims first when `inner_first`.
fn seamed_tube_numbered(ri: f64, ro: f64, h: f64, n: usize, inner_first: bool) -> (BoundarySurface, Vec<Option<Surface>>) {
    seamed_tube_at(ri, ro, h, n, inner_first, &|k| angle(k, n))
}

/// [`seamed_tube_numbered`] with the rims' `n` vertices at the angles `at(k)` (increasing, in
/// [0, 2π)), so the tessellation samples the circles unevenly.
fn seamed_tube_at(ri: f64, ro: f64, h: f64, n: usize, inner_first: bool, at: &dyn Fn(usize) -> f64) -> (BoundarySurface, Vec<Option<Surface>>) {
    let mut g = Revolved { pts: Vec::new(), tris: Vec::new(), tags: Vec::new() };
    // Rings 0..4 are the outer and inner rims at z = 0, then at z = h; `slot` is where each is
    // numbered.
    let slot = |ring: usize| if inner_first { [1, 0, 3, 2][ring] } else { ring };
    let rims = [(ro, 0.0), (ri, 0.0), (ro, h), (ri, h)];
    for s in 0..4 {
        let (r, z) = rims[(0..4).find(|&ring| slot(ring) == s).unwrap()];
        for k in 0..n {
            let t = at(k);
            g.pts.push([r * t.cos(), r * t.sin(), z]);
        }
    }
    let id = |ring: usize, k: usize| (slot(ring) * n + k % n) as u32;
    for k in 0..n {
        let t = angle(2 * k + 1, 2 * n);
        let out = [t.cos(), t.sin(), 0.0];
        for (q, outward, tag) in [
            ([id(0, k), id(0, k + 1), id(2, k + 1), id(2, k)], out, 0),
            ([id(1, k), id(1, k + 1), id(3, k + 1), id(3, k)], [-out[0], -out[1], 0.0], 1),
            ([id(0, k), id(0, k + 1), id(1, k + 1), id(1, k)], [0.0, 0.0, -1.0], 2),
            ([id(2, k), id(2, k + 1), id(3, k + 1), id(3, k)], [0.0, 0.0, 1.0], 3),
        ] {
            g.tri([q[0], q[1], q[2]], outward);
            g.tri([q[0], q[2], q[3]], outward);
            g.tags.extend([tag, tag]);
        }
    }
    let surfaces = vec![
        Some(Surface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: ro }),
        Some(Surface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius: ri }),
        Some(Surface::Plane { point: [0.0; 3], normal: [0.0, 0.0, -1.0] }),
        Some(Surface::Plane { point: [0.0, 0.0, h], normal: [0.0, 0.0, 1.0] }),
    ];
    (g.surface(&[vec![id(0, 0), id(2, 0)], vec![id(1, 0), id(3, 0)]]), surfaces)
}

/// A curve is divided along its exact curve, not along the tessellation's chords of it: the
/// tube's rims, sampled at angles jittered by up to a fifth of their even spacing, get their
/// nodes at even angles. Divided by the chords' lengths they were not (the merged hole of #512
/// then had a node column on one seam and none a quarter turn round).
#[test]
fn rim_nodes_are_evenly_spaced_however_the_rims_are_sampled() {
    use std::f64::consts::TAU;
    let (ri, ro, h, n) = (0.5, 1.0, 1.0, 24);
    // A fixed jitter of up to a fifth of the spacing, the first vertex (the seam's) kept at 0.
    let jitter = |k: usize| if k == 0 { 0.0 } else { 0.2 * (TAU / n as f64) * ((k * 7919 % 13) as f64 / 6.0 - 1.0) };
    let (s, faces) = seamed_tube_at(ri, ro, h, n, false, &|k| angle(k, n) + jitter(k));
    for method in [HexMethod::Extrude, HexMethod::Sweep] {
        let opts = HexOptions { method, chordal_tolerance: ro * (1.0 - (TAU / 64.0).cos()), ..HexOptions::default() };
        let m = hex_mesh(&s, &faces, &UniformSize(0.2), &opts).unwrap();
        assert_eq!(m.report.method, method, "{}", m.report.description);
        let mut rim: Vec<f64> = m
            .nodes
            .iter()
            .filter(|p| p[2] == 0.0 && ((p[0] * p[0] + p[1] * p[1]).sqrt() - ro).abs() < 1e-9)
            .map(|p| p[1].atan2(p[0]).rem_euclid(TAU))
            .collect();
        rim.sort_by(f64::total_cmp);
        assert!(rim.len() >= 16, "{method:?}: {} rim nodes", rim.len());
        let step = TAU / rim.len() as f64;
        for (i, t) in rim.iter().enumerate() {
            let off = (t - rim[0] - i as f64 * step).abs();
            assert!(off < 1e-7, "{method:?}: rim node {i} is {off} rad off the even spacing ({} nodes)", rim.len());
        }
    }
}

/// A block stepped along x (top at z = 1 for x < 1, at z = 2 beyond), each face planar, its
/// tags: bottom 0, low top 1, high top 2, riser 3, x = 0 side 4, x = 2 side 5, y = 0 side 6,
/// y = 1 side 7.
fn stepped_block() -> (BoundarySurface, Vec<Option<Surface>>) {
    let mut g = Revolved { pts: Vec::new(), tris: Vec::new(), tags: Vec::new() };
    // Per side y = 0 and y = 1: A (0, 0), B (1, 0), C (2, 0), D (0, 1), E (1, 1), F (1, 2), G (2, 2) in (x, z).
    for y in [0.0, 1.0] {
        for (x, z) in [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (0.0, 1.0), (1.0, 1.0), (1.0, 2.0), (2.0, 2.0)] {
            g.pts.push([x, y, z]);
        }
    }
    let v = |side: u32, k: u32| side * 7 + k;
    let (a, b, c, d, e, f, gg) = (0, 1, 2, 3, 4, 5, 6);
    let quad = |g: &mut Revolved, q: [u32; 4], out: [f64; 3], tag: u32| {
        g.tri([q[0], q[1], q[2]], out);
        g.tri([q[0], q[2], q[3]], out);
        g.tags.extend([tag, tag]);
    };
    quad(&mut g, [v(0, a), v(0, b), v(1, b), v(1, a)], [0.0, 0.0, -1.0], 0);
    quad(&mut g, [v(0, b), v(0, c), v(1, c), v(1, b)], [0.0, 0.0, -1.0], 0);
    quad(&mut g, [v(0, d), v(0, e), v(1, e), v(1, d)], [0.0, 0.0, 1.0], 1);
    quad(&mut g, [v(0, f), v(0, gg), v(1, gg), v(1, f)], [0.0, 0.0, 1.0], 2);
    quad(&mut g, [v(0, e), v(0, f), v(1, f), v(1, e)], [-1.0, 0.0, 0.0], 3);
    quad(&mut g, [v(0, a), v(0, d), v(1, d), v(1, a)], [-1.0, 0.0, 0.0], 4);
    quad(&mut g, [v(0, c), v(0, gg), v(1, gg), v(1, c)], [1.0, 0.0, 0.0], 5);
    for (side, out, tag) in [(0, [0.0, -1.0, 0.0], 6), (1, [0.0, 1.0, 0.0], 7)] {
        for t in [[a, b, e], [a, e, d], [b, c, gg], [b, gg, e], [e, gg, f]] {
            g.tri(t.map(|k| v(side, k)), out);
            g.tags.push(tag);
        }
    }
    let plane = |point: [f64; 3], normal: [f64; 3]| Some(Surface::Plane { point, normal });
    let faces = vec![
        plane([0.0; 3], [0.0, 0.0, -1.0]),
        plane([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]),
        plane([0.0, 0.0, 2.0], [0.0, 0.0, 1.0]),
        plane([1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]),
        plane([0.0; 3], [-1.0, 0.0, 0.0]),
        plane([2.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
        plane([0.0; 3], [0.0, -1.0, 0.0]),
        plane([0.0, 1.0, 0.0], [0.0, 1.0, 0.0]),
    ];
    (g.surface(&[]), faces)
}

/// A body whose planar faces parallel to the source lie at more than one level is refused for
/// that reason, whichever linking face the rings reach first: the crank arm, its outer loop
/// swept first, reached its round end (a cylinder its seam crosses) before any cap and was
/// refused for that face's broken chain. A tube, its ends one level apart, is not.
#[test]
fn a_body_ending_at_two_levels_is_refused_for_its_levels() {
    let (s, faces) = stepped_block();
    let brep = Brep::new(&s, &faces).unwrap();
    let bottom = brep.faces.iter().position(|f| f.id == 0).unwrap();
    let why = super::sweep::levels(&brep, bottom).unwrap().to_string();
    assert!(why.contains("more than one level") && why.contains("method `extrude`"), "{why}");
    let (s, faces) = seamed_tube(0.5, 1.0, 1.0, 32);
    let brep = Brep::new(&s, &faces).unwrap();
    let bottom = brep.faces.iter().position(|f| f.id == 2).unwrap();
    assert_eq!(super::sweep::levels(&brep, bottom), None);
}

/// A planar face's outer loop comes first whatever the vertex numbering: with the tube's inner
/// rims numbered first, the ends' loops were walked inner rim first, and the sweep took the
/// inner rim for the outer loop ("hole loop 1 lies outside the outer loop"), as a welded
/// analysis mesh numbers them.
#[test]
fn a_planar_face_lists_its_outer_loop_first_however_its_vertices_are_numbered() {
    let (ri, ro, h) = (0.5, 1.0, 1.0);
    for inner_first in [false, true] {
        let (s, faces) = seamed_tube_numbered(ri, ro, h, 32, inner_first);
        let brep = Brep::new(&s, &faces).unwrap();
        for f in &brep.faces[2..] {
            let first = f.loops.first().and_then(|l| l.first()).map(|&(e, fwd)| brep.edge_points(e, fwd)).unwrap();
            assert!(first.iter().all(|p| (p[0].hypot(p[1]) - ro).abs() < 1e-9), "inner_first {inner_first}: face {} starts with {first:?}", f.id);
        }
        let opts =
            HexOptions { method: HexMethod::Sweep, chordal_tolerance: ro * (1.0 - (std::f64::consts::PI / 32.0).cos()), ..HexOptions::default() };
        let m = hex_mesh(&s, &faces, &UniformSize(0.2), &opts).unwrap();
        assert_eq!(m.report.method, HexMethod::Sweep, "inner_first {inner_first}: {}", m.report.description);
        assert!(m.report.gate.passed(), "inner_first {inner_first}");
    }
}

/// A whole circle in one edge, as a kernel gives a seamed tube's ends, is divided by its chordal
/// tolerance however coarse the size: at the sagitta of a 16-gon's chords it gets at least 16
/// pieces, where at a size of a sixth of the circumference it got 6, a hexagon whose prism lost
/// 17 % of the tube. Swept, extruded or revolved, the tube's volume is now the exact one within
/// the 16-gon's chords.
#[test]
fn a_whole_circle_gets_sixteen_divisions_at_a_coarse_size() {
    use std::f64::consts::PI;
    let (ri, ro, h) = (0.5, 1.0, 1.0);
    let (s, faces) = seamed_tube(ri, ro, h, 64);
    let exact = PI * (ro * ro - ri * ri) * h;
    // The 16-gon keeps (16 / 2π) sin(2π / 16) of the circle's area.
    let chords = 1.0 - 16.0 / (2.0 * PI) * (2.0 * PI / 16.0).sin();
    for method in [HexMethod::Sweep, HexMethod::Extrude, HexMethod::Revolve] {
        let opts = HexOptions { method, chordal_tolerance: ro * (1.0 - (PI / 16.0).cos()), ..HexOptions::default() };
        let m = hex_mesh(&s, &faces, &UniformSize(2.0 * PI * 0.75 / 6.0), &opts).unwrap();
        assert!(m.report.gate.passed(), "{method:?}");
        let outer: std::collections::BTreeSet<[u64; 2]> = m
            .nodes
            .iter()
            .filter(|p| p[2] == 0.0 && ((p[0] * p[0] + p[1] * p[1]).sqrt() - ro).abs() < 1e-9)
            .map(|p| [p[0].to_bits(), p[1].to_bits()])
            .collect();
        assert!(outer.len() >= 16, "{method:?}: {} nodes round the outer circle", outer.len());
        let error = (exact - m.report.volume) / exact;
        assert!((0.0..=chords + 1e-3).contains(&error), "{method:?}: {} against {exact} ({error})", m.report.volume);
    }
}

/// A tube whose walls are each one face with a seam and whose ends are whole annuli, with no seam
/// and no edge across them (as SolidCraft gives a cylinder with a coaxial bore), revolves about
/// its axis (#895): the ends' outlines are their meridians, so the cross-section is the rectangle
/// between the walls' seams and the ends. It was refused, "the projected outline encloses no
/// region", since only edges across the sweep were projected and the ends have none.
#[test]
fn a_tube_with_whole_annular_ends_revolves() {
    let (ri, ro, h) = (0.5, 1.0, 1.0);
    let (s, faces) = seamed_tube(ri, ro, h, 32);
    let brep = Brep::new(&s, &faces).unwrap();
    assert!(brep.faces[2..].iter().all(|f| f.loops.len() == 2 && f.loops.iter().all(|l| l.len() == 1)), "the ends are annuli of two rims");
    let opts =
        HexOptions { method: HexMethod::Revolve, chordal_tolerance: ro * (1.0 - (std::f64::consts::PI / 32.0).cos()), ..HexOptions::default() };
    let m = hex_mesh(&s, &faces, &UniformSize(0.2), &opts).unwrap();
    assert_eq!(m.report.method, HexMethod::Revolve, "{}", m.report.description);
    check_curved(&m, &s);
    assert!(m.report.min_scaled_jacobian > 0.5, "{}", m.report.min_scaled_jacobian);
    assert!(on_radius(&m, &[0], ro) && on_radius(&m, &[1], ri));
    for (tag, z) in [(2, 0.0), (3, h)] {
        let on_end = m.boundary.iter().filter(|b| b.brep_face == tag).all(|b| {
            let e = m.element(b.element as usize).unwrap();
            m.element_kind(b.element as usize).faces()[b.face as usize - 1].iter().all(|&i| m.nodes[e[i] as usize][2] == z)
        });
        assert!(on_end, "the nodes of end {tag} lie on its plane");
    }
}

/// A torus about z (radii `major` > `minor`), one face with its two seams: the meridian at
/// angle 0 round the tube and the parallel on the outer equator round the axis.
fn seamed_torus(major: f64, minor: f64, nu: usize, nv: usize) -> (BoundarySurface, BoundarySurface, Vec<Option<Surface>>) {
    let mut g = Revolved { pts: Vec::new(), tris: Vec::new(), tags: Vec::new() };
    for i in 0..nu {
        for j in 0..nv {
            let (u, v) = (angle(i, nu), angle(j, nv));
            let rho = major + minor * v.cos();
            g.pts.push([rho * u.cos(), rho * u.sin(), minor * v.sin()]);
        }
    }
    let id = |i: usize, j: usize| ((i % nu) * nv + j % nv) as u32;
    for i in 0..nu {
        for j in 0..nv {
            let (u, v) = (angle(2 * i + 1, 2 * nu), angle(2 * j + 1, 2 * nv));
            let out = [v.cos() * u.cos(), v.cos() * u.sin(), v.sin()];
            g.tri([id(i, j), id(i + 1, j), id(i + 1, j + 1)], out);
            g.tri([id(i, j), id(i + 1, j + 1), id(i, j + 1)], out);
            g.tags.extend([0, 0]);
        }
    }
    let meridian: Vec<u32> = (0..=nv).map(|j| id(0, j)).collect();
    let parallel: Vec<u32> = (0..=nu).map(|i| id(i, 0)).collect();
    let surfaces = vec![Some(Surface::Torus { center: [0.0; 3], axis: [0.0, 0.0, 1.0], major, minor })];
    (g.surface(&[meridian, parallel]), g.surface(&[]), surfaces)
}

/// A sphere of radius `r` about the origin, one face with its seam from pole to pole at angle 0.
fn seamed_sphere(r: f64, nu: usize, nv: usize) -> (BoundarySurface, Vec<Option<Surface>>) {
    let mut g = Revolved { pts: Vec::new(), tris: Vec::new(), tags: Vec::new() };
    let (north, south) = (0u32, 1u32);
    g.pts.push([0.0, 0.0, r]);
    g.pts.push([0.0, 0.0, -r]);
    // Rings 1 .. nv - 1 from the north pole.
    for j in 1..nv {
        let phi = std::f64::consts::PI * j as f64 / nv as f64;
        for i in 0..nu {
            let u = angle(i, nu);
            g.pts.push([r * phi.sin() * u.cos(), r * phi.sin() * u.sin(), r * phi.cos()]);
        }
    }
    let id = |j: usize, i: usize| (2 + (j - 1) * nu + i % nu) as u32;
    let centre = |a: [f64; 3], b: [f64; 3], c: [f64; 3]| [(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0, (a[2] + b[2] + c[2]) / 3.0];
    for i in 0..nu {
        let (a, b) = (id(1, i), id(1, i + 1));
        let out = centre(g.pts[0], g.pts[a as usize], g.pts[b as usize]);
        g.tri([north, a, b], out);
        let (a, b) = (id(nv - 1, i), id(nv - 1, i + 1));
        let out = centre(g.pts[1], g.pts[a as usize], g.pts[b as usize]);
        g.tri([south, a, b], out);
        g.tags.extend([0, 0]);
    }
    for j in 1..nv - 1 {
        for i in 0..nu {
            let q = [id(j, i), id(j, i + 1), id(j + 1, i + 1), id(j + 1, i)];
            let out = centre(g.pts[q[0] as usize], g.pts[q[1] as usize], g.pts[q[2] as usize]);
            g.tri([q[0], q[1], q[2]], out);
            g.tri([q[0], q[2], q[3]], out);
            g.tags.extend([0, 0]);
        }
    }
    let seam: Vec<u32> = std::iter::once(north).chain((1..nv).map(|j| id(j, 0))).chain(std::iter::once(south)).collect();
    (g.surface(&[seam]), vec![Some(Surface::Sphere { center: [0.0; 3], radius: r })])
}

/// A whole cylinder's side, one face with a seam, is a linking face (Blacker 1996: its loop is
/// the bottom circle, the seam, the top circle and the seam back): the cylinder sweeps one to one
/// from its bottom to its top, its nodes on the cylinder. Without the seam the side has two
/// loops and is no linking face.
#[test]
fn a_cylinder_whose_side_is_one_face_sweeps_across_its_seam() {
    let (s, plain, faces) = seamed_cylinder(1.0, 2.0, 24, 4);
    let brep = Brep::new(&s, &faces).unwrap();
    let side = &brep.faces[0];
    assert_eq!(side.loops.len(), 1, "{:?}", side.loops);
    assert_eq!(side.loops[0].len(), 4, "bottom, seam, top, seam back: {:?}", side.loops[0]);
    let seam = side.loops[0].iter().find(|&&(e, _)| brep.is_seam(e)).unwrap().0;
    assert_eq!(side.loops[0].iter().filter(|&&(e, _)| e == seam).count(), 2);
    let opts = HexOptions { method: HexMethod::Sweep, ..HexOptions::default() };
    let m = hex_mesh(&s, &faces, &UniformSize(0.25), &opts).unwrap();
    check_curved(&m, &s);
    assert!(on_radius(&m, &[0], 1.0), "the side's nodes lie on the cylinder");
    let e = hex_mesh(&plain, &faces, &UniformSize(0.25), &opts).unwrap_err().to_string();
    assert!(e.contains("boundary loops"), "{e}");
}

/// A torus in one face, with its seams: the meridian seam is a level of the revolution, so the
/// torus revolves; without the seams it has no level to revolve from.
#[test]
fn a_torus_in_one_face_revolves_from_its_meridian_seam() {
    let (s, plain, faces) = seamed_torus(3.0, 1.0, 32, 16);
    let opts = HexOptions { method: HexMethod::Revolve, ..HexOptions::default() };
    let m = hex_mesh(&s, &faces, &UniformSize(0.4), &opts).unwrap();
    check_curved(&m, &s);
    let e = hex_mesh(&plain, &faces, &UniformSize(0.4), &opts).unwrap_err().to_string();
    assert!(e.contains("no source and target faces"), "{e}");
}

/// A sphere in one face with a seam from pole to pole gets seven conforming mapped blocks.
#[test]
fn a_sphere_with_a_seam_gets_a_mapped_mesh() {
    let (s, faces) = seamed_sphere(1.0, 24, 12);
    let brep = Brep::new(&s, &faces).unwrap();
    assert_eq!(brep.faces.len(), 1);
    assert_eq!(brep.faces[0].loops.len(), 1, "{:?}", brep.faces[0].loops);
    assert_eq!(brep.faces[0].loops[0].len(), 2);
    for quadratic in [false, true] {
        let opts = HexOptions { quadratic, ..HexOptions::default() };
        let m = hex_mesh(&s, &faces, &UniformSize(0.3), &opts).unwrap();
        assert_eq!(m.report.method, HexMethod::Mapped);
        assert_conforming(&m);
        assert!(m.report.min_scaled_jacobian > 0.0);
        assert_eq!(m, hex_mesh(&s, &faces, &UniformSize(0.3), &opts).unwrap());
    }
}

#[test]
fn a_capped_hemisphere_is_not_mapped_as_a_full_sphere() {
    let points = [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]];
    let triangles = [[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 1], [1, 3, 2], [1, 4, 3]];
    let surface = BoundarySurface::new(&points, &triangles, &[0; 6], &SurfaceOptions::default()).unwrap();
    let faces = [Some(Surface::Sphere { center: [0.0; 3], radius: 1.0 })];
    let opts = HexOptions { method: HexMethod::Mapped, ..HexOptions::default() };
    let error = hex_mesh(&surface, &faces, &UniformSize(0.3), &opts).unwrap_err();
    assert!(error.to_string().contains("does not enclose its centre"), "{error}");
}

/// Sphere geometry error converges as the surface grid is refined. Linear and quadratic
/// isoparametric hexes approximate a smooth surface at second and fourth order respectively.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn mapped_sphere_volume_converges_for_both_element_orders() {
    let (surface, faces) = seamed_sphere(1.0, 96, 48);
    let exact = 4.0 * std::f64::consts::PI / 3.0;
    for quadratic in [false, true] {
        let opts = HexOptions { method: HexMethod::Mapped, quadratic, ..HexOptions::default() };
        let mut errors = Vec::new();
        for size in [0.4, 0.2, 0.1] {
            let mesh = hex_mesh(&surface, &faces, &UniformSize(size), &opts).unwrap();
            let error = (mesh.report.volume - exact).abs();
            println!("quadratic {quadratic}, size {size}, volume error {error:e}, quality {}", mesh.report.min_scaled_jacobian);
            if let Some(previous) = errors.last() {
                assert!(error < *previous, "volume error {error:e} did not improve from {previous:e}");
            }
            errors.push(error);
        }
        let rate = (errors[1] / errors[2]).log2();
        let expected = if quadratic { 4.0 } else { 2.0 };
        assert!((rate - expected).abs() < 0.5, "quadratic {quadratic}: convergence order {rate}, errors {errors:?}");
    }
}

/// A hex mesh of a curved body: valid, conforming, its volume the faceted boundary's within the
/// chords' share.
fn check_curved(m: &HexMesh, s: &BoundarySurface) {
    assert!(m.report.gate.passed(), "{}", m.report.description);
    assert_conforming(m);
    assert!(m.report.min_scaled_jacobian > 0.2, "{}", m.report.min_scaled_jacobian);
    assert!((m.report.volume - s.volume()).abs() < 2e-2 * s.volume(), "{} vs {}", m.report.volume, s.volume());
}

/// A 6 × 10 rectangle swept along a line, a 90° bend of radius 40 and a line: its two sides
/// across the bend's plane are a plane, a cylinder and a plane each, the other two one plane
/// each. Returns the surface and the faces' surfaces (tags: 0 bottom, 1 top, 2 start, 3 end,
/// 4–6 inner side, 7–9 outer side).
fn bent_bar() -> (BoundarySurface, Vec<Option<Surface>>) {
    let (w, h, r, l, n) = (6.0, 10.0, 40.0, 30.0, 16usize);
    // Stations: the centreline point, the unit direction outward from the bend centre, and the
    // segment (0 first line, 1 bend, 2 second line) up to the next station.
    let mut stations: Vec<([f64; 2], [f64; 2], usize)> = vec![([-l, -r], [0.0, -1.0], 0)];
    for k in 0..=n {
        let a = -std::f64::consts::FRAC_PI_2 + std::f64::consts::FRAC_PI_2 * k as f64 / n as f64;
        stations.push(([r * a.cos(), r * a.sin()], [a.cos(), a.sin()], if k < n { 1 } else { 2 }));
    }
    stations.push(([r, l], [1.0, 0.0], 2));
    let mut pts: Vec<[f64; 3]> = Vec::new();
    // Per station: inner bottom, outer bottom, outer top, inner top.
    for (c, d, _) in &stations {
        let (i, o) = ([c[0] - d[0] * w / 2.0, c[1] - d[1] * w / 2.0], [c[0] + d[0] * w / 2.0, c[1] + d[1] * w / 2.0]);
        pts.extend([[i[0], i[1], 0.0], [o[0], o[1], 0.0], [o[0], o[1], h], [i[0], i[1], h]]);
    }
    let id = |k: usize, j: u32| (4 * k) as u32 + j;
    let (mut tris, mut tags) = (Vec::new(), Vec::new());
    let mut quad = |q: [u32; 4], outward: [f64; 3], tag: u32| {
        let p = |v: u32| pts[v as usize];
        let nrm = cross(sub(p(q[2]), p(q[0])), sub(p(q[3]), p(q[1])));
        let q = if dot(nrm, outward) > 0.0 { q } else { [q[3], q[2], q[1], q[0]] };
        tris.extend([[q[0], q[1], q[2]], [q[0], q[2], q[3]]]);
        tags.extend([tag, tag]);
    };
    let last = stations.len() - 1;
    for k in 0..last {
        let (_, d, seg) = stations[k];
        let (_, d1, _) = stations[k + 1];
        let mid = [(d[0] + d1[0]) / 2.0, (d[1] + d1[1]) / 2.0, 0.0];
        quad([id(k, 0), id(k + 1, 0), id(k + 1, 1), id(k, 1)], [0.0, 0.0, -1.0], 0);
        quad([id(k, 3), id(k, 2), id(k + 1, 2), id(k + 1, 3)], [0.0, 0.0, 1.0], 1);
        quad([id(k, 0), id(k, 3), id(k + 1, 3), id(k + 1, 0)], [-mid[0], -mid[1], 0.0], 4 + seg as u32);
        quad([id(k, 1), id(k + 1, 1), id(k + 1, 2), id(k, 2)], mid, 7 + seg as u32);
    }
    quad([id(0, 0), id(0, 1), id(0, 2), id(0, 3)], [-1.0, 0.0, 0.0], 2);
    quad([id(last, 0), id(last, 1), id(last, 2), id(last, 3)], [0.0, 1.0, 0.0], 3);
    let s = BoundarySurface::new(&pts, &tris, &tags, &SurfaceOptions::default()).unwrap();
    let plane = |point: [f64; 3], normal: [f64; 3]| Some(Surface::Plane { point, normal });
    let cyl = |radius: f64| Some(Surface::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0], radius });
    let faces = vec![
        plane([0.0; 3], [0.0, 0.0, -1.0]),
        plane([0.0, 0.0, h], [0.0, 0.0, 1.0]),
        plane([-l, 0.0, 0.0], [-1.0, 0.0, 0.0]),
        plane([0.0, l, 0.0], [0.0, 1.0, 0.0]),
        plane([0.0, -r + w / 2.0, 0.0], [0.0, 1.0, 0.0]),
        cyl(r - w / 2.0),
        plane([r - w / 2.0, 0.0, 0.0], [-1.0, 0.0, 0.0]),
        plane([0.0, -r - w / 2.0, 0.0], [0.0, -1.0, 0.0]),
        cyl(r + w / 2.0),
        plane([r + w / 2.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
    ];
    (s, faces)
}

/// A rectangle swept round a bend sweeps one to one: each side that runs straight, round the
/// bend and straight again is one linking side, though it is three faces.
#[test]
fn a_bar_bent_round_a_corner_sweeps_one_to_one() {
    let (s, faces) = bent_bar();
    let opts = HexOptions { method: HexMethod::Sweep, ..HexOptions::default() };
    let plan = hex_plan(&s, &faces, &UniformSize(2.0), &opts).unwrap();
    let sweep = plan.iter().find(|p| p.method == HexMethod::Sweep).unwrap();
    assert!(sweep.found.is_ok(), "{:?}", sweep.found);
    let m = hex_mesh(&s, &faces, &UniformSize(2.0), &opts).unwrap();
    assert_eq!(m.report.method, HexMethod::Sweep);
    assert!(m.report.gate.passed(), "{}", m.report.description);
    assert_conforming(&m);
    assert!(m.report.min_scaled_jacobian > 0.5, "{}", m.report.min_scaled_jacobian);
}

/// A cross-section's round regions on held nodes, a disk of 16 and an annulus of 16 round 16,
/// come out all quadrilaterals, quad-dominant or all-quad: the butterfly and the mapped ring.
#[test]
fn round_section_regions_are_all_quadrilaterals() {
    let ring = |r: f64, n: usize, ccw: bool| -> Vec<[f64; 2]> {
        (0..n)
            .map(|k| {
                let a = std::f64::consts::TAU * k as f64 / n as f64 * if ccw { 1.0 } else { -1.0 };
                [r * a.cos(), r * a.sin()]
            })
            .collect()
    };
    let opts = crate::quad::QuadOptions::default();
    for all_quad in [false, true] {
        let disk = super::section::shell_region(&[closed(ring(3.0, 16, true))], all_quad, &opts).unwrap();
        assert!(disk.tris.is_empty() && !disk.quads.is_empty(), "disk, all_quad {all_quad}: {} triangles", disk.tris.len());
        let annulus = super::section::shell_region(&[closed(ring(5.0, 16, true)), closed(ring(2.0, 16, false))], all_quad, &opts).unwrap();
        assert!(annulus.tris.is_empty() && !annulus.quads.is_empty(), "annulus, all_quad {all_quad}: {} triangles", annulus.tris.len());
    }
}

/// A cross-section's flange region on held nodes, a rim of 27 elements round a bore of 8 a third
/// its radius (all-quad, so 54 and 16 nodes with the midpoints): the ring steps down to the bore
/// by transition templates, all quadrilaterals.
#[test]
fn a_held_flange_section_region_is_a_stepped_ring() {
    let ring = |r: f64, n: usize, ccw: bool| -> Vec<[f64; 2]> {
        (0..n)
            .map(|k| {
                let a = std::f64::consts::TAU * k as f64 / n as f64 * if ccw { 1.0 } else { -1.0 };
                [r * a.cos(), r * a.sin()]
            })
            .collect()
    };
    let m = super::section::shell_region(&[closed(ring(9.0, 54, true)), closed(ring(3.0, 16, false))], true, &crate::quad::QuadOptions::default())
        .unwrap();
    assert!(m.tris.is_empty() && !m.quads.is_empty(), "{} triangles", m.tris.len());
}

/// A loop of points as one closed side, its polyline its own nodes.
fn closed(mut pts: Vec<[f64; 2]>) -> Vec<super::section::Side> {
    if let Some(&p0) = pts.first() {
        pts.push(p0);
    }
    vec![super::section::Side { nodes: pts.clone(), geometry: pts }]
}

/// An extruded L's section is cut on its lattice into three mapped blocks.
#[test]
fn an_extruded_l_section_is_three_mapped_blocks() {
    let l = [[0.0, 0.0], [60.0, 0.0], [60.0, 10.0], [10.0, 10.0], [10.0, 60.0], [0.0, 60.0]];
    let s = prism(&l, 0.0, 30.0);
    for elements in [SweepElements::HexDominant, SweepElements::HexOnly] {
        let opts = HexOptions { method: HexMethod::Extrude, elements, ..HexOptions::default() };
        let m = hex_mesh(&s, &[], &UniformSize(4.0), &opts).unwrap();
        let text = m.report.description.to_string();
        assert!(text.contains("3 regions (3 structured, 0 free)"), "{elements:?}: {text}");
        assert!(m.report.min_scaled_jacobian > 0.99, "{elements:?}: {}", m.report.min_scaled_jacobian);
        check(&m, 33000.0);
    }
}

/// A quarter torus of round bar (bend radius 20, bar radius 5, its wall in four quarters round
/// the bar, its ends two caps) sweeps from cap to cap with its section carried rigidly round the
/// bend: every layer's worst scaled Jacobian is the first layer's within 0.02 (the layers differ
/// only by where the tessellation's chords fall).
#[test]
fn a_bent_bar_keeps_its_section_round_the_bend() {
    let (rb, r, nphi, nalpha) = (20.0, 5.0, 24usize, 32usize);
    let quarter = std::f64::consts::FRAC_PI_2;
    let mut g = Revolved { pts: Vec::new(), tris: Vec::new(), tags: Vec::new() };
    for i in 0..=nphi {
        let phi = quarter * i as f64 / nphi as f64;
        for j in 0..nalpha {
            let a = angle(j, nalpha);
            let rho = rb + r * a.cos();
            g.pts.push([rho * phi.cos(), rho * phi.sin(), r * a.sin()]);
        }
    }
    let id = |i: usize, j: usize| (i * nalpha + j % nalpha) as u32;
    let (c0, c1) = (g.pts.len() as u32, g.pts.len() as u32 + 1);
    g.pts.push([rb, 0.0, 0.0]);
    g.pts.push([0.0, rb, 0.0]);
    for i in 0..nphi {
        for j in 0..nalpha {
            let (phi, a) = (quarter * (i as f64 + 0.5) / nphi as f64, std::f64::consts::TAU * (j as f64 + 0.5) / nalpha as f64);
            let out = [a.cos() * phi.cos(), a.cos() * phi.sin(), a.sin()];
            g.tri([id(i, j), id(i + 1, j), id(i + 1, j + 1)], out);
            g.tri([id(i, j), id(i + 1, j + 1), id(i, j + 1)], out);
            let face = (4 * j / nalpha) as u32;
            g.tags.extend([face, face]);
        }
    }
    for j in 0..nalpha {
        g.tri([c0, id(0, j), id(0, j + 1)], [0.0, -1.0, 0.0]);
        g.tri([c1, id(nphi, j), id(nphi, j + 1)], [-1.0, 0.0, 0.0]);
        g.tags.extend([4, 5]);
    }
    let s = g.surface(&[]);
    let opts = HexOptions { method: HexMethod::Sweep, elements: SweepElements::HexOnly, ..HexOptions::default() };
    let size = UniformSize(2.0);
    let m = hex_mesh(&s, &[], &size, &opts).unwrap();
    assert_eq!(m.report.method, HexMethod::Sweep, "{}", m.report.description);
    let layers = hex_sweep_preview(&s, &[], &size, &opts).unwrap().layers;
    // Each hexahedron's layer, by its centre's angle round the bend.
    let mut worst = vec![f64::INFINITY; layers];
    for e in 0..m.element_count() {
        let xyz: Vec<P> = m.element(e).unwrap().iter().map(|&v| m.nodes[v as usize]).collect();
        let c = xyz.iter().fold([0.0; 3], |s, p| [s[0] + p[0] / 8.0, s[1] + p[1] / 8.0, s[2] + p[2] / 8.0]);
        let layer = ((c[1].atan2(c[0]) / quarter * layers as f64).floor() as usize).min(layers - 1);
        let sj = crate::quality::element_quality(ElementKind::Hex8, &xyz).unwrap().get(crate::quality::Metric::ScaledJacobian).unwrap();
        worst[layer] = worst[layer].min(sj);
    }
    for (j, &w) in worst.iter().enumerate() {
        assert!(w >= worst[0] - 0.02, "layer {j}: {w} against the first layer's {}: {worst:?}", worst[0]);
    }
}

/// A held side of a section region: its nodes, and its geometry (its nodes when straight).
fn held_side(nodes: Vec<[f64; 2]>, geometry: Option<Vec<[f64; 2]>>) -> super::section::Side {
    let geometry = geometry.unwrap_or_else(|| nodes.clone());
    super::section::Side { nodes, geometry }
}

/// `n` pieces of the counter-clockwise arc about `c` from `from` to `to`, and its geometry of 17
/// points: its ends are `from` and `to` exactly, the points its neighbouring sides share.
fn held_arc(c: [f64; 2], from: [f64; 2], to: [f64; 2], n: usize) -> super::section::Side {
    let r = (from[0] - c[0]).hypot(from[1] - c[1]);
    let a0 = (from[1] - c[1]).atan2(from[0] - c[0]);
    let mut a1 = (to[1] - c[1]).atan2(to[0] - c[0]);
    if a1 <= a0 {
        a1 += std::f64::consts::TAU;
    }
    let points = |count: usize| -> Vec<[f64; 2]> {
        (0..=count)
            .map(|k| match k {
                0 => from,
                k if k == count => to,
                k => {
                    let a = a0 + (a1 - a0) * k as f64 / count as f64;
                    [c[0] + r * a.cos(), c[1] + r * a.sin()]
                }
            })
            .collect()
    };
    held_side(points(n), Some(points(16)))
}

/// The smallest corner (degrees) of the polygon `p`.
fn least_corner(p: &[[f64; 2]]) -> f64 {
    let n = p.len();
    (0..n)
        .map(|k| {
            let (a, b, c) = (p[(k + n - 1) % n], p[k], p[(k + 1) % n]);
            let (u, v) = ([a[0] - b[0], a[1] - b[1]], [c[0] - b[0], c[1] - b[1]]);
            let cos = (u[0] * v[0] + u[1] * v[1]) / ((u[0] * u[0] + u[1] * u[1]).sqrt() * (v[0] * v[0] + v[1] * v[1]).sqrt());
            cos.clamp(-1.0, 1.0).acos().to_degrees()
        })
        .fold(180.0, f64::min)
}

/// A free region beside a held fillet of short edges has no corner under 20° (uniform inside lengths once left needles on them).
#[test]
fn a_free_region_beside_short_held_edges_keeps_the_20_degree_rule() {
    // A 30 mm square whose corner at the origin is a fillet of radius 1.5 in four 0.585 mm pieces;
    // its sides graded from them by 0.3 per unit length up to 3 mm, the rest in equal pieces
    // nearest 3 mm.
    let mut d = vec![0.0f64];
    while let Some(&last) = d.last() {
        let step = 0.585 + 0.3 * last;
        if step >= 3.0 {
            break;
        }
        d.push(last + step);
    }
    let last = *d.last().unwrap();
    let pieces = ((28.5 - last) / 3.0).round() as usize;
    d.extend((1..pieces).map(|k| last + (28.5 - last) * k as f64 / pieces as f64));
    d.push(28.5);
    let bottom: Vec<[f64; 2]> = d.iter().map(|&x| [1.5 + x, 0.0]).collect();
    let left: Vec<[f64; 2]> = d.iter().rev().map(|&y| [0.0, 1.5 + y]).collect();
    let right: Vec<[f64; 2]> = (0..=10).map(|k| [30.0, 3.0 * f64::from(k)]).collect();
    let top: Vec<[f64; 2]> = (0..=10).map(|k| [30.0 - 3.0 * f64::from(k), 30.0]).collect();
    let sides = vec![
        held_side(bottom, None),
        held_side(right, None),
        held_side(top, None),
        held_side(left, None),
        held_arc([1.5, 1.5], [0.0, 1.5], [1.5, 0.0], 4),
    ];
    let m = super::section::shell_region(&[sides], false, &crate::quad::QuadOptions::default()).unwrap();
    for t in &m.tris {
        let p = t.map(|v| m.nodes[v as usize]);
        assert!(least_corner(&p) >= crate::shell::POOR_ANGLE, "a triangle {p:?} has a corner of {}°", least_corner(&p));
    }
}

/// A cross-section region of the crank with its root arcs tangent to the spindle boss, at the
/// size the extrusion first tries: the outline's three sides, then the spindle hole's side, nodes
/// and geometry as the section mesher passes them to [`super::section::shell_region`].
#[rustfmt::skip]
const CRANK_REGION: &[(&[[f64; 2]], &[[f64; 2]])] = &[
    // Loop 0, side 0.
    (
        &[
            [10.415835559271505, -31.582932377298533], [9.872622189911372, -30.83262074878408],
            [9.189389268595498, -30.010126737748863], [8.229600556857608, -29.029344939925494],
            [6.843701011908648, -27.88435092898584], [4.835522708696183, -26.648010286893623],
            [1.9615407896606376, -25.532581620349305], [-1.9999999963257713, -25.0], [-5.961540787871966, -25.532581619859513],
            [-8.835522711253137, -26.64801028820264], [-10.843701013068026, -27.884350929832124],
            [-12.229600553272807, -29.029344936582845], [-13.189389276774536, -30.010126746910004],
            [-13.872622195191521, -30.8326207556224], [-14.415835559271503, -31.582932377298533],
        ],
        &[
            [10.415835559271505, -31.582932377298533], [9.391818774204399, -30.241595160289563],
            [8.172941972548013, -28.97678578529971], [5.179835702940633, -26.829959784466183],
            [1.603150113466858, -25.439185831148592], [-2.244195720731781, -25.001987850052387],
            [-5.98637167757939, -25.539403855712123], [-9.299198800341234, -26.89573745405346],
            [-12.054858900088888, -28.86897073495433], [-13.29710430949429, -30.13210082031614],
            [-14.415835559271503, -31.582932377298533],
        ],
    ),
    // Loop 0, side 1.
    (
        &[
            [-14.415835559271503, -31.582932377298533], [-14.945720609827776, -32.4231723068107],
            [-15.560792947984824, -33.58869010093218], [-16.214209717889915, -35.20873272548445],
            [-16.781453833642068, -37.44879977972954], [-16.992151419798216, -40.48517605654257],
            [-16.338047368082712, -44.40685802705468], [-14.280622621907876, -48.613147393275256],
            [-11.014453629858401, -51.989146164557866], [-6.864258097416612, -54.18939720924453],
            [-2.237036056221351, -54.99812701333241], [2.4134315615216932, -54.33602531567814],
            [6.631084183902612, -52.26802289736963],
        ],
        &[
            [-14.415835559271503, -31.582932377298533], [-15.052075291330453, -32.607887271595416],
            [-15.617816650166564, -33.71071787224915], [-16.48979893677763, -36.12111784507985],
            [-16.9464354327476, -38.73348199590086], [-16.93112510241724, -41.43579357010887],
            [-16.429165469833766, -44.09868074435633], [-15.472338969603424, -46.595156001802025],
            [-14.132832222967771, -48.820112371694336], [-12.50872129061396, -50.703587101350536],
            [-8.476989299284446, -53.529545802315596], [-6.018249537993279, -54.451770502274655],
            [-3.3723875215873775, -54.93708647931689], [-0.6601791678646078, -54.94004284256826],
            [1.9872426273279036, -54.460356020196], [4.448861905176673, -53.54297530559512],
            [6.631084183902612, -52.26802289736963],
        ],
    ),
    // Loop 0, side 2.
    (
        &[
            [6.631084183902612, -52.26802289736963], [10.037757388678047, -48.949435571661894],
            [12.232987578651976, -44.73519425007453], [12.983394119832122, -40.70562075492458],
            [12.80366848122447, -37.5810333822061], [12.238294505446813, -35.28078718681144],
            [11.5770589978675, -33.623208567906175], [10.952966997640958, -32.43556704319323],
            [10.415835559271505, -31.582932377298533],
        ],
        &[
            [6.631084183902612, -52.26802289736963], [8.705623773379385, -50.50664644988373],
            [10.485601133410402, -48.31322827410514], [11.872972324843719, -45.704440277022854],
            [12.737016584787629, -42.796487471757075], [12.998003789191662, -39.755291317291864],
            [12.647437938042046, -36.76695780243952], [11.748319206514925, -34.00135690378457],
            [10.415835559271505, -31.582932377298533],
        ],
    ),
    // Loop 1, side 0.
    (
        &[
            [2.0272667579478103, -45.72548010740837], [0.895123485082415, -46.37324564143927],
            [-0.3401853330836708, -46.800368759963675], [-1.6279722772636758, -46.99010696438302],
            [-2.957865420249886, -46.93415415437889], [-4.206133282628831, -46.643265457534994],
            [-5.437409325557033, -46.09788628367025], [-6.48322142321595, -45.37593951513756],
            [-7.425226788431871, -44.42345049639772], [-8.135250736243666, -43.370266814871115],
            [-8.665105321643251, -42.13924543972928], [-8.941883821501568, -40.900138327577736],
            [-8.985362646255565, -39.547552544158975], [-8.788714728509326, -38.29314548513352],
            [-8.371223898032095, -37.10043002478915], [-7.769827702132429, -36.03653077623849],
            [-6.991482445038607, -35.09234241201867], [-6.033121196241892, -34.27864234500029],
            [-4.902394993357055, -33.63006253542977], [-3.666784414563381, -33.201336181618615],
            [-2.3799882401921897, -33.01032125650147], [-1.0493836437183006, -33.064848340290666],
            [0.1987126088481017, -33.354274842901475], [1.4309067933426194, -33.89845277200976],
            [2.4728220691315377, -34.61540505349848], [3.355005538143657, -35.491794626855295],
            [4.0552035161802324, -36.4879478395618], [4.578217533453261, -37.60687357572397],
            [4.900852541009354, -38.82601779943434], [4.997955592945206, -40.16916713382696],
            [4.84980305938468, -41.442289169218384], [4.452952198769251, -42.712822869337316],
            [3.8391027424185182, -43.860683768904295], [3.0195776926634084, -44.87891789102014],
            [2.0272667579478103, -45.72548010740837],
        ],
        &[
            [2.0272667579478103, -45.72548010740837], [-0.3630134204412925, -46.80590000942897],
            [-3.200818175305095, -46.8962334436892], [-5.841068834238979, -45.85202445403624],
            [-7.725480107408344, -44.027266757947785], [-8.805900009428909, -41.63698657955871],
            [-8.896233443689137, -38.79918182469493], [-7.852024454036185, -36.15893116576103],
            [-6.02726675794773, -34.274519892591655], [-3.6369865795586582, -33.19409999057109],
            [-0.7991818246948565, -33.10376655631086], [1.8410688342390271, -34.147975545963845],
            [3.7254801074083925, -35.97273324205227], [4.8059000094289575, -38.36301342044135],
            [4.896233443689186, -41.20081817530516], [3.8520244540362345, -43.84106883423905],
            [2.0272667579478103, -45.72548010740837],
        ],
    ),
];

#[test]
fn the_crank_section_with_tangent_root_arcs_meshes_all_quad() {
    let side = |&(nodes, geometry): &(&[[f64; 2]], &[[f64; 2]])| held_side(nodes.to_vec(), Some(geometry.to_vec()));
    let (outer, hole) = CRANK_REGION.split_at(3);
    let loops = vec![outer.iter().map(side).collect(), hole.iter().map(side).collect()];
    let m = super::section::shell_region(&loops, true, &crate::quad::QuadOptions::default()).unwrap();
    assert!(m.tris.is_empty() && !m.quads.is_empty());
    for q in &m.quads {
        let p = q.map(|v| m.nodes[v as usize]);
        for k in 0..4 {
            let (a, b, c) = (p[(k + 3) % 4], p[k], p[(k + 1) % 4]);
            let turn = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0]);
            assert!(turn > 0.0, "a quadrilateral {p:?} turns over at {b:?}");
        }
    }
}

/// A slot's corner arc keeps an inside edge at its middle node (a quad with two edges on the arc once folded hex20).
#[test]
fn a_slot_corner_arc_keeps_an_inside_edge_at_its_middle_node() {
    // The crank's pocket: x 48 to 130, y -7 to 7, corners of radius 5, counter-clockwise.
    let line = |a: [f64; 2], b: [f64; 2], n: usize| {
        held_side((0..=n).map(|k| [a[0] + (b[0] - a[0]) * k as f64 / n as f64, a[1] + (b[1] - a[1]) * k as f64 / n as f64]).collect(), None)
    };
    let centres = [[125.0, -2.0], [125.0, 2.0], [53.0, 2.0], [53.0, -2.0]];
    let sides = vec![
        line([53.0, -7.0], [125.0, -7.0], 24),
        held_arc(centres[0], [125.0, -7.0], [130.0, -2.0], 4),
        line([130.0, -2.0], [130.0, 2.0], 2),
        held_arc(centres[1], [130.0, 2.0], [125.0, 7.0], 4),
        line([125.0, 7.0], [53.0, 7.0], 24),
        held_arc(centres[2], [53.0, 7.0], [48.0, 2.0], 4),
        line([48.0, 2.0], [48.0, -2.0], 2),
        held_arc(centres[3], [48.0, -2.0], [53.0, -7.0], 4),
    ];
    let m = super::section::shell_region(&[sides], true, &crate::quad::QuadOptions::default()).unwrap();
    assert!(m.tris.is_empty() && !m.quads.is_empty());
    for q in &m.quads {
        let p = q.map(|v| m.nodes[v as usize]);
        for c in centres {
            let on = p.iter().filter(|x| (((x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2)).sqrt() - 5.0).abs() < 1e-9).count();
            assert!(on < 3, "a quadrilateral {p:?} has {on} nodes on the arc about {c:?}");
        }
        // Valid: every corner turns left.
        for k in 0..4 {
            let (a, b, c) = (p[(k + 3) % 4], p[k], p[(k + 1) % 4]);
            let turn = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0]);
            assert!(turn > 0.0, "a quadrilateral {p:?} turns over at corner {k}");
        }
    }
}
