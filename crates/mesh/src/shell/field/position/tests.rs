use super::super::tests::{cylinder, grid, sphere, square};
use super::*;
use crate::shell::field::{GRAIN, cross_field};

fn input<'a>(points: &'a [P], triangles: &'a [[u32; 3]], curve_edges: &'a [(u32, u32, u32)]) -> FieldInput<'a> {
    FieldInput { points, triangles, curve_edges, corners: &[], nodes: &[] }
}

/// How far `x` is from a whole number.
fn off_whole(x: f64) -> f64 {
    (x - x.round()).abs()
}

#[test]
fn a_square_with_straight_sides_gets_the_lattice_of_its_corners() {
    let (points, tris, curves) = square();
    let h = 0.25;
    let f = fields(&input(&points, &tris, &curves), &FieldOptions::default(), h).unwrap();
    assert_eq!(f.position.positions.len(), points.len());
    for (p, v) in f.position.positions.iter().zip(&points) {
        // Every lattice is the one through the corners: whole steps from the origin.
        assert!(off_whole(p[0] / h) < 1e-3 && off_whole(p[1] / h) < 1e-3 && p[2].abs() < 1e-12, "{p:?} for {v:?}");
        // And the vertex's own lattice point is the one nearest it.
        assert!((p[0] - v[0]).abs() <= 0.5 * h + 1e-3 * h && (p[1] - v[1]).abs() <= 0.5 * h + 1e-3 * h, "{p:?} for {v:?}");
    }
    assert_eq!(f.position.report.stopped, 0, "{:?}", f.position.report);
}

#[test]
fn corners_hold_their_point_and_curves_their_line_exactly() {
    let (points, tris, curves) = square();
    let f = fields(&input(&points, &tris, &curves), &FieldOptions::default(), 0.3).unwrap();
    let n = 12;
    for (i, j) in [(0, 0), (n, 0), (0, n), (n, n)] {
        let v = j * (n + 1) + i;
        assert_eq!(f.position.positions[v], points[v], "corner {v}");
    }
    // The bottom side is the line y = 0, the left x = 0.
    for k in 1..n {
        assert_eq!(f.position.positions[k][1], 0.0, "bottom {k}");
        assert_eq!(f.position.positions[k * (n + 1)][0], 0.0, "left {k}");
    }
}

#[test]
fn a_declared_corner_on_no_curve_holds_its_point() {
    let points = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
    // A number past the last vertex is no corner.
    let input = FieldInput { points: &points, triangles: &[[0, 1, 2]], curve_edges: &[], corners: &[0, 9], nodes: &[] };
    for max_sweeps in [0, 100] {
        let f = fields(&input, &FieldOptions { max_sweeps, ..FieldOptions::default() }, 1.0).unwrap();
        assert_eq!(f.position.positions[0], points[0], "{max_sweeps} sweeps");
        assert_eq!(f.cross.report.corners, 1);
        assert!(!f.cross.constrained[0]);
    }
}

#[test]
fn a_cylinder_s_rows_follow_its_end_circles() {
    let (points, tris, curves) = cylinder();
    // The height 2 is five steps, so both end circles are isolines of one lattice.
    let h = 0.4;
    let f = fields(&input(&points, &tris, &curves), &FieldOptions::default(), h).unwrap();
    for (p, v) in f.position.positions.iter().zip(&points) {
        assert!(off_whole(p[2] / h) < 0.02, "{p:?} for {v:?}");
    }
    // The end circles are lattice lines exactly: their vertices' points stay at their height.
    for (p, v) in f.position.positions.iter().zip(&points) {
        if v[2] == 0.0 || v[2] == 2.0 {
            assert!((p[2] - v[2]).abs() < 1e-12, "{p:?} for {v:?}");
        }
    }
}

#[test]
fn the_cross_field_is_the_one_cross_field_makes() {
    let (points, tris, curves) = cylinder();
    let options = FieldOptions::default();
    let f = fields(&input(&points, &tris, &curves), &options, 0.4).unwrap();
    assert_eq!(f.cross, cross_field(&input(&points, &tris, &curves), &options).unwrap());
}

#[test]
fn the_same_input_gives_the_same_field_on_any_thread_count() {
    // Large enough that a colour phase spans several parallel blocks.
    let (points, tris) = sphere(5);
    assert!(points.len() > 4 * GRAIN);
    let run = || fields(&input(&points, &tris, &[]), &FieldOptions::default(), 0.05).unwrap();
    let (one, again, four) =
        (fieldcraft_parallel::with_threads(1, run), fieldcraft_parallel::with_threads(1, run), fieldcraft_parallel::with_threads(4, run));
    let bits = |f: &Fields| -> Vec<u64> { f.position.positions.iter().flatten().chain([&f.position.report.change]).map(|x| x.to_bits()).collect() };
    assert_eq!(bits(&one), bits(&again));
    assert_eq!(bits(&one), bits(&four));
}

#[test]
fn every_point_is_in_its_tangent_plane_near_its_vertex() {
    let (points, tris) = sphere(3);
    let h = 0.2;
    let f = fields(&input(&points, &tris, &[]), &FieldOptions::default(), h).unwrap();
    for ((p, v), n) in f.position.positions.iter().zip(&points).zip(&f.cross.normals) {
        let d = sub(*p, *v);
        assert!(dot(d, *n).abs() < 1e-12, "off the plane: {p:?}");
        // The nearest lattice point is within half a cell's diagonal.
        assert!(dot(d, d).sqrt() <= h * std::f64::consts::FRAC_1_SQRT_2 + 1e-12, "{p:?} for {v:?}");
    }
}

#[test]
fn neighbouring_lattices_on_a_flat_grid_agree() {
    // A sheared grid with no curves: the lattices still settle into one.
    let (points, tris) = grid(10, 10, false, |i, j| [i as f64 * 0.1 + 0.03 * j as f64, j as f64 * 0.1, 0.0]);
    let h = 0.15;
    let f = fields(&input(&points, &tris, &[]), &FieldOptions::default(), h).unwrap();
    let (p0, o, n) = (f.position.positions[0], f.cross.directions[0], f.cross.normals[0]);
    for p in &f.position.positions {
        let c = coordinates(*p, p0, o, n, h);
        assert!(off_whole(c[0]) < 1e-2 && off_whole(c[1]) < 1e-2, "{p:?}: {c:?}");
    }
}

#[test]
fn matching_points_of_one_lattice_coincide() {
    let (n, o) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let h = 0.5;
    // Two vertices of one plane whose lattice points are three and one steps apart.
    let (a, b) = matching_points(([0.1, 0.1, 0.0], n, o, [0.0, 0.0, 0.0]), ([0.4, 0.2, 0.0], n, [0.0, 1.0, 0.0], [1.5, 0.5, 0.0]), h);
    assert_eq!(a, b);
    // Near the middle of their edge.
    assert!(sub(a, [0.25, 0.15, 0.0]).iter().all(|x| x.abs() <= h));
}

#[test]
fn hostile_spacings_and_meshes_are_refused_or_survived() {
    let (points, tris, curves) = square();
    let options = FieldOptions::default();
    for h in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e300] {
        assert!(fields(&input(&points, &tris, &curves), &options, h).is_err(), "{h}");
    }
    // More steps across the mesh than elements allowed.
    let small = FieldOptions { max_elements: 1000, ..FieldOptions::default() };
    let e = fields(&input(&points, &tris, &curves), &small, 1e-4).unwrap_err();
    // The spacing is data in the message, so the caller shows it in its own units.
    assert!(matches!(&e, Error::Measured(crate::Kind::Limit, _)), "{e:?}");
    // No sweeps, no triangles, lone points: still a field, no panic.
    let none = FieldOptions { max_sweeps: 0, ..FieldOptions::default() };
    let f = fields(&input(&points, &tris, &curves), &none, 0.25).unwrap();
    assert!(f.position.positions.iter().flatten().all(|x| x.is_finite()));
    let lone = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let f = fields(&input(&lone, &[], &[]), &options, 0.5).unwrap();
    assert_eq!(f.position.positions.len(), 2);
    // Points stacked on one spot (no triangle has area) are survived.
    let stacked = [[0.0; 3]; 3];
    assert!(fields(&input(&stacked, &[[0, 1, 2]], &[]), &options, 0.5).is_ok());
}

#[test]
fn the_gap_between_two_plates_does_not_count_as_lattice_steps() {
    // Two plates of side 1/2, 1024 apart, at spacing 1: half a step across each, 1024 across both.
    let (mut points, mut tris, _) = square();
    points.iter_mut().for_each(|p| *p = scale(*p, 0.5));
    let n = points.len() as u32;
    points.extend(points.clone().iter().map(|p| add(*p, [1024.0, 0.0, 0.0])));
    tris.extend(tris.clone().iter().map(|t| t.map(|v| v + n)));
    let options = FieldOptions { max_elements: 1000, ..FieldOptions::default() };
    assert!(fields(&input(&points, &tris, &[]), &options, 1.0).is_ok());
    // Joined by one long triangle they are one piece, 1024 steps across.
    tris.push([0, n, n + 1]);
    let e = fields(&input(&points, &tris, &[]), &options, 1.0).unwrap_err();
    assert_eq!(e.kind(), Some(crate::Kind::Limit), "{e}");
}

#[test]
fn a_cancelled_command_stops_the_fields() {
    // Cancelled before the call, so the orientation stage stops it; the position stage polls
    // through the same `sweeps`.
    let (points, tris) = sphere(2);
    let progress = fieldcraft_model::progress::Progress::new();
    progress.cancel();
    let out = fieldcraft_model::progress::scoped(Some(progress), || fields(&input(&points, &tris, &[]), &FieldOptions::default(), 0.1));
    assert!(matches!(out, Err(Error::Model(fieldcraft_model::Error::Cancelled))), "{out:?}");
}

#[test]
fn a_cancelled_command_stops_the_fields_without_a_sweep() {
    let (points, tris, curves) = square();
    let options = FieldOptions { max_sweeps: 0, ..FieldOptions::default() };
    assert!(fields(&input(&points, &tris, &curves), &options, 0.25).is_ok());
    let progress = fieldcraft_model::progress::Progress::new();
    progress.cancel();
    fieldcraft_model::progress::scoped(Some(progress), || {
        let cancelled = |r: Result<()>| assert!(matches!(r, Err(Error::Model(fieldcraft_model::Error::Cancelled))), "{r:?}");
        cancelled(cross_field(&input(&points, &tris, &curves), &options).map(|_| ()));
        cancelled(fields(&input(&points, &tris, &curves), &options, 0.25).map(|_| ()));
    });
}

#[test]
fn every_level_s_tangent_planes_hold_their_pins() {
    // A bent patch inside one closed curve, where the mean of a pair's line points and the
    // area-weighted mean of its vertices are different points.
    let points = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 2.0, 0.0], [0.0, 1.0, 1.0]];
    let tris = [[0, 1, 2], [0, 2, 3]];
    let curves = [(0, 1, 0), (1, 2, 0), (2, 3, 0), (0, 3, 0)];
    let prepared = prepare(&input(&points, &tris, &curves), &FieldOptions::default()).unwrap();
    assert!(prepared.levels.len() > 1);
    let mut coarse_lines = 0;
    for (k, (level, _)) in prepared.levels.iter().enumerate() {
        for v in 0..level.len() as u32 {
            match level.pin(v) {
                Pin::Line(c, _) => {
                    coarse_lines += usize::from(k > 0);
                    assert_eq!(level.point(v), c);
                }
                Pin::Point(c) => assert_eq!(level.point(v), c),
                Pin::Free => {}
            }
        }
    }
    assert!(coarse_lines > 0);
}

#[test]
fn a_spacing_below_the_coordinates_rounding_is_refused_not_infinite() {
    // Coincident points far from the origin and the smallest positive spacing: the coarse mean is
    // a rounding step off each point, and that step over the spacing is infinite.
    let points = [[100000000.1, 0.0, 0.0]; 3];
    let tris = [[0, 1, 2]];
    let options = FieldOptions { max_sweeps: 0, ..FieldOptions::default() };
    if let Ok(f) = fields(&input(&points, &tris, &[]), &options, f64::from_bits(1)) {
        assert!(f.position.positions.iter().flatten().all(|c| c.is_finite()), "{:?}", f.position.positions);
    }
}

#[test]
fn a_square_s_lattice_closes_round_every_triangle() {
    let (points, tris, curves) = square();
    let f = fields(&input(&points, &tris, &curves), &FieldOptions::default(), 0.25).unwrap();
    let singular: Vec<_> = tris.iter().filter(|t| f.position_singular(&points, **t)).collect();
    assert!(singular.is_empty(), "{singular:?}");
}
