//! A real part: the filleted L-bracket of the oracle (`tests/oracle/filleted-bracket-fillet-stress`),
//! built by SolidCraft from that case's `design.json` and solved on the grid with no volume mesh.
//!
//! An 8 mm L-bracket with an R6 inside fillet and a hole through each leg. The foot face is
//! clamped and 2 kN in +x act on the top face (steel, E = 210 GPa, ν = 0.3). The oracle's
//! reference is the peak von Mises stress on the fillet face, 213 MPa within 3 %, the
//! mesh-independent value of a four-level study of quadratic tetrahedral meshes (that case's
//! README.md), and the reaction, −2000 N, which equilibrium gives.
//!
//! The numbers here are in the consistent set millimetre, newton, megapascal, the units of the
//! design and of the oracle's recipe.
//!
//! What the peak of one solution is worth shows over several positions of the grid
//! (`the_fillet_stress_over_grid_positions`): the grid is uniform, and the peak of a fillet of
//! 6 mm in a wall of 8 mm moves with where the cells' faces fall, as the stress at a hole does
//! (`tests/hole.rs`). Over six positions it stays within 21 % of the reference on 8 mm cells at
//! degree 3, 14 % at degree 4 and 10 % at degree 5; on 4 mm cells within 5 % at degree 3 and
//! within the oracle's 3 % at degree 4 ([`WITHIN`]; the test prints the ranges). So the
//! accuracy of the peak on a grid is that range, never the value of one position, and the
//! oracle's tolerance is met from two cells through the wall at degree 4.
//!
//! With the cells divided where the surface is curved (`Options::refine`), the 8 mm grid meets
//! the oracle's tolerance at every position: divided twice at degree 3, or once at degree 4
//! (`the_fillet_stress_with_the_cells_divided_at_the_fillet`).

use std::time::Instant;

use fieldcraft_fcm::{Load, Material, Options, Support, solve};
use fieldcraft_geometry::{open_design, script_design};
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_solver::Limits;

const STEEL: Material = Material { young: 210_000.0, poisson: 0.3, density: 7.85e-9 };
const FORCE: f64 = 2000.0;
const REFERENCE: f64 = 213.0;

/// The bracket's boundary at a chordal tolerance, with the tags of its foot, top and fillet
/// faces.
fn bracket(tolerance: f64) -> (BoundarySurface, [u32; 3]) {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/oracle/filleted-bracket-fillet-stress/design.json");
    let script = std::fs::read_to_string(path).unwrap();
    let design = open_design(&script_design(&script).unwrap()).unwrap();
    assert!(design.errors.is_empty(), "{:?}", design.errors);
    let body = design.body("Bracket").unwrap();
    let mesh = body.tessellate(tolerance).unwrap();
    let options = SurfaceOptions { weld_distance: mesh.weld_distance, ..SurfaceOptions::default() };
    let surface = BoundarySurface::new(&mesh.positions, &mesh.triangles, &mesh.tri_face, &options).unwrap();
    let face = |name: &str| body.face_index(name).unwrap();
    (surface, [face("F2:side:l1"), face("F2:side:l5"), face("F3:blend(F2:side:l3|F2:side:l4)")])
}

/// Points all over a face: every triangle of the face divided evenly until no edge is longer
/// than `spacing`, its corners and edges included.
fn samples(surface: &BoundarySurface, face: u32, spacing: f64) -> Vec<[f64; 3]> {
    let mut points = Vec::new();
    for (triangle, tag) in surface.triangles().iter().zip(surface.tri_face()) {
        if *tag != face {
            continue;
        }
        let [a, b, c] = triangle.map(|v| surface.points()[v as usize]);
        let length = |p: [f64; 3], q: [f64; 3]| (0..3).map(|i| (p[i] - q[i]) * (p[i] - q[i])).sum::<f64>().sqrt();
        let steps = (length(a, b).max(length(b, c)).max(length(c, a)) / spacing).ceil().max(1.0) as usize;
        for i in 0..=steps {
            for j in 0..=steps - i {
                let (s, t) = (i as f64 / steps as f64, j as f64 / steps as f64);
                points.push([0, 1, 2].map(|k| a[k] + s * (b[k] - a[k]) + t * (c[k] - a[k])));
            }
        }
    }
    points
}

/// The chordal tolerance of the tessellation, in millimetres.
const TOLERANCE: f64 = 0.01;

/// The spacing of the points the fillet peak is read at, in millimetres: far below the finest
/// cells, so the peak is the largest stress on the face and not the largest at the corners of
/// its facets.
const SAMPLING: f64 = 0.5;

/// The oracle's tolerance for the peak.
const TOLERANCE_OF_THE_ORACLE: f64 = 0.03;

/// Cell size, degree and how far from the reference the fillet peak may lie at any of the grid
/// positions: the claim the module's docs make. The last is the oracle's tolerance. The others
/// are the largest deviations measured (16.6, 10.5, 7.0 and 3.7 %) with a margin on top: the
/// facets of the fillet change with the tessellation, and the peaks with them (with the
/// tessellation of an earlier SolidCraft they were 18.3, 11.6, 7.1 and 3.5 %).
const WITHIN: [(f64, usize, f64); 5] = [(8.0, 3, 0.21), (8.0, 4, 0.14), (8.0, 5, 0.10), (4.0, 3, 0.05), (4.0, 4, TOLERANCE_OF_THE_ORACLE)];

/// Six positions of the grid, in cells: the first has the grid start at the part's corner, so
/// faces of the bracket lie in grid planes.
const POSITIONS: [[f64; 3]; 6] = [[0.0, 0.0, 0.0], [0.37, 0.21, 0.43], [0.11, 0.63, 0.87], [0.71, 0.05, 0.29], [0.5, 0.5, 0.5], [0.93, 0.41, 0.17]];

/// The relative error the reaction may have. Equilibrium holds for the discrete solution
/// whatever the cells, divided or not, so this is the rounding of the solve, with the bound
/// `tests/corpus.rs` has for it: 7e-13 at most with the cells divided at the curved faces.
const REACTION: f64 = 1e-9;

/// The fillet peak at each of the six positions of the grid, for one cell size, degree and number
/// of levels of refinement: the largest von Mises stress over the points all over the fillet,
/// as an application reads it. At every position the foot carries the load, the cells hold the
/// part's volume, the stress is a number at every point, and the cells at the curved faces are
/// divided as often as asked. It prints a line and returns the peaks.
fn peaks(part: &(BoundarySurface, [u32; 3]), on_fillet: &[[f64; 3]], cell: f64, degree: usize, refine: usize) -> Vec<f64> {
    let (surface, [foot, top, _]) = part;
    let supports = [Support { face: *foot, fixed: [true; 3], value: [0.0; 3] }];
    let loads = [Load::Force { face: *top, force: [FORCE, 0.0, 0.0] }];
    let (mut unknowns, mut seconds, mut unbalanced) = (0usize, 0.0f64, 0.0f64);
    let mut peaks = Vec::new();
    for offset in POSITIONS {
        let options = Options { degree, refine, offset, ..Options::new(cell) };
        let started = Instant::now();
        let solution = solve(surface, &STEEL, &supports, &loads, &options, &Limits::default()).unwrap();
        seconds += started.elapsed().as_secs_f64() / POSITIONS.len() as f64;
        let stresses: Vec<f64> = on_fillet.iter().map(|x| solution.von_mises(*x).unwrap()).collect();
        // `f64::max` would pass over a stress that is no number, and an empty face has no peak.
        assert!(!stresses.is_empty() && stresses.iter().all(|stress| stress.is_finite()), "the stress on the fillet, grid at {offset:?}");
        peaks.push(stresses.into_iter().fold(0.0, f64::max));
        let stats = &solution.stats;
        // The cells at the curved faces are divided as often as asked.
        assert!(stats.levels[refine] > 0 && stats.levels[refine + 1..].iter().all(|cells| *cells == 0), "cells by level {:?}", stats.levels);
        unknowns = unknowns.max(stats.unknowns);
        let reaction = solution.reactions.iter().find(|r| r.face == *foot).unwrap().force;
        // Equilibrium holds to rounding, as in the oracle's case; the volume to what the octree
        // leaves in the cells it integrates (`tests/corpus.rs`).
        unbalanced = unbalanced.max((reaction[0] + FORCE).abs() / FORCE);
        assert!((reaction[0] + FORCE).abs() < REACTION * FORCE, "the foot carries the load: {reaction:?}");
        assert!((stats.volume - stats.surface_volume).abs() < 1e-6 * stats.surface_volume, "the cells hold the part's volume");
    }
    let (lowest, highest) = peaks.iter().fold((f64::INFINITY, 0.0f64), |(low, high), peak| (low.min(*peak), high.max(*peak)));
    let [low, high] = [lowest, highest].map(|peak| 100.0 * (peak - REFERENCE) / REFERENCE);
    let shown: Vec<String> = peaks.iter().map(|peak| format!("{peak:.1}")).collect();
    let divided = if refine > 0 { format!(", {refine} levels at the curved faces") } else { String::new() };
    println!(
        "cell {cell} mm, degree {degree}{divided}: up to {unknowns} unknowns, {seconds:.1} s a solve; fillet peak from {lowest:.1} to {highest:.1} MPa ({low:+.1} to {high:+.1} % of {REFERENCE}): {}; the reaction is up to {unbalanced:.1e} of the load off it",
        shown.join(" ")
    );
    peaks
}

/// The largest deviation of the peaks from the reference, and the width of their range, both as
/// fractions of the reference.
fn off_and_width(peaks: &[f64]) -> (f64, f64) {
    let (lowest, highest) = peaks.iter().fold((f64::INFINITY, 0.0f64), |(low, high), peak| (low.min(*peak), high.max(*peak)));
    ((lowest / REFERENCE - 1.0).abs().max((highest / REFERENCE - 1.0).abs()), (highest - lowest) / REFERENCE)
}

/// The fillet peak over six positions of the grid for each cell size and degree. Asserted: the
/// foot carries the load and the cells hold the part's volume at every position; the peak stays
/// within its bound ([`WITHIN`]), which on 4 mm cells at degree 4 is the oracle's tolerance; and
/// the range narrows with the degree on the same cells and with the cell size at the same
/// degree.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn the_fillet_stress_over_grid_positions() {
    let part = bracket(TOLERANCE);
    let on_fillet = samples(&part.0, part.1[2], SAMPLING);
    println!("tessellation at {TOLERANCE} mm: {} triangles, the fillet read at {} points", part.0.triangles().len(), on_fillet.len());
    assert!(!on_fillet.is_empty());
    let mut widths = Vec::new();
    for (cell, degree, within) in WITHIN {
        let (off, width) = off_and_width(&peaks(&part, &on_fillet, cell, degree, 0));
        assert!(off < within, "cell {cell} mm, degree {degree}: {:.1} % off the reference, more than {:.0} %", 100.0 * off, 100.0 * within);
        widths.push(width);
    }
    let [coarse3, coarse4, coarse5, fine3, fine4] = widths[..] else { panic!("five cases: {widths:?}") };
    assert!(coarse3 > coarse4 && coarse4 > coarse5 && fine3 > fine4, "the range narrows with the degree: {widths:?}");
    assert!(coarse3 > fine3 && coarse4 > fine4, "the range narrows with the cell size: {widths:?}");
}

/// Cell size, degree and levels of refinement at which the fillet peak is within the oracle's
/// tolerance at every position of the grid, with the cells divided where the surface is curved
/// (`Options::refine`): 8 mm cells divided twice at degree 3 (2 mm at the fillet, three cells to
/// its radius) and once at degree 4 (4 mm). Measured: −0.3 to +2.1 % and −1.9 to +1.5 %. As
/// many levels as the limits of the degrees ask at the bracket's small holes are more than the
/// direct solver holds, so the levels are given.
const DIVIDED: [(f64, usize, usize); 2] = [(8.0, 3, 2), (8.0, 4, 1)];

/// With the cells divided at the curved faces the 8 mm grid reads the fillet peak within the
/// oracle's tolerance at every position, where undivided it is up to 17 % off: the foot still
/// carries the load, to the rounding of the solve ([`REACTION`]).
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn the_fillet_stress_with_the_cells_divided_at_the_fillet() {
    let part = bracket(TOLERANCE);
    let on_fillet = samples(&part.0, part.1[2], SAMPLING);
    for (cell, degree, refine) in DIVIDED {
        let (off, _) = off_and_width(&peaks(&part, &on_fillet, cell, degree, refine));
        assert!(off < TOLERANCE_OF_THE_ORACLE, "cell {cell} mm, degree {degree}, {refine} levels: {:.1} % off the reference", 100.0 * off);
    }
}
