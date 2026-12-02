//! Where the grid sits: the stress at a hole over positions of the grid.
//!
//! The exact stress does not know where the grid starts, and the top and the bottom of a hole
//! in a plate pulled along x carry the same stress. So the spread of σ_xx over those two points
//! and over six grid positions is an error of the solution with no reference needed, and it is
//! the honest accuracy of a stress peak at a resolution: one grid position tells little.
//!
//! It is not the error against a reference: what every position has in common does not show in
//! a spread. Nothing here says the stress is right, only how much it moves with the grid. This
//! plate has no closed form to hold it against (its faces are 8 radii from the hole's centre,
//! and the values settle near 3.04 where Kirsch's plate without end has 3). The bound of 2 %
//! below is the figure of the oracle's tolerance for this stress, taken as a bound for the
//! spread.
//!
//! What it shows (`where_the_grid_sits`): the stress at a hole falls to a third within one
//! radius; a cell as large as the radius carries that peak in one polynomial, and the value at
//! the hole then depends on where the cell's faces fall: ± 10 %, 6.5 % and 3 % at degrees 3, 4
//! and 5 with one cell a radius, ± 4 % and 0.7 % at degrees 3 and 4 with two, ± 0.8 % at degree
//! 3 with four. A grid that is the same everywhere needs two cells a radius of the smallest
//! stressed feature at degree 4.
//!
//! Refining only there does as well (`fieldcraft_fcm::Options::refine`,
//! `where_the_refined_grid_sits`): cells of the hole's radius divided at the hole, twice at
//! degree 3 and once at degree 4, spread by less than the same 2 %, as the uniform grid of the
//! same finest cells does (± 0.7 % against ± 0.8 %, and ± 0.6 % against ± 0.7 %).
//!
//! The stress itself is held against closed forms elsewhere: Kirsch's on a plate of half width
//! 30 in `benchmarks.rs`, and Goodier's at a cavity, at every grid position, in `turning.rs`.

mod common;

use common::{AT_Z0, AT_Z1, OUTER_A, OUTER_B, ring, slide};
use fieldcraft_fcm::{Basis, Load, MAX_REFINE, Material, Options, solve};
use fieldcraft_solver::Limits;

/// A whole plate of half width 8 with a hole of radius 1 (no support near the hole) on grids
/// that differ only in their start: the spread of σ_xx over the top and the bottom of the hole,
/// half the range over the mean, for each cell size and degree. It narrows with the degree on
/// the same cells and with the cell size at the same degree, and with two cells a radius at
/// degree 4 or four at degree 3 it is below 2 %, the figure of the tolerance the oracle's
/// Kirsch plate has for this stress (`tests/oracle/kirsch-plate`), here a bound for the spread.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn where_the_grid_sits() {
    const N: usize = 512;
    let half = 8.0;
    let (left, bottom) = (8u32, 9u32);
    let material = Material { young: 1000.0, poisson: 0.3, density: 0.0 };
    let mut spreads = Vec::new();
    for (cell, degree) in [(1.0, 3), (1.0, 4), (1.0, 5), (0.5, 3), (0.5, 4), (0.25, 3)] {
        let surface = ring(
            N,
            cell,
            |i| {
                let t = 2.0 * std::f64::consts::PI * i as f64 / N as f64;
                let (c, s) = (libm::cos(t), libm::sin(t));
                let m = c.abs().max(s.abs());
                ([c, s], [half * (c / m), half * (s / m)])
            },
            |a, b| {
                if a[0] == half && b[0] == half {
                    OUTER_A
                } else if a[0] == -half && b[0] == -half {
                    left
                } else if a[1] == -half && b[1] == -half {
                    bottom
                } else {
                    OUTER_B
                }
            },
        );
        let supports = [slide(left, 0), slide(bottom, 1), slide(AT_Z0, 2), slide(AT_Z1, 2)];
        let loads = [Load::Traction { face: OUTER_A, traction: [1.0, 0.0, 0.0] }];
        let (mut lowest, mut highest) = (f64::INFINITY, 0.0f64);
        for offset in [[0.0, 0.0, 0.0], [0.0, 0.21, 0.0], [0.37, 0.21, 0.0], [0.37, 0.9, 0.0], [0.9, 0.1, 0.0], [0.9, 0.5, 0.0]] {
            let options = Options { degree, offset, ..Options::new(cell) };
            let s = solve(&surface, &material, &supports, &loads, &options, &Limits::default()).unwrap();
            for y in [1.0, -1.0] {
                let stress = s.stress([0.0, y, 0.5 * cell]).unwrap()[0];
                // The spread below means nothing for a stress that is not the tension it is.
                assert!(stress.is_finite() && stress > 0.0, "cell {cell}, degree {degree}, grid at {offset:?}: σ_xx {stress} at the hole");
                (lowest, highest) = (lowest.min(stress), highest.max(stress));
            }
        }
        let spread = (highest - lowest) / (highest + lowest);
        println!(
            "cell {cell}, degree {degree}: σ_xx at the hole from {lowest:.3} to {highest:.3} over six grid positions (± {:.1} %)",
            100.0 * spread
        );
        spreads.push(spread);
    }
    let [coarse3, coarse4, coarse5, middle3, middle4, fine3] = spreads[..] else { panic!("six cases: {spreads:?}") };
    assert!(coarse3 > coarse4 && coarse4 > coarse5 && middle3 > middle4, "the spread narrows with the degree: {spreads:?}");
    assert!(coarse3 > middle3 && middle3 > fine3 && coarse4 > middle4, "the spread narrows with the cell size: {spreads:?}");
    assert!(middle4 < 0.02 && fine3 < 0.02, "two cells a radius at degree 4, four at degree 3: {spreads:?}");
}

/// Where the grid sits, with local refinement (`Options::refine`): the whole plate of
/// `where_the_grid_sits` on cells as large as the hole's radius, divided once and twice at the
/// hole, against uniform grids. The spread of σ_xx at the top and the bottom of the hole over
/// the same six grid positions is printed with the unknowns and the time of a solve. A grid of
/// one cell a radius, divided at the hole only, spreads by less than 2 % as the uniform grid
/// of the same finest cells does, with a fraction of its unknowns. At degree 4
/// the second level changes nothing: cells of half the radius resolve the hole, and no cell is
/// divided again (asserted at every position: the cells are divided as far as the limit of the
/// degree asks and the levels allow, and no further). The plate is one cell of the grid thick,
/// so the uniform grids have one layer of cells where the divided ones have two or four: a
/// part that is not a plate gains more.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn where_the_refined_grid_sits() {
    const N: usize = 512;
    let half = 8.0;
    let (left, bottom) = (8u32, 9u32);
    let material = Material { young: 1000.0, poisson: 0.3, density: 0.0 };
    let mut spreads = Vec::new();
    let cases = [
        (1.0, 3, 0, 0, Basis::Tensor),
        (1.0, 3, 1, 0, Basis::Tensor),
        (1.0, 3, 2, 0, Basis::Tensor),
        (0.5, 3, 0, 0, Basis::Tensor),
        (0.25, 3, 0, 0, Basis::Tensor),
        (1.0, 4, 0, 0, Basis::Tensor),
        (1.0, 4, 1, 0, Basis::Tensor),
        (1.0, 4, 2, 0, Basis::Tensor),
        (0.5, 4, 0, 0, Basis::Tensor),
        (2.0, 4, 2, 0, Basis::Tensor),
        (2.0, 3, 3, 0, Basis::Tensor),
        // Rounds that follow the solution in place of the levels at the hole.
        (1.0, 3, 0, 2, Basis::Tensor),
        (1.0, 3, 0, 3, Basis::Tensor),
        // The trunk space on the cells divided at the hole.
        (1.0, 3, 2, 0, Basis::Trunk),
        (1.0, 4, 2, 0, Basis::Trunk),
    ];
    for (cell, degree, refine, adapt, basis) in cases {
        // One cell of the grid thick, whatever the cells at the hole.
        let surface = ring(
            N,
            cell,
            |i| {
                let t = 2.0 * std::f64::consts::PI * i as f64 / N as f64;
                let (c, s) = (libm::cos(t), libm::sin(t));
                let m = c.abs().max(s.abs());
                ([c, s], [half * (c / m), half * (s / m)])
            },
            |a, b| {
                if a[0] == half && b[0] == half {
                    OUTER_A
                } else if a[0] == -half && b[0] == -half {
                    left
                } else if a[1] == -half && b[1] == -half {
                    bottom
                } else {
                    OUTER_B
                }
            },
        );
        let supports = [slide(left, 0), slide(bottom, 1), slide(AT_Z0, 2), slide(AT_Z1, 2)];
        let loads = [Load::Traction { face: OUTER_A, traction: [1.0, 0.0, 0.0] }];
        let pull: f64 = (surface.triangles().iter().zip(surface.tri_face()))
            .filter(|(_, tag)| **tag == OUTER_A)
            .map(|(triangle, _)| {
                let [a, b, c] = triangle.map(|v| surface.points()[v as usize]);
                // The loaded face is in a plane x = const: half the cross product's x.
                0.5 * ((b[1] - a[1]) * (c[2] - a[2]) - (b[2] - a[2]) * (c[1] - a[1])).abs()
            })
            .sum();
        let (mut lowest, mut highest) = (f64::INFINITY, 0.0f64);
        let (mut fewest, mut most, mut seconds) = (usize::MAX, 0usize, 0.0f64);
        let mut levels = [0usize; 5];
        for offset in [[0.0, 0.0, 0.0], [0.0, 0.21, 0.0], [0.37, 0.21, 0.0], [0.37, 0.9, 0.0], [0.9, 0.1, 0.0], [0.9, 0.5, 0.0]] {
            let options = Options { degree, offset, refine, adapt, basis, ..Options::new(cell) };
            let started = std::time::Instant::now();
            let s = solve(&surface, &material, &supports, &loads, &options, &Limits::default()).unwrap();
            seconds += started.elapsed().as_secs_f64() / 6.0;
            (fewest, most) = (fewest.min(s.stats.unknowns), most.max(s.stats.unknowns));
            // The left face carries the pull on the loaded one (the right side less the segment
            // at a corner that rounding tags otherwise), and the quadrature of the divided cells
            // gives the plate's volume to the tessellation of the hole.
            let reaction = s.reactions.iter().find(|r| r.face == left).unwrap().force[0];
            assert!((reaction + pull).abs() < 1e-6 * pull, "cell {cell}, degree {degree}, {refine} levels: reaction {reaction} against {pull}");
            assert!((s.stats.volume - s.stats.surface_volume).abs() < 1e-4 * s.stats.surface_volume, "volume {}", s.stats.volume);
            assert_eq!(s.stats.levels.iter().sum::<usize>(), s.stats.inside_cells + s.stats.cut_cells);
            // Every round asked for was solved: none was left out, none found nothing to divide
            // and none ended the rounds by changing nothing. What is said of two rounds and of
            // three below is said of those.
            assert_eq!(
                (s.stats.rounds, s.stats.left_out),
                (adapt, false),
                "cell {cell}, degree {degree}, {adapt} rounds, grid at {offset:?}: {:?}",
                s.stats
            );
            // Without rounds, the cells are divided at the hole as far as the degree asks and
            // the levels allow, and no further: the hole has the radius 1, so a cell resolves it
            // once its size is within the limit of its degree (`Options::turn_limit`). Where the
            // levels end before that, the solution says so.
            if adapt == 0 {
                let limit = Options { degree, basis, ..Options::new(cell) }.turn_limit();
                let asked = (0..=MAX_REFINE).find(|level| cell / f64::from(1u32 << level) <= limit).unwrap();
                let (deepest, by_level) = (refine.min(asked), &s.stats.levels);
                assert!(
                    by_level[deepest] > 0 && by_level[deepest + 1..].iter().all(|cells| *cells == 0),
                    "cell {cell}, degree {degree}, {refine} levels, grid at {offset:?}: cells by level {by_level:?}, the deepest should be {deepest}"
                );
                assert_eq!(s.stats.turning_cells > 0, refine > 0 && refine < asked, "cell {cell}, degree {degree}, {refine} levels: {:?}", s.stats);
            }
            for (total, count) in levels.iter_mut().zip(&s.stats.levels) {
                *total = (*total).max(*count);
            }
            for y in [1.0, -1.0] {
                let stress = s.stress([0.0, y, 0.5 * cell]).unwrap()[0];
                // The spread below means nothing for a stress that is not the tension it is.
                assert!(
                    stress.is_finite() && stress > 0.0,
                    "cell {cell}, degree {degree} ({basis:?}), {refine} levels, {adapt} rounds, grid at {offset:?}: σ_xx {stress} at the hole"
                );
                (lowest, highest) = (lowest.min(stress), highest.max(stress));
            }
        }
        let spread = (highest - lowest) / (highest + lowest);
        println!(
            "cell {cell}, degree {degree} ({basis:?}), {refine} levels, {adapt} rounds: σ_xx at the hole from {lowest:.3} to {highest:.3} over six grid positions (± {:.1} %); {fewest} to {most} unknowns, at most {levels:?} cells by level, {seconds:.1} s a solve",
            100.0 * spread
        );
        spreads.push((spread, most));
    }
    // Divided at the hole as far as the degree asks (twice at degree 3; at degree 4 once, also
    // when two levels are allowed), cells of the radius spread by less than 2 % (the figure of
    // the oracle's tolerance, `tests/oracle/kirsch-plate`; a bound for the spread, and no error
    // against a reference), and so does the uniform grid of the same finest cells: four cells
    // a radius at degree 3, two at degree 4. Measured: ± 0.7 % against
    // ± 0.8 % at degree 3, with a sixth of the unknowns (a quarter is asserted, a loose bound on
    // that), and ± 0.6 % against ± 0.7 % at degree 4, with a third of them (fewer is asserted).
    assert!(spreads[2].0 < 0.02 && spreads[4].0 < 0.02 && spreads[2].1 < spreads[4].1 / 4, "{spreads:?}");
    assert!(spreads[7].0 < 0.02 && spreads[8].0 < 0.02 && spreads[7].1 < spreads[8].1, "{spreads:?}");
    // Rounds that follow the solution ([`Options::adapt`]) follow the strain energy, of which a
    // stress peak holds little. Measured: two of them leave the stress at the hole within
    // ± 8.4 % and three within ± 4.2 %, where two levels at the hole leave it within ± 0.7 %.
    // Asserted: the third round narrows the spread (and above, that each of the solves ran the
    // rounds it was asked for).
    assert!(spreads[12].0 < spreads[11].0, "{spreads:?}");
    // On cells divided at the hole as far as its degree asks (four cells a radius at degrees 3
    // and 4), the trunk space spreads by less than 2 % with fewer unknowns than the tensor
    // product of degree 3 on the same cells. Measured: ± 1.1 % at degree 3 and
    // ± 0.5 % at degree 4, where the tensor product of degree 3 has ± 0.7 %, with 0.30 and
    // 0.54 of its unknowns. Asserted: fewer.
    assert!(spreads[13].0 < 0.02 && spreads[13].1 < spreads[2].1, "{spreads:?}");
    assert!(spreads[14].0 < 0.02 && spreads[14].1 < spreads[2].1, "{spreads:?}");
}
