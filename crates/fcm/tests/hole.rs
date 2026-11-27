//! Where the grid sits: the stress at a hole over positions of the grid.
//!
//! The exact stress does not know where the grid starts, and the top and the bottom of a hole
//! in a plate pulled along x carry the same stress. So the spread of σ_xx over those two points
//! and over six grid positions is an error of the solution with no reference needed, and it is
//! the honest accuracy of a stress peak at a resolution: one grid position tells little.
//!
//! What it shows (`where_the_grid_sits`): the stress at a hole falls to a third within one
//! radius; a cell as large as the radius carries that peak in one polynomial, and the value at
//! the hole then depends on where the cell's faces fall: ± 10 %, 6.5 % and 3 % at degrees 3, 4
//! and 5 with one cell a radius, ± 4 % and 0.7 % at degrees 3 and 4 with two, ± 0.8 % at degree
//! 3 with four. A grid that is the same everywhere needs two cells a radius of the smallest
//! stressed feature at degree 4.
//!
//! The stress itself is checked against Kirsch's closed form in `benchmarks.rs`.

mod common;

use common::{AT_Z0, AT_Z1, OUTER_A, OUTER_B, ring, slide};
use fieldcraft_fcm::{Load, Material, Options, solve};
use fieldcraft_solver::Limits;

/// A whole plate of half width 8 with a hole of radius 1 (no support near the hole) on grids
/// that differ only in their start: the spread of σ_xx over the top and the bottom of the hole,
/// half the range over the mean, for each cell size and degree. It narrows with the degree on
/// the same cells and with the cell size at the same degree, and with two cells a radius at
/// degree 4 or four at degree 3 it is within 2 %, the tolerance the oracle's Kirsch plate has
/// for this stress (`tests/oracle/kirsch-plate`).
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
