//! Standard benchmarks on the grid: the published targets of problems the oracle also runs
//! (`tests/oracle`), each solved over several cell sizes or degrees and asserted against its
//! target, within the tolerance the oracle's case of the same problem has and for the same
//! reason. Along each sequence of degrees the error must fall. A solve that fails, fails the
//! test. The shapes are generated in code as tessellated surfaces.
//!
//! The grid of these tests is uniform, so a hole is resolved by the degree alone: on cells as
//! large as its radius Kirsch's values are met from degree 7 on. The orders of convergence are
//! measured where the solution is smooth and known in closed form, on Lamé's cylinder
//! (`tests/lame.rs`).
//!
//! - **Kirsch's plate with a hole** (G. Kirsch, Z. VDI 42:797–807, 1898; Timoshenko and Goodier,
//!   *Theory of Elasticity*, 3rd ed., 1970): a quarter of a 60 × 60 plate with a hole of radius 1
//!   in tension. The stress at the top of the hole is 3 times the remote stress, at its side −1
//!   times. Solved in plane strain (the in-plane stresses of this problem do not depend on the
//!   elastic constants), one cell thick. Tolerances 2 % and 3 %: the values are those of an
//!   infinite plate, which the finite one exceeds by a few tenths of a per cent.
//! - **NAFEMS LE1**, the elliptic membrane (NAFEMS, *The Standard NAFEMS Benchmarks*, TNSB Rev. 3,
//!   1990): σ_yy = 92.7 MPa at D (2, 0). Half the 0.1 m thickness, with the mid-plane a symmetry
//!   plane, as the oracle's case models it. Tolerance 1 %: the target is published to three
//!   figures.
//! - **MacNeal–Harder straight and curved cantilevers** (R. H. MacNeal, R. L. Harder, *A proposed
//!   standard set of problems to test finite element accuracy*, Finite Elem. Anal. Des. 1:3–20,
//!   1985, Table 3): tip displacements under unit tip loads. Tolerance 2 %, within which the
//!   paper grades an element A (its page 14).
//! - **MacNeal–Harder thick-walled cylinder** (the same paper): the radial displacement of the
//!   bore as Poisson's ratio approaches one half, against Lamé's closed form, within the same
//!   2 % from degree 3 on. At ν = 0.4999 and degrees 4 and 5 the default fictitious stiffness
//!   leaves the system singular to working precision, and the solver raises it a hundred times
//!   and says so ([`fieldcraft_fcm::Stats::fictitious`]).
//!
//! Kirsch's plate and LE1 are also solved with local refinement (`Options::refine`): a coarse
//! grid whose cells are divided at the hole, or towards the end of the ellipse where it is
//! curved most, as far as the limit of the degree asks (`Options::turn_limit`, which comes from
//! another case: `tests/turning.rs`). They meet the same tolerances at degrees 3 and 4.

mod common;

use std::time::Instant;

use common::{AT_X0, AT_Y0, AT_Z0, AT_Z1, INNER, OUTER_A, OUTER_B, X_HI, X_LO, block, quarter_tube, slide, strip};
use fieldcraft_fcm::{Basis, Load, Material, Options, Solution, Support, solve};
use fieldcraft_mesh::surface::BoundarySurface;
use fieldcraft_solver::Limits;

const OFF_GRID: [f64; 3] = [0.37, 0.21, 0.43];
/// More levels of refinement than any of these cases takes: the cells are divided until they
/// resolve the surface, and no further ([`divided_until_resolved`] asserts it).
const LEVELS: usize = 5;

/// Solve; a solve that fails, fails the test.
fn run(case: &str, surface: &BoundarySurface, material: &Material, supports: &[Support], loads: &[Load], options: &Options) -> (Solution, String) {
    let started = Instant::now();
    let solution = solve(surface, material, supports, loads, options, &Limits::default())
        .unwrap_or_else(|e| panic!("{case}: cell {}, degree {}: {e}", options.cell_size, options.degree));
    // With refinement, the cells of each level.
    let levels = if options.refine > 0 { format!(", cells by level {:?}", solution.stats.levels) } else { String::new() };
    let run = format!(
        "{case}: cell {}, degree {}{levels}: {} unknowns, {:.1} s",
        options.cell_size,
        options.degree,
        solution.stats.unknowns,
        started.elapsed().as_secs_f64()
    );
    (solution, run)
}

/// The levels a cell of the size `cell` is divided by until the surface, of the radius of
/// curvature `radius` where it is curved most, turns across it by no more than the limit of
/// the degree and the basis (`Options::turn_limit`).
fn levels_to_resolve(cell: f64, radius: f64, degree: usize, basis: Basis) -> usize {
    let limit = Options { degree, basis, ..Options::new(cell) }.turn_limit();
    (0..LEVELS).find(|level| cell / f64::from(1u32 << level) <= limit * radius).unwrap_or(LEVELS)
}

/// With [`LEVELS`] allowed, the cells are divided until they resolve the surface, and no
/// further: there are cells of the level `deepest`, none of a level beyond it, and no cell is
/// left across which the surface turns more than the limit.
fn divided_until_resolved(case: &str, solution: &Solution, deepest: usize) {
    let stats = &solution.stats;
    assert!(
        deepest < LEVELS && stats.levels[deepest] > 0 && stats.levels[deepest + 1..].iter().all(|cells| *cells == 0) && stats.turning_cells == 0,
        "{case}: cells by level {:?}, {} cells the surface still turns across; the deepest level should be {deepest}",
        stats.levels,
        stats.turning_cells
    );
}

/// The error of `value` as a fraction of `target`.
fn error(value: f64, target: f64) -> f64 {
    (value - target) / target
}

/// Along a sequence of rising degrees the error falls, and the last one is within `tolerance`.
fn converges(what: &str, errors: &[f64], tolerance: f64) {
    for pair in errors.windows(2) {
        assert!(pair[1].abs() < pair[0].abs(), "{what}: the error rises from {:+.2e} to {:+.2e}", pair[0], pair[1]);
    }
    let last = errors.last().copied().unwrap_or(f64::INFINITY);
    assert!(last.abs() < tolerance, "{what}: {last:+.2e} is not within {tolerance}");
}

fn percent(value: f64, target: f64) -> String {
    format!("{value:.5e} ({:+.2} % of {target})", 100.0 * (value - target) / target)
}

/// A quarter turn in `segments` steps: (cos, sin), exact at both ends.
fn turn(i: usize, segments: usize) -> (f64, f64) {
    if i == 0 {
        (1.0, 0.0)
    } else if i == segments {
        (0.0, 1.0)
    } else {
        let t = std::f64::consts::FRAC_PI_2 * i as f64 / segments as f64;
        (libm::cos(t), libm::sin(t))
    }
}

/// A quarter of a square plate of half width 30 with a hole of radius 1, pulled along x, in
/// plane strain: the errors of σ_xx at the top of the hole (of 3) and of σ_yy at its side (of
/// −1), for each cell size, degree and number of levels of refinement.
fn kirsch(basis: Basis, cases: &[(f64, usize, usize)]) -> Vec<[f64; 2]> {
    const SEGMENTS: usize = 128;
    let half = 30.0;
    let material = Material { young: 1000.0, poisson: 0.3, density: 0.0 };
    let mut errors = Vec::new();
    for &(cell, degree, refine) in cases {
        // Plane strain: one cell thick, with both faces on grid planes.
        let at = 0.5 * cell;
        let surface = strip(
            SEGMENTS,
            cell,
            |i| {
                let (c, s) = turn(i, SEGMENTS);
                // The outer curve is the square's boundary along the same ray.
                let outer = match i.cmp(&(SEGMENTS / 2)) {
                    std::cmp::Ordering::Less => [half, half * s / c],
                    std::cmp::Ordering::Equal => [half, half],
                    std::cmp::Ordering::Greater => [half * c / s, half],
                };
                ([c, s], outer)
            },
            |i| if i < SEGMENTS / 2 { OUTER_A } else { OUTER_B },
        );
        let supports = [slide(AT_X0, 0), slide(AT_Y0, 1), slide(AT_Z0, 2), slide(AT_Z1, 2)];
        let loads = [Load::Traction { face: OUTER_A, traction: [1.0, 0.0, 0.0] }];
        // The grid is off the part in x and y.
        let options = Options { degree, basis, refine, offset: [0.37, 0.21, 0.0], ..Options::new(cell) };
        let (solution, run) = run("kirsch", &surface, &material, &supports, &loads, &options);
        if refine > 0 {
            // The hole has the radius 1.
            divided_until_resolved(&run, &solution, levels_to_resolve(cell, 1.0, degree, basis));
        }
        let top = solution.stress([0.0, 1.0, at]).unwrap()[0];
        let side = solution.stress([1.0, 0.0, at]).unwrap()[1];
        println!("{run}; σ_xx at the top of the hole {}, σ_yy at its side {}", percent(top, 3.0), percent(side, -1.0));
        errors.push([error(top, 3.0), error(side, -1.0)]);
    }
    errors
}

/// Cells as large as the hole's radius resolve it by the degree: the errors fall from degree 5
/// to 7, where both stresses are within the tolerances (the trunk space, whose system fits the
/// limits at these degrees).
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn kirsch_plate_with_a_hole() {
    let errors = kirsch(Basis::Trunk, &[(1.0, 5, 0), (1.0, 6, 0), (1.0, 7, 0)]);
    converges("σ_xx at the top of the hole", &errors.iter().map(|e| e[0]).collect::<Vec<f64>>(), 0.02);
    converges("σ_yy at the side of the hole", &errors.iter().map(|e| e[1]).collect::<Vec<f64>>(), 0.03);
}

/// The same plate with local refinement (`Options::refine`): cells as large as the hole's
/// radius and twice as large, divided at the hole as far as their degree asks. A uniform grid
/// of this plate cannot have the four cells a radius degree 3 needs (the system would not
/// fit); divided at the hole only, both stresses are within the tolerances.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn kirsch_plate_with_a_hole_refined() {
    for [top, side] in kirsch(Basis::Tensor, &[(1.0, 3, LEVELS), (1.0, 4, LEVELS), (2.0, 3, LEVELS), (2.0, 4, LEVELS)]) {
        assert!(top.abs() < 0.02 && side.abs() < 0.03, "σ_xx at the top of the hole {top:+.2e}, σ_yy at its side {side:+.2e}");
    }
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn nafems_le1_elliptic_membrane() {
    const SEGMENTS: usize = 96;
    let material = Material { young: 210_000.0, poisson: 0.3, density: 0.0 };
    let surface = strip(
        SEGMENTS,
        0.05,
        |i| {
            let (c, s) = turn(i, SEGMENTS);
            ([2.0 * c, s], [3.25 * c, 2.75 * s])
        },
        |_| OUTER_A,
    );
    let supports = [slide(AT_X0, 0), slide(AT_Y0, 1), slide(AT_Z0, 2)];
    // 10 MPa pulling outward on the outer ellipse.
    let loads = [Load::Pressure { face: OUTER_A, pressure: -10.0 }];
    for cell in [0.5, 0.25] {
        let mut errors = Vec::new();
        for degree in [3, 4, 5] {
            let options = Options { degree, offset: OFF_GRID, ..Options::new(cell) };
            let (solution, run) = run("le1", &surface, &material, &supports, &loads, &options);
            let stress = solution.stress([2.0, 0.0, 0.0]).unwrap()[1];
            println!("{run}; σ_yy at D {} MPa", percent(stress, 92.7));
            errors.push(error(stress, 92.7));
        }
        converges(&format!("σ_yy at D on cells of {cell}"), &errors, 0.01);
    }
    // With local refinement: the inner ellipse has the radius of curvature 0.5 at D and 4 at
    // its other end, so the cells are divided towards D, as far as their degree asks. The
    // membrane is three cells of 0.5 wide; on cells of 1, one or two across it, dividing the
    // cells at D does not make up for the rest and degree 3 is 1.1 % low.
    for (cell, degree) in [(0.5, 3), (0.5, 4)] {
        let options = Options { degree, refine: LEVELS, offset: OFF_GRID, ..Options::new(cell) };
        let (solution, run) = run("le1, refined", &surface, &material, &supports, &loads, &options);
        divided_until_resolved(&run, &solution, levels_to_resolve(cell, 0.5, degree, Basis::Tensor));
        let stress = solution.stress([2.0, 0.0, 0.0]).unwrap()[1];
        println!("{run}; σ_yy at D {} MPa", percent(stress, 92.7));
        assert!(error(stress, 92.7).abs() < 0.01, "cells of {cell} divided, degree {degree}: σ_yy at D {stress}");
    }
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn macneal_harder_straight_cantilever() {
    let material = Material { young: 1.0e7, poisson: 0.3, density: 0.0 };
    let surface = block([0.0; 3], [6.0, 0.2, 0.1]);
    let supports = [Support { face: X_LO, fixed: [true; 3], value: [0.0; 3] }];
    for (cell, degree) in [(1.0, 2), (1.0, 3), (1.0, 4), (1.0, 5), (0.5, 3), (0.5, 4)] {
        let options = Options { degree, offset: OFF_GRID, ..Options::new(cell) };
        let mut line = String::new();
        for (name, axis, target) in [("extension", 0, 3.0e-5), ("in-plane", 1, 0.1081), ("out-of-plane", 2, 0.4321)] {
            let mut force = [0.0; 3];
            force[axis] = 1.0;
            let (solution, run) = run("straight", &surface, &material, &supports, &[Load::Force { face: X_HI, force }], &options);
            if line.is_empty() {
                line = run;
            }
            let tip = solution.displacement([6.0, 0.1, 0.05]).unwrap()[axis];
            line += &format!("; {name} {}", percent(tip, target));
            assert!(error(tip, target).abs() < 0.02, "cell {cell}, degree {degree}, {name}: {tip} against {target}");
        }
        println!("{line}");
    }
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn macneal_harder_curved_cantilever() {
    let material = Material { young: 1.0e7, poisson: 0.25, density: 0.0 };
    let surface = quarter_tube(4.12, 4.32, 0.1, 96);
    // Clamped where it meets the plane y = 0; the tip is in the plane x = 0.
    let supports = [Support { face: AT_Y0, fixed: [true; 3], value: [0.0; 3] }];
    for (cell, degree) in [(1.0, 3), (1.0, 4), (1.0, 5), (0.5, 3), (0.5, 4)] {
        let options = Options { degree, offset: OFF_GRID, ..Options::new(cell) };
        let mut line = String::new();
        for (name, axis, target) in [("in-plane", 1, 0.08734), ("out-of-plane", 2, 0.5022)] {
            let mut force = [0.0; 3];
            force[axis] = 1.0;
            let (solution, run) = run("curved", &surface, &material, &supports, &[Load::Force { face: AT_X0, force }], &options);
            if line.is_empty() {
                line = run;
            }
            let tip = solution.displacement([0.0, 4.22, 0.05]).unwrap()[axis];
            line += &format!("; {name} {}", percent(tip, target));
            assert!(error(tip, target).abs() < 0.02, "cell {cell}, degree {degree}, {name}: {tip} against {target}");
        }
        println!("{line}");
    }
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn macneal_harder_thick_cylinder_near_incompressible() {
    let (a, b) = (3.0, 9.0);
    let surface = quarter_tube(a, b, 1.0, 64);
    let supports = [slide(AT_X0, 0), slide(AT_Y0, 1), slide(AT_Z0, 2), slide(AT_Z1, 2)];
    let loads = [Load::Pressure { face: INNER, pressure: 1.0 }];
    for poisson in [0.49, 0.499, 0.4999] {
        let material = Material { young: 1000.0, poisson, density: 0.0 };
        // Just inside the facets of the bore, where Lamé's displacement is evaluated too.
        let r = 1.001 * a;
        let exact = (1.0 + poisson) / material.young * (a * a / (b * b - a * a)) * ((1.0 - 2.0 * poisson) * r + b * b / r);
        for degree in 2..=5 {
            let options = Options { degree, offset: OFF_GRID, ..Options::new(3.0) };
            // Where the default fictitious stiffness leaves the system singular to working
            // precision, the solver raises it (`Options::fictitious`) and says so in its stats.
            let (solution, run) = run(&format!("thick cylinder, ν = {poisson}"), &surface, &material, &supports, &loads, &options);
            let q = std::f64::consts::FRAC_1_SQRT_2;
            let u = solution.displacement([r * q, r * q, 0.5]).unwrap();
            let radial = (u[0] + u[1]) * q;
            println!("{run}; fictitious stiffness {:.1e}; radial displacement of the bore {}", solution.stats.fictitious, percent(radial, exact));
            assert!(solution.stats.fictitious >= Options::FICTITIOUS);
            // Degree 2 locks as the material becomes incompressible (8 % low at ν = 0.4999).
            if degree >= 3 {
                assert!(error(radial, exact).abs() < 0.02, "ν = {poisson}, degree {degree}: {radial} against {exact}");
            }
        }
    }
}
