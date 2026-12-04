//! Theory: Lamé's thick-walled cylinder under internal pressure, in plane strain.
//!
//! A tube with inner radius a and outer radius b under the internal pressure p has
//! σ_r = A (1 − b²/r²), σ_θ = A (1 + b²/r²) with A = p a² / (b² − a²), and in plane strain the
//! radial displacement u_r = (1 + ν)/E · A ((1 − 2ν) r + b²/r) (S. P. Timoshenko, J. N. Goodier,
//! *Theory of Elasticity*, 3rd ed., McGraw-Hill 1970, the thick-walled cylinder).
//!
//! The model is a quarter of the tube with sliding supports on its two cuts and on both ends.
//! Its curved faces cut the cells at every angle, so this is the case the quadrature of cut cells
//! and the Nitsche supports on them have to get right. The surface is a tessellation, 32 flat
//! strips to the quarter circle, whose own error (a sagitta of 3e-4 of the radius) is below the
//! tolerances here.

mod common;

use common::{AT_X0, AT_Y0, AT_Z0, AT_Z1, INNER, eta2, quarter_tube, work_apart};
use fieldcraft_fcm::{Load, Material, Options, Solution, Solver, Support, solve};
use fieldcraft_solver::Limits;

const STEEL: Material = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
const INNER_RADIUS: f64 = 0.1;
const OUTER_RADIUS: f64 = 0.2;
const LENGTH: f64 = 0.05;
const PRESSURE: f64 = 100e6;

fn tube(options: &Options) -> Solution {
    tube_within(options, &Limits::default()).unwrap()
}

fn tube_within(options: &Options, limits: &Limits) -> Result<Solution, fieldcraft_fcm::Error> {
    let loads = [Load::Pressure { face: INNER, pressure: PRESSURE }];
    solve(&quarter_tube(INNER_RADIUS, OUTER_RADIUS, LENGTH, 32), &STEEL, &sliding(), &loads, options, limits)
}

/// The sliding supports on the tube's two cuts and on both its ends.
fn sliding() -> [Support; 4] {
    [
        Support { face: AT_X0, fixed: [true, false, false], value: [0.0; 3] },
        Support { face: AT_Y0, fixed: [false, true, false], value: [0.0; 3] },
        Support { face: AT_Z0, fixed: [false, false, true], value: [0.0; 3] },
        Support { face: AT_Z1, fixed: [false, false, true], value: [0.0; 3] },
    ]
}

/// The largest errors of the radial displacement (relative to its value at the bore) and of the
/// hoop and radial stress (relative to the hoop stress at the bore) over points in the wall.
fn errors(solution: &Solution) -> (f64, f64) {
    let (a, b) = (INNER_RADIUS, OUTER_RADIUS);
    let scale = PRESSURE * a * a / (b * b - a * a);
    let radial = |r: f64| (1.0 + STEEL.poisson) / STEEL.young * scale * ((1.0 - 2.0 * STEEL.poisson) * r + b * b / r);
    let hoop_at_bore = scale * (1.0 + b * b / (a * a));
    let (mut displacement, mut stress) = (0.0f64, 0.0f64);
    for fraction in [0.02, 0.25, 0.5, 0.75, 0.98] {
        let r = a + fraction * (b - a);
        for degrees in [5.0f64, 30.0, 45.0, 70.0, 85.0] {
            let (sin, cos) = (libm::sin(degrees.to_radians()), libm::cos(degrees.to_radians()));
            let x = [r * cos, r * sin, 0.4 * LENGTH];
            let u = solution.displacement(x).unwrap();
            let s = solution.stress(x).unwrap();
            displacement = displacement.max((u[0] * cos + u[1] * sin - radial(r)).abs() / radial(a));
            // The stress in the polar axes: σ_r = n·σ·n, σ_θ = t·σ·t.
            let sigma_r = s[0] * cos * cos + s[1] * sin * sin + 2.0 * s[3] * sin * cos;
            let sigma_t = s[0] * sin * sin + s[1] * cos * cos - 2.0 * s[3] * sin * cos;
            stress = stress.max((sigma_r - scale * (1.0 - b * b / (r * r))).abs() / hoop_at_bore);
            stress = stress.max((sigma_t - scale * (1.0 + b * b / (r * r))).abs() / hoop_at_bore);
        }
    }
    (displacement, stress)
}

fn report(name: &str, solution: &Solution) -> (f64, f64) {
    let volume = std::f64::consts::FRAC_PI_4 * (OUTER_RADIUS * OUTER_RADIUS - INNER_RADIUS * INNER_RADIUS) * LENGTH;
    let (displacement, stress) = errors(solution);
    let stats = &solution.stats;
    // The pressure on the bore pushes the quarter outward: p a L along each of x and y, which
    // the two cuts take.
    let force = PRESSURE * INNER_RADIUS * LENGTH;
    let reaction = |face: u32, i: usize| solution.reactions.iter().find(|r| r.face == face).unwrap().force[i];
    println!(
        "{name}: cells {:?} ({} inside, {} cut), {} unknowns, {} points, volume error {:.2e}, smallest fraction {:.2e}, displacement error {displacement:.2e}, stress error {stress:.2e}, reactions {:.4} {:.4} of p a L",
        stats.cells,
        stats.inside_cells,
        stats.cut_cells,
        stats.unknowns,
        stats.quadrature_points,
        (stats.volume - volume).abs() / volume,
        stats.smallest_fraction,
        -reaction(AT_X0, 0) / force,
        -reaction(AT_Y0, 1) / force
    );
    (displacement, stress)
}

/// Four cells of degree 2 across the quarter: a coarse check that stays in the trunk gate.
#[test]
fn a_coarse_grid_is_within_a_few_per_cent() {
    let options = Options { degree: 2, depth: 1, ..Options::new(0.1) };
    let solution = tube(&options);
    let (displacement, stress) = report("degree 2", &solution);
    assert!(displacement < 0.05, "displacement error {displacement:.3e}");
    assert!(stress < 0.25, "stress error {stress:.3e}");
}

/// The tube solved by the iteration ([`Solver::Iterate`]): cells that a curved surface cuts,
/// with cells divided at the bore and by rounds that follow the solution. Where it stops for
/// its tolerance η², the fictitious stiffness, the work of its loads is as near the
/// factorization's as the stop puts it ([`work_apart`]: the stop is about the energy of the
/// system, not the part's strain energy), and the reaction of each cut holds the pressure's
/// push to η. The last case ends in a round whose system is so small that the steps it is
/// allowed run out, and it is factored after all: its rounds end with the unknowns and levels
/// of the factorization's, and it is held to n ε κ of it, with n the unknowns, ε the rounding
/// unit and κ the condition number the iteration measured. That κ is the preconditioned
/// system's, the one number there is: a check of this case, and no bound of a
/// factorization's rounding.
#[test]
fn the_iteration_finds_the_tube_as_the_factorization_does() {
    let force = PRESSURE * INNER_RADIUS * LENGTH;
    for (name, options, gives_way) in [
        ("degree 2", Options { degree: 2, depth: 1, ..Options::new(0.025) }, false),
        ("degree 3, a level at the bore", Options { degree: 3, depth: 1, refine: 1, ..Options::new(0.1) }, false),
        ("degree 2, a level and a round", Options { degree: 2, depth: 1, refine: 1, adapt: 1, ..Options::new(0.1) }, true),
    ] {
        let factored = tube(&Options { solver: Solver::Factor, ..options });
        let iterated = tube(&Options { solver: Solver::Iterate, ..options });
        let (direct, found) = (report(&format!("{name}, factored"), &factored), report(&format!("{name}, iterated"), &iterated));
        let stats = &iterated.stats;
        println!(
            "{name}: {} steps, condition {:.1}, estimate {:.1e}, refactored {}, errors {found:?} against {direct:?}",
            stats.iterations, stats.iteration_condition, stats.iteration_error, stats.refactored
        );
        let tolerance = eta2(stats);
        assert!(stats.iterations > 0 && stats.refactored == gives_way && gives_way == (stats.iteration_error > tolerance), "{name}: {stats:?}");
        assert_eq!(stats.iterated, !gives_way, "{name}: {stats:?}");
        assert_eq!((stats.unknowns, stats.levels, stats.rounds), (factored.stats.unknowns, factored.stats.levels, factored.stats.rounds), "{name}");
        let energy = (iterated.strain_energy - factored.strain_energy).abs() / factored.strain_energy;
        if gives_way {
            let rounding = stats.unknowns as f64 * f64::EPSILON * stats.iteration_condition;
            assert!(energy <= rounding, "{name}: the strain energies are {energy:.1e} apart, rounding {rounding:.1e}");
            assert!((found.0 - direct.0).abs() <= rounding && (found.1 - direct.1).abs() <= rounding, "{name}: {found:?} against {direct:?}");
        } else {
            let (short, allowed) = work_apart(&factored.stats, stats);
            assert!(short.abs() <= allowed, "{name}: the work is short by {short:.1e}, allowed {allowed:.1e} (strain energies {energy:.1e} apart)");
            for face_axis in [(AT_X0, 0), (AT_Y0, 1)] {
                let push = -iterated.reactions.iter().find(|r| r.face == face_axis.0).unwrap().force[face_axis.1];
                assert!((push - force).abs() <= tolerance.sqrt() * force, "{name}: reaction {push} of {force}");
            }
        }
    }
}

/// The change between two degrees on the same cells is the convergence indicator: it falls as
/// the degree rises, and its energy part tracks the error to the closed form.
#[test]
fn the_change_between_degrees_falls_as_the_solution_converges() {
    let solve_at = |degree: usize| tube(&Options { degree, ..Options::new(0.1) });
    let solutions = [solve_at(1), solve_at(2), solve_at(3), solve_at(4)];
    // Points through the wall, off the supports.
    let mut points = Vec::new();
    for fraction in [0.02, 0.25, 0.5, 0.75, 0.98] {
        for degrees in [5.0f64, 30.0, 45.0, 70.0, 85.0] {
            let r = INNER_RADIUS + fraction * (OUTER_RADIUS - INNER_RADIUS);
            points.push([r * libm::cos(degrees.to_radians()), r * libm::sin(degrees.to_radians()), 0.4 * LENGTH]);
        }
    }
    let same = solutions[2].change_from(&solutions[2], &points);
    assert_eq!((same.strain_energy, same.peak_von_mises, same.von_mises, same.points), (0.0, 0.0, 0.0, points.len()));
    // A point outside the part counts for nothing.
    assert_eq!(solutions[2].change_from(&solutions[1], &[[10.0, 10.0, 10.0]]).points, 0);
    let mut previous = (f64::INFINITY, f64::INFINITY);
    for pair in solutions.windows(2) {
        let change = pair[1].change_from(&pair[0], &points);
        let (_, stress) = errors(&pair[1]);
        println!(
            "change to the next degree: strain energy {:+.2e}, peak von Mises {:+.2e}, von Mises anywhere {:.2e}; stress error to Lamé {stress:.2e}",
            change.strain_energy, change.peak_von_mises, change.von_mises
        );
        assert_eq!(change.points, points.len());
        assert!(change.strain_energy.abs() < previous.0 && change.von_mises < previous.1, "{change:?} after {previous:?}");
        previous = (change.strain_energy.abs(), change.von_mises);
    }
    assert!(previous.0 < 5e-3 && previous.1 < 0.05, "degree 3 to 4: {previous:?}");
}

/// Raising the degree on the same four cells: the error falls by about a decade from degree 1
/// to 2 and from 2 to 3, to a few tenths of a per cent at degree 4.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn the_error_falls_with_the_degree() {
    let mut previous = f64::INFINITY;
    for degree in 1..=4 {
        let options = Options { degree, depth: 1, ..Options::new(0.1) };
        let (displacement, stress) = report(&format!("degree {degree}"), &tube(&options));
        assert!(displacement < previous, "degree {degree}: displacement error {displacement:.3e} after {previous:.3e}");
        previous = displacement;
        if degree == 4 {
            assert!(displacement < 0.005, "displacement error {displacement:.3e}");
            assert!(stress < 0.02, "stress error {stress:.3e}");
        }
    }
}

/// The trunk space on the same four cells: degree for degree it has fewer unknowns and a larger
/// error than the tensor product, and reaches the tensor product's accuracy at degree 4 with
/// two more degrees and fewer unknowns.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn the_trunk_space_converges_with_fewer_unknowns() {
    let tensor = tube(&Options { degree: 4, depth: 1, ..Options::new(0.1) });
    let (tensor_displacement, tensor_stress) = report("tensor product, degree 4", &tensor);
    let mut previous = f64::INFINITY;
    for degree in 2..=6 {
        let solution = tube(&Options { degree, depth: 1, basis: fieldcraft_fcm::Basis::Trunk, ..Options::new(0.1) });
        let (displacement, stress) = report(&format!("trunk, degree {degree}"), &solution);
        assert!(displacement < previous, "degree {degree}: displacement error {displacement:.3e} after {previous:.3e}");
        previous = displacement;
        if degree == 6 {
            assert!(solution.stats.unknowns < tensor.stats.unknowns);
            assert!(displacement < 2.0 * tensor_displacement && stress < 2.0 * tensor_stress, "{displacement:.3e}, {stress:.3e}");
        }
    }
}

/// A finer grid at degree 3, with the grid moved off the part's corner.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn a_finer_grid_at_degree_three() {
    let options = Options { degree: 3, depth: 1, offset: [0.37, 0.21, 0.43], ..Options::new(0.05) };
    let (displacement, stress) = report("degree 3, cell 0.05", &tube(&options));
    assert!(displacement < 0.005, "displacement error {displacement:.3e}");
    assert!(stress < 0.03, "stress error {stress:.3e}");
}

/// The root mean squares of the errors of the displacement (of the bore's radial displacement)
/// and of the stress (of the bore's hoop stress) over a lattice of 24 × 36 points of the wall
/// at mid-length, every point with the same weight: the radial and the tangential
/// displacement, and the stress in the plane of the section (its radial and its tangential
/// component and its shear, the shear twice, as in the norm of the tensor). A sampled
/// measure, which stands for the L2 norms that the orders of convergence refer to; it is no
/// integral over the wall, and the components along the axis are not in it.
fn mean_errors(solution: &Solution) -> (f64, f64) {
    let (a, b) = (INNER_RADIUS, OUTER_RADIUS);
    let scale = PRESSURE * a * a / (b * b - a * a);
    let radial = |r: f64| (1.0 + STEEL.poisson) / STEEL.young * scale * ((1.0 - 2.0 * STEEL.poisson) * r + b * b / r);
    let hoop_at_bore = scale * (1.0 + b * b / (a * a));
    let (mut displacement, mut stress, mut count) = (0.0f64, 0.0f64, 0usize);
    for i in 0..24 {
        let r = a + (i as f64 + 0.5) / 24.0 * (b - a);
        for j in 0..36 {
            let angle = (j as f64 + 0.5) / 36.0 * std::f64::consts::FRAC_PI_2;
            let (sin, cos) = (libm::sin(angle), libm::cos(angle));
            let x = [r * cos, r * sin, 0.5 * LENGTH];
            let (u, s) = (solution.displacement(x).unwrap(), solution.stress(x).unwrap());
            let (along, across) = (u[0] * cos + u[1] * sin - radial(r), u[1] * cos - u[0] * sin);
            displacement += (along * along + across * across) / (radial(a) * radial(a));
            let sigma_r = s[0] * cos * cos + s[1] * sin * sin + 2.0 * s[3] * sin * cos - scale * (1.0 - b * b / (r * r));
            let sigma_t = s[0] * sin * sin + s[1] * cos * cos - 2.0 * s[3] * sin * cos - scale * (1.0 + b * b / (r * r));
            let shear = (s[1] - s[0]) * sin * cos + s[3] * (cos * cos - sin * sin);
            stress += (sigma_r * sigma_r + sigma_t * sigma_t + 2.0 * shear * shear) / (hoop_at_bore * hoop_at_bore);
            count += 1;
        }
    }
    ((displacement / count as f64).sqrt(), (stress / count as f64).sqrt())
}

/// The orders of convergence as the cells are halved, at degrees 1 to 3.
///
/// For a smooth solution the error of a finite element solution of degree p falls as h^(p + 1)
/// in the displacement and as h^p in the stress, both in the L2 norm (B. Szabó,
/// I. Babuška, *Finite Element Analysis*, Wiley 1991, chapter 4). That the cells are cut does
/// not lower them: M. Dauge, A. Düster, E. Rank, *Theoretical and numerical investigation of
/// the finite cell method*, J. Sci. Comput. 65(3):1039–1064, 2015, analyse the finite cell
/// method's convergence, and E. Burman, P. Hansbo, *Fictitious domain finite element methods
/// using cut elements: II. A stabilized Nitsche method*, Appl. Numer. Math. 62(4):328–341,
/// 2012, prove both orders for supports imposed by Nitsche's method on cut elements (with a
/// stabilisation of their own, where this solver has the fictitious stiffness). Lamé's
/// solution is smooth, so the orders observed between two cell
/// sizes, log(e₁ / e₂) / log(h₁ / h₂), with the sampled root mean squares of `mean_errors`
/// standing for the norms, must come to those. They are asserted to within half an order
/// below, between the two finest cell sizes at which the error is still that of the grid:
/// the surface is a tessellation of 512 flat strips to the quarter circle, whose own error, a
/// sagitta of 1.2e-6 of the radius, the displacement at degree 3 reaches on cells of an eighth
/// of the wall. The grid is off the part's faces, so every cell is cut at another
/// position each time the cells are halved, and the orders are those of cut cells.
///
/// Measured (displacement, stress): degree 1: 1.98, 0.98; degree 2: 2.87, 1.87; degree 3:
/// 3.57, 2.78.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn the_error_falls_at_the_order_of_the_degree() {
    let supports = sliding();
    let loads = [Load::Pressure { face: INNER, pressure: PRESSURE }];
    let surface = quarter_tube(INNER_RADIUS, OUTER_RADIUS, LENGTH, FINE_SEGMENTS);
    // The cell sizes whose last two give the order of the displacement, and of the stress.
    for (degree, for_displacement, for_stress) in
        [(1, [0.025, 0.0125], [0.025, 0.0125]), (2, [0.025, 0.0125], [0.025, 0.0125]), (3, [0.05, 0.025], [0.025, 0.0125])]
    {
        let errors = |cell: f64| {
            let options = Options { degree, offset: [0.37, 0.21, 0.43], ..Options::new(cell) };
            let solution = solve(&surface, &STEEL, &supports, &loads, &options, &Limits::default()).unwrap();
            assert_eq!(solution.stats.exact_cells, solution.stats.cut_cells, "every cut cell is integrated from its triangles");
            mean_errors(&solution)
        };
        let order = |cells: [f64; 2], errors: [f64; 2]| (errors[0] / errors[1]).ln() / (cells[0] / cells[1]).ln();
        let displacement = order(for_displacement, for_displacement.map(|cell| errors(cell).0));
        let stress = order(for_stress, for_stress.map(|cell| errors(cell).1));
        println!("degree {degree}: order {displacement:.2} of the displacement, {stress:.2} of the stress");
        let (expected_displacement, expected_stress) = (degree as f64 + 1.0, degree as f64);
        assert!(displacement > expected_displacement - ORDER_MARGIN, "degree {degree}: the displacement converges at order {displacement:.2}");
        assert!(stress > expected_stress - ORDER_MARGIN, "degree {degree}: the stress converges at order {stress:.2}");
    }
}

/// The order at which an error fell from one solution to another, by their unknowns: with N
/// unknowns in three dimensions a uniform grid has cells of a size h ∝ N^(−1/3), so the order
/// is log(e₁ / e₂) / log((N₂ / N₁)^(1/3)).
fn order_by_unknowns(unknowns: [usize; 2], errors: [f64; 2]) -> f64 {
    3.0 * (errors[0] / errors[1]).ln() / (unknowns[1] as f64 / unknowns[0] as f64).ln()
}

/// The tube of `the_error_falls_at_the_order_of_the_degree`, its grid off the part's faces:
/// the unknowns and the mean errors of the displacement and of the stress.
fn fine_tube(options: &Options) -> (usize, (f64, f64)) {
    let loads = [Load::Pressure { face: INNER, pressure: PRESSURE }];
    let surface = quarter_tube(INNER_RADIUS, OUTER_RADIUS, LENGTH, FINE_SEGMENTS);
    let options = Options { offset: [0.37, 0.21, 0.43], ..*options };
    let solution = solve(&surface, &STEEL, &sliding(), &loads, &options, &Limits::default()).unwrap();
    (solution.stats.unknowns, mean_errors(&solution))
}

/// Half an order: what an observed order may be below the theoretical one, in the three tests
/// of orders here.
const ORDER_MARGIN: f64 = 0.5;

/// The flat strips to the quarter circle of the tube those tests solve: a sagitta of 1.2e-6 of
/// the radius.
const FINE_SEGMENTS: usize = 512;

/// The grids of the two tests below: a degree and its cell size.
const BY_DEGREE: [(usize, f64); 3] = [(1, 0.05), (2, 0.1), (3, 0.1)];

/// The orders by the unknowns from the solution `coarse` to the solution `fine`, of the
/// displacement and of the stress, asserted against the orders p + 1 and p of the degree.
fn assert_orders(what: &str, degree: usize, coarse: (usize, (f64, f64)), fine: (usize, (f64, f64))) {
    let unknowns = [coarse.0, fine.0];
    assert!(fine.0 > coarse.0, "degree {degree}, {what}: {unknowns:?} unknowns");
    let (displacement, stress) = (order_by_unknowns(unknowns, [coarse.1.0, fine.1.0]), order_by_unknowns(unknowns, [coarse.1.1, fine.1.1]));
    println!("degree {degree}, {what}, {} to {} unknowns: order {displacement:.2} of the displacement, {stress:.2} of the stress", coarse.0, fine.0);
    assert!(displacement > degree as f64 + 1.0 - ORDER_MARGIN, "degree {degree}, {what}: the displacement converges at order {displacement:.2}");
    assert!(stress > degree as f64 - ORDER_MARGIN, "degree {degree}, {what}: the stress converges at order {stress:.2}");
}

/// Local refinement at the curved faces ([`Options::refine`]) converges at the order of the
/// degree, by the unknowns it spends.
///
/// The orders of a smooth solution are h^(p + 1) in the displacement and h^p in the stress
/// (`the_error_falls_at_the_order_of_the_degree` has the sources), and a uniform grid of N
/// unknowns has h ∝ N^(−1/3). Cells divided only where they are needed must do no worse by
/// their unknowns, or the levels would cost more than a finer grid. The orders are taken from
/// the grid's own cells to two levels, the cells at every curved face divided whatever they
/// resolve, and asserted to within half an order below the theoretical ones. On this tube the
/// wall is one or two cells thick and the levels reach nearly every cell; where they do not,
/// the cells left whole bound the error, and the order falls off with more levels.
///
/// Measured (displacement, stress): degree 1: 2.45, 1.29; degree 2: 4.06, 2.57; degree 3:
/// 5.09, 3.84.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn levels_at_the_curved_faces_converge_at_the_order_of_the_degree() {
    for (degree, cell) in BY_DEGREE {
        let at = |refine: usize| fine_tube(&Options { degree, refine, turn: Some(1e-3), ..Options::new(cell) });
        assert_orders("two levels", degree, at(0), at(2));
    }
}

/// The rounds that follow the solution ([`Options::adapt`]) converge at the order of the
/// degree, by the unknowns they spend.
///
/// An adaptive method that marks by Dörfler's criterion converges at the best rate a mesh of
/// as many cells could reach: N^(−p/d) in the energy norm for a smooth solution in d
/// dimensions, which is the rate of a uniform grid (J. M. Cascón, C. Kreuzer, R. H. Nochetto,
/// K. G. Siebert, *Quasi-optimal convergence rate for an adaptive finite element method*, SIAM
/// J. Numer. Anal. 46(5):2524–2550, 2008; proved for conforming meshes of simplices and a
/// residual estimator, and taken here as what the rounds are held against). In the terms of
/// [`order_by_unknowns`] that is the order p of the stress, and p + 1 of the displacement.
/// The orders are taken from the grid's own cells to six rounds and asserted to within half an
/// order below the theoretical ones. From one round to the next the errors fall unevenly (a
/// round that divides few cells moves them little), so no order is read between two rounds.
///
/// Measured (displacement, stress): degree 1: 2.60, 1.42; degree 2: 4.35, 2.93; degree 3:
/// 5.12, 4.19.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn rounds_converge_at_the_order_of_the_degree() {
    for (degree, cell) in BY_DEGREE {
        let at = |adapt: usize| fine_tube(&Options { degree, adapt, ..Options::new(cell) });
        assert_orders("six rounds", degree, at(0), at(6));
    }
}

/// The relative error the reactions may have. Equilibrium holds for the discrete solution
/// whatever the cells, divided or not, so this is the rounding of the solve, with the bound
/// `tests/corpus.rs` has for it: 5e-15 at most over the tests here.
const REACTION: f64 = 1e-9;

/// How far the reactions of the two cuts are from the pressure on the bore, p a L along each of
/// x and y (the facets of the bore project onto the cuts exactly), as a fraction of it: the
/// larger of the two.
fn unbalanced(solution: &Solution) -> f64 {
    let force = PRESSURE * INNER_RADIUS * LENGTH;
    let off = |face: u32, axis: usize| (solution.reactions.iter().find(|r| r.face == face).unwrap().force[axis] + force).abs() / force;
    off(AT_X0, 0).max(off(AT_Y0, 1))
}

/// Local refinement on the tube: the bore has the radius of one cell, so its cells and those
/// around them are divided, and the coarse grid's error falls. One level is not all that degree
/// 2 asks for at this bore (sixteen cells a radius, four levels), and the solution says so
/// ([`fieldcraft_fcm::Stats::turning_cells`]).
///
/// The orders the errors fall at are asserted on their own
/// (`levels_at_the_curved_faces_converge_at_the_order_of_the_degree`); here, that both fall.
#[test]
fn refinement_at_the_bore_lowers_the_error() {
    let coarse_solution = tube(&Options { degree: 2, depth: 1, ..Options::new(0.1) });
    let coarse = report("degree 2, no refinement", &coarse_solution);
    let solution = tube(&Options { degree: 2, depth: 1, refine: 1, ..Options::new(0.1) });
    let refined = report("degree 2, one level", &solution);
    assert!(solution.stats.levels[1] > 0 && solution.stats.turning_cells > 0, "{:?}", solution.stats);
    assert_eq!((coarse_solution.stats.levels[1], coarse_solution.stats.turning_cells), (0, 0), "{:?}", coarse_solution.stats);
    assert_eq!(solution.stats.levels.iter().sum::<usize>(), solution.stats.inside_cells + solution.stats.cut_cells);
    assert!(refined.0 < coarse.0 && refined.1 < coarse.1, "{refined:?} after {coarse:?}");
    // The cuts still carry the pressure on the bore.
    println!(
        "the reactions are {:.1e} of the pressure's force off it, {:.1e} without refinement",
        unbalanced(&solution),
        unbalanced(&coarse_solution)
    );
    assert!(unbalanced(&solution) < REACTION && unbalanced(&coarse_solution) < REACTION, "{:?}", solution.reactions);
}

/// The tube with one and two levels of refinement at degrees 3 and 4, printed beside the
/// uniform grids: errors, unknowns and time. Asserted: both errors are below those of the grid
/// the refinement starts from.
///
/// Measured against the uniform grid of the same finest cells (displacement error, stress
/// error, unknowns): at degree 3, cells of 0.1 divided twice 3.7e-4, 1.3e-3 and 10 722, cells of
/// 0.025 3.8e-4, 1.2e-3 and 15 960; at degree 4, cells of 0.1 divided once 3.9e-4, 9.9e-4 and
/// 8 700, cells of 0.05 3.8e-4, 1.4e-3 and 8 451. The tube's wall is one cell of 0.1 thick and
/// nearly every cell of the grid is divided (the test prints the cells by level), so on this
/// part there are few unknowns to save.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn refinement_lowers_the_error_at_degrees_three_and_four() {
    let mut errors = Vec::new();
    for (cell, degree, refine) in
        [(0.1, 3, 0), (0.1, 3, 1), (0.1, 3, 2), (0.05, 3, 0), (0.025, 3, 0), (0.1, 4, 0), (0.1, 4, 1), (0.1, 4, 2), (0.05, 4, 0), (0.2, 4, 2)]
    {
        let started = std::time::Instant::now();
        let solution = tube(&Options { degree, refine, offset: [0.37, 0.21, 0.43], ..Options::new(cell) });
        let seconds = started.elapsed().as_secs_f64();
        let found = report(
            &format!("cell {cell}, degree {degree}, {refine} levels, {seconds:.1} s, cells by level {:?}", &solution.stats.levels[..=refine]),
            &solution,
        );
        errors.push(found);
    }
    // Refinement is better than the grid it starts from, in the displacement and in the stress.
    for (start, degree) in [(0, 3), (5, 4)] {
        for refined in [start + 1, start + 2] {
            assert!(errors[refined].0 < errors[start].0 && errors[refined].1 < errors[start].1, "degree {degree}: {errors:?}");
        }
    }
}

/// Refinement that follows the solution ([`Options::adapt`]): with no cell divided for the
/// bore's curvature, each round divides the cells the last solution is least resolved in, and
/// the errors against Lamé's solution are lower after the rounds.
#[test]
fn rounds_that_follow_the_solution_lower_the_error() {
    let grid = |adapt: usize| Options { degree: 2, depth: 1, adapt, ..Options::new(0.1) };
    let mut errors = Vec::new();
    let mut settled = Vec::new();
    for adapt in 0..=6 {
        let solution = tube(&grid(adapt));
        let stats = &solution.stats;
        println!(
            "{adapt} rounds asked: {} done, the last changed the strain energy by {:.2e}, cells by level {:?}",
            stats.rounds, stats.settled, stats.levels
        );
        assert_eq!(stats.rounds, adapt);
        errors.push(report(&format!("degree 2, {adapt} rounds, {} unknowns", stats.unknowns), &solution));
        settled.push(stats.settled);
        // The cuts still carry the pressure on the bore.
        println!("the reactions are {:.1e} of the pressure's force off it", unbalanced(&solution));
        assert!(unbalanced(&solution) < REACTION, "{:?}", solution.reactions);
    }
    // The errors after the rounds are below those of the grid's own cells; the orders they
    // fall at are asserted on their own (`rounds_converge_at_the_order_of_the_degree`).
    assert!(errors[6].0 < errors[0].0 && errors[6].1 < errors[0].1, "{errors:?}");
    // What a round changes is small against the solution, and none without a round: the
    // strain energy changes by 4.8e-3 of itself at most (the second round), asserted within
    // 1e-2. It rises in the first three rounds and falls in the last three.
    assert!(settled[0] == 0.0 && settled[1..].iter().all(|change| change.abs() < 1e-2 && *change != 0.0), "{settled:?}");
}

/// The rounds end once one has moved the solution by no more than [`Options::settle`], as
/// √|ΔU / U| of the strain energy tells it, and a round whose system would be too large is
/// left out: the result is then the solution of the rounds before it, bit for bit.
#[test]
fn the_rounds_end_once_the_solution_has_settled() {
    let grid = |adapt: usize, settle: f64| Options { degree: 2, depth: 1, adapt, settle, ..Options::new(0.1) };
    let same = |a: &Solution, b: &Solution| {
        a.strain_energy.to_bits() == b.strain_energy.to_bits() && a.stats.unknowns == b.stats.unknowns && a.stats.levels == b.stats.levels
    };
    // What each of three rounds moves the solution by.
    let all: Vec<Solution> = (0..=3).map(|adapt| tube(&grid(adapt, 0.0))).collect();
    let moved: Vec<f64> = all.iter().map(|solution| solution.stats.settled.abs().sqrt()).collect();
    println!("the rounds move the solution by {:?} (√|ΔU / U|)", &moved[1..]);
    assert!(moved[0] == 0.0 && moved[1..].iter().all(|m| *m > 0.0 && *m < 0.1), "{moved:?}");
    // Asked to settle within what a round moved it by, the rounds end with that round.
    for last in 1..=3 {
        let Some(ends) = (1..=3).find(|round| moved[*round] <= moved[last]) else { continue };
        let solution = tube(&grid(3, moved[last]));
        assert_eq!(solution.stats.rounds, ends, "settle within {}: {moved:?}", moved[last]);
        assert!(same(&solution, &all[ends]) && !solution.stats.left_out);
    }
    // What a round moves the solution by is no measure of what is left: measured, the three
    // rounds move this tube by 2.5 %, 6.9 % and 1.7 %, the second more than the first (printed
    // above; nothing here depends on it). Asked to settle within less than any of them, the
    // rounds never end early.
    assert_eq!(tube(&grid(3, 0.5 * moved[1..].iter().copied().fold(f64::INFINITY, f64::min))).stats.rounds, 3);
    // A round that does not fit is left out.
    let fits_two = Limits { max_dofs: all[2].stats.unknowns, ..Limits::default() };
    let capped = tube_within(&grid(3, 0.0), &fits_two).unwrap();
    assert!(capped.stats.left_out && capped.stats.rounds == 2 && same(&capped, &all[2]), "{:?}", capped.stats);
    let fits_none = Limits { max_dofs: all[0].stats.unknowns, ..Limits::default() };
    let capped = tube_within(&grid(3, 0.0), &fits_none).unwrap();
    assert!(capped.stats.left_out && capped.stats.rounds == 0 && same(&capped, &all[0]), "{:?}", capped.stats);
    // Not a change to end at.
    for settle in [-0.1, f64::NAN, f64::INFINITY] {
        assert!(matches!(tube_within(&grid(1, settle), &Limits::default()), Err(fieldcraft_fcm::Error::Invalid(_))), "{settle}");
    }
}

/// The same bits on one thread and on several, with rounds that follow the solution.
#[test]
fn the_rounds_do_not_depend_on_the_threads() {
    let run = |threads: usize| {
        fieldcraft_parallel::with_threads(threads, || {
            let solution = tube(&Options { degree: 2, depth: 2, adapt: 2, offset: [0.37, 0.21, 0.43], ..Options::new(0.1) });
            assert_eq!(solution.stats.rounds, 2);
            let mut bits = vec![solution.strain_energy.to_bits(), solution.stats.unknowns as u64, solution.stats.settled.to_bits()];
            bits.extend(solution.stats.levels.iter().map(|cells| *cells as u64));
            for x in [[0.1, 0.0, 0.025], [0.0, 0.2, 0.05], [0.11, 0.1, 0.02]] {
                bits.extend(solution.displacement(x).unwrap().map(f64::to_bits));
                bits.extend(solution.stress(x).unwrap().map(f64::to_bits));
            }
            bits
        })
    };
    let one = run(1);
    assert_eq!(one, run(2));
    assert_eq!(one, run(7));
}
