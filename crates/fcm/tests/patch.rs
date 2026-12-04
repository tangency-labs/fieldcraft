//! Theory: a block in uniaxial tension has a constant stress and a linear displacement, which
//! every degree represents exactly, and the quadrature of cut cells is exact for flat faces along
//! the axes. What the grid solution misses is then the fictitious stiffness alone
//! ([`Options::FICTITIOUS`], 1e-8 of the material's): the strain energy is off by its order, and
//! the stress at a point of the cell that holds least material by about its square root.
//!
//! A block from the origin with sliding supports on its three lower faces and a traction σ₀ on
//! its upper x face: σ_xx = σ₀, every other stress zero, u = (σ₀ x, −ν σ₀ y, −ν σ₀ z) / E
//! (S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd ed., McGraw-Hill 1970, the
//! uniform tension of a prismatic bar).

mod common;

use common::{AT_X0, AT_Y0, AT_Z0, AT_Z1, INNER, X_HI, X_LO, Y_LO, Z_LO, block, quarter_tube};
use fieldcraft_fcm::{Basis, Error, Load, Material, Options, Solution, Solver, Support, solve, step_bound};
use fieldcraft_solver::Limits;

const STEEL: Material = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
const SIZE: [f64; 3] = [0.75, 0.5, 0.25];
const STRESS: f64 = 100e6;

fn sliding() -> [Support; 3] {
    [
        Support { face: X_LO, fixed: [true, false, false], value: [0.0; 3] },
        Support { face: Y_LO, fixed: [false, true, false], value: [0.0; 3] },
        Support { face: Z_LO, fixed: [false, false, true], value: [0.0; 3] },
    ]
}

fn tension(options: &Options) -> Result<Solution, Error> {
    tension_within(options, &Limits::default())
}

fn tension_within(options: &Options, limits: &Limits) -> Result<Solution, Error> {
    let loads = [Load::Traction { face: X_HI, traction: [STRESS, 0.0, 0.0] }];
    solve(&block([0.0; 3], SIZE), &STEEL, &sliding(), &loads, options, limits)
}

/// The largest errors of the displacement (relative to the block's elongation) and of the
/// stress (relative to σ₀) over points in the block and on its surface.
fn errors(solution: &Solution) -> (f64, f64) {
    let elongation = STRESS * SIZE[0] / STEEL.young;
    let (mut displacement, mut stress) = (0.0f64, 0.0f64);
    for fx in [0.0, 0.07, 0.31, 0.5, 0.88, 1.0] {
        for fy in [0.0, 0.23, 0.6, 1.0] {
            for fz in [0.0, 0.41, 1.0] {
                let x = [fx * SIZE[0], fy * SIZE[1], fz * SIZE[2]];
                let exact = [STRESS * x[0] / STEEL.young, -STEEL.poisson * STRESS * x[1] / STEEL.young, -STEEL.poisson * STRESS * x[2] / STEEL.young];
                let u = solution.displacement(x).unwrap();
                let s = solution.stress(x).unwrap();
                for i in 0..3 {
                    displacement = displacement.max((u[i] - exact[i]).abs() / elongation);
                }
                stress = stress.max((s[0] - STRESS).abs() / STRESS);
                for component in &s[1..] {
                    stress = stress.max(component.abs() / STRESS);
                }
            }
        }
    }
    (displacement, stress)
}

fn check(name: &str, solution: &Solution, tolerance: f64) {
    let volume = SIZE[0] * SIZE[1] * SIZE[2];
    let (displacement, stress) = errors(solution);
    let stats = &solution.stats;
    println!(
        "{name}: cells {:?} ({} inside, {} cut), {} unknowns, {} points, volume error {:.2e}, smallest fraction {:.2e}, displacement error {displacement:.2e}, stress error {stress:.2e}",
        stats.cells,
        stats.inside_cells,
        stats.cut_cells,
        stats.unknowns,
        stats.quadrature_points,
        (stats.volume - volume).abs() / volume,
        stats.smallest_fraction
    );
    assert!((stats.surface_volume - volume).abs() < 1e-12 * volume);
    assert!(displacement < tolerance, "{name}: displacement error {displacement:.3e}");
    assert!(stress < tolerance, "{name}: stress error {stress:.3e}");
    // The supports carry the load: the lower x face takes all of it, the others none.
    let force = STRESS * SIZE[1] * SIZE[2];
    let reaction = |face: u32| solution.reactions.iter().find(|r| r.face == face).unwrap().force;
    assert!((reaction(X_LO)[0] + force).abs() < 1e-6 * force, "{name}: reaction {:?}", reaction(X_LO));
    assert!(reaction(Y_LO)[1].abs() < tolerance * force && reaction(Z_LO)[2].abs() < tolerance * force);
    let energy = 0.5 * STRESS * STRESS / STEEL.young * volume;
    assert!((solution.strain_energy - energy).abs() < 2.0 * tolerance * energy, "{name}: energy {} vs {energy}", solution.strain_energy);
}

/// Faces a quarter, a half and three quarters of a cell into the cells they cut.
#[test]
fn constant_stress_with_faces_at_fractions_of_a_cell() {
    for degree in [1, 2] {
        let options = Options { degree, depth: 2, offset: [0.25, 0.5, 0.75], ..Options::new(0.25) };
        let solution = tension(&options).unwrap();
        assert!((solution.stats.volume - SIZE[0] * SIZE[1] * SIZE[2]).abs() < 1e-13);
        check(&format!("fractions, degree {degree}"), &solution, 5e-3);
    }
}

/// Every face of the block on a grid plane: each face belongs to the cell that holds its
/// material, and no cell is cut through.
#[test]
fn constant_stress_with_faces_on_grid_planes() {
    let options = Options { degree: 2, depth: 1, ..Options::new(0.25) };
    let solution = tension(&options).unwrap();
    assert_eq!(solution.stats.cells, [3, 2, 1]);
    assert!((solution.stats.volume - SIZE[0] * SIZE[1] * SIZE[2]).abs() < 1e-13);
    // No cell holds anything but material: nothing is fictitious, and the answer is exact.
    assert!((solution.stats.smallest_fraction - 1.0).abs() < 1e-12);
    check("on grid planes", &solution, 1e-10);
}

/// Faces anywhere in their cells, at any octree depth: the cell that holds least material holds
/// 1.5 % of its volume, and the stress at its corner of the block is the least accurate value.
#[test]
fn constant_stress_with_faces_anywhere() {
    for (degree, depth) in [(2, 0), (2, 3), (3, 1)] {
        let options = Options { degree, depth, offset: [0.31, 0.62, 0.13], ..Options::new(0.25) };
        let solution = tension(&options).unwrap();
        assert!((solution.stats.volume - SIZE[0] * SIZE[1] * SIZE[2]).abs() < 1e-13);
        check(&format!("anywhere, degree {degree}, depth {depth}"), &solution, 5e-3);
    }
}

/// The trunk space holds the linear displacement too: the same patch with far fewer unknowns
/// than the tensor product of the same degree.
#[test]
fn constant_stress_in_the_trunk_space() {
    for degree in [2, 4] {
        let options = Options { degree, basis: Basis::Trunk, offset: [0.31, 0.62, 0.13], ..Options::new(0.25) };
        let solution = tension(&options).unwrap();
        assert!((solution.stats.volume - SIZE[0] * SIZE[1] * SIZE[2]).abs() < 1e-13);
        let full = tension(&Options { basis: Basis::Tensor, ..options }).unwrap().stats.unknowns;
        assert!(solution.stats.unknowns < full, "degree {degree}: {} trunk unknowns, {full} of the tensor product", solution.stats.unknowns);
        check(&format!("trunk, degree {degree}"), &solution, 5e-3);
    }
    // On grid planes the answer is exact, as with the tensor product.
    let options = Options { degree: 3, basis: Basis::Trunk, ..Options::new(0.25) };
    check("trunk on grid planes", &tension(&options).unwrap(), 1e-10);
}

/// A nearly incompressible block cut by the grid: its constant stress is found at the default
/// fictitious stiffness, to a few tenths of a per cent where a cell holds 1.5 % material (the
/// pressure, bulk modulus times a change of volume, shows the fictitious stiffness first), and
/// a larger fictitious stiffness costs accuracy there.
#[test]
fn a_nearly_incompressible_block_keeps_its_constant_stress() {
    let rubber = Material { young: 2e6, poisson: 0.4999, density: 1000.0 };
    let loads = [Load::Traction { face: X_HI, traction: [STRESS, 0.0, 0.0] }];
    let errors = |degree: usize, fictitious: f64| -> (f64, f64) {
        let options = Options { degree, fictitious, offset: [0.31, 0.62, 0.13], ..Options::new(0.25) };
        let solution = solve(&block([0.0; 3], SIZE), &rubber, &sliding(), &loads, &options, &Limits::default()).unwrap();
        assert_eq!(solution.stats.fictitious, fictitious, "solved at the fraction asked for");
        let (mut displacement, mut stress) = (0.0f64, 0.0f64);
        for fractions in [[0.0, 0.0, 0.0], [0.31, 0.6, 0.41], [1.0, 1.0, 1.0], [0.88, 0.23, 0.0]] {
            let x = [fractions[0] * SIZE[0], fractions[1] * SIZE[1], fractions[2] * SIZE[2]];
            let exact =
                [STRESS * x[0] / rubber.young, -rubber.poisson * STRESS * x[1] / rubber.young, -rubber.poisson * STRESS * x[2] / rubber.young];
            let (u, s) = (solution.displacement(x).unwrap(), solution.stress(x).unwrap());
            for i in 0..3 {
                displacement = displacement.max((u[i] - exact[i]).abs() / (STRESS * SIZE[0] / rubber.young));
            }
            stress = stress.max((s[0] - STRESS).abs() / STRESS);
            for component in &s[1..] {
                stress = stress.max(component.abs() / STRESS);
            }
        }
        println!(
            "nearly incompressible, degree {degree}, fictitious {fictitious:.1e}: displacement error {displacement:.2e}, stress error {stress:.2e}"
        );
        (displacement, stress)
    };
    for degree in [2, 4] {
        let (displacement, stress) = errors(degree, Options::FICTITIOUS);
        assert!(displacement < 1e-4 && stress < 5e-3, "degree {degree}: displacement error {displacement:.3e}, stress error {stress:.3e}");
    }
    let (_, raised) = errors(4, 2500.0 * Options::FICTITIOUS);
    assert!(raised > 0.02 && raised < 0.2, "the fictitious stiffness that keeps the pivot margin at ν = 0.4999: stress error {raised:.3e}");
}

/// The same bits on one thread and on several: cells are integrated in parallel and assembled in
/// order. With refinement too: a quarter tube under pressure, whose curved faces divide the cells
/// they cut twice, with supports on divided cut cells.
#[test]
fn the_result_does_not_depend_on_the_threads() {
    let bits = |solution: &Solution, points: &[[f64; 3]]| {
        let mut bits = vec![solution.strain_energy.to_bits(), solution.stats.volume.to_bits(), solution.stats.unknowns as u64];
        for reaction in &solution.reactions {
            bits.extend(reaction.force.map(f64::to_bits));
        }
        for x in points {
            bits.extend(solution.displacement(*x).unwrap().map(f64::to_bits));
            bits.extend(solution.stress(*x).unwrap().map(f64::to_bits));
        }
        bits
    };
    let run = |threads: usize| {
        fieldcraft_parallel::with_threads(threads, || {
            let options = Options { degree: 3, basis: Basis::Trunk, offset: [0.31, 0.62, 0.13], ..Options::new(0.25) };
            bits(&tension(&options).unwrap(), &[[0.0; 3], [0.3, 0.2, 0.1], SIZE])
        })
    };
    let one = run(1);
    assert_eq!(one, run(2));
    assert_eq!(one, run(7));

    let tube = quarter_tube(0.1, 0.2, 0.05, 32);
    let supports = [
        Support { face: AT_X0, fixed: [true, false, false], value: [0.0; 3] },
        Support { face: AT_Y0, fixed: [false, true, false], value: [0.0; 3] },
        Support { face: AT_Z0, fixed: [false, false, true], value: [0.0; 3] },
        Support { face: AT_Z1, fixed: [false, false, true], value: [0.0; 3] },
    ];
    let loads = [Load::Pressure { face: INNER, pressure: STRESS }];
    let refined = |threads: usize| {
        fieldcraft_parallel::with_threads(threads, || {
            // A limit of a quarter of a radian a cell leaves cells of the first level between
            // those divided twice at the bore and the grid's own.
            let options = Options { degree: 2, refine: 2, turn: Some(0.25), offset: [0.37, 0.21, 0.43], ..Options::new(0.1) };
            let solution = solve(&tube, &STEEL, &supports, &loads, &options, &Limits::default()).unwrap();
            assert!(solution.stats.levels[1] > 0 && solution.stats.levels[2] > 0, "cells of every level: {:?}", solution.stats.levels);
            bits(&solution, &[[0.1, 0.0, 0.0], [0.0, 0.2, 0.05], [0.11, 0.1, 0.02], [0.14, 0.03, 0.04]])
        })
    };
    let one = refined(1);
    assert_eq!(one, refined(2));
    assert_eq!(one, refined(7));
}

#[test]
fn unusable_input_is_refused() {
    let part = block([0.0; 3], SIZE);
    let loads = [Load::Traction { face: X_HI, traction: [STRESS, 0.0, 0.0] }];
    let run = |material: &Material, supports: &[Support], loads: &[Load], options: &Options| {
        solve(&part, material, supports, loads, options, &Limits::default())
    };
    let options = Options { degree: 1, depth: 1, ..Options::new(0.25) };
    assert!(matches!(run(&STEEL, &[], &loads, &options), Err(Error::Invalid(_))), "no support");
    assert!(
        matches!(run(&STEEL, &[Support { face: 9, fixed: [true; 3], value: [0.0; 3] }], &loads, &options), Err(Error::Invalid(_))),
        "no such face"
    );
    assert!(matches!(run(&STEEL, &[Support { face: X_LO, fixed: [false; 3], value: [0.0; 3] }], &loads, &options), Err(Error::Invalid(_))));
    let twice = [Support { face: X_LO, fixed: [true; 3], value: [0.0; 3] }, Support { face: X_LO, fixed: [true, false, false], value: [0.0; 3] }];
    assert!(matches!(run(&STEEL, &twice, &loads, &options), Err(Error::Invalid(_))));
    let fixed = [Support { face: X_LO, fixed: [true; 3], value: [0.0; 3] }];
    assert!(matches!(run(&STEEL, &fixed, &[Load::Pressure { face: X_HI, pressure: f64::NAN }], &options), Err(Error::Invalid(_))));
    assert!(matches!(run(&Material { poisson: 0.5, ..STEEL }, &fixed, &loads, &options), Err(Error::Invalid(_))));
    for bad in [
        Options { degree: 0, ..options },
        Options { degree: 99, ..options },
        Options { depth: 99, ..options },
        Options { refine: 99, ..options },
        Options { gaps: 99, ..options },
        Options { adapt: 99, ..options },
        Options { share: 0.0, ..options },
        Options { share: 1.0, ..options },
        Options { share: f64::NAN, ..options },
        Options { turn: Some(0.0), ..options },
        Options { turn: Some(-0.25), ..options },
        Options { turn: Some(f64::NAN), ..options },
        Options { turn: Some(f64::INFINITY), ..options },
        Options { settle: -1.0, ..options },
        Options { settle: f64::NAN, ..options },
        Options { settle: f64::INFINITY, ..options },
        Options { fictitious: 0.0, ..options },
    ] {
        assert!(matches!(run(&STEEL, &fixed, &loads, &bad), Err(Error::Invalid(_))), "{bad:?}");
    }
    for size in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(run(&STEEL, &fixed, &loads, &Options { cell_size: size, ..options }), Err(Error::Invalid(_))), "cell size {size}");
    }
    assert!(matches!(run(&STEEL, &fixed, &loads, &Options { cell_size: 1e-4, ..options }), Err(Error::Limit(_))), "too many cells");
    let small = Limits { max_dofs: 10, ..Limits::default() };
    assert!(matches!(solve(&part, &STEEL, &fixed, &loads, &options, &small), Err(Error::Limit(_))));
    // The value of a free component is not read; that of a fixed one must be a number.
    let mut supports = sliding();
    supports[0].value = [0.0, f64::NAN, f64::INFINITY];
    let solution = run(&STEEL, &supports, &loads, &options).unwrap();
    assert_eq!(solution.strain_energy, run(&STEEL, &sliding(), &loads, &options).unwrap().strain_energy);
    supports[0].value = [f64::NAN, 0.0, 0.0];
    assert!(matches!(run(&STEEL, &supports, &loads, &options), Err(Error::Invalid(_))));
}

/// A plate thinner than the grid tells apart (a tenth of the distance within which a vertex is
/// moved onto a grid plane): both of its faces come to lie in the grid's lowest plane, and the
/// upper one, which faces out of the grid there, has no cell behind it. A load on it is refused
/// and not dropped.
#[test]
fn a_load_on_a_face_no_cell_holds_is_refused() {
    let plate = block([0.0; 3], [1e-4, 0.5, 0.25]);
    let options = Options { degree: 1, depth: 1, ..Options::new(1e6) };
    let fixed = [Support { face: X_LO, fixed: [true; 3], value: [0.0; 3] }];
    let loads = [Load::Force { face: X_HI, force: [1.0, 0.0, 0.0] }];
    let result = solve(&plate, &STEEL, &fixed, &loads, &options, &Limits::default());
    assert!(matches!(&result, Err(Error::Invalid(message)) if message.contains("is held by no cell")), "{:?}", result.map(|s| s.stats));
}

/// Supports that leave a rigid motion free give an error, not a panic or a wrong answer.
#[test]
fn a_part_that_is_not_held_is_singular() {
    let options = Options { degree: 1, depth: 1, ..Options::new(0.25) };
    let loads = [Load::Traction { face: X_HI, traction: [STRESS, 0.0, 0.0] }];
    let only_x = [Support { face: X_LO, fixed: [true, false, false], value: [0.0; 3] }];
    let result = solve(&block([0.0; 3], SIZE), &STEEL, &only_x, &loads, &options, &Limits::default());
    assert!(matches!(result, Err(Error::Singular(_))), "{:?}", result.map(|s| s.stats));
}

/// Hostile cuts: a cell that holds a sliver of material a millionth of its size thick, with a
/// support on it, and a part far smaller than one cell. Both solve the tension; the stress in
/// the sliver's cell is the least accurate.
#[test]
fn slivers_and_parts_smaller_than_a_cell() {
    let sliver = Options { degree: 2, depth: 3, offset: [1.0 - 1e-6, 0.0, 0.0], ..Options::new(0.25) };
    let solution = tension(&sliver).unwrap();
    assert!((solution.stats.smallest_fraction - 1e-6).abs() < 1e-9, "{}", solution.stats.smallest_fraction);
    check("sliver", &solution, 3e-2);
    let coarse = Options { degree: 2, depth: 5, offset: [0.4, 0.3, 0.2], ..Options::new(4.0) };
    let solution = tension(&coarse).unwrap();
    assert_eq!(solution.stats.cells, [1, 1, 1]);
    check("smaller than a cell", &solution, 5e-3);
}

/// The values a solution is compared by, bit for bit: its strain energy, its reactions and
/// the displacement and stress at points through the block.
fn bits_of(solution: &Solution) -> Vec<u64> {
    let mut bits = vec![solution.strain_energy.to_bits()];
    for reaction in &solution.reactions {
        bits.extend(reaction.force.map(f64::to_bits));
    }
    for x in [[0.0; 3], [0.3, 0.2, 0.1], [0.41, 0.07, 0.22], SIZE] {
        bits.extend(solution.displacement(x).unwrap().map(f64::to_bits));
        bits.extend(solution.stress(x).unwrap().map(f64::to_bits));
    }
    bits
}

/// The patch solved by the iteration ([`Solver::Iterate`]): no more steps than [`step_bound`]
/// gives at the condition number it measured, fewer entries in its factors than in the
/// factor, and the result by `check` within `tolerance`.
fn iterated(name: &str, options: &Options, tolerance: f64) -> Solution {
    let solution = tension(&Options { solver: Solver::Iterate, ..*options }).unwrap();
    let stats = &solution.stats;
    println!(
        "{name}: {} steps, condition {:.1}, estimate {:.1e}, {} entries in its factors",
        stats.iterations, stats.iteration_condition, stats.iteration_error, stats.factor_entries
    );
    assert!(stats.iterated && stats.iterations > 0 && !stats.refactored, "{name}: {stats:?}");
    assert!(stats.iteration_error <= Options::FICTITIOUS && stats.fictitious == options.fictitious, "{name}: {stats:?}");
    let bound = step_bound(stats.iteration_condition, stats.fictitious.min(Options::FICTITIOUS));
    assert!(stats.iterations <= bound, "{name}: {} steps, bound {bound} at condition {}", stats.iterations, stats.iteration_condition);
    let factored = tension(&Options { solver: Solver::Factor, ..*options }).unwrap();
    assert!(!factored.stats.iterated && factored.stats.iterations == 0 && !factored.stats.refactored && factored.stats.iteration_error == 0.0);
    assert!(stats.factor_entries < factored.stats.factor_entries, "{name}: {} against {}", stats.factor_entries, factored.stats.factor_entries);
    check(name, &solution, tolerance);
    solution
}

/// Where the grid cuts the block the error is the fictitious stiffness's, as with the
/// factorization and within the same tolerance: the iteration stops where its estimate of the
/// error is of that order. Where every face is on a grid plane nothing is fictitious and the
/// factorization is exact; the iteration is then exact to its tolerance η, the square root of
/// the fictitious stiffness: of the one a step has when none is asked for, also where a larger
/// one is asked for, which is no reason to stop sooner (a fictitious stiffness of one would
/// otherwise end the iteration at its tenth step whatever it had found). Degree 2 here; the
/// other degrees and the trunk space are in
/// `the_iteration_finds_the_constant_stress_at_higher_degrees`.
#[test]
fn the_iteration_finds_the_constant_stress() {
    let degree = 2;
    iterated("iterated, cut cells, degree 2", &Options { degree, offset: [0.31, 0.62, 0.13], ..Options::new(0.125) }, 5e-3);
    let solution = iterated("iterated, on grid planes, degree 2", &Options { degree, ..Options::new(0.125) }, Options::FICTITIOUS.sqrt());
    assert!((solution.stats.smallest_fraction - 1.0).abs() < 1e-12);
    iterated(
        "iterated, on grid planes, degree 2, a fictitious stiffness of one",
        &Options { degree, fictitious: 1.0, ..Options::new(0.125) },
        Options::FICTITIOUS.sqrt(),
    );
}

/// The same at degree 3 and in the trunk space.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn the_iteration_finds_the_constant_stress_at_higher_degrees() {
    let degree = 3;
    iterated("iterated, cut cells, degree 3", &Options { degree, offset: [0.31, 0.62, 0.13], ..Options::new(0.125) }, 5e-3);
    let solution = iterated("iterated, on grid planes, degree 3", &Options { degree, ..Options::new(0.125) }, Options::FICTITIOUS.sqrt());
    assert!((solution.stats.smallest_fraction - 1.0).abs() < 1e-12);
    iterated(
        "iterated, on grid planes, degree 3, a fictitious stiffness of one",
        &Options { degree, fictitious: 1.0, ..Options::new(0.125) },
        Options::FICTITIOUS.sqrt(),
    );
    iterated("iterated, trunk space", &Options { degree: 4, basis: Basis::Trunk, offset: [0.31, 0.62, 0.13], ..Options::new(0.125) }, 5e-3);
}

/// A system so small that factoring it takes less work than the iteration needs steps for:
/// the iteration uses up the steps it may take and the system is factored after all, which is
/// said. The answer is then the factorization's, exact on grid planes.
#[test]
fn a_system_too_small_to_iterate_on_is_factored_after_all() {
    let options = Options { degree: 2, depth: 1, solver: Solver::Iterate, ..Options::new(0.25) };
    let solution = tension(&options).unwrap();
    let stats = &solution.stats;
    assert!(stats.refactored && stats.iterations > 0 && stats.iteration_error > stats.fictitious.min(Options::FICTITIOUS), "{stats:?}");
    assert!(!stats.iterated, "the solution is the factorization's: {stats:?}");
    check("iterated and factored after all", &solution, 1e-10);
    // Where the factor of that fallback does not fit either, the step is refused.
    let limits = Limits { max_factor_entries: stats.factor_entries - 1, ..Limits::default() };
    let refused = tension_within(&options, &limits);
    assert!(matches!(&refused, Err(Error::Limit(message)) if message.contains("did not settle")), "{:?}", refused.err());
}

/// A block in one cell: every function is that cell's own, so the iteration has no unknown
/// left to find and takes no step. The solution is still the iteration's, which is said, and
/// its strain energy is the factorization's to rounding: both eliminate the same matrix, the
/// one cell by cell and the other as a whole.
#[test]
fn an_iteration_with_nothing_to_find_is_still_the_iteration() {
    let options = Options { degree: 2, ..Options::new(1.0) };
    let iterated = tension(&Options { solver: Solver::Iterate, ..options }).unwrap();
    let stats = &iterated.stats;
    assert_eq!(stats.cells, [1, 1, 1], "{stats:?}");
    assert!(stats.iterated && stats.iterations == 0 && !stats.refactored && stats.iteration_error == 0.0, "{stats:?}");
    let factored = tension(&Options { solver: Solver::Factor, ..options }).unwrap();
    assert!(!factored.stats.iterated && factored.stats.iterations == 0, "{:?}", factored.stats);
    let energy = (iterated.strain_energy - factored.strain_energy).abs() / factored.strain_energy;
    assert!(energy < 1e-12, "the strain energies are {energy:.1e} apart");
}

/// A system whose factor does not fit its limit is iterated on when the choice is left open
/// ([`Solver::Auto`]), and refused when it must be factored; one whose factor fits is factored
/// either way. The limit holds the iteration's factors as well.
#[test]
fn a_factor_that_does_not_fit_is_not_needed() {
    let options = Options { degree: 2, offset: [0.31, 0.62, 0.13], ..Options::new(0.125) };
    let within = |solver: Solver, max_factor_entries: usize| {
        tension_within(&Options { solver, ..options }, &Limits { max_factor_entries, ..Limits::default() })
    };
    let most = Limits::default().max_factor_entries;
    let factored = within(Solver::Factor, most).unwrap();
    let iterated = within(Solver::Iterate, most).unwrap();
    let (factor, factors) = (factored.stats.factor_entries, iterated.stats.factor_entries);
    assert!(factors < factor && iterated.stats.iterations > 0 && !iterated.stats.refactored);
    // Left open, and the factor fits: factored, the same to the bit.
    let open = within(Solver::Auto, factor).unwrap();
    assert!(open.stats.iterations == 0 && open.stats.factor_entries == factor && bits_of(&open) == bits_of(&factored));
    // An entry short: refused when it must be factored, iterated on when it may be, with the
    // result of the iteration that was asked for.
    assert!(matches!(within(Solver::Factor, factor - 1), Err(Error::Limit(_))));
    let open = within(Solver::Auto, factor - 1).unwrap();
    assert!(open.stats == iterated.stats && bits_of(&open) == bits_of(&iterated), "{:?}", open.stats);
    // The iteration's own factors: just room for them, and an entry short.
    assert!(bits_of(&within(Solver::Auto, factors).unwrap()) == bits_of(&iterated));
    for solver in [Solver::Auto, Solver::Iterate] {
        assert!(matches!(within(solver, factors - 1), Err(Error::Limit(_))), "{solver:?}");
    }
}

/// The iteration gives the same bits on any number of threads.
fn the_same_on_any_threads(options: &Options) {
    let run = |threads: usize| {
        fieldcraft_parallel::with_threads(threads, || {
            let solution = tension(&Options { solver: Solver::Iterate, ..*options }).unwrap();
            assert!(solution.stats.iterations > 0 && !solution.stats.refactored);
            (bits_of(&solution), solution.stats)
        })
    };
    let one = run(1);
    assert!(one == run(2) && one == run(7));
}

/// At degree 2 on cells of 0.25.
#[test]
fn the_iteration_does_not_depend_on_the_threads() {
    the_same_on_any_threads(&Options { degree: 2, offset: [0.31, 0.62, 0.13], ..Options::new(0.25) });
}

/// At degree 3 on cells of 0.125.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn the_iteration_does_not_depend_on_the_threads_at_degree_3() {
    the_same_on_any_threads(&Options { degree: 3, offset: [0.31, 0.62, 0.13], ..Options::new(0.125) });
}

/// A block that its supports leave free to move is singular for the iteration as it is for
/// the factorization: the coarse level of the preconditioner holds the rigid motions.
#[test]
fn a_block_that_nothing_holds_is_singular_for_the_iteration() {
    let loads = [Load::Traction { face: X_HI, traction: [STRESS, 0.0, 0.0] }];
    // Held along x alone: free to slide along y and z and to turn about x.
    let supports = [Support { face: X_LO, fixed: [true, false, false], value: [0.0; 3] }];
    for solver in [Solver::Factor, Solver::Iterate] {
        for offset in [[0.0; 3], [0.31, 0.62, 0.13]] {
            let options = Options { degree: 2, offset, solver, ..Options::new(0.125) };
            let refused = solve(&block([0.0; 3], SIZE), &STEEL, &supports, &loads, &options, &Limits::default());
            assert!(matches!(refused, Err(Error::Singular(_))), "{solver:?}, offset {offset:?}: {:?}", refused.err());
        }
    }
}
