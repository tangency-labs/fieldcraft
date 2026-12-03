//! The iteration ([`Options::solver`]) at sizes the trunk gate has no time for: a block held
//! at one end and bent by a load on the other, on a grid that cuts it, and a quarter of a tube
//! under pressure, each solved by the factorization and by the iteration.
//!
//! The times are printed, not asserted: they are the machine's (run with `--nocapture`, on the
//! commits to compare). What is asserted is what must hold on every machine: no more steps
//! than [`step_bound`] gives at the condition number the iteration itself measured (which
//! checks that estimate against the run it came from, and says nothing of the preconditioner:
//! the estimates are printed), how near the work of its loads is to the factorization's
//! ([`work_apart`]), and that a step whose factor does not fit is solved by it.
//! `tests/patch.rs`, `tests/lame.rs` and `tests/bonds.rs` hold it against closed forms, in
//! the trunk gate for the small cases and in the heavy job for the larger ones.

mod common;

use std::time::Instant;

use common::{AT_X0, AT_Y0, AT_Z0, INNER, X_HI, X_LO, block, eta2, quarter_tube, work_apart};
use fieldcraft_fcm::{Basis, Error, Load, Material, Options, Solution, Solver, Support, solve, step_bound};
use fieldcraft_solver::Limits;

const STEEL: Material = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
const SIZE: [f64; 3] = [0.75, 0.5, 0.25];
/// A grid that no face of the block lies in a plane of.
const OFF_GRID: [f64; 3] = [0.31, 0.62, 0.13];
const SHEAR: f64 = 1e6;

/// A solve and the seconds it took.
fn timed(run: impl FnOnce() -> Result<Solution, Error>) -> (Result<Solution, Error>, f64) {
    let start = Instant::now();
    let solution = run();
    (solution, start.elapsed().as_secs_f64())
}

/// The block, held at x = 0 and sheared along z at its other end.
fn beam(options: &Options) -> (Result<Solution, Error>, f64) {
    let supports = [Support { face: X_LO, fixed: [true; 3], value: [0.0; 3] }];
    let loads = [Load::Traction { face: X_HI, traction: [0.0, 0.0, SHEAR] }];
    timed(|| solve(&block([0.0; 3], SIZE), &STEEL, &supports, &loads, options, &Limits::default()))
}

/// A quarter of a tube under pressure in its bore, sliding in its planes of symmetry.
fn tube(options: &Options) -> (Result<Solution, Error>, f64) {
    let supports = [
        Support { face: AT_X0, fixed: [true, false, false], value: [0.0; 3] },
        Support { face: AT_Y0, fixed: [false, true, false], value: [0.0; 3] },
        Support { face: AT_Z0, fixed: [false, false, true], value: [0.0; 3] },
    ];
    let loads = [Load::Pressure { face: INNER, pressure: 1e7 }];
    timed(|| solve(&quarter_tube(0.1, 0.2, 0.1, 48), &STEEL, &supports, &loads, options, &Limits::default()))
}

/// The steps and the condition number estimate of an iteration that stopped for its
/// tolerance, the steps no more than [`step_bound`] gives at that estimate; anything else
/// fails the test.
fn steps(name: &str, (solution, seconds): (Result<Solution, Error>, f64)) -> (usize, f64) {
    let solution = solution.unwrap_or_else(|e| panic!("{name}: {e}"));
    let stats = &solution.stats;
    println!(
        "{name}: {} unknowns, {} matrix entries, {} entries of the preconditioner's factors, {} steps, condition {:.1}, estimate {:.1e}, {seconds:.2} s",
        stats.unknowns, stats.stiffness_entries, stats.factor_entries, stats.iterations, stats.iteration_condition, stats.iteration_error
    );
    assert!(stats.iterations > 0 && !stats.refactored && stats.iteration_error <= eta2(stats), "{name}: {stats:?}");
    let bound = step_bound(stats.iteration_condition, eta2(stats));
    assert!(stats.iterations <= bound, "{name}: {} steps, bound {bound} at condition {}", stats.iterations, stats.iteration_condition);
    (stats.iterations, stats.iteration_condition)
}

/// On fitted grids the preconditioner's condition number, and with it the steps to a
/// tolerance, is bounded whatever the size of the cells and the degree (Pavarino 1993, for a
/// scalar problem, with a constant that is not given); not proved on cut cells. Each run is
/// held to the steps its measured condition number allows, and the numbers are printed: a
/// condition number that grows with the grid or the degree shows in them.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn the_steps_follow_the_condition_number_over_the_grid_and_the_degree() {
    let iterate = |degree: usize, cell: f64| Options { degree, offset: OFF_GRID, solver: Solver::Iterate, ..Options::new(cell) };
    for cell in [0.125, 0.0625, 0.04] {
        steps(&format!("block, degree 3, cell {cell}"), beam(&iterate(3, cell)));
    }
    for degree in [2, 3, 4, 5] {
        steps(&format!("block, degree {degree}, cell 0.125"), beam(&iterate(degree, 0.125)));
    }
    for cell in [0.025, 0.0125, 0.00625] {
        steps(&format!("tube, degree 2, cell {cell}"), tube(&Options { degree: 2, solver: Solver::Iterate, ..Options::new(cell) }));
    }
}

/// Both paths on one step: the work of the loads is as near the factorization's as the stop
/// puts it ([`work_apart`]; the strain energies are printed), and the iteration's factors
/// hold fewer entries than the factor.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn the_iteration_finds_the_energy_of_the_factorization() {
    let cases: [(&str, &dyn Fn(Solver) -> (Result<Solution, Error>, f64)); 3] = [
        ("block, degree 3, cell 0.04", &|solver| beam(&Options { degree: 3, offset: OFF_GRID, solver, ..Options::new(0.04) })),
        ("block, degree 2, cell 0.04", &|solver| beam(&Options { degree: 2, offset: OFF_GRID, solver, ..Options::new(0.04) })),
        ("tube, degree 3, cell 0.0125", &|solver| tube(&Options { degree: 3, solver, ..Options::new(0.0125) })),
    ];
    for (name, run) in cases {
        let (factored, direct) = run(Solver::Factor);
        let factored = factored.unwrap_or_else(|e| panic!("{name}, factored: {e}"));
        let (iterated, iteration) = run(Solver::Iterate);
        let iterated = iterated.unwrap_or_else(|e| panic!("{name}, iterated: {e}"));
        let (f, i) = (&factored.stats, &iterated.stats);
        let apart = (factored.strain_energy - iterated.strain_energy) / factored.strain_energy;
        println!(
            "{name}: {} unknowns; factored {} entries, {direct:.2} s; iterated {} entries, {} steps, {iteration:.2} s; energies {apart:.1e} apart",
            f.unknowns, f.factor_entries, i.factor_entries, i.iterations
        );
        assert!(f.iterations == 0 && i.iterations > 0 && !i.refactored, "{name}: {f:?}, {i:?}");
        assert_eq!((f.unknowns, f.stiffness_entries, f.fictitious), (i.unknowns, i.stiffness_entries, i.fictitious), "{name}");
        assert!(i.factor_entries < f.factor_entries, "{name}: the preconditioner's factors are no smaller than the factor");
        let (short, allowed) = work_apart(f, i);
        println!("    the work is short by {short:.1e}, allowed {allowed:.1e}");
        assert!(short.abs() <= allowed, "{name}: the work is short by {short:.1e}, allowed {allowed:.1e}");
    }
}

/// A step whose factor does not fit the limit FieldCraft ships with: refused when it must be
/// factored, solved by the iteration when the choice is left open, and the load reaches the
/// support to η.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn a_step_whose_factor_does_not_fit_is_iterated_on() {
    let options = Options { degree: 3, offset: OFF_GRID, ..Options::new(0.031) };
    let (refused, seconds) = beam(&Options { solver: Solver::Factor, ..options });
    println!("factored: refused after {seconds:.2} s");
    assert!(matches!(&refused, Err(Error::Limit(message)) if message.contains("factor")), "{:?}", refused.map(|solution| solution.stats));
    let (open, seconds) = beam(&options);
    let open = open.unwrap_or_else(|e| panic!("left open: {e}"));
    let stats = &open.stats;
    println!("left open: {} unknowns, {} steps, estimate {:.1e}, {seconds:.2} s", stats.unknowns, stats.iterations, stats.iteration_error);
    assert!(stats.iterations > 0 && !stats.refactored && stats.iteration_error <= eta2(stats), "{stats:?}");
    let load = SHEAR * SIZE[1] * SIZE[2];
    let reaction = open.reactions.iter().find(|reaction| reaction.face == X_LO).map(|reaction| reaction.force).unwrap();
    let near = eta2(stats).sqrt() * load;
    assert!(
        reaction[0].abs() < near && reaction[1].abs() < near && (reaction[2] + load).abs() < near,
        "the reaction is {reaction:?}, the load {load}"
    );
    let (asked, _) = beam(&Options { solver: Solver::Iterate, ..options });
    let asked = asked.unwrap_or_else(|e| panic!("iterated: {e}"));
    assert!(asked.stats == open.stats && asked.strain_energy.to_bits() == open.strain_energy.to_bits());
}

/// Where the iteration takes more steps, each step solved by both paths: thin plates in
/// cells many times their thickness, nearly incompressible material, cells divided at a bore,
/// and the trunk space. Each says whether the iteration stopped for its tolerance or gave
/// way to the factorization, the work of the loads on the two solutions is as near as the
/// stop and the rounding of the factorizations put it ([`work_apart`]; the strain energies
/// are printed), and the condition number the iteration measures grows where said (a
/// coarse level that suits thin walls would change that, and the docs with it). A run that
/// stopped for its tolerance took no more steps than [`step_bound`] gives at the condition
/// number it measured.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn where_the_iteration_takes_more_steps() {
    let limits = Limits::default();
    let supports = [Support { face: X_LO, fixed: [true; 3], value: [0.0; 3] }];
    let loads = [Load::Traction { face: X_HI, traction: [0.0, 0.0, SHEAR] }];
    // The steps, and whether the iteration gave way.
    let both = |name: &str, run: &dyn Fn(Solver) -> Result<Solution, Error>| {
        let (factored, direct) = timed(|| run(Solver::Factor));
        let factored = factored.unwrap_or_else(|e| panic!("{name}, factored: {e}"));
        let (iterated, iteration) = timed(|| run(Solver::Iterate));
        let iterated = iterated.unwrap_or_else(|e| panic!("{name}, iterated: {e}"));
        let stats = &iterated.stats;
        let short = (factored.strain_energy - iterated.strain_energy) / factored.strain_energy;
        println!(
            "{name}: {} unknowns; factored {direct:.2} s; iterated {} steps, estimate {:.1e}, refactored {}, {iteration:.2} s; condition {:.0}, energy short by {short:.1e}, the factorization's own error {:.1e}",
            stats.unknowns, stats.iterations, stats.iteration_error, stats.refactored, stats.iteration_condition, factored.stats.factor_error
        );
        assert!(stats.iterations > 0 && stats.refactored == (stats.iteration_error > eta2(stats)), "{name}: {stats:?}");
        assert_eq!((stats.unknowns, stats.fictitious), (factored.stats.unknowns, factored.stats.fictitious), "{name}");
        let (work_short, allowed) = work_apart(&factored.stats, stats);
        println!("    the work is short by {work_short:.1e}, allowed {allowed:.1e}");
        assert!(work_short.abs() <= allowed, "{name}: the work is short by {work_short:.1e}, allowed {allowed:.1e}");
        let bound = step_bound(stats.iteration_condition, eta2(stats));
        assert!(stats.refactored || stats.iterations <= bound, "{name}: {} steps, bound {bound}", stats.iterations);
        (stats.iteration_condition, stats.refactored, stats.iterations)
    };
    // A plate in bending, in cells 2.5, 10 and 50 times its thickness.
    let plate = |thickness: f64, degree: usize| {
        let surface = block([0.0; 3], [0.5, 0.5, thickness]);
        both(&format!("plate {thickness} thick, degree {degree}"), &|solver| {
            let options = Options { degree, solver, offset: [0.0, 0.0, 0.37], ..Options::new(0.05) };
            solve(&surface, &STEEL, &supports, &loads, &options, &limits)
        })
    };
    let thick = [plate(0.02, 2), plate(0.02, 3)];
    plate(0.005, 2);
    let thinner = plate(0.005, 3);
    let thin = [plate(0.001, 2), plate(0.001, 3)];
    assert!(thick.iter().all(|(_, refactored, _)| !refactored) && thin.iter().all(|(_, refactored, _)| *refactored), "{thick:?}, {thin:?}");
    assert!(!thinner.1 && thinner.0 > thick[1].0, "{thick:?}, {thinner:?}");
    // Nearly incompressible.
    let surface = block([0.0; 3], SIZE);
    let [soft, nearly] = [0.49, 0.4999].map(|poisson| {
        let rubber = Material { young: 1e7, poisson, density: 1000.0 };
        both(&format!("Poisson's ratio {poisson}"), &|solver| {
            let options = Options { degree: 3, solver, offset: OFF_GRID, ..Options::new(0.0625) };
            solve(&surface, &rubber, &supports, &loads, &options, &limits)
        })
    });
    assert!(!soft.1 && !nearly.1 && nearly.0 > soft.0, "{soft:?}, {nearly:?}");
    // The tube on cells of one size, and on cells twice as large divided twice at its
    // bore.
    let even = both("tube, degree 2, cells of one size", &|solver| tube(&Options { degree: 2, solver, ..Options::new(0.025) }).0);
    let divided = both("tube, degree 2, two levels", &|solver| tube(&Options { degree: 2, solver, refine: 2, ..Options::new(0.05) }).0);
    both("tube, degree 3, two levels", &|solver| tube(&Options { degree: 3, solver, refine: 2, ..Options::new(0.05) }).0);
    assert!(!even.1 && !divided.1 && divided.0 > even.0, "{even:?}, {divided:?}");
    // The trunk space, beside the tensor space on the same step.
    let block = |name: &str, degree: usize, basis: Basis| {
        both(name, &|solver| {
            let options = Options { degree, solver, basis, offset: OFF_GRID, ..Options::new(0.0625) };
            solve(&surface, &STEEL, &supports, &loads, &options, &limits)
        })
    };
    let tensor = block("tensor space, degree 3", 3, Basis::Tensor);
    for degree in [3, 5] {
        let trunk = block(&format!("trunk space, degree {degree}"), degree, Basis::Trunk);
        assert!(!tensor.1 && !trunk.1 && trunk.2 <= step_bound(tensor.0, Options::FICTITIOUS), "degree {degree}: {tensor:?}, {trunk:?}");
    }
}
