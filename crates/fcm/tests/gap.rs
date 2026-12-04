//! Theory: a fork pulled by one of its two prongs. The prong that is pulled is a prismatic bar
//! in uniaxial tension, with the stress of the load on every section and the stretch σ L / E
//! over any length L of it; the other prong carries nothing (S. P. Timoshenko, J. N. Goodier,
//! *Theory of Elasticity*, 3rd ed., McGraw-Hill 1970: the uniform tension of a prismatic bar,
//! and Saint-Venant's principle for how far from the root and the tip that holds).
//!
//! The gap between the prongs is a tenth of their thickness and the cells are wider than a
//! prong and the gap together, so no cell holds the lower prong alone: where the grid sits in
//! these tests ([`OFFSET`]), the row of cells that holds the lower prong holds the gap and the
//! lowest quarter of the upper prong too, and the row above it holds the rest of the upper
//! prong. One polynomial a cell would join them: the prong that is not pulled then takes a
//! tenth of the load along its whole length (measured 0.108 at half its length;
//! `joined_the_prongs_share_the_load` asserts more than 0.08). With the material of a cell
//! told apart into its separate pieces ([`Options::separate`]) the pulled prong has the stress
//! of the load and the other none: to a thousandth of the load two cells off the root, and to
//! five digits from two thirds of their length on (the test states what is measured at each
//! section, and asserts about a decade above it). At the root the two prongs are one piece of
//! material and the cell there still joins them over its own length, which dividing the cells
//! where the gap ends shortens ([`Options::gaps`]).

mod common;

use common::{AT_X0, AT_Y0, AT_Z0, AT_Z1, INNER, ROOT, TIP_UPPER, fork, quarter_tube, slide};
use fieldcraft_fcm::{Load, Material, Options, Solution, Support, solve};
use fieldcraft_solver::Limits;

const STEEL: Material = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
/// The root block's length, the prongs' length and thickness, the gap between them and the
/// fork's depth.
const ROOT_LENGTH: f64 = 0.02;
const LENGTH: f64 = 0.1;
const THICKNESS: f64 = 0.01;
const GAP: f64 = 0.001;
const DEPTH: f64 = 0.02;
const STRESS: f64 = 100e6;
/// Wider than a prong and the gap: a cell that holds the lower prong holds the gap and a part
/// of the upper prong too (its lowest 2.4 mm where the grid sits here, [`OFFSET`]).
const CELL: f64 = 0.017;

fn pulled(options: &Options) -> Solution {
    pulled_within(options, &Limits::default()).unwrap()
}

fn pulled_within(options: &Options, limits: &Limits) -> Result<Solution, fieldcraft_fcm::Error> {
    let surface = fork(ROOT_LENGTH, LENGTH, THICKNESS, GAP, DEPTH);
    let supports = [Support { face: ROOT, fixed: [true; 3], value: [0.0; 3] }];
    let loads = [Load::Traction { face: TIP_UPPER, traction: [STRESS, 0.0, 0.0] }];
    solve(&surface, &STEEL, &supports, &loads, options, limits)
}

/// The middle of the upper (pulled) and of the lower prong at the fraction `along` of their
/// length from the root.
fn middles(along: f64) -> [[f64; 3]; 2] {
    let x = ROOT_LENGTH + along * LENGTH;
    [[x, 1.5 * THICKNESS + GAP, 0.5 * DEPTH], [x, 0.5 * THICKNESS, 0.5 * DEPTH]]
}

/// The stress along the prongs in their middles at `along`, as fractions of the load: the
/// pulled prong's and the other's.
fn shares(solution: &Solution, along: f64) -> [f64; 2] {
    middles(along).map(|x| solution.stress(x).unwrap()[0] / STRESS)
}

/// Where the grid starts, in cells before the fork's lowest corner.
const OFFSET: [f64; 3] = [0.37, 0.21, 0.43];

fn options(gaps: usize) -> Options {
    Options { gaps, offset: OFFSET, ..Options::new(CELL) }
}

/// A point of the upper (pulled) prong 1 mm above the gap, at the fraction `along` of the
/// prongs' length from the root: in the row of cells that holds the lower prong too, so the
/// stress there is read from the piece of a cell that is told apart from the lower prong.
fn above_the_gap(along: f64) -> [f64; 3] {
    [ROOT_LENGTH + along * LENGTH, THICKNESS + GAP + 0.001, 0.5 * DEPTH]
}

#[test]
fn a_fork_pulled_by_one_prong_leaves_the_other_free() {
    let solution = pulled(&options(0));
    let stats = &solution.stats;
    assert!(stats.split_cells > 0 && stats.separated > 0 && !stats.joined && stats.unmeasured_cells == 0, "{stats:?}");
    // The first plane of the grid above the fork's underside is above the gap and below the
    // middle of the upper prong: the row of cells under it holds the lower prong, the gap and
    // the upper prong's lowest part, and the middle of the upper prong is in the row above.
    let plane = (1.0 - OFFSET[1]) * CELL;
    assert!(above_the_gap(0.5)[1] < plane && plane < middles(0.5)[0][1], "the first plane of the grid is at y = {plane}");
    // From two cells off the root on: the stress of the load in the one prong, none in the
    // other, each within a fraction of the load that is about a decade above the largest
    // measured at that section. Measured (the pulled prong's stress off the load in its middle
    // and above the gap, the other prong's stress, the largest other component): at 0.4 of the
    // prongs 4.1e-4, 8.0e-4, 2.5e-4 and 8.6e-4, where the root is still felt: the bound there
    // is a thousandth, which is no decade above; at 0.5 5.7e-6, 9.8e-6, 2.1e-5 and 1.3e-4; at
    // 0.65 1.4e-6, 7.2e-6, 2.0e-6 and 1.3e-5; at 0.8 5.8e-7, 1.8e-6, 2.3e-7 and 2.1e-6; at 0.9
    // 2.1e-6, 3.4e-6, 3.5e-8 and 3.2e-6.
    for (along, within) in [(0.4, 1e-3), (0.5, 1e-3), (0.65, 1e-4), (0.8, 3e-5), (0.9, 3e-5)] {
        let [pulled, free] = shares(&solution, along);
        // The pulled prong where its cell holds the lower prong too: its own piece of the cell.
        let beside = solution.stress(above_the_gap(along)).unwrap();
        let mut other = 0.0f64;
        for stress in middles(along).map(|x| solution.stress(x).unwrap()).iter().chain([&beside]) {
            assert!(stress.iter().all(|s| s.is_finite()), "at {along}: {stress:?}");
            other = stress[1..].iter().fold(other, |most, s| most.max(s.abs() / STRESS));
        }
        println!(
            "at {along} of the prongs: the pulled prong is {:+.1e} off the load in its middle and {:+.1e} above the gap, the other has {free:+.1e} of it; no other stress above {other:.1e} of it",
            pulled - 1.0,
            beside[0] / STRESS - 1.0
        );
        assert!((pulled - 1.0).abs() < within && free.abs() < within, "at {along}: {pulled} and {free}");
        assert!((beside[0] / STRESS - 1.0).abs() < within, "at {along}, above the gap: {beside:?}");
        // And no other stress in either.
        assert!(other < within, "at {along}: another stress of {other:.1e} of the load");
    }
    // The stretch of the pulled prong between two of its sections, and none of the other.
    let stretch = |from: f64, to: f64, prong: usize| {
        solution.displacement(middles(to)[prong]).unwrap()[0] - solution.displacement(middles(from)[prong]).unwrap()[0]
    };
    let exact = STRESS * 0.4 * LENGTH / STEEL.young;
    println!("stretch from 0.5 to 0.9 of the prongs: {:.6e} (exact {exact:.6e}), the other {:.3e}", stretch(0.5, 0.9, 0), stretch(0.5, 0.9, 1));
    // Measured: the pulled prong's stretch is 1e-6 off σ L / E, and the other prong's is 5e-7
    // of it; both bounds are a decade above.
    assert!((stretch(0.5, 0.9, 0) / exact - 1.0).abs() < 1e-5);
    assert!(stretch(0.5, 0.9, 1).abs() < 1e-5 * exact);
    // The root carries the load: equilibrium holds for the discrete solution, so to the rounding
    // of the solve (7e-15 of the load here; the bound is the one `tests/corpus.rs` has for it).
    let load = STRESS * THICKNESS * DEPTH;
    let unbalanced = (solution.reactions[0].force[0] + load).abs() / load;
    println!("the reaction of the root is {unbalanced:.1e} of the load off it");
    assert!(unbalanced < 1e-9, "{:?}", solution.reactions);
}

/// What telling the pieces apart is for: one polynomial a cell holds the prongs together along
/// their whole length, and the prong that is not pulled takes a tenth of the load.
///
/// Measured: 0.8920 of the load in the pulled prong and 0.1080 in the other at half their
/// length, 0.8897 and 0.1102 at 0.8 of it. That tenth is a measurement and no theory gives it:
/// the 0.08 asserted is a loose bound below it. What theory gives is asserted beside it: the
/// root carries the whole load (the reaction, to the rounding of the solve), and two equal
/// prongs welded along their whole length would share it equally, so the prong that is not
/// pulled never has more than half. The two stresses read in the middles of the prongs add up
/// to the load's to 1e-4 (asserted a decade above): that is what the stress in the middle of
/// each section is, not the force the section carries, which the reaction holds.
#[test]
fn joined_the_prongs_share_the_load() {
    let solution = pulled(&Options { separate: false, ..options(0) });
    assert_eq!((solution.stats.split_cells, solution.stats.separated), (0, 0));
    let load = STRESS * THICKNESS * DEPTH;
    let unbalanced = (solution.reactions[0].force[0] + load).abs() / load;
    assert!(unbalanced < 1e-9, "the reaction is {unbalanced:.1e} of the load off it: {:?}", solution.reactions);
    for along in [0.5, 0.8] {
        let [pulled, free] = shares(&solution, along);
        assert!(pulled.is_finite() && free.is_finite(), "at {along}: {pulled} and {free}");
        println!(
            "joined, at {along} of the prongs: {pulled:.4} of the load in the pulled prong, {free:.4} in the other, {:+.1e} off the whole load together",
            pulled + free - 1.0
        );
        assert!(pulled < 0.92 && free > 0.08, "at {along}: {pulled} and {free}");
        assert!(free < 0.5 && (pulled + free - 1.0).abs() < 1e-3, "at {along}: {pulled} and {free}");
    }
}

/// Where the gap ends, the cell joins the two prongs over its own length. Dividing the cells
/// there ([`Options::gaps`]) shortens that: a tenth of the prongs' length from the root, the
/// prong that is not pulled carries 4.7 % of the load on the grid's own cells and 0.3 % on
/// cells divided twice, where the pulled prong is 0.3 % off the load. The bounds of 3 % and 1 %
/// lie between the two measured values: they assert the direction and no accuracy.
#[test]
fn cells_are_divided_where_the_gap_ends() {
    let (coarse, divided) = (pulled(&options(0)), pulled(&options(2)));
    assert_eq!(coarse.stats.levels[1..], [0; 6]);
    assert!(divided.stats.levels[1] > 0 && divided.stats.levels[2] > 0, "{:?}", divided.stats.levels);
    let ([_, before], [pulled, after]) = (shares(&coarse, 0.1), shares(&divided, 0.1));
    println!(
        "a tenth along the prongs: {before:.4} of the load in the free prong, {after:.4} with the cells divided at the root, where the pulled prong is {:+.1e} off the load",
        pulled - 1.0
    );
    assert!(before.abs() > 0.03 && after.abs() < 0.01 && (pulled - 1.0).abs() < 0.01, "{before}, {after}, {pulled}");
    // Far from the root nothing changes: measured 1.4e-7 off the load in the pulled prong and
    // 1.3e-9 of it in the other, asserted a decade above the larger.
    let [pulled, free] = shares(&divided, 0.8);
    println!(
        "at 0.8 of the prongs, cells divided at the root: the pulled prong is {:+.1e} off the load, the other has {free:+.1e} of it",
        pulled - 1.0
    );
    assert!((pulled - 1.0).abs() < 2e-6 && free.abs() < 2e-6, "{pulled} and {free}");
}

/// Levels at the end of the gap that do not fit are given up, and the solution says how many
/// ([`fieldcraft_fcm::Stats::dropped_gap_levels`]): with room for the unknowns of the step
/// without those cells and for no more, the two levels asked for are dropped, and the result is
/// that of the step without them, bit for bit. A limit the step reaches without any such cell
/// is the step's own and is returned.
#[test]
fn levels_at_the_gap_that_do_not_fit_are_given_up_and_counted() {
    let (coarse, divided) = (pulled(&options(0)), pulled(&options(2)));
    assert_eq!((coarse.stats.gap_cells, coarse.stats.dropped_gap_levels), (0, 0), "{:?}", coarse.stats);
    // Seven cells more for every cell divided, of which some hold no material.
    assert!(divided.stats.gap_cells > 0 && divided.stats.gap_cells % 7 == 0 && divided.stats.dropped_gap_levels == 0, "{:?}", divided.stats);
    let cells = |solution: &Solution| solution.stats.levels.iter().sum::<usize>();
    assert!(cells(&divided) > cells(&coarse) && cells(&divided) <= cells(&coarse) + divided.stats.gap_cells, "{:?}", divided.stats);
    let room = |unknowns: usize| Limits { max_dofs: unknowns, ..Limits::default() };
    let fewer = pulled_within(&options(2), &room(coarse.stats.unknowns)).unwrap();
    assert_eq!((fewer.stats.dropped_gap_levels, fewer.stats.gap_cells), (2, 0), "{:?}", fewer.stats);
    assert_eq!(
        (fewer.strain_energy.to_bits(), fewer.stats.unknowns, fewer.stats.levels),
        (coarse.strain_energy.to_bits(), coarse.stats.unknowns, coarse.stats.levels)
    );
    // Room for one level and not for two: one is dropped.
    let one = pulled(&options(1));
    assert!(one.stats.unknowns < divided.stats.unknowns && one.stats.gap_cells > 0, "{:?}", one.stats);
    let fewer = pulled_within(&options(2), &room(one.stats.unknowns)).unwrap();
    assert_eq!((fewer.stats.dropped_gap_levels, fewer.strain_energy.to_bits()), (1, one.strain_energy.to_bits()), "{:?}", fewer.stats);
    // Too large without a cell at the gap: no level less would fit either.
    let error = pulled_within(&options(2), &room(coarse.stats.unknowns - 1)).unwrap_err();
    assert!(matches!(error, fieldcraft_fcm::Error::Limit(_)), "{error}");
}

/// A round of [`Options::adapt`] makes cells for the solution that are at most one level
/// deeper than the solution before it had; the cells at the end of a gap are divided again in
/// every solve, as far as [`Options::gaps`] says, and that is to the finest level the options
/// allow. Two rounds are asked for and the first ends them (it settles within any change):
/// without a level at the gap its cells are of level 1, where the options allow 2; with one
/// level at the gap no cell is deeper than the 3 they allow then.
#[test]
fn a_round_goes_one_level_deeper_and_the_end_of_a_gap_as_deep_as_asked() {
    let one_round = |gaps: usize| pulled(&Options { adapt: 2, settle: 1e30, ..options(gaps) }).stats;
    let (alone, with_gap) = (one_round(0), one_round(1));
    println!("after one round of two: cells by level {:?}; with a level at the gap {:?}", alone.levels, with_gap.levels);
    assert!(alone.rounds == 1 && alone.levels[1] > 0 && alone.levels[2..].iter().all(|cells| *cells == 0), "{alone:?}");
    assert!(with_gap.rounds == 1 && with_gap.gap_cells > 0 && with_gap.levels[4..].iter().all(|cells| *cells == 0), "{with_gap:?}");
}

/// The same bits on one thread and on several, with islands and cells divided where the gap ends.
#[test]
fn the_result_with_islands_does_not_depend_on_the_threads() {
    let run = |threads: usize| {
        fieldcraft_parallel::with_threads(threads, || {
            let solution = pulled(&options(1));
            // Islands, and cells divided where the gap ends: or this would be the plain solve.
            let stats = &solution.stats;
            assert!(stats.split_cells > 0 && stats.separated > 0 && stats.levels[1] > 0 && !stats.joined && stats.unmeasured_cells == 0, "{stats:?}");
            let mut bits = vec![solution.strain_energy.to_bits(), solution.stats.unknowns as u64, solution.stats.separated as u64];
            for along in [0.05, 0.3, 0.9] {
                for x in middles(along) {
                    bits.extend(solution.displacement(x).unwrap().map(f64::to_bits));
                    bits.extend(solution.stress(x).unwrap().map(f64::to_bits));
                }
            }
            bits
        })
    };
    let one = run(1);
    assert_eq!(one, run(2));
    assert_eq!(one, run(7));
}

/// Rounds that follow the solution ([`Options::adapt`]) on a part with a gap: both rounds are
/// done, and the prong that is not pulled stays free (measured at 0.8 of the prongs: 1.4e-7 off
/// the load in the pulled prong and 8.5e-10 of it in the other, asserted a decade above the
/// larger). Two seconds.
#[test]
fn rounds_keep_the_pieces_apart() {
    let started = std::time::Instant::now();
    let solution = pulled(&Options { adapt: 2, ..options(1) });
    let stats = &solution.stats;
    println!("{} rounds in {:.1} s, cells by level {:?}, left out {}", stats.rounds, started.elapsed().as_secs_f64(), stats.levels, stats.left_out);
    assert!(stats.rounds == 2 && !stats.left_out && stats.split_cells > 0 && stats.separated > 0 && !stats.joined, "{stats:?}");
    let [pulled, free] = shares(&solution, 0.8);
    println!("at 0.8 of the prongs, after the rounds: the pulled prong is {:+.1e} off the load, the other has {free:+.1e} of it", pulled - 1.0);
    assert!((pulled - 1.0).abs() < 2e-6 && free.abs() < 2e-6, "{pulled} and {free}");
}

/// The levels of [`Options::gaps`] and the rounds of [`Options::adapt`] together make no cell
/// finer than the two ask for, the level the surface is moved onto the planes of: a round does
/// not divide a cell that the end of a gap has already brought to that level. A share of nearly
/// all of the indicator marks almost every cell, those too; the rounds then made 208 cells of
/// level 4 here, where one level at the gaps and two rounds ask for 3. Three seconds.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn rounds_and_gaps_stay_within_the_levels_asked_for() {
    let (gaps, adapt) = (1, 2);
    let stats = pulled(&Options { adapt, share: 0.99, ..options(gaps) }).stats;
    println!("{gaps} level at gaps, {adapt} rounds of nearly all cells: cells by level {:?}", stats.levels);
    assert!(stats.rounds == adapt && !stats.left_out, "{stats:?}");
    // They reach the finest level, and stop there.
    assert!(stats.levels[gaps + adapt] > 0 && stats.levels[gaps + adapt + 1..].iter().all(|cells| *cells == 0), "{:?}", stats.levels);
}

/// Where no cell holds a gap, telling pieces apart changes nothing: the same unknowns and the
/// same bits, on cells of several levels too.
#[test]
fn a_part_without_gaps_is_solved_as_it_was() {
    let tube = quarter_tube(0.1, 0.2, 0.05, 32);
    let supports = [
        Support { face: AT_X0, fixed: [true, false, false], value: [0.0; 3] },
        Support { face: AT_Y0, fixed: [false, true, false], value: [0.0; 3] },
        Support { face: AT_Z0, fixed: [false, false, true], value: [0.0; 3] },
        Support { face: AT_Z1, fixed: [false, false, true], value: [0.0; 3] },
    ];
    let loads = [Load::Pressure { face: INNER, pressure: STRESS }];
    let run = |separate: bool, gaps: usize| {
        // A limit of a quarter of a radian a cell leaves cells of the first level between those
        // divided twice at the bore and the grid's own (the limit of degree 2 divides them all
        // twice).
        let options = Options { degree: 2, refine: 2, turn: Some(0.25), separate, gaps, offset: OFFSET, ..Options::new(0.1) };
        let solution = solve(&tube, &STEEL, &supports, &loads, &options, &Limits::default()).unwrap();
        assert_eq!((solution.stats.split_cells, solution.stats.separated, solution.stats.joined), (0, 0, false));
        let levels = &solution.stats.levels;
        assert!(levels[1] > 0 && levels[2] > 0 && levels[3..].iter().all(|cells| *cells == 0), "cells of several levels: {levels:?}");
        let mut bits = vec![solution.strain_energy.to_bits(), solution.stats.unknowns as u64, solution.stats.factor_entries as u64];
        for x in [[0.1, 0.0, 0.0], [0.0, 0.2, 0.05], [0.11, 0.1, 0.02], [0.14, 0.03, 0.04]] {
            bits.extend(solution.displacement(x).unwrap().map(f64::to_bits));
            bits.extend(solution.stress(x).unwrap().map(f64::to_bits));
        }
        bits
    };
    let plain = run(false, 0);
    assert_eq!(plain, run(true, 0));
    assert_eq!(plain, run(true, 3));
}

/// A wall that goes on from a cell into the next past a corner of theirs is no gap. Where
/// small cells lie beside large ones, a small cell and the large one beside it can each hold
/// a part of one wall with none of it in the face between them, the wall passing through the
/// small cell's neighbour: the two parts lie close together, and look the same way. A quarter
/// tube whose cells are divided for its bore and not for its outer wall has such cells along
/// the outer wall. None of them holds the sides of a gap together, and with cells asked for
/// where gaps end none is divided.
#[test]
fn a_wall_that_goes_on_past_a_corner_is_no_gap() {
    let surface = quarter_tube(0.1, 0.14, 0.05, 64);
    let supports = [slide(AT_X0, 0), slide(AT_Y0, 1), slide(AT_Z0, 2), slide(AT_Z1, 2)];
    let loads = [Load::Pressure { face: INNER, pressure: STRESS }];
    for gaps in [0, 2] {
        let options = Options { refine: 1, gaps, ..Options::new(0.03) };
        let stats = solve(&surface, &STEEL, &supports, &loads, &options, &Limits::default()).unwrap().stats;
        // Cells of both sizes, and none smaller.
        assert!(stats.levels[0] > 0 && stats.levels[1] > 0 && stats.levels[2..].iter().all(|cells| *cells == 0), "{stats:?}");
        assert_eq!((stats.holding, stats.gap_cells, stats.separated, stats.unmeasured_cells), (0, 0, 0, 0), "{stats:?}");
    }
}

/// A strip of material beside an edge at which the surface is tangent to a cell's face is still
/// joined to the cell across that face. A quarter of a thick tube under pressure, cut by the
/// plane y = 0: its bore meets that plane at x = 1, a plane of the cells that are divided
/// twice, and is tangent to it there, so the cell before x = 1 holds a strip of the wall that
/// thins to nothing along the edge. Nothing is told apart in a part without gaps, and the
/// stress on the bore is Lamé's; it was a thousand times that in the strip when the cell was
/// taken for cut loose from the wall behind it.
#[test]
fn a_strip_beside_a_tangent_edge_is_not_cut_loose() {
    let (a, b, nu) = (1.0f64, 4.0f64, 0.3);
    let surface = quarter_tube(a, b, 1.0, 256);
    let material = Material { young: 1000.0, poisson: nu, density: 0.0 };
    let supports = [slide(AT_X0, 0), slide(AT_Y0, 1), slide(AT_Z0, 2), slide(AT_Z1, 2)];
    let loads = [Load::Pressure { face: INNER, pressure: 1.0 }];
    let options = Options { degree: 3, refine: 2, offset: [0.0, 0.21, 0.0], ..Options::new(1.0) };
    let solution = solve(&surface, &material, &supports, &loads, &options, &Limits::default()).unwrap();
    assert_eq!((solution.stats.separated, solution.stats.joined), (0, false), "{:?}", solution.stats);
    assert!(solution.stats.smallest_fraction < 1e-3, "the strip is in a cell: {:?}", solution.stats);
    // Divided twice at the bore, which is what degree 3 asks for there, and no further.
    let levels = &solution.stats.levels;
    assert!(levels[2] > 0 && levels[3..].iter().all(|cells| *cells == 0) && solution.stats.turning_cells == 0, "{:?}", solution.stats);
    // Lamé's stresses at the bore in plane strain, as the von Mises stress.
    let scale = a * a / (b * b - a * a);
    let (radial, hoop) = (scale * (1.0 - b * b / (a * a)), scale * (1.0 + b * b / (a * a)));
    let (axial, mut worst) = (nu * (radial + hoop), 0.0f64);
    let exact = (0.5 * ((radial - hoop).powi(2) + (hoop - axial).powi(2) + (axial - radial).powi(2))).sqrt();
    for i in 0..400 {
        // On the bore, the closer together the nearer the plane y = 0.
        let angle = std::f64::consts::FRAC_PI_2 * (i as f64 / 400.0).powi(3);
        for z in [0.3, 0.7] {
            let stress = solution.von_mises([a * libm::cos(angle), a * libm::sin(angle), z]).unwrap();
            // `f64::max` would pass over a stress that is no number.
            assert!(stress.is_finite(), "the stress on the bore at {angle} rad, z = {z}: {stress}");
            worst = worst.max((stress / exact - 1.0).abs());
        }
    }
    // Within 1 %, the bound the stress on a bore has at these cells a radius
    // (`tests/turning.rs`); measured 0.18 %.
    println!("the stress on the bore is within {worst:.2e} of Lamé's");
    assert!(worst < 0.01, "the stress on the bore is {:.2e} off", worst);
}
