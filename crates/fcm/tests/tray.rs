//! A real sheet metal part: a tray of 2 mm steel, 400 × 300 mm with four walls 50 mm high bent
//! up from its floor, built by SolidCraft's sheet metal commands from the recipe below (a base
//! flange, four edge flanges with an inside bend radius of 2 mm, a Ø60 passage and six Ø8 holes
//! in the floor, two Ø6 holes in each long wall). Its four corners are open: the ends of two
//! neighbouring walls are 2 mm apart, as the bends leave them.
//!
//! A cell of a twentieth of the tray's diagonal is 25 mm, a dozen sheet thicknesses, and holds
//! both walls at a corner. Two load cases show what that does:
//! - **Hung by one wall.** The outside of the back wall is fixed and 100 N pull the front wall
//!   down. Everything goes through the bend along the back wall; the side walls end free at the
//!   back corners. One polynomial a cell joins them to the back wall there, and they carry the
//!   load as ribs: the floor then sags a small fraction of what it does with the pieces of
//!   material told apart ([`Options::separate`]), and less again than with the cells divided
//!   where the gaps end ([`Options::gaps`]).
//! - **Bolted.** The four holes near the corners are fixed and a pressure of 1 kPa acts on the
//!   floor. The corners carry little, and joined or not the floor sags the same.
//!
//! This part has no closed form and no published value, so nothing here is compared with a
//! reference and no accuracy is claimed: the stress and the deflection of a grid solution are
//! checked where there is a standard (`tests/benchmarks.rs`, `tests/lame.rs`, `tests/gap.rs`).
//! What is asserted is what must hold on a real sheet metal part whatever its deflection is:
//! the supports carry the load in both cases (the pull, and the pressure times the area of the
//! floor's face), the cells hold the part's volume, the floor sags downward, the pieces are
//! told apart in some cells and the step is solved without joining them, the cells are divided
//! where the gaps end and every round asked for is done, and the sag changes with each of the
//! options in the direction the mechanics says. How much it changes is measured and stated
//! with the assertions; the bounds there are no more than that.
//!
//! The numbers are in the consistent set millimetre, newton, megapascal.

use std::collections::BTreeMap;
use std::time::Instant;

use fieldcraft_fcm::{Load, Material, Options, Support, solve};
use fieldcraft_geometry::{open_design, script_design};
use fieldcraft_mesh::surface::{BoundarySurface, SurfaceOptions};
use fieldcraft_solver::Limits;

const STEEL: Material = Material { young: 210_000.0, poisson: 0.3, density: 7.85e-9 };
/// The tray's design: SolidCraft's own script form.
const RECIPE: &str = r#"{"commands": [
  {"command": "sheet.manage_rules", "params": {"name": "Steel2", "thickness": "2 mm", "k_factor": "0.44", "bend_radius": "2 mm", "active": true}},
  {"command": "sketch.create", "params": {"plane": "XY", "name": "BaseSketch"}},
  {"command": "sketch.draw.dimensioned", "params": {"command": "sketch.rectangle.center", "params": {"center": [0, 0], "corner": [200, 150]}, "dimensions": {"width": "400", "height": "300"}}},
  {"command": "sketch.finish", "params": {}},
  {"command": "sheet.flange", "params": {"sketch": "BaseSketch", "type": "base", "name": "Base", "body_name": "Tray"}},
  {"command": "sheet.flange", "params": {"type": "edge", "edges": [[0, 150, 2], [0, -150, 2], [200, 0, 2], [-200, 0, 2]], "height": 50, "angle": "90 deg", "name": "Walls", "body": "Tray"}},
  {"command": "solid.hole", "params": {"position": [0, 0, 2], "diameter": 60, "name": "Passage"}},
  {"command": "solid.hole", "params": {"position": [150, 100, 2], "diameter": 8, "name": "Mount1"}},
  {"command": "solid.hole", "params": {"position": [-150, 100, 2], "diameter": 8, "name": "Mount2"}},
  {"command": "solid.hole", "params": {"position": [150, -100, 2], "diameter": 8, "name": "Mount3"}},
  {"command": "solid.hole", "params": {"position": [-150, -100, 2], "diameter": 8, "name": "Mount4"}},
  {"command": "solid.hole", "params": {"position": [0, 100, 2], "diameter": 8, "name": "Mount5"}},
  {"command": "solid.hole", "params": {"position": [0, -100, 2], "diameter": 8, "name": "Mount6"}},
  {"command": "solid.hole", "params": {"position": [100, 150, 30], "diameter": 6, "depth": 2, "name": "Side1"}},
  {"command": "solid.hole", "params": {"position": [-100, 150, 30], "diameter": 6, "depth": 2, "name": "Side2"}},
  {"command": "solid.hole", "params": {"position": [100, -150, 30], "diameter": 6, "depth": 2, "name": "Side3"}},
  {"command": "solid.hole", "params": {"position": [-100, -150, 30], "diameter": 6, "depth": 2, "name": "Side4"}}
]}"#;
/// The volume of the tray, mm³: the flat pattern's bends and holes worked out by hand agree
/// with what SolidCraft measures.
const VOLUME: f64 = 361_623.99;
/// A twentieth of the tray's diagonal: the cell an application takes when none is given.
const CELL: f64 = 25.12468905280223;
/// The pull on the front wall of the tray that hangs by its back wall, N, and the pressure on
/// the floor of the bolted one, MPa.
const PULL: f64 = 100.0;
const PRESSURE: f64 = 0.001;
/// How far the reaction may be from the load, N: equilibrium holds for the discrete solution,
/// so this is what the solve loses, about a decade above the largest measured. Bolted, 7.1e-9 N
/// of 111.3 N. Hung without rounds, 1.8e-7 N of 100 N. Hung with two rounds that follow the
/// solution, which divide cells down to a 32nd of the grid's, 8.3e-5 N: the bound there is
/// 1e-4 N, which is no decade above.
const REACTION_BOLTED: f64 = 1e-7;
const REACTION_HUNG: f64 = 2e-6;
const REACTION_HUNG_AFTER_ROUNDS: f64 = 1e-4;

struct Tray {
    surface: BoundarySurface,
    /// The faces of the four bolt holes near the corners, the floor's upper face and the
    /// outsides of the back and the front wall.
    bolts: Vec<u32>,
    floor: u32,
    back: u32,
    front: u32,
    /// The area of the floor's upper face, summed from its triangles.
    floor_area: f64,
}

fn tray(tolerance: f64) -> Tray {
    let design = open_design(&script_design(RECIPE).unwrap()).unwrap();
    assert!(design.errors.is_empty(), "{:?}", design.errors);
    let body = design.body("Tray").unwrap();
    let measured = body.measure().unwrap().volume;
    assert!((measured / VOLUME - 1.0).abs() < 1e-6, "volume {measured}");
    let mesh = body.tessellate(tolerance).unwrap();
    let options = SurfaceOptions { weld_distance: mesh.weld_distance, ..SurfaceOptions::default() };
    let surface = BoundarySurface::new(&mesh.positions, &mesh.triangles, &mesh.tri_face, &options).unwrap();
    // The faces by where they are: the box each face's triangles lie in.
    let mut boxes: BTreeMap<u32, ([f64; 3], [f64; 3])> = BTreeMap::new();
    for (triangle, tag) in surface.triangles().iter().zip(surface.tri_face()) {
        let (lo, hi) = boxes.entry(*tag).or_insert(([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]));
        for v in triangle {
            let p = surface.points()[*v as usize];
            for a in 0..3 {
                lo[a] = lo[a].min(p[a]);
                hi[a] = hi[a].max(p[a]);
            }
        }
    }
    let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
    let flat = |axis: usize, at: f64, least: f64| -> u32 {
        let found: Vec<u32> = boxes
            .iter()
            .filter(|(_, (lo, hi))| near(lo[axis], at) && near(hi[axis], at) && hi[(axis + 1) % 3] - lo[(axis + 1) % 3] > least)
            .map(|(tag, _)| *tag)
            .collect();
        assert_eq!(found.len(), 1, "one face in the plane {at} across axis {axis}: {found:?}");
        found[0]
    };
    // The halves of the Ø8 holes at (±150, ±100): within 4 mm of their axes, through the floor.
    let bolts: Vec<u32> = boxes
        .iter()
        .filter(|(_, (lo, hi))| {
            let centre = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
            near(lo[2], 0.0)
                && near(hi[2], 2.0)
                && hi[0] - lo[0] < 8.1
                && hi[1] - lo[1] < 8.1
                && (centre[0].abs() - 150.0).abs() < 4.1
                && (centre[1].abs() - 100.0).abs() < 4.1
        })
        .map(|(tag, _)| *tag)
        .collect();
    assert_eq!(bolts.len(), 8, "{bolts:?}");
    let floor = flat(2, 2.0, 300.0);
    let floor_area: f64 = (surface.triangles().iter().zip(surface.tri_face()))
        .filter(|(_, tag)| **tag == floor)
        .map(|(triangle, _)| {
            let [a, b, c] = triangle.map(|v| surface.points()[v as usize]);
            // The face is in a plane z = const: half the cross product's z.
            0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).abs()
        })
        .sum();
    assert!(floor_area > 0.0, "the floor's face has no area");
    Tray { floor, back: flat(1, 150.0, 40.0), front: flat(1, -150.0, 40.0), bolts, surface, floor_area }
}

/// The sag at the floor's edge at the passage, and the solution's own account.
fn sag(tray: &Tray, hung: bool, options: &Options) -> (f64, String) {
    let (supports, loads): (Vec<Support>, Vec<Load>) = if hung {
        (vec![Support { face: tray.back, fixed: [true; 3], value: [0.0; 3] }], vec![Load::Force { face: tray.front, force: [0.0, 0.0, -PULL] }])
    } else {
        (
            tray.bolts.iter().map(|face| Support { face: *face, fixed: [true; 3], value: [0.0; 3] }).collect(),
            vec![Load::Pressure { face: tray.floor, pressure: PRESSURE }],
        )
    };
    let started = Instant::now();
    let solution = solve(&tray.surface, &STEEL, &supports, &loads, options, &Limits::default()).unwrap();
    let stats = &solution.stats;
    assert!(!stats.joined, "{stats:?}");
    // What was asked for was done: pieces told apart in some cells when they are to be (the
    // corners), cells divided where the gaps end (one level at the curved faces is all the
    // surface divides, so cells of a deeper level are theirs or a round's), and every round.
    assert_eq!(stats.split_cells > 0 && stats.separated > 0, options.separate, "{stats:?}");
    assert!(options.gaps == 0 || stats.levels[2..].iter().sum::<usize>() > 0, "no cell is divided where a gap ends: {:?}", stats.levels);
    assert!(stats.rounds == options.adapt && !stats.left_out, "{} rounds of {}: {stats:?}", stats.rounds, options.adapt);
    let volume_error = (stats.volume - stats.surface_volume).abs() / stats.surface_volume;
    assert!(volume_error < 1e-4, "volume error {volume_error}");
    let total = solution.reactions.iter().fold([0.0; 3], |sum, r| [sum[0] + r.force[0], sum[1] + r.force[1], sum[2] + r.force[2]]);
    // The supports carry the load, straight up: the back wall the pull on the front one, the
    // bolts the pressure on the floor's upper face, which lies in a plane z = const.
    let load = if hung { PULL } else { PRESSURE * tray.floor_area };
    // A maximum passes over what is no number.
    assert!(total.iter().all(|force| force.is_finite()), "the reaction is {total:?}");
    let unbalanced = (total[2] - load).abs().max(total[0].abs()).max(total[1].abs());
    let within = match (hung, options.adapt) {
        (false, _) => REACTION_BOLTED,
        (true, 0) => REACTION_HUNG,
        (true, _) => REACTION_HUNG_AFTER_ROUNDS,
    };
    assert!(unbalanced < within, "the reaction is {total:?} against {load} N, {unbalanced:.1e} N off");
    let account = format!(
        "{} unknowns, {} rounds (the last changed the strain energy by {:.2} %), cells by level {:?}, {} cells of several pieces ({} unknowns more), reaction {:.3?} N ({unbalanced:.1e} N off the load), {:.1} s",
        stats.unknowns,
        stats.rounds,
        100.0 * stats.settled,
        stats.levels,
        stats.split_cells,
        stats.separated,
        total,
        started.elapsed().as_secs_f64()
    );
    // The loads push the floor down.
    let sag = -solution.displacement([30.0, 0.0, 2.0]).unwrap()[2];
    assert!(sag.is_finite() && sag > 0.0, "the floor sags {sag} mm");
    (sag, account)
}

#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn a_sheet_metal_tray_with_open_corners() {
    let tray = tray(0.05);
    println!("{} triangles", tray.surface.triangles().len());
    let grid = |separate: bool, gaps: usize| Options { refine: 1, separate, gaps, offset: [0.37, 0.21, 0.43], ..Options::new(CELL) };

    // Hung by its back wall. Joined, the side walls carry the load as ribs.
    let (joined, account) = sag(&tray, true, &grid(false, 0));
    println!("hung, corners joined: {joined:.4} mm ({account})");
    // Told apart, the walls are still held together where the gap between them ends.
    let (apart, account) = sag(&tray, true, &grid(true, 0));
    println!("hung, pieces told apart: {apart:.4} mm ({account})");
    // With the cells divided where the gaps end, what is left is the plate's own bending.
    let (divided, account) = sag(&tray, true, &grid(true, 4));
    println!("hung, cells divided where the gaps end: {divided:.4} mm ({account})");
    // Measured: 0.0268 mm joined, 1.0543 mm told apart and 1.9142 mm with the cells divided
    // where the gaps end. Joined it is 0.014 of the last, and told apart 39 times the first:
    // the twentieth and the ten times asserted are loose bounds on those two ratios and come
    // from nothing else. The order of the three is what the mechanics says.
    assert!(joined < 0.05 * divided, "joined, the tray sags {joined} mm of {divided}");
    assert!(apart > 10.0 * joined && apart < divided, "{joined}, {apart}, {divided}");

    // And with the cells divided where the solution is least resolved, which is the bend along
    // the wall that holds the tray: the rounds add functions there, and the tray gives more.
    let rounds = Options { adapt: 2, ..grid(true, 4) };
    let (adapted, account) = sag(&tray, true, &rounds);
    println!("hung, two rounds that follow the solution: {adapted:.4} mm ({account})");
    assert!(adapted > divided, "{adapted} after {divided}");

    // Bolted. The corners carry little: joined or not, and with the rounds, the floor sags the
    // same to a few per cent. Measured: 0.15079 mm joined, 0.15203 mm told apart with the cells
    // divided where the gaps end and 0.15328 mm after two rounds, 0.8 % either side of the
    // middle one; the 3 % asserted is a loose bound on that.
    let (bolted_joined, account) = sag(&tray, false, &grid(false, 0));
    println!("bolted, corners joined: {bolted_joined:.5} mm ({account})");
    let (bolted, account) = sag(&tray, false, &grid(true, 4));
    println!("bolted, pieces told apart and cells divided where the gaps end: {bolted:.5} mm ({account})");
    let (bolted_adapted, account) = sag(&tray, false, &rounds);
    println!("bolted, two rounds that follow the solution: {bolted_adapted:.5} mm ({account})");
    assert!(
        (bolted_joined / bolted - 1.0).abs() < 0.03 && (bolted_adapted / bolted - 1.0).abs() < 0.03,
        "{bolted_joined}, {bolted}, {bolted_adapted}"
    );
}
