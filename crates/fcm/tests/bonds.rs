//! Theory: a bar in uniaxial tension has a constant stress, whatever it is cut into. Two blocks
//! end to end, each on a grid of its own and bonded where they touch, carry σ_xx = σ₀ through
//! the bond with every other stress zero, and u_x grows by σ₀ / E along each (S. P. Timoshenko,
//! J. N. Goodier, *Theory of Elasticity*, 3rd ed., McGraw-Hill 1970, the uniform tension of a
//! prismatic bar; with Poisson's ratio zero in both blocks the two may be of unlike materials).
//! Every degree represents that exactly, so with all faces on planes of the grids, where no
//! cell holds anything fictitious, the answer is exact to rounding on any two grids: the patch
//! test of the bond. And whatever the grids, the bond carries the whole load: the reaction of
//! the support behind it is the load. Through a joint that slides the same bar goes with each
//! block as narrow as its own Poisson's ratio makes it; bonded, the two would have to agree on
//! their width where they meet.

mod common;

use common::{X_HI, X_LO, Y_HI, Y_LO, Z_HI, Z_LO, block, slide};
use fieldcraft_fcm::{Assembly, Basis, Bond, Curved, Error, Grip, Load, Material, Options, Part, Solver, Support, solve_assembly, step_bound};
use fieldcraft_mesh::surface::BoundarySurface;
use fieldcraft_solver::Limits;

const STEEL: Material = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
const ALUMINIUM: Material = Material { young: 70e9, poisson: 0.33, density: 2700.0 };
const STRESS: f64 = 100e6;
/// Where the two blocks meet, the end of the second, and the cross-section of both.
const MEET: f64 = 0.45;
const END: f64 = 1.05;
const ACROSS: [f64; 2] = [0.6, 0.3];
/// The cell sizes whose planes the faces lie on: 3 × 4 × 2 cells and 6 × 6 × 3, so that the
/// face the two blocks share is 4 × 2 cells of the one on 6 × 3 of the other.
const CELLS: [f64; 2] = [0.15, 0.1];

fn blocks() -> [BoundarySurface; 2] {
    [block([0.0; 3], [MEET, ACROSS[0], ACROSS[1]]), block([MEET, 0.0, 0.0], [END, ACROSS[0], ACROSS[1]])]
}

/// The bar of the two blocks pulled at its far end, held at its near end along x and on two of
/// its sides across, with the bond between the two named from either body and holding them as
/// `grip` says.
fn pulled(materials: [Material; 2], options: [Options; 2], grip: Grip, swap: bool) -> Result<Assembly, Error> {
    let surfaces = blocks();
    let near = [slide(X_LO, 0), slide(Y_LO, 1), slide(Z_LO, 2)];
    let far = [slide(Y_LO, 1), slide(Z_LO, 2)];
    let loads = [Load::Traction { face: X_HI, traction: [STRESS, 0.0, 0.0] }];
    let parts = [
        Part { surface: &surfaces[0], material: materials[0], supports: &near, loads: &[], options: options[0], curved: &[] },
        Part { surface: &surfaces[1], material: materials[1], supports: &far, loads: &loads, options: options[1], curved: &[] },
    ];
    let (first, second) = ((0, vec![X_HI]), (1, vec![X_LO]));
    let (first, second) = if swap { (second, first) } else { (first, second) };
    solve_assembly(&parts, &[Bond { first, second, tolerance: 1e-9, grip }], &Limits::default())
}

/// The largest errors of the displacement (relative to the bar's elongation) and of the stress
/// (relative to σ₀) over points in both blocks, on their surfaces and on the bond.
fn errors(assembly: &Assembly, materials: [Material; 2]) -> (f64, f64) {
    let stretch = |x: f64| STRESS * (x.min(MEET) / materials[0].young + (x - MEET).max(0.0) / materials[1].young);
    let elongation = stretch(END);
    let (mut displacement, mut stress) = (0.0f64, 0.0f64);
    for (body, (from, to)) in [(0.0, MEET), (MEET, END)].into_iter().enumerate() {
        let (solution, material) = (&assembly.solutions[body], materials[body]);
        for fx in [0.0, 0.07, 0.31, 0.5, 0.88, 1.0] {
            for fy in [0.0, 0.23, 0.6, 1.0] {
                for fz in [0.0, 0.41, 1.0] {
                    let x = [from + fx * (to - from), fy * ACROSS[0], fz * ACROSS[1]];
                    let across = -material.poisson * STRESS / material.young;
                    let exact = [stretch(x[0]), across * x[1], across * x[2]];
                    let (u, s) = solution.at(x).unwrap();
                    // A number that is none would pass every comparison below.
                    assert!(u.iter().chain(&s).all(|value| value.is_finite()), "body {body}: {u:?}, {s:?} at {x:?}");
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
    }
    (displacement, stress)
}

fn check(name: &str, assembly: &Assembly, materials: [Material; 2], tolerance: f64) {
    let (displacement, stress) = errors(assembly, materials);
    let area = ACROSS[0] * ACROSS[1];
    let stats: Vec<_> = assembly.solutions.iter().map(|solution| solution.stats).collect();
    println!(
        "{name}: {} + {} unknowns, bond area error {:.2e}, displacement error {displacement:.2e}, stress error {stress:.2e}",
        stats[0].unknowns,
        stats[1].unknowns,
        (assembly.areas[0] - area).abs() / area
    );
    assert!((assembly.areas[0] - area).abs() < 1e-12 * area, "{name}: bond area {}", assembly.areas[0]);
    assert!(displacement < tolerance, "{name}: displacement error {displacement:.3e}");
    assert!(stress < tolerance, "{name}: stress error {stress:.3e}");
    // The support behind the bond takes the whole load, the sides none.
    let force = STRESS * area;
    let reaction = |body: usize, face: u32| assembly.solutions[body].reactions.iter().find(|r| r.face == face).unwrap().force;
    assert!((reaction(0, X_LO)[0] + force).abs() < 1e-6 * force, "{name}: reaction {:?}", reaction(0, X_LO));
    for body in 0..2 {
        assert!(reaction(body, Y_LO)[1].abs() < tolerance.max(1e-9) * force && reaction(body, Z_LO)[2].abs() < tolerance.max(1e-9) * force, "{name}");
    }
    // The strain energy of each block is its own.
    for (body, length) in [MEET, END - MEET].into_iter().enumerate() {
        let energy = 0.5 * STRESS * STRESS / materials[body].young * area * length;
        let found = assembly.solutions[body].strain_energy;
        assert!((found - energy).abs() < 2.0 * tolerance * energy, "{name}: energy {found} vs {energy} in body {body}");
    }
    // One system: its entries are reported with every body.
    assert_eq!(stats[0].stiffness_entries, stats[1].stiffness_entries);
    assert_eq!(stats[0].factor_entries, stats[1].factor_entries);
}

/// Every face on a plane of its body's grid, and the two grids unlike: no cell is cut through,
/// nothing is fictitious, and the answer is exact, at unlike degrees and bases as well, and
/// whichever body the bond names first.
#[test]
fn constant_stress_goes_through_a_bond_between_two_grids() {
    let grid = |cells: f64, degree: usize, basis: Basis| Options { degree, basis, depth: 1, ..Options::new(cells) };
    for (name, degrees, bases) in [
        ("degree 1 and 1", [1, 1], [Basis::Tensor; 2]),
        ("degree 2 and 2", [2, 2], [Basis::Tensor; 2]),
        ("degree 2 and 3", [2, 3], [Basis::Tensor, Basis::Trunk]),
        ("degree 3 and 1", [3, 1], [Basis::Trunk, Basis::Tensor]),
    ] {
        for swap in [false, true] {
            let options = [grid(CELLS[0], degrees[0], bases[0]), grid(CELLS[1], degrees[1], bases[1])];
            let assembly = pulled([STEEL; 2], options, Grip::Bonded, swap).unwrap();
            for solution in &assembly.solutions {
                assert!((solution.stats.smallest_fraction - 1.0).abs() < 1e-12);
            }
            check(&format!("{name}, swapped {swap}"), &assembly, [STEEL; 2], 1e-9);
        }
    }
}

/// The bar of the two blocks solved by the iteration where each part asks for it, on grids
/// of `cells` and degrees `degrees`, for each of `cases` (a name, the offset of the grids and
/// the tolerance of the answer) and `grips`: every two cells the bond couples are a block of
/// the preconditioner. The stress is found to `tolerance` and the reaction, which the
/// factorization has to a part in a million, is within η, the square root of the fictitious
/// stiffness, of the load. The steps are no more than [`step_bound`] gives at the condition
/// number the iteration measured.
fn through_a_bond_by_the_iteration(cases: &[(&str, [f64; 3], f64)], grips: &[Grip], cells: [f64; 2], degrees: [usize; 2]) {
    let eta = Options::FICTITIOUS.sqrt();
    for (name, offset, tolerance) in cases {
        for grip in grips {
            let grid = |cells: f64, degree: usize, solver: Solver| Options { degree, offset: *offset, solver, ..Options::new(cells) };
            let options = [grid(cells[0], degrees[0], Solver::Iterate), grid(cells[1], degrees[1], Solver::Iterate)];
            let assembly = pulled([STEEL; 2], options, *grip, false).unwrap();
            let first = assembly.solutions[0].stats;
            for solution in &assembly.solutions {
                let stats = &solution.stats;
                assert!(
                    stats.iterated && stats.iterations > 0 && !stats.refactored && stats.iteration_error <= stats.fictitious.min(Options::FICTITIOUS),
                    "{name}, {grip:?}: {stats:?}"
                );
                let bound = step_bound(stats.iteration_condition, stats.fictitious.min(Options::FICTITIOUS));
                assert!(stats.iterations <= bound, "{name}, {grip:?}: {} steps, bound {bound}", stats.iterations);
                assert_eq!(
                    (stats.iterations, stats.iteration_error, stats.factor_entries),
                    (first.iterations, first.iteration_error, first.factor_entries)
                );
            }
            let (displacement, stress) = errors(&assembly, [STEEL; 2]);
            let force = STRESS * ACROSS[0] * ACROSS[1];
            let reaction = assembly.solutions[0].reactions.iter().find(|r| r.face == X_LO).unwrap().force[0];
            println!(
                "iterated, {name}, {grip:?}: {} + {} unknowns, {} steps, displacement error {displacement:.2e}, stress error {stress:.2e}, reaction {:.1e} off",
                first.unknowns,
                assembly.solutions[1].stats.unknowns,
                first.iterations,
                (reaction + force).abs() / force
            );
            assert!(
                displacement < *tolerance && stress < *tolerance,
                "{name}, {grip:?}: displacement error {displacement:.3e}, stress error {stress:.3e}"
            );
            assert!((reaction + force).abs() < eta * force, "{name}, {grip:?}: reaction {reaction}");
        }
    }
}

/// Two bodies and their bond are one system, which the iteration solves when the parts ask
/// for it ([`Solver::Iterate`]), and parts that ask for different ways are refused. Two small
/// grids on planes, bonded: the constant stress goes through to η.
#[test]
fn constant_stress_goes_through_a_bond_by_the_iteration() {
    let eta = Options::FICTITIOUS.sqrt();
    let grid = |solver: Solver| Options { degree: 2, solver, ..Options::new(0.15) };
    let mixed = [grid(Solver::Iterate), grid(Solver::Factor)];
    assert!(matches!(pulled([STEEL; 2], mixed, Grip::Bonded, false), Err(Error::Invalid(message)) if message.contains("the same solver")));
    through_a_bond_by_the_iteration(&[("on grid planes", [0.0; 3], eta)], &[Grip::Bonded], [0.15, 0.15], [2, 2]);
}

/// The same through bonds and sliding joints, on grids of different sizes and degrees, and on
/// cut cells (to the fictitious stiffness's own error, as by the factorization).
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn constant_stress_goes_through_bonds_and_joints_by_the_iteration() {
    let eta = Options::FICTITIOUS.sqrt();
    let grid = |cells: f64, degree: usize, solver: Solver| Options { degree, solver, ..Options::new(cells) };
    for grip in [Grip::Bonded, Grip::Sliding] {
        let mixed = [grid(CELLS[0], 2, Solver::Iterate), grid(CELLS[1], 3, Solver::Factor)];
        assert!(matches!(pulled([STEEL; 2], mixed, grip, false), Err(Error::Invalid(message)) if message.contains("the same solver")));
    }
    through_a_bond_by_the_iteration(
        &[("on grid planes", [0.0; 3], eta), ("cut cells", [0.31, 0.62, 0.13], 5e-3)],
        &[Grip::Bonded, Grip::Sliding],
        CELLS,
        [2, 3],
    );
}

/// Unlike materials, with Poisson's ratio zero so that neither wants to be narrower than the
/// other: each block stretches by its own modulus, whichever of the two is the softer and
/// whichever the bond names first.
#[test]
fn constant_stress_goes_through_a_bond_between_two_materials() {
    let stiff = Material { young: 210e9, poisson: 0.0, density: 7850.0 };
    let soft = Material { young: 70e9, poisson: 0.0, density: 2700.0 };
    let options = [Options { degree: 2, depth: 1, ..Options::new(CELLS[0]) }, Options { degree: 2, depth: 1, ..Options::new(CELLS[1]) }];
    for materials in [[stiff, soft], [soft, stiff]] {
        for swap in [false, true] {
            let assembly = pulled(materials, options, Grip::Bonded, swap).unwrap();
            check(&format!("moduli {:e} and {:e}, swapped {swap}", materials[0].young, materials[1].young), &assembly, materials, 1e-9);
        }
    }
}

/// The bar through a joint that slides, of unlike materials with unlike Poisson's ratios: each
/// block has the stress and its own width, to rounding again, at unlike degrees and bases,
/// with the traction taken from either body and the bond named from either. Bonded, the two
/// blocks cannot both have their widths where they meet, and the stress shows it.
#[test]
fn constant_stress_goes_through_a_joint_that_slides() {
    let grid = |cells: f64, degree: usize, basis: Basis| Options { degree, basis, depth: 1, ..Options::new(cells) };
    for (materials, degrees) in [([STEEL, ALUMINIUM], [2, 2]), ([ALUMINIUM, STEEL], [2, 3]), ([STEEL, STEEL], [1, 2])] {
        let options = [grid(CELLS[0], degrees[0], Basis::Tensor), grid(CELLS[1], degrees[1], Basis::Trunk)];
        for swap in [false, true] {
            let name = format!("sliding, moduli {:e} and {:e}, degrees {degrees:?}, swapped {swap}", materials[0].young, materials[1].young);
            check(&name, &pulled(materials, options, Grip::Sliding, swap).unwrap(), materials, 1e-9);
        }
    }
    let options = [grid(CELLS[0], 2, Basis::Tensor), grid(CELLS[1], 2, Basis::Tensor)];
    let (_, stress) = errors(&pulled([STEEL, ALUMINIUM], options, Grip::Bonded, false).unwrap(), [STEEL, ALUMINIUM]);
    println!("bonded, with unlike Poisson's ratios: stress error {stress:.2e}");
    assert!(stress > 1e-3, "{stress:.3e}");
}

/// The grids moved off the faces, so that every face cuts through cells of its body: what is
/// missed is the fictitious stiffness of those cells, as for one body (`tests/patch.rs`).
#[test]
fn constant_stress_goes_through_a_bond_between_cut_cells() {
    for degree in [1, 2] {
        let options = [
            Options { degree, depth: 2, offset: [0.25, 0.5, 0.75], ..Options::new(0.2) },
            Options { degree, depth: 2, offset: [0.6, 0.3, 0.1], ..Options::new(0.13) },
        ];
        let assembly = pulled([STEEL; 2], options, Grip::Bonded, false).unwrap();
        check(&format!("cut cells, degree {degree}"), &assembly, [STEEL; 2], 5e-3);
    }
}

/// A block that stands on a wider one, off its middle, and is pushed sideways and down: the
/// bond joins the area of the smaller face, and the support under the wider block takes the
/// whole load, on grids that cut through both.
#[test]
fn a_bond_carries_the_load_of_the_body_it_holds() {
    let base = block([0.0, 0.0, 0.0], [1.0, 0.8, 0.2]);
    let post = block([0.3, 0.1, 0.2], [0.7, 0.4, 0.9]);
    let held = [Support { face: Z_LO, fixed: [true; 3], value: [0.0; 3] }];
    let force = [3.0e3, -2.0e3, -5.0e3];
    let loads = [Load::Force { face: Y_HI, force }];
    for (degree, offsets) in [(1, [[0.0; 3]; 2]), (2, [[0.3, 0.6, 0.1], [0.7, 0.2, 0.5]])] {
        let parts = [
            Part {
                surface: &base,
                material: STEEL,
                supports: &held,
                loads: &[],
                options: Options { degree, offset: offsets[0], ..Options::new(0.19) },
                curved: &[],
            },
            Part {
                surface: &post,
                material: STEEL,
                supports: &[],
                loads: &loads,
                options: Options { degree, offset: offsets[1], ..Options::new(0.11) },
                curved: &[],
            },
        ];
        // The post's lower face lies on the base's upper one, which is the larger.
        let bond = Bond { first: (0, vec![Z_HI]), second: (1, vec![Z_LO]), tolerance: 1e-9, grip: Grip::Bonded };
        let assembly = solve_assembly(&parts, &[bond], &Limits::default()).unwrap();
        assert!((assembly.areas[0] - 0.4 * 0.3).abs() < 1e-12, "degree {degree}: area {}", assembly.areas[0]);
        let reaction = assembly.solutions[0].reactions.iter().find(|r| r.face == Z_LO).unwrap().force;
        println!("degree {degree}: reaction {reaction:?} for the load {force:?}");
        for i in 0..3 {
            assert!((reaction[i] + force[i]).abs() < 1e-6 * 5.0e3, "degree {degree}: reaction {reaction:?}");
        }
        // The bond holds the two together: where they touch, the two displacements differ by
        // a small part of how far the top of the post moves.
        let top = assembly.solutions[1].displacement([0.5, 0.25, 0.9]).unwrap();
        let meet = [0.5, 0.25, 0.2];
        let (below, above) = (assembly.solutions[0].displacement(meet).unwrap(), assembly.solutions[1].displacement(meet).unwrap());
        // A number that is none would pass the two maxima below.
        assert!(top.iter().chain(&below).chain(&above).all(|u| u.is_finite()), "degree {degree}: {top:?}, {below:?}, {above:?}");
        let size = top.iter().fold(0.0f64, |most, u| most.max(u.abs()));
        let jump = (0..3).fold(0.0f64, |most, i| most.max((below[i] - above[i]).abs()));
        println!("degree {degree}: the two differ by {:.2e} of the top's displacement at the bond", jump / size);
        assert!(jump < 0.05 * size, "degree {degree}: {below:?} and {above:?} at the bond");
    }
}

/// Three bodies: the second half of the bar is two blocks side by side, each bonded to the
/// first half and the two to each other, so that cells of the first block are bonded to two
/// bodies at once, and one block is held only through the others. Then three in a row, the
/// middle one the softest: it gives the traction to both its neighbours. The stress is
/// constant through all of it.
#[test]
fn constant_stress_goes_through_the_bonds_of_three_bodies() {
    let soft = Material { young: 70e9, poisson: 0.0, density: 2700.0 };
    let stiff = Material { young: 210e9, poisson: 0.0, density: 7850.0 };
    let half = 0.5 * ACROSS[0];
    let grid = |cells: f64, degree: usize| Options { degree, depth: 1, ..Options::new(cells) };
    let pull = [Load::Traction { face: X_HI, traction: [STRESS, 0.0, 0.0] }];
    let near = [slide(X_LO, 0), slide(Y_LO, 1), slide(Z_LO, 2)];
    let on_z = [slide(Z_LO, 2)];
    // The bar by its lengths of one modulus each, and the ends of each body along it.
    let exact = |assembly: &Assembly, lengths: &[(f64, f64, Material)], ends: [(f64, f64); 3], name: &str| {
        // u_x by the moduli along the bar, from x = 0.
        let stretch = |x: f64| lengths.iter().map(|(from, to, material)| STRESS * (x.min(*to) - from).max(0.0) / material.young).sum::<f64>();
        for (body, solution) in assembly.solutions.iter().enumerate() {
            let (from, to) = ends[body];
            let mut read = 0;
            for fx in [0.0, 0.4, 1.0] {
                for (y, z) in [(0.05, 0.0), (0.29, 0.1), (0.31, 0.3), (0.6, 0.2)] {
                    let x = [from + fx * (to - from), y, z];
                    // A point beside the body is none of its own.
                    let Some((u, s)) = solution.at(x) else { continue };
                    read += 1;
                    assert!((u[0] - stretch(x[0])).abs() < 1e-9 * stretch(END), "{name}, body {body}: u {u:?} at {x:?}");
                    assert!(u[1].abs() < 1e-9 * stretch(END) && u[2].abs() < 1e-9 * stretch(END), "{name}, body {body}: u {u:?} at {x:?}");
                    assert!(
                        (s[0] - STRESS).abs() < 1e-9 * STRESS && s[1..].iter().all(|other| other.abs() < 1e-9 * STRESS),
                        "{name}, body {body}: {s:?} at {x:?}"
                    );
                }
            }
            assert!(read >= 6, "{name}, body {body}: {read} points read");
        }
    };

    // One block, and two side by side behind it.
    let surfaces = [
        block([0.0; 3], [MEET, ACROSS[0], ACROSS[1]]),
        block([MEET, 0.0, 0.0], [END, half, ACROSS[1]]),
        block([MEET, half, 0.0], [END, ACROSS[0], ACROSS[1]]),
    ];
    let parts = [
        Part { surface: &surfaces[0], material: stiff, supports: &near, loads: &[], options: grid(0.15, 2), curved: &[] },
        Part { surface: &surfaces[1], material: soft, supports: &on_z, loads: &pull, options: grid(0.1, 2), curved: &[] },
        Part { surface: &surfaces[2], material: soft, supports: &[], loads: &pull, options: grid(0.075, 3), curved: &[] },
    ];
    let bonds = [
        Bond { first: (0, vec![X_HI]), second: (1, vec![X_LO]), tolerance: 1e-9, grip: Grip::Bonded },
        Bond { first: (2, vec![X_LO]), second: (0, vec![X_HI]), tolerance: 1e-9, grip: Grip::Bonded },
        Bond { first: (1, vec![Y_HI]), second: (2, vec![Y_LO]), tolerance: 1e-9, grip: Grip::Bonded },
    ];
    let assembly = solve_assembly(&parts, &bonds, &Limits::default()).unwrap();
    let area = ACROSS[0] * ACROSS[1];
    assert_eq!(assembly.areas.len(), bonds.len());
    for (found, expected) in assembly.areas.iter().zip([0.5 * area, 0.5 * area, (END - MEET) * ACROSS[1]]) {
        assert!((found - expected).abs() < 1e-12 * expected, "areas {:?}", assembly.areas);
    }
    exact(&assembly, &[(0.0, MEET, stiff), (MEET, END, soft)], [(0.0, MEET), (MEET, END), (MEET, END)], "side by side");
    let reaction = assembly.solutions[0].reactions.iter().find(|r| r.face == X_LO).unwrap().force;
    assert!((reaction[0] + STRESS * area).abs() < 1e-9 * STRESS * area, "{reaction:?}");

    // Three in a row: the bar's second block cut in two across.
    let cut = 0.75;
    let surfaces = [
        block([0.0; 3], [MEET, ACROSS[0], ACROSS[1]]),
        block([MEET, 0.0, 0.0], [cut, ACROSS[0], ACROSS[1]]),
        block([cut, 0.0, 0.0], [END, ACROSS[0], ACROSS[1]]),
    ];
    let parts = [
        Part { surface: &surfaces[0], material: stiff, supports: &near, loads: &[], options: grid(0.15, 2), curved: &[] },
        Part { surface: &surfaces[1], material: soft, supports: &[], loads: &[], options: grid(0.1, 3), curved: &[] },
        Part { surface: &surfaces[2], material: stiff, supports: &[], loads: &pull, options: grid(0.15, 1), curved: &[] },
    ];
    let bonds = [
        Bond { first: (0, vec![X_HI]), second: (1, vec![X_LO]), tolerance: 1e-9, grip: Grip::Bonded },
        Bond { first: (2, vec![X_LO]), second: (1, vec![X_HI]), tolerance: 1e-9, grip: Grip::Bonded },
    ];
    let assembly = solve_assembly(&parts, &bonds, &Limits::default()).unwrap();
    exact(&assembly, &[(0.0, MEET, stiff), (MEET, cut, soft), (cut, END, stiff)], [(0.0, MEET), (MEET, cut), (cut, END)], "in a row");
    // The middle block has no support and gives both bonds their traction: its cells at the
    // bonds have a parameter, and the statistics say so. The last block has no support and
    // gives no traction: it has none. The first has its supports'.
    let parameters: Vec<f64> = assembly.solutions.iter().map(|solution| solution.stats.largest_nitsche).collect();
    assert!(parameters[0] > 0.0 && parameters[1] > 0.0 && parameters[2] == 0.0, "{parameters:?}");
}

/// Faces that lie on each other far from the origin, with a tolerance below the rounding of
/// their coordinates: they touch, whichever body the bond names first. (The box a piece is
/// searched in is then no wider than the piece, and the other body's cells only touch it.)
#[test]
fn faces_touch_within_a_tolerance_below_the_rounding_of_their_coordinates() {
    let surfaces = [block([99.75, 0.0, 0.0], [100.0, 0.25, 0.25]), block([100.0, 0.0, 0.0], [100.25, 0.25, 0.25])];
    let held = [Support { face: X_LO, fixed: [true; 3], value: [0.0; 3] }];
    let loads = [Load::Traction { face: X_HI, traction: [STRESS, 0.0, 0.0] }];
    let options = Options { degree: 1, ..Options::new(0.25) };
    let parts = [
        Part { surface: &surfaces[0], material: STEEL, supports: &held, loads: &[], options, curved: &[] },
        Part { surface: &surfaces[1], material: STEEL, supports: &[], loads: &loads, options, curved: &[] },
    ];
    for tolerance in [1e-15, f64::MIN_POSITIVE] {
        for (first, second) in [((0, vec![X_HI]), (1, vec![X_LO])), ((1, vec![X_LO]), (0, vec![X_HI]))] {
            let assembly = solve_assembly(&parts, &[Bond { first, second, tolerance, grip: Grip::Bonded }], &Limits::default()).unwrap();
            assert!((assembly.areas[0] - 0.0625).abs() < 1e-12, "tolerance {tolerance}: area {}", assembly.areas[0]);
        }
    }
}

/// What a bond cannot join is refused, and so is a body that nothing holds.
#[test]
fn bonds_that_cannot_be_are_refused() {
    let surfaces = blocks();
    let near = [Support { face: X_LO, fixed: [true; 3], value: [0.0; 3] }];
    let loads = [Load::Traction { face: X_HI, traction: [STRESS, 0.0, 0.0] }];
    let options = Options { degree: 1, ..Options::new(0.15) };
    let parts = [
        Part { surface: &surfaces[0], material: STEEL, supports: &near, loads: &[], options, curved: &[] },
        Part { surface: &surfaces[1], material: STEEL, supports: &[], loads: &loads, options, curved: &[] },
    ];
    let good = Bond { first: (0, vec![X_HI]), second: (1, vec![X_LO]), tolerance: 1e-9, grip: Grip::Bonded };
    let limits = Limits::default();
    assert!(solve_assembly(&parts, std::slice::from_ref(&good), &limits).is_ok());
    let invalid = |bonds: &[Bond], what: &str| {
        let error = solve_assembly(&parts, bonds, &limits).unwrap_err();
        assert!(matches!(&error, Error::Invalid(message) if message.contains(what)), "{what}: {error}");
    };
    invalid(&[Bond { first: (0, vec![X_HI]), second: (2, vec![X_LO]), ..good.clone() }], "names body 2");
    invalid(&[Bond { first: (0, vec![X_HI]), second: (0, vec![X_LO]), ..good.clone() }], "to itself");
    invalid(&[Bond { first: (0, vec![]), ..good.clone() }], "no face");
    invalid(&[Bond { first: (0, vec![77]), ..good.clone() }], "does not have");
    invalid(&[good.clone(), good.clone()], "more than once");
    for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        invalid(&[Bond { tolerance, ..good.clone() }], "tolerance");
    }
    // A curved surface for a face that is not there, two for one face, and surfaces whose
    // numbers cannot be.
    let (z, cylinder) = ([0.0, 0.0, 1.0], Curved::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0] });
    for (curved, what) in [
        (vec![(77, cylinder)], "which its surface does not have"),
        (vec![(X_HI, cylinder), (X_HI, cylinder)], "two curved surfaces"),
        (vec![(X_HI, Curved::Cylinder { origin: [0.0; 3], axis: [0.0; 3] })], "its axis has no direction"),
        (vec![(X_HI, Curved::Sphere { centre: [f64::NAN, 0.0, 0.0] })], "is no number"),
        (vec![(X_HI, Curved::Cone { apex: [0.0; 3], axis: z, half_angle: 2.0 })], "half angle"),
        (vec![(X_HI, Curved::Torus { centre: [0.0; 3], axis: z, major: -1.0 })], "radius of its ring"),
    ] {
        let named = [Part { curved: &curved, ..parts[0] }, parts[1]];
        let error = solve_assembly(&named, std::slice::from_ref(&good), &limits).unwrap_err();
        assert!(matches!(&error, Error::Invalid(message) if message.contains(what)), "{what}: {error}");
    }
    // Faces that are apart, and faces that touch but look the same way.
    invalid(&[Bond { first: (0, vec![X_LO]), ..good.clone() }], "joins nothing");
    invalid(&[Bond { first: (0, vec![Y_LO]), second: (1, vec![Y_LO]), ..good.clone() }], "joins nothing");
    // Faces that look at each other and share an edge, and no area: the second block moved
    // across by its width, at a place off any power of two.
    let beside = block([MEET, ACROSS[0], 0.0], [END, 2.0 * ACROSS[0], ACROSS[1]]);
    let moved = [parts[0], Part { surface: &beside, ..parts[1] }];
    let error = solve_assembly(&moved, std::slice::from_ref(&good), &limits).unwrap_err();
    assert!(matches!(&error, Error::Invalid(message) if message.contains("joins nothing")), "{error}");
    // Faces in one plane that look the same way: a block that ends where the first one does.
    let within = block([MEET - 0.15, 0.0, 0.0], [MEET, ACROSS[0], ACROSS[1]]);
    let overlapping = [parts[0], Part { surface: &within, ..parts[1] }];
    let alike = Bond { first: (0, vec![X_HI]), second: (1, vec![X_HI]), tolerance: 1e-9, grip: Grip::Bonded };
    let error = solve_assembly(&overlapping, &[alike], &limits).unwrap_err();
    assert!(matches!(&error, Error::Invalid(message) if message.contains("joins nothing")), "{error}");
    // A face that is bonded carries no support and no load where it is, in either body.
    let also_held = [near[0], slide(X_HI, 0)];
    let supported = [Part { supports: &also_held, ..parts[0] }, parts[1]];
    let error = solve_assembly(&supported, std::slice::from_ref(&good), &limits).unwrap_err();
    assert!(matches!(&error, Error::Invalid(message) if message.contains("face 1 of body 0 is bonded where it is supported or loaded")), "{error}");
    let pushed = [Load::Pressure { face: X_LO, pressure: 1.0 }];
    let loaded = [parts[0], Part { loads: &pushed, ..parts[1] }];
    let error = solve_assembly(&loaded, std::slice::from_ref(&good), &limits).unwrap_err();
    assert!(matches!(&error, Error::Invalid(message) if message.contains("face 0 of body 1 is bonded where it is supported or loaded")), "{error}");
    // A tolerance above the cells.
    invalid(&[Bond { tolerance: 0.2, ..good.clone() }], "smallest cells");
    // More bonds than there may be.
    let many = vec![good.clone(); fieldcraft_fcm::MAX_BONDS + 1];
    invalid(&many, "at most");
    // No body, and more than there may be.
    assert!(matches!(solve_assembly(&[], &[], &limits), Err(Error::Invalid(_))));
    let many = vec![parts[0]; fieldcraft_fcm::MAX_PARTS + 1];
    assert!(matches!(solve_assembly(&many, &[], &limits), Err(Error::Invalid(_))));
    // The rounds that follow the solution are not run over several bodies yet.
    let adapting = [Part { options: Options { adapt: 1, ..options }, ..parts[0] }, parts[1]];
    let error = solve_assembly(&adapting, std::slice::from_ref(&good), &limits).unwrap_err();
    assert!(matches!(&error, Error::Invalid(message) if message.contains("not supported yet")), "{error}");
    // Without the bond the second block is held by nothing.
    let error = solve_assembly(&parts, &[], &limits).unwrap_err();
    assert!(matches!(&error, Error::Invalid(message) if message.contains("nothing holds body 1")), "{error}");
    // One body and no bond is one body's solve.
    let pulled = [Load::Traction { face: X_HI, traction: [STRESS, 2.0e6, -3.0e6] }];
    let one = [Part { loads: &pulled, ..parts[0] }];
    let alone = solve_assembly(&one, &[], &limits).unwrap();
    let single = fieldcraft_fcm::solve(&surfaces[0], &STEEL, &near, &pulled, &options, &limits).unwrap();
    assert_eq!(alone.solutions[0].stats, single.stats);
    assert!(alone.areas.is_empty());
    // To the bit: the displacement and the stress at points, the energy and the reactions.
    for x in [[0.01, 0.02, 0.03], [0.2, 0.31, 0.14], [MEET, ACROSS[0], ACROSS[1]]] {
        let bits = |(u, s): ([f64; 3], [f64; 6])| (u.map(f64::to_bits), s.map(f64::to_bits));
        assert_eq!(alone.solutions[0].at(x).map(bits), single.at(x).map(bits));
        assert!(single.at(x).is_some_and(|(u, _)| u.iter().any(|component| *component != 0.0)));
    }
    assert_eq!(alone.solutions[0].strain_energy.to_bits(), single.strain_energy.to_bits());
    assert_eq!(alone.solutions[0].reactions, single.reactions);
}
