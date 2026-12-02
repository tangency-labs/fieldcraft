//! Theory: two bodies that slide on each other without friction share the displacement across
//! the faces that touch and pull or push on each other only across them. A state of stress
//! whose traction on the joint is along its normal alone goes through it as through nothing,
//! whatever the grids (the bar in tension that is cut across is with the bonded one, in
//! `bonds.rs`):
//!
//! - a block pressed along one axis that rests on another: the one beneath it feels nothing;
//! - a uniform pressure in two bodies that meet in a plane inclined to the axes: σ = −p I,
//!   and u = −p (1 − 2ν) x / E (S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd
//!   ed., McGraw-Hill 1970, the hydrostatic state).

mod common;

use common::{X_HI, X_LO, Y_LO, Z_HI, Z_LO, block, extruded, slide};
use fieldcraft_fcm::{Assembly, Bond, Error, Grip, Load, Material, Options, Part, Support, solve_assembly};
use fieldcraft_solver::Limits;

const STEEL: Material = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
const ALUMINIUM: Material = Material { young: 70e9, poisson: 0.33, density: 2700.0 };
const STRESS: f64 = 100e6;

/// Every component of a displacement and of a stress is a number.
fn finite(u: &[f64; 3], s: &[f64; 6]) -> bool {
    u.iter().chain(s).all(|value| value.is_finite())
}

/// A block that rests on a wider one and is pressed along x between a support and a load. Where
/// the two slide, the block beneath feels nothing: no stress, no displacement, no reaction, and
/// the block above has its uniform stress and its three strains. Where the two are bonded the
/// block beneath is pulled along, and it shows.
#[test]
fn a_block_pressed_along_the_joint_leaves_the_one_beneath_it_alone() {
    let base = block([0.0; 3], [1.0, 0.8, 0.2]);
    let (lo, hi) = ([0.3, 0.1, 0.2], [0.7, 0.4, 0.9]);
    let rider = block(lo, hi);
    let held = [Support { face: Z_LO, fixed: [true; 3], value: [0.0; 3] }];
    let guided = [slide(X_LO, 0), slide(Y_LO, 1)];
    let pressed = [Load::Traction { face: X_HI, traction: [-STRESS, 0.0, 0.0] }];
    let options = |cells: f64, degree: usize| Options { degree, depth: 1, ..Options::new(cells) };
    let solve = |grip: Grip, degrees: [usize; 2]| -> Result<Assembly, Error> {
        let parts = [
            Part { surface: &base, material: STEEL, supports: &held, loads: &[], options: options(0.2, degrees[0]) },
            Part { surface: &rider, material: ALUMINIUM, supports: &guided, loads: &pressed, options: options(0.1, degrees[1]) },
        ];
        solve_assembly(&parts, &[Bond { first: (0, vec![Z_HI]), second: (1, vec![Z_LO]), tolerance: 1e-9, grip }], &Limits::default())
    };
    let force = STRESS * (hi[1] - lo[1]) * (hi[2] - lo[2]);
    let strain = STRESS / ALUMINIUM.young;
    let under = [[0.5, 0.25, 0.2], [0.35, 0.15, 0.1], [0.9, 0.7, 0.0], [0.5, 0.25, 0.19]];
    for degrees in [[1, 1], [2, 2], [3, 2]] {
        let assembly = solve(Grip::Sliding, degrees).unwrap();
        assert!((assembly.areas[0] - (hi[0] - lo[0]) * (hi[1] - lo[1])).abs() < 1e-12, "{degrees:?}: area {}", assembly.areas[0]);
        for x in under {
            let (u, s) = assembly.solutions[0].at(x).unwrap();
            assert!(finite(&u, &s), "{degrees:?}: {u:?}, {s:?} at {x:?}");
            assert!(s.iter().all(|stress| stress.abs() < 1e-9 * STRESS), "{degrees:?}: stress {s:?} beneath at {x:?}");
            assert!(u.iter().all(|moved| moved.abs() < 1e-9 * strain), "{degrees:?}: displacement {u:?} beneath at {x:?}");
        }
        let beneath = assembly.solutions[0].reactions.iter().find(|r| r.face == Z_LO).unwrap().force;
        assert!(beneath.iter().all(|reaction| reaction.abs() < 1e-9 * force), "{degrees:?}: reaction {beneath:?} beneath");
        // The block above: pressed along x from its supported face, wider across by its
        // Poisson's ratio, from its guided face and from the joint.
        for fx in [0.0, 0.4, 1.0] {
            for (fy, fz) in [(0.0, 0.0), (0.6, 0.3), (1.0, 1.0)] {
                let x = [lo[0] + fx * (hi[0] - lo[0]), lo[1] + fy * (hi[1] - lo[1]), lo[2] + fz * (hi[2] - lo[2])];
                let (u, s) = assembly.solutions[1].at(x).unwrap();
                assert!(finite(&u, &s), "{degrees:?}: {u:?}, {s:?} at {x:?}");
                let exact = [-strain * (x[0] - lo[0]), ALUMINIUM.poisson * strain * (x[1] - lo[1]), ALUMINIUM.poisson * strain * (x[2] - lo[2])];
                assert!((0..3).all(|i| (u[i] - exact[i]).abs() < 1e-9 * strain), "{degrees:?}: {u:?} against {exact:?} at {x:?}");
                assert!(
                    (s[0] + STRESS).abs() < 1e-9 * STRESS && s[1..].iter().all(|other| other.abs() < 1e-9 * STRESS),
                    "{degrees:?}: {s:?} at {x:?}"
                );
            }
        }
        let guide = assembly.solutions[1].reactions.iter().find(|r| r.face == X_LO).unwrap().force;
        assert!((guide[0] - force).abs() < 1e-9 * force, "{degrees:?}: reaction {guide:?} of the guide");
    }
    // Bonded, the block beneath takes a part of the load.
    let bonded = solve(Grip::Bonded, [2, 2]).unwrap();
    let beneath = bonded.solutions[0].reactions.iter().find(|r| r.face == Z_LO).unwrap().force;
    let (_, s) = bonded.solutions[0].at(under[3]).unwrap();
    println!(
        "bonded: the block beneath takes {:.3} of the load, and has {:.3} of the stress beneath the joint",
        beneath[0] / force,
        s[4].abs().max(s[0].abs()) / STRESS
    );
    assert!(beneath[0] > 0.01 * force, "{beneath:?}");
}

/// A uniform pressure in two bodies that slide on each other in a plane inclined to the axes
/// of both grids: a wedge and the rest of the block it is cut from. Every traction is along
/// its normal, so the joint is no different from the material: σ = −p I in both. The cells the
/// inclined plane cuts hold fictitious material, which is what the answer is off by, as for
/// one body (`tests/hydrostatic.rs`, `tests/patch.rs`).
#[test]
fn a_pressure_goes_through_an_inclined_joint_that_slides() {
    let (reach, size, height) = (0.3, [0.6, 0.4], 0.2);
    // The wedge: its faces along y = 0, the inclined plane, and along x = 0; then bottom, top.
    let wedge = extruded(&[[0.0, 0.0], [reach, 0.0], [0.0, reach]], height);
    // The rest: along y = 0, x = size, y = size, x = 0, the inclined plane; then bottom, top.
    let rest = extruded(&[[reach, 0.0], [size[0], 0.0], [size[0], size[1]], [0.0, size[1]], [0.0, reach]], height);
    let on_wedge = [slide(2, 0), slide(0, 1), slide(3, 2)];
    let on_rest = [slide(3, 0), slide(0, 1), slide(5, 2)];
    let squeeze_wedge = [Load::Pressure { face: 4, pressure: STRESS }];
    let squeeze_rest = [1, 2, 6].map(|face| Load::Pressure { face, pressure: STRESS });
    for (degree, tolerance) in [(1, 5e-3), (2, 5e-3)] {
        for grip in [Grip::Sliding, Grip::Bonded] {
            let parts = [
                Part {
                    surface: &wedge,
                    material: STEEL,
                    supports: &on_wedge,
                    loads: &squeeze_wedge,
                    options: Options { degree, ..Options::new(0.1) },
                },
                Part {
                    surface: &rest,
                    material: STEEL,
                    supports: &on_rest,
                    loads: &squeeze_rest,
                    options: Options { degree, offset: [0.3, 0.6, 0.0], ..Options::new(0.13) },
                },
            ];
            let bond = Bond { first: (0, vec![1]), second: (1, vec![4]), tolerance: 1e-9, grip };
            let assembly = solve_assembly(&parts, &[bond], &Limits::default()).unwrap();
            let area = reach * std::f64::consts::SQRT_2 * height;
            assert!((assembly.areas[0] - area).abs() < 1e-9 * area, "degree {degree}, {grip:?}: area {}", assembly.areas[0]);
            let shrink = -STRESS * (1.0 - 2.0 * STEEL.poisson) / STEEL.young;
            let (mut displacement, mut stress) = (0.0f64, 0.0f64);
            let points = [
                (0, [0.05, 0.05, 0.1]),
                (0, [0.14, 0.15, 0.02]),
                (0, [0.2, 0.05, 0.2]),
                (0, [0.15, 0.15, 0.1]),
                (1, [0.16, 0.16, 0.1]),
                (1, [0.5, 0.3, 0.05]),
                (1, [0.05, 0.35, 0.2]),
                (1, [0.6, 0.0, 0.0]),
            ];
            for (body, x) in points {
                let (u, s) = assembly.solutions[body].at(x).unwrap();
                assert!(finite(&u, &s), "degree {degree}, {grip:?}, body {body}: {u:?}, {s:?} at {x:?}");
                displacement = (0..3).fold(displacement, |most, i| most.max((u[i] - shrink * x[i]).abs() / (shrink.abs() * size[0])));
                stress = (0..3).fold(stress, |most, i| most.max((s[i] + STRESS).abs() / STRESS));
                stress = s[3..].iter().fold(stress, |most, shear| most.max(shear.abs() / STRESS));
            }
            println!("degree {degree}, {grip:?}: displacement error {displacement:.2e}, stress error {stress:.2e}");
            assert!(displacement < tolerance && stress < tolerance, "degree {degree}, {grip:?}: {displacement:.3e}, {stress:.3e}");
        }
    }
}
