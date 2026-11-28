//! How many cells a radius of curvature needs: where `Options::TURN` and `Options::TURN_TRUNK`
//! come from.
//!
//! `Options::refine` divides the cells across which the surface turns more than a limit, which
//! is the cell's size over the radius of a hole or a fillet. The limit of each degree and basis
//! is derived here from the error against a closed form, on cases that are none of the
//! benchmarks the solver is reported on (`tests/benchmarks.rs`, `tests/hole.rs`,
//! `tests/bracket.rs`), and asserted, so the tables cannot drift from where they come from.
//!
//! - **A spherical cavity in a body pulled along one axis** (J. N. Goodier, *Concentration of
//!   stress around spherical and cylindrical inclusions and flaws*, J. Appl. Mech. 1(2):39–44,
//!   1933; S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*, 3rd ed., McGraw-Hill 1970).
//!   On the plane of the cavity's equator, at the distance r from the centre of a cavity of
//!   radius a, the stress along the pull is
//!   1 + (4 − 5ν) / (2 (7 − 5ν)) · a³/r³ + 9 / (2 (7 − 5ν)) · a⁵/r⁵ times the pull: on the
//!   equator itself (27 − 15ν) / (2 (7 − 5ν)) times it, the same all round. (Two checks of the
//!   expression that need no book: at r = a it is that factor, and what it adds to the pull,
//!   summed over the plane outside the cavity, is π a² times the pull, the load the cavity's
//!   section does not carry.)
//!
//!   The limit of a degree is the coarsest of 1, 2, 4, … cells a radius at which the stress at
//!   every point of the equator is within 2 % of that closed form at each of six positions of
//!   the grid; 2 % is the tolerance the oracle's stress concentrations have
//!   (`tests/oracle/kirsch-plate`). The test asserts both halves: within the tolerance at the
//!   limit, and not within it at half as many cells.
//!
//!   What the model adds to the closed form is kept below the tolerance:
//!   - The closed form is for a body without end. The block's faces are ten radii from the
//!     centre, where the cavity adds 2.4e-4 of the pull by the expression above (ν = 0.3);
//!     what the faces change at the cavity is of that order.
//!   - The sphere is a tessellation, and at a corner of a facet the stress of the faceted
//!     cavity is not the sphere's. Its facets are a fifth of the finest cells at most, so the
//!     cells do not resolve them.
//!   - The cells are divided at the cavity alone, and those away from it stay as large as the
//!     levels leave them. The grid's own cells are two radii across, and one radius at degree
//!     1, where cells of two radii leave more than the tolerance at the cavity by themselves.
//! - **A thick tube and a thick hollow sphere under internal pressure** (Lamé; Timoshenko and
//!   Goodier, as above): fields that fall off more slowly than the cavity's. At the cells a
//!   radius the cavity asks for, at degrees 3 and 4 in the tensor product, the von Mises stress
//!   at a few hundred points of the bore is within 1 % of the closed form at each of the six
//!   positions of the grid.

mod common;

use common::{AT_X0, AT_Y0, AT_Z0, AT_Z1, BLOCK_Z1, INNER, cavity_block, eighth_shell, quarter_tube, slide};
use fieldcraft_fcm::{Basis, Load, Material, Options, solve};
use fieldcraft_mesh::surface::BoundarySurface;
use fieldcraft_solver::Limits;

/// Six positions of the grid, in cells: the first has the grid start at the part's corner.
const POSITIONS: [[f64; 3]; 6] = [[0.0, 0.0, 0.0], [0.0, 0.21, 0.0], [0.37, 0.21, 0.43], [0.37, 0.9, 0.2], [0.9, 0.1, 0.7], [0.9, 0.5, 0.5]];

/// The tolerance of the oracle's stress concentrations (`tests/oracle/kirsch-plate`).
const TOLERANCE: f64 = 0.02;

const MATERIAL: Material = Material { young: 1000.0, poisson: 0.3, density: 0.0 };

/// The half width of the block around the cavity of radius 1.
const HALF_WIDTH: f64 = 10.0;

/// Cells of the size `cell`, divided `levels` times at every curved face whatever they
/// resolve: cells of `cell` / 2^levels there.
fn divided(degree: usize, basis: Basis, cell: f64, levels: usize, offset: [f64; 3]) -> Options {
    Options { degree, basis, refine: levels, turn: Some(1e-3), offset, ..Options::new(cell) }
}

/// The levels that divide cells of the size `cell` down to the limit of the degree and the
/// basis, for a radius of 1: the limit is one over a number of cells a radius that is a power
/// of two.
fn levels_at_the_limit(degree: usize, basis: Basis, cell: f64) -> usize {
    let limit = Options { degree, basis, ..Options::new(cell) }.turn_limit();
    (0..=6).find(|levels| limit * (1u32 << levels) as f64 == cell).unwrap()
}

/// A cavity of radius 1 in a cube of half width [`HALF_WIDTH`], an eighth of it between its
/// three planes of symmetry, with `divisions` facets to the quarter circle; and the corners of
/// the cavity's facets on its equator.
fn cavity(divisions: usize) -> (BoundarySurface, Vec<[f64; 3]>) {
    let equator = (0..=divisions)
        .map(|s| {
            let d = [s as f64, (divisions - s) as f64];
            let length = (d[0] * d[0] + d[1] * d[1]).sqrt();
            [d[0] / length, d[1] / length, 0.0]
        })
        .collect();
    (cavity_block(1.0, HALF_WIDTH, divisions), equator)
}

/// The largest error of σ_zz at the points of the cavity's equator, of Goodier's closed form,
/// over the positions of the grid.
fn error_at_the_cavity(part: &(BoundarySurface, Vec<[f64; 3]>), degree: usize, basis: Basis, cell: f64, levels: usize) -> f64 {
    let (surface, equator) = part;
    let nu = MATERIAL.poisson;
    let exact = (27.0 - 15.0 * nu) / (2.0 * (7.0 - 5.0 * nu));
    let supports = [slide(AT_X0, 0), slide(AT_Y0, 1), slide(AT_Z0, 2)];
    let loads = [Load::Traction { face: BLOCK_Z1, traction: [0.0, 0.0, 1.0] }];
    let mut worst = 0.0f64;
    for offset in POSITIONS {
        let solution = solve(surface, &MATERIAL, &supports, &loads, &divided(degree, basis, cell, levels, offset), &Limits::default()).unwrap();
        // The cells at the cavity are divided as often as asked.
        assert!(solution.stats.levels[levels] > 0, "{basis:?}, degree {degree}, {levels} levels: cells by level {:?}", solution.stats.levels);
        for x in equator {
            let stress = solution.stress(*x).unwrap()[2];
            // `f64::max` would pass over a stress that is no number.
            assert!(stress.is_finite(), "{basis:?}, degree {degree}, {levels} levels, grid at {offset:?}: σ_zz {stress} at {x:?}");
            worst = worst.max((stress / exact - 1.0).abs());
        }
    }
    worst
}

/// The limits of the degrees are the ones the closed form gives: at one over the limit in
/// cells a radius the stress on the cavity is within the tolerance of Goodier's wherever the
/// grid lies, and at half as many it is not.
///
/// Measured (the error at the limit, and at half the cells): tensor product, degree 1: 1.72 %
/// and 2.49 %; 2: 1.01 % and 2.81 %; 3: 1.48 % and 9.46 %; 4: 1.39 % and 13.6 %; 5: 0.40 % and
/// 5.35 %. Trunk space, degree 2: 0.78 % and 2.42 %; 3: 1.13 % and 11.1 %; 4: 0.77 % and
/// 3.26 %; 5: 0.44 % and 2.55 %; 6: 0.96 % and 10.1 %.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn the_cells_a_radius_of_each_degree() {
    // The facets of the sphere, to the quarter circle: a fifth of the finest cells at most.
    let (fine, coarse) = (cavity(256), cavity(64));
    let cases = [
        (Basis::Tensor, 1),
        (Basis::Tensor, 2),
        (Basis::Tensor, 3),
        (Basis::Tensor, 4),
        (Basis::Tensor, 5),
        (Basis::Trunk, 2),
        (Basis::Trunk, 3),
        (Basis::Trunk, 4),
        (Basis::Trunk, 5),
        (Basis::Trunk, 6),
    ];
    for (basis, degree) in cases {
        // The grid's own cells, in radii, and the sphere.
        let (cell, part) = match degree {
            1 => (1.0, &fine),
            2 => (2.0, &fine),
            _ => (2.0, &coarse),
        };
        let levels = levels_at_the_limit(degree, basis, cell);
        let cells_a_radius = (1u32 << levels) as f64 / cell;
        let facet = std::f64::consts::FRAC_PI_2 / (part.1.len() - 1) as f64;
        assert!(5.0 * facet * cells_a_radius <= 1.0, "{basis:?}, degree {degree}: facets of {facet:.4} and {cells_a_radius} cells a radius");
        let (at, coarser) = (error_at_the_cavity(part, degree, basis, cell, levels), error_at_the_cavity(part, degree, basis, cell, levels - 1));
        println!(
            "{basis:?}, degree {degree}: σ_zz on the cavity's equator within {:.2} % of Goodier's at {cells_a_radius} cells a radius, {:.2} % at {}",
            100.0 * at,
            100.0 * coarser,
            0.5 * cells_a_radius
        );
        assert!(at < TOLERANCE, "{basis:?}, degree {degree}: {at:.4} at the limit");
        assert!(coarser > TOLERANCE, "{basis:?}, degree {degree}: {coarser:.4} at half the cells, where the limit could be twice as large");
    }
}

/// The largest error of the von Mises stress over the points of the bore and the positions of
/// the grid, of its closed form.
fn worst_on_the_bore(surface: &BoundarySurface, supports: &[fieldcraft_fcm::Support], exact: f64, degree: usize, levels: usize) -> f64 {
    // The corners and the middles of the bore's facets, a few hundred of them.
    let mut bore = Vec::new();
    for (triangle, tag) in surface.triangles().iter().zip(surface.tri_face()) {
        if *tag == INNER {
            let [a, b, c] = triangle.map(|v| surface.points()[v as usize]);
            bore.extend([a, [0, 1, 2].map(|k| (a[k] + b[k] + c[k]) / 3.0)]);
        }
    }
    assert!(!bore.is_empty(), "the surface has no bore");
    let step = (bore.len() / 400).max(1);
    let loads = [Load::Pressure { face: INNER, pressure: 1.0 }];
    let mut worst = 0.0f64;
    for offset in POSITIONS {
        let solution = solve(surface, &MATERIAL, supports, &loads, &divided(degree, Basis::Tensor, 1.0, levels, offset), &Limits::default()).unwrap();
        assert!(solution.stats.levels[levels] > 0, "degree {degree}, {levels} levels: cells by level {:?}", solution.stats.levels);
        for x in bore.iter().step_by(step) {
            let stress = solution.von_mises(*x).unwrap();
            // `f64::max` would pass over a stress that is no number.
            assert!(stress.is_finite(), "degree {degree}, {levels} levels, grid at {offset:?}: von Mises stress {stress} at {x:?}");
            worst = worst.max((stress / exact - 1.0).abs());
        }
    }
    worst
}

/// Fields that fall off more slowly than the cavity's are resolved by the same cells a radius:
/// Lamé's tube (bore 1, outer radius 4, plane strain) and hollow sphere (bore 1, outer radius
/// 3) under internal pressure, the von Mises stress all over the bore against the closed form.
///
/// Measured: the tube 0.23 % at degree 3 and 0.28 % at degree 4, the sphere 0.24 % and 0.44 %.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn a_bore_under_pressure_at_the_cells_a_radius_of_its_degree() {
    let nu = MATERIAL.poisson;
    // The tube: σ_r = s (1 − b²/r²), σ_θ = s (1 + b²/r²), σ_z = ν (σ_r + σ_θ), s = a²/(b² − a²).
    let (a, b) = (1.0f64, 4.0f64);
    let s = a * a / (b * b - a * a);
    let (radial, hoop) = (s * (1.0 - b * b / (a * a)), s * (1.0 + b * b / (a * a)));
    let axial = nu * (radial + hoop);
    let tube_exact = (0.5 * ((radial - hoop).powi(2) + (hoop - axial).powi(2) + (axial - radial).powi(2))).sqrt();
    let tube = quarter_tube(a, b, 1.0, 256);
    let tube_supports = [slide(AT_X0, 0), slide(AT_Y0, 1), slide(AT_Z0, 2), slide(AT_Z1, 2)];
    // The sphere: σ_r = s (1 − b³/r³), σ_θ = s (1 + b³/(2r³)), s = a³/(b³ − a³); the von Mises
    // stress is their difference.
    let b = 3.0f64;
    let s = a * a * a / (b * b * b - a * a * a);
    let sphere_exact = s * (1.0 + b * b * b / (2.0 * a * a * a)) - s * (1.0 - b * b * b / (a * a * a));
    let sphere = eighth_shell(a, b, 64);
    let sphere_supports = [slide(AT_X0, 0), slide(AT_Y0, 1), slide(AT_Z0, 2)];
    for degree in [3, 4] {
        let levels = levels_at_the_limit(degree, Basis::Tensor, 1.0);
        let on_tube = worst_on_the_bore(&tube, &tube_supports, tube_exact, degree, levels);
        let on_sphere = worst_on_the_bore(&sphere, &sphere_supports, sphere_exact, degree, levels);
        println!(
            "degree {degree}, {} cells a radius: the stress on the bore within {:.2} % of Lamé's on the tube, {:.2} % on the sphere",
            1 << levels,
            100.0 * on_tube,
            100.0 * on_sphere
        );
        assert!(on_tube < 0.01 && on_sphere < 0.01, "degree {degree}: {on_tube:.4} on the tube, {on_sphere:.4} on the sphere");
    }
}
