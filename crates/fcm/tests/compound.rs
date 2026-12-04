//! Theory: a compound cylinder under internal pressure, in plane strain.
//!
//! Two tubes, one in the other and bonded where they meet. Each is Lamé's thick-walled tube
//! with constants of its own: u_r = A r + B / r, σ_r = 2 (λ + μ) A − 2 μ B / r²,
//! σ_θ = 2 (λ + μ) A + 2 μ B / r² (S. P. Timoshenko, J. N. Goodier, *Theory of Elasticity*,
//! 3rd ed., McGraw-Hill 1970, the thick-walled cylinder, and the built-up cylinder made of
//! two). The four constants follow from the pressure p at the bore, no traction on the outside,
//! and the radial displacement and the radial stress being the same in both tubes at the
//! radius where they meet. With one material in both it is Lamé's solution of the whole wall.
//!
//! The model is a quarter of each tube with sliding supports on its two cuts and on both ends,
//! each on a grid of its own, and one bond across the cylinder between them. The two curved
//! faces that meet are tessellated into unlike numbers of flat strips, so no facet of the one
//! lies on a facet of the other: this is the case the bond has to get right on curved faces.

mod common;

use common::{AT_X0, AT_Y0, AT_Z0, AT_Z1, INNER, OUTER, quarter_tube, slide};
use fieldcraft_fcm::{Assembly, Bond, Curved, Grip, Load, Material, Options, Part, Support, solve_assembly};
use fieldcraft_solver::Limits;

const STEEL: Material = Material { young: 210e9, poisson: 0.3, density: 7850.0 };
const ALUMINIUM: Material = Material { young: 70e9, poisson: 0.33, density: 2700.0 };
/// The bore, where the two tubes meet, and the outside.
const RADII: [f64; 3] = [0.1, 0.15, 0.2];
const LENGTH: f64 = 0.05;
const PRESSURE: f64 = 100e6;

/// The sliding supports on a tube's two cuts and on both its ends.
fn sliding() -> [Support; 4] {
    [slide(AT_X0, 0), slide(AT_Y0, 1), slide(AT_Z0, 2), slide(AT_Z1, 2)]
}

/// Lamé's constants λ and μ of a material.
fn lame(material: &Material) -> (f64, f64) {
    let (e, nu) = (material.young, material.poisson);
    (e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)), e / (2.0 * (1.0 + nu)))
}

/// The largest distance of a chord of `segments` to the quarter circle of radius `radius` from
/// the circle.
fn sagitta(radius: f64, segments: usize) -> f64 {
    radius * (1.0 - libm::cos(std::f64::consts::FRAC_PI_4 / segments as f64))
}

/// The cylinder the two tubes meet on.
const AXIS: Curved = Curved::Cylinder { origin: [0.0; 3], axis: [0.0, 0.0, 1.0] };

/// The two tubes bonded, the inner one of `materials[0]` and tessellated into `segments[0]`
/// strips to the quarter circle, the outer one likewise, each on the grid `options` has for it.
fn compound(materials: [Material; 2], segments: [usize; 2], options: [Options; 2]) -> Assembly {
    joined(materials, segments, options, Grip::Bonded, [false; 2])
}

/// [`compound`], with the two tubes held as `grip` says where they meet, and the face of each
/// that meets the other named with their cylinder where `round` says so.
fn joined(materials: [Material; 2], segments: [usize; 2], options: [Options; 2], grip: Grip, round: [bool; 2]) -> Assembly {
    let tubes = [quarter_tube(RADII[0], RADII[1], LENGTH, segments[0]), quarter_tube(RADII[1], RADII[2], LENGTH, segments[1])];
    let supports = sliding();
    let loads = [Load::Pressure { face: INNER, pressure: PRESSURE }];
    let (outside, inside) = ([(OUTER, AXIS)], [(INNER, AXIS)]);
    let curved: [&[(u32, Curved)]; 2] = [if round[0] { &outside } else { &[] }, if round[1] { &inside } else { &[] }];
    let parts = [
        Part { surface: &tubes[0], material: materials[0], supports: &supports, loads: &loads, options: options[0], curved: curved[0] },
        Part { surface: &tubes[1], material: materials[1], supports: &supports, loads: &[], options: options[1], curved: curved[1] },
    ];
    // The chords of both faces lie inside the circle they share, no farther from each other
    // than the coarser ones' sagitta: twice that, to be above it.
    let tolerance = 2.0 * sagitta(RADII[1], segments[0]).max(sagitta(RADII[1], segments[1]));
    let bond = Bond { first: (0, vec![OUTER]), second: (1, vec![INNER]), tolerance, grip };
    solve_assembly(&parts, &[bond], &Limits::default()).unwrap()
}

/// The constants A and B of each tube, from the four conditions of the module.
fn constants(materials: [Material; 2]) -> [[f64; 2]; 2] {
    let ((l1, m1), (l2, m2)) = (lame(&materials[0]), lame(&materials[1]));
    let [a, c, b] = RADII;
    // The unknowns A₁, B₁, A₂, B₂; the rows of the stresses in units of the pressure.
    let p = PRESSURE;
    let mut rows = [
        [2.0 * (l1 + m1) / p, -2.0 * m1 / (a * a) / p, 0.0, 0.0, -1.0],
        [c, 1.0 / c, -c, -1.0 / c, 0.0],
        [2.0 * (l1 + m1) / p, -2.0 * m1 / (c * c) / p, -2.0 * (l2 + m2) / p, 2.0 * m2 / (c * c) / p, 0.0],
        [0.0, 0.0, 2.0 * (l2 + m2) / p, -2.0 * m2 / (b * b) / p, 0.0],
    ];
    // Gaussian elimination with the largest pivot of each column.
    for column in 0..4 {
        let pivot = (column..4).max_by(|i, j| rows[*i][column].abs().total_cmp(&rows[*j][column].abs())).unwrap();
        rows.swap(column, pivot);
        let pivot = rows[column];
        for (row, values) in rows.iter_mut().enumerate() {
            if row != column {
                let factor = values[column] / pivot[column];
                for (value, above) in values.iter_mut().zip(&pivot) {
                    *value -= factor * above;
                }
            }
        }
    }
    let x: Vec<f64> = (0..4).map(|i| rows[i][4] / rows[i][i]).collect();
    [[x[0], x[1]], [x[2], x[3]]]
}

/// The root mean squares of the errors of the displacement (of the bore's radial displacement)
/// and of the stress (of the bore's hoop stress) over a lattice of 12 × 36 points of each
/// tube's wall at mid-length, every point with the same weight: the radial and the tangential
/// displacement, and the stress in the plane of the section (its radial and its tangential
/// component and its shear, the shear twice, as in the norm of the tensor). A sampled
/// measure, which stands for the L2 norms that the orders of convergence refer to; it is no
/// integral over the wall, and the components along the axis are not in it.
fn mean_errors(assembly: &Assembly, materials: [Material; 2]) -> (f64, f64) {
    let found = constants(materials);
    let exact = |body: usize, r: f64| {
        let ([a, b], (lambda, mu)) = (found[body], lame(&materials[body]));
        (a * r + b / r, 2.0 * (lambda + mu) * a - 2.0 * mu * b / (r * r), 2.0 * (lambda + mu) * a + 2.0 * mu * b / (r * r))
    };
    let (at_bore, _, hoop_at_bore) = exact(0, RADII[0]);
    let (mut displacement, mut stress, mut count) = (0.0f64, 0.0f64, 0usize);
    for (body, solution) in assembly.solutions.iter().enumerate() {
        for i in 0..12 {
            let r = RADII[body] + (i as f64 + 0.5) / 12.0 * (RADII[body + 1] - RADII[body]);
            let (radial, sigma_r, sigma_t) = exact(body, r);
            for j in 0..36 {
                let angle = (j as f64 + 0.5) / 36.0 * std::f64::consts::FRAC_PI_2;
                let (sin, cos) = (libm::sin(angle), libm::cos(angle));
                let (u, s) = solution.at([r * cos, r * sin, 0.5 * LENGTH]).unwrap();
                let (along, across) = (u[0] * cos + u[1] * sin - radial, u[1] * cos - u[0] * sin);
                displacement += (along * along + across * across) / (at_bore * at_bore);
                let radial_error = s[0] * cos * cos + s[1] * sin * sin + 2.0 * s[3] * sin * cos - sigma_r;
                let hoop_error = s[0] * sin * sin + s[1] * cos * cos - 2.0 * s[3] * sin * cos - sigma_t;
                let shear = (s[1] - s[0]) * sin * cos + s[3] * (cos * cos - sin * sin);
                stress += (radial_error * radial_error + hoop_error * hoop_error + 2.0 * shear * shear) / (hoop_at_bore * hoop_at_bore);
                count += 1;
            }
        }
    }
    ((displacement / count as f64).sqrt(), (stress / count as f64).sqrt())
}

/// With one material the constants are Lamé's for the whole wall, and the radial stress is
/// the pressure at the bore and nothing outside.
#[test]
fn the_constants_of_one_material_are_those_of_one_tube() {
    let [a, _, b] = RADII;
    let scale = PRESSURE * a * a / (b * b - a * a);
    let (e, nu) = (STEEL.young, STEEL.poisson);
    let expected = [(1.0 + nu) / e * scale * (1.0 - 2.0 * nu), (1.0 + nu) / e * scale * b * b];
    for tube in constants([STEEL; 2]) {
        assert!(
            (tube[0] - expected[0]).abs() < 1e-12 * expected[0] && (tube[1] - expected[1]).abs() < 1e-12 * expected[1],
            "{tube:?} vs {expected:?}"
        );
    }
    // Unlike materials: the conditions hold for what was solved.
    let found = constants([STEEL, ALUMINIUM]);
    let radial = |body: usize, material: &Material, r: f64| {
        let (lambda, mu) = lame(material);
        2.0 * (lambda + mu) * found[body][0] - 2.0 * mu * found[body][1] / (r * r)
    };
    assert!((radial(0, &STEEL, RADII[0]) + PRESSURE).abs() < 1e-9 * PRESSURE);
    assert!(radial(1, &ALUMINIUM, RADII[2]).abs() < 1e-9 * PRESSURE);
    assert!((radial(0, &STEEL, RADII[1]) - radial(1, &ALUMINIUM, RADII[1])).abs() < 1e-9 * PRESSURE);
    let jump = found[0][0] * RADII[1] + found[0][1] / RADII[1] - found[1][0] * RADII[1] - found[1][1] / RADII[1];
    assert!(jump.abs() < 1e-12 * found[0][1] / RADII[1]);
}

/// The bond joins the whole of the cylinder the two tubes share, as the facets have it, and
/// the solution is the closed form's on coarse grids already.
#[test]
fn two_tubes_bonded_across_a_cylinder() {
    let segments = [32, 24];
    for (name, materials) in [("steel in steel", [STEEL; 2]), ("steel in aluminium", [STEEL, ALUMINIUM]), ("aluminium in steel", [ALUMINIUM, STEEL])]
    {
        let options = [
            Options { degree: 3, offset: [0.37, 0.21, 0.43], ..Options::new(0.05) },
            Options { degree: 3, offset: [0.11, 0.63, 0.29], ..Options::new(0.04) },
        ];
        let assembly = compound(materials, segments, options);
        // The area of the facets of the first tube's outer face: all of it is bonded.
        let chord = 2.0 * RADII[1] * libm::sin(std::f64::consts::FRAC_PI_4 / segments[0] as f64);
        let area = segments[0] as f64 * chord * LENGTH;
        let (displacement, stress) = mean_errors(&assembly, materials);
        println!("{name}: bond area {:.6e} of {area:.6e}, displacement error {displacement:.2e}, stress error {stress:.2e}", assembly.areas[0]);
        // Whichever tube gives the traction, the bonded area is that of its facets, which
        // differ from the other's by the squares of their angles.
        assert!((assembly.areas[0] - area).abs() < 1e-3 * area, "{name}: bond area {}", assembly.areas[0]);
        // The bounds are a third to two fifths above the largest of the three errors, so that
        // a bond which costs the solution its accuracy fails here.
        assert!(displacement < 5e-4, "{name}: displacement error {displacement:.3e}");
        assert!(stress < 5e-3, "{name}: stress error {stress:.3e}");
    }
}

/// Two tubes that slide on each other across the cylinder have the solution of the two bonded:
/// the pressure is axisymmetric, so there is no shear on the cylinder for a bond to carry. The
/// faces are held across the cylinder's normal at every point, with the cylinder named on both
/// tubes, on the inner one alone and on the outer one alone: on the tube whose traction is
/// taken, and on the other.
#[test]
fn two_tubes_that_slide_across_a_cylinder() {
    let segments = [32, 24];
    for (name, materials, round) in [
        ("steel in steel", [STEEL; 2], [true, true]),
        ("steel in aluminium", [STEEL, ALUMINIUM], [true, false]),
        ("aluminium in steel", [ALUMINIUM, STEEL], [false, true]),
        ("aluminium in steel, named on the inner", [ALUMINIUM, STEEL], [true, false]),
    ] {
        let options = [
            Options { degree: 3, offset: [0.37, 0.21, 0.43], ..Options::new(0.05) },
            Options { degree: 3, offset: [0.11, 0.63, 0.29], ..Options::new(0.04) },
        ];
        let (displacement, stress) = mean_errors(&joined(materials, segments, options, Grip::Sliding, round), materials);
        println!("{name}, sliding: displacement error {displacement:.2e}, stress error {stress:.2e}");
        // The bounds of the bonded tubes: the errors are theirs.
        assert!(displacement < 5e-4, "{name}: displacement error {displacement:.3e}");
        assert!(stress < 5e-3, "{name}: stress error {stress:.3e}");
    }
}

/// Half an order: what an observed order may be below the theoretical one.
const ORDER_MARGIN: f64 = 0.5;

/// The orders of convergence through a bond as the cells of both tubes are halved, at degrees
/// 1 to 3.
///
/// For a smooth solution the error of a finite element solution of degree p falls as h^(p + 1)
/// in the displacement and as h^p in the stress, both in the L2 norm (B. Szabó,
/// I. Babuška, *Finite Element Analysis*, Wiley 1991, chapter 4), and Nitsche's method for an
/// interface keeps both orders on meshes that do not match (A. Hansbo, P. Hansbo, *An unfitted
/// finite element method, based on Nitsche's method, for elliptic interface problems*, Comput.
/// Methods Appl. Mech. Engrg. 191(47–48):5537–5552, 2002, for the method the bond is). The
/// solution is smooth in each tube, so the orders observed between two cell sizes,
/// log(e₁ / e₂) / log(h₁ / h₂), with the sampled root mean squares of `mean_errors` standing
/// for the norms, must come to those. They are asserted to within half an order below, between
/// cells of a half and of a quarter of a tube's wall, with unlike materials and
/// unlike grids in the two tubes, both off the faces. The faces are tessellated finely enough
/// for their own error to stay below the grids': 512 and 384 strips to the quarter circle at
/// degrees 1 and 2, and twice as many at degree 3, whose displacement on the finer cells
/// reaches the sagitta of the coarser strips.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn the_error_falls_at_the_order_of_the_degree_through_a_bond() {
    orders(Grip::Bonded, [false; 2], "");
}

/// The orders of convergence of the two tubes held as `grip` says where they meet
/// ([`joined`]), asserted and printed with `label`.
fn orders(grip: Grip, round: [bool; 2], label: &str) {
    let materials = [STEEL, ALUMINIUM];
    let cells = [0.025, 0.0125];
    for (degree, segments) in [(1, [512, 384]), (2, [512, 384]), (3, [1024, 768])] {
        let errors = cells.map(|cell| {
            // The outer tube's cells a fifth smaller, so that the two grids share no plane.
            let options = [
                Options { degree, offset: [0.37, 0.21, 0.43], ..Options::new(cell) },
                Options { degree, offset: [0.11, 0.63, 0.29], ..Options::new(0.8 * cell) },
            ];
            mean_errors(&joined(materials, segments, options, grip, round), materials)
        });
        let order = |errors: [f64; 2]| (errors[0] / errors[1]).ln() / (cells[0] / cells[1]).ln();
        let (displacement, stress) = (order(errors.map(|error| error.0)), order(errors.map(|error| error.1)));
        println!("degree {degree}{label}: order {displacement:.2} of the displacement, {stress:.2} of the stress");
        assert!(displacement > degree as f64 + 1.0 - ORDER_MARGIN, "degree {degree}: the displacement converges at order {displacement:.2}");
        assert!(stress > degree as f64 - ORDER_MARGIN, "degree {degree}: the stress converges at order {stress:.2}");
    }
}

/// The orders of convergence through a joint that slides on a cylinder, as
/// `the_error_falls_at_the_order_of_the_degree_through_a_bond` has them for a bond: the same
/// tubes, materials, grids and tessellations, with the faces that meet held across the
/// cylinder's normal at every point.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn the_error_falls_at_the_order_of_the_degree_through_a_joint_that_slides() {
    orders(Grip::Sliding, [true; 2], ", sliding");
}
