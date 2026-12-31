//! Anisotropic elasticity against a closed form: a bar cut from a cubic crystal (silicon) in several directions,
//! whose turned stiffness fills all 21 places, stretches by Young's modulus in its direction (J. F. Nye, *Physical
//! Properties of Crystals*, Oxford 1957, ch. VIII): 1/E = S₁₁ − 2 (S₁₁ − S₁₂ − S₄₄/2)(l²m² + m²n² + n²l²). And
//! what a 2D section refuses.

mod common;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Limits, solve_static};

/// C₁₁, C₁₂ and C₄₄ of silicon in GPa (M. A. Hopcroft, W. D. Nix, T. W. Kenny, *What is the Young's modulus of
/// silicon?*, J. Microelectromech. Syst. 19(2):229–238, 2010).
const SILICON: [f64; 3] = [165.7, 63.9, 79.6];

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

fn unit(v: [f64; 3]) -> [f64; 3] {
    v.map(|x| x / dot(v, v).sqrt())
}

/// The crystal seen from axes along `along`, `side` made square to it and the third of them.
fn turned(along: [f64; 3], side: [f64; 3]) -> Elastic {
    let x = unit(along);
    let y = unit(std::array::from_fn(|k| side[k] - dot(side, x) * x[k]));
    let r = [x, y, [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]]];
    let [c11, c12, c44] = SILICON;
    // C_ijkl = C₁₂ δ_ij δ_kl + C₄₄ (δ_ik δ_jl + δ_il δ_jk) + (C₁₁ − C₁₂ − 2C₄₄) Σ_a r_ia r_ja r_ka r_la.
    let c = |[i, j]: [usize; 2], [k, l]: [usize; 2]| {
        let same = |a: usize, b: usize| if a == b { 1.0 } else { 0.0 };
        let cube: f64 = (0..3).map(|a| r[i][a] * r[j][a] * r[k][a] * r[l][a]).sum();
        c12 * same(i, j) * same(k, l) + c44 * (same(i, k) * same(j, l) + same(i, l) * same(j, k)) + (c11 - c12 - 2.0 * c44) * cube
    };
    let pairs = [[0, 0], [1, 1], [2, 2], [0, 1], [0, 2], [1, 2]];
    let mut upper = (0..6).flat_map(|column| (0..=column).map(move |row| (row, column)));
    let stiffness = std::array::from_fn(|_| upper.next().map(|(row, column)| c(pairs[row], pairs[column])).unwrap());
    Elastic::Anisotropic { stiffness }
}

#[test]
fn a_crystal_bar_stretches_by_the_modulus_of_its_direction() {
    let [c11, c12, c44] = SILICON;
    let scale = (c11 - c12) * (c11 + 2.0 * c12);
    let (s11, s12, s44) = ((c11 + c12) / scale, -c12 / scale, 1.0 / c44);
    let pull = 0.01;
    for (along, side) in [
        ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        ([1.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
        ([1.0, 1.0, 1.0], [1.0, -1.0, 0.0]),
        ([1.0, -2.0, 4.0], [1.0, 1.0, 0.5]),
    ] {
        let elastic = turned(along, side);
        let [l, m, n] = unit(along).map(|x| x * x);
        let young = 1.0 / (s11 - 2.0 * (s11 - s12 - 0.5 * s44) * (l * m + m * n + n * l));
        for (kind, formulation) in
            [(ElementKind::Hex8, full()), (ElementKind::Hex8, incompatible()), (ElementKind::Hex20, reduced()), (ElementKind::Tet10, full())]
        {
            let mut g = grid([2, 2, 2], kind, |x| x);
            g.define(elastic, None, formulation, Procedure::Static {});
            // Held against rigid motion alone: the bar is free to shear as it stretches.
            for (name, at, values) in [
                ("origin", [0.0, 0.0, 0.0], [Some(0.0); 3]),
                ("x", [1.0, 0.0, 0.0], [None, Some(0.0), Some(0.0)]),
                ("y", [0.0, 1.0, 0.0], [None, None, Some(0.0)]),
            ] {
                g.node_set(name, |p| (0..3).all(|k| near(p[k], at[k])));
                let [x, y, z] = values;
                g.bc(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values: [x, y, z, None, None, None] });
            }
            for (name, end) in [("left", 0.0), ("right", 1.0)] {
                g.face_set(name, |p| near(p[0], end));
                g.load(name, Load::Pressure { set: name.into(), magnitude: -pull });
            }
            let r = solve_static(&g.model, None, &Limits::default()).unwrap();
            for p in r.elements.iter().flat_map(|e| &e.points) {
                assert!((p.stress[0] / pull - 1.0).abs() < 1e-9 && p.stress[1..].iter().all(|s| s.abs() < 1e-9 * pull), "{kind:?}: {:?}", p.stress);
                assert!((p.strain[0] * young / pull - 1.0).abs() < 1e-9, "{along:?} {kind:?}: {} vs {}", p.strain[0], pull / young);
                // A cube's change of volume is the same in every direction.
                let volume = p.strain[0] + p.strain[1] + p.strain[2];
                assert!((volume / (pull * (s11 + 2.0 * s12)) - 1.0).abs() < 1e-9, "{along:?} {kind:?}: {volume}");
            }
        }
    }
}

/// Turned about Z the crystal is a 2D section's material still; tilted out of the plane it is not.
#[test]
fn a_tilted_crystal_is_refused_in_a_2d_section() {
    let solve = |elastic: Elastic| {
        let mut m = Model::default();
        for (label, xyz) in [(1, [0.0, 0.0, 0.0]), (2, [1.0, 0.0, 0.0]), (3, [1.0, 1.0, 0.0]), (4, [0.0, 1.0, 0.0])] {
            m.set_node(label, xyz).unwrap();
        }
        m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        m.add_set("all", Set { elements: [1].into_iter().collect(), ..Set::default() }).unwrap();
        m.add_set("side", Set { nodes: [1, 4].into_iter().collect(), ..Set::default() }).unwrap();
        m.add_material("Si", Material { elastic: Some(elastic), ..Material::default() }).unwrap();
        let kind = SectionKind::PlaneStrain { thickness: 1.0 };
        m.add_section("s", Section { set: "all".into(), material: "Si".into(), kind, formulation: full(), reference_point: None }).unwrap();
        m.add_step(Step::new("Step", Procedure::Static {}), None).unwrap();
        let held = BoundaryCondition::Displacement { target: Target::Set("side".into()), values: [Some(0.0), Some(0.0), None, None, None, None] };
        m.add_boundary_condition("held", held).unwrap();
        m.set_boundary_condition_active("Step", "held", true).unwrap();
        solve_static(&m, None, &Limits::default()).map(|_| ())
    };
    solve(turned([2.0, 1.0, 0.0], [-1.0, 2.0, 0.0])).unwrap();
    let e = solve(turned([2.0, 1.0, 1.0], [-1.0, 2.0, 0.0])).unwrap_err().to_string();
    assert!(e.contains("2D section") && e.contains("Si"), "{e}");
}
