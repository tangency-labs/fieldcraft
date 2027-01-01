//! Holzapfel–Gasser–Ogden tissue in nonlinear static steps: a strip with two fibre families in
//! uniaxial tension, an artery's wall under pressure (G. A. Holzapfel, T. C. Gasser, R. W. Ogden,
//! J. Elasticity 61:1–48, 2000, §3 and §5), and the 2D models whose fibres have no mirror image.

mod common;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Error, Limits, StaticResult, solve_nonlinear};

/// Constants of the order of an artery's media, in kPa (Holzapfel et al. 2000, table 1): the
/// matrix's μ = c, k₁ and k₂.
const SHEAR: f64 = 3.0;
const K1: f64 = 2.3632;
const K2: f64 = 0.8393;

fn tissue(poisson: f64, dispersion: f64, fibre: [f64; 3], second_fibre: Option<[f64; 3]>) -> Material {
    Material {
        elastic: Some(iso(2.0 * SHEAR * (1.0 + poisson), poisson)),
        hyperelastic: Some(Hyperelastic::Holzapfel { k1: K1, k2: K2, dispersion, fibre, second_fibre }),
        ..Material::default()
    }
}

fn hybrid() -> Formulation {
    Formulation { hybrid: true, ..Formulation::default() }
}

fn bisect(mut lo: f64, mut hi: f64, positive: impl Fn(f64) -> bool) -> f64 {
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if positive(mid) { hi = mid } else { lo = mid }
    }
    0.5 * (lo + hi)
}

/// Families at ±35° to the pull, with dispersion: the principal axes stay the global ones, so the
/// two free stretches are those at which ∂W/∂λ vanishes, found on W itself.
#[test]
fn a_strip_with_two_fibre_families() {
    let (poisson, dispersion, lam) = (0.49, 0.1, 1.4);
    let (c, s) = (35f64.to_radians().cos(), 35f64.to_radians().sin());
    let kappa = 2.0 * SHEAR * (1.0 + poisson) / (3.0 * (1.0 - 2.0 * poisson));
    let energy = |l: [f64; 3]| {
        let j = l[0] * l[1] * l[2];
        let scale = j.powf(-2.0 / 3.0);
        let i1 = scale * (l[0] * l[0] + l[1] * l[1] + l[2] * l[2]);
        let i4 = scale * (l[0] * l[0] * c * c + l[1] * l[1] * s * s);
        let e = (dispersion * (i1 - 3.0) + (1.0 - 3.0 * dispersion) * (i4 - 1.0)).max(0.0);
        // Two families, k₁/(2k₂) each.
        0.5 * SHEAR * (i1 - 3.0) + K1 / K2 * ((K2 * e * e).exp() - 1.0) + 0.5 * kappa * (j - 1.0) * (j - 1.0)
    };
    let stress = |l: [f64; 3]| -> [f64; 3] {
        std::array::from_fn(|k| {
            let h = 1e-5;
            let at = |d: f64| {
                let mut m = l;
                m[k] += d;
                energy(m)
            };
            l[k] * (at(h) - at(-h)) / (2.0 * h) / (l[0] * l[1] * l[2])
        })
    };
    let depth = |y: f64| bisect(0.3, 1.5, |z| stress([lam, y, z])[2] > 0.0);
    let y = bisect(0.3, 1.5, |y| stress([lam, y, depth(y)])[1] > 0.0);
    let stretches = [lam, y, depth(y)];
    let want = stress(stretches)[0];
    assert!((stretches[1] - stretches[2]).abs() > 0.01, "the fibres make it anisotropic: {stretches:?}");

    let mut g = grid([1, 1, 1], ElementKind::Hex20, |x| x);
    g.define(iso(1.0, 0.3), None, hybrid(), Procedure::NonlinearStatic(NonlinearStatic::default()));
    g.model.replace_material("Mat", tissue(poisson, dispersion, [c, s, 0.0], Some([c, -s, 0.0]))).unwrap();
    g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
    g.node_set("x1", |x| near(x[0], 1.0));
    g.bc("pull", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(lam - 1.0), None, None, None, None, None] });
    let r = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap();
    let corner = g.nodes_where(|x| near(x[0], 1.0) && near(x[1], 1.0) && near(x[2], 1.0))[0];
    let u = r.displacement[r.nodes.binary_search(&corner).unwrap()];
    for k in 0..3 {
        assert!((u[k] - (stretches[k] - 1.0)).abs() < 1e-6, "{u:?}, not {stretches:?}");
    }
    for s in &r.stress {
        assert!((s[0] - want).abs() < 1e-6 * want && s[1].abs() < 1e-6 * want && s[2].abs() < 1e-6 * want, "{s:?}, not {want}");
    }
}

/// A slice of a tube r ∈ [1, 1.4] held at its length: `n` elements over the wall, r along X and
/// the axis along Y, with `pressure` inside.
fn tube(section: SectionKind, material: Material, n: usize, pressure: f64) -> Model {
    let mut m = Model::default();
    let height = 0.05;
    let label = |i: usize, j: usize| (1 + i + (2 * n + 1) * j) as u32;
    for j in 0..3 {
        for i in 0..=2 * n {
            m.set_node(label(i, j), [1.0 + 0.4 * i as f64 / (2 * n) as f64, height * j as f64 / 2.0, 0.0]).unwrap();
        }
    }
    for e in 0..n {
        let i = 2 * e;
        let nodes = [(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)].iter().map(|(a, b)| label(i + a, *b)).collect();
        m.set_element(e as u32 + 1, ElementKind::Quad8, nodes).unwrap();
    }
    m.add_set("wall", Set { elements: (1..=n as u32).collect(), ..Set::default() }).unwrap();
    m.add_material("Tissue", material).unwrap();
    // Plane stress has no mixed elements.
    let formulation = if matches!(section, SectionKind::PlaneStress { .. }) { Formulation::default() } else { hybrid() };
    m.add_section("wall", Section { set: "wall".into(), material: "Tissue".into(), kind: section, formulation, reference_point: None }).unwrap();
    let ends: Vec<u32> = (0..=2 * n).flat_map(|i| [label(i, 0), label(i, 2)]).collect();
    m.add_set("ends", Set { nodes: ends, ..Set::default() }).unwrap();
    // Edge 4 of a quadrilateral joins its last corner to its first: here the bore's side.
    m.add_set("bore", Set { edges: vec![ElementEdge { element: 1, edge: 4 }], ..Set::default() }).unwrap();
    let values = [None, Some(0.0), None, None, None, None];
    m.add_boundary_condition("ends", BoundaryCondition::Displacement { target: Target::Set("ends".into()), values }).unwrap();
    m.add_load("pressure", Load::Pressure { set: "bore".into(), magnitude: pressure }).unwrap();
    let mut step = Step::new("Inflate", Procedure::NonlinearStatic(NonlinearStatic::default()));
    step.boundary_conditions = ["ends".to_string()].into();
    if !matches!(section, SectionKind::Axisymmetric { .. }) {
        // No hoop holds a flat wall.
        let back = (0..3).map(|j| label(2 * n, j)).collect();
        m.add_set("back", Set { nodes: back, ..Set::default() }).unwrap();
        let values = [Some(0.0), None, None, None, None, None];
        m.add_boundary_condition("back", BoundaryCondition::Displacement { target: Target::Set("back".into()), values }).unwrap();
        step.boundary_conditions.insert("back".to_string());
    }
    step.loads = ["pressure".to_string()].into();
    m.add_step(step, None).unwrap();
    m
}

fn moved(m: &Model, r: &StaticResult, x: f64) -> f64 {
    let node = *m.nodes().iter().find(|(_, n)| near(n.xyz[0], x) && near(n.xyz[1], 0.0)).unwrap().0;
    r.displacement[r.nodes.binary_search(&node).unwrap()][0]
}

/// An artery's media, its two families helical at 29° to the hoop direction, held at its length
/// and inflated. For an incompressible wall r² = r_i² + R² − R_i², and the pressure is
/// ∫ λ Ŵ′(λ) dr/r over the wall with λ = r/R and Ŵ(λ) = μ/2 (λ² + λ⁻² − 2) + k₁/k₂ (exp(k₂E²) − 1),
/// E = cos²β (λ² − 1) (Holzapfel et al. 2000, §3.3); the bore's radius is the one with the pressure
/// applied. The wall solved is compressible by p/κ ≈ 10⁻⁴.
#[test]
fn an_artery_under_pressure() {
    let (pressure, angle) = (2.0, 29f64.to_radians());
    let (c, s) = (angle.cos(), angle.sin());
    let (inner, outer) = (1.0_f64, 1.4_f64);
    let carried = |bore: f64| {
        let part = |big: f64| {
            let r = (bore * bore + big * big - inner * inner).sqrt();
            let l = r / big;
            let e = c * c * (l * l - 1.0);
            let slope = SHEAR * (l * l - l.powi(-2)) + 4.0 * K1 * e * (K2 * e * e).exp() * c * c * l * l;
            // dr/r = R dR/r².
            slope * big / (r * r)
        };
        // Simpson's rule.
        let n = 400;
        let h = (outer - inner) / f64::from(n);
        (0..=n)
            .map(|i| {
                part(inner + h * f64::from(i))
                    * if i == 0 || i == n {
                        1.0
                    } else if i % 2 == 1 {
                        4.0
                    } else {
                        2.0
                    }
            })
            .sum::<f64>()
            * h
            / 3.0
    };
    let bore = bisect(1.0, 2.0, |r| carried(r) > pressure);
    assert!((1.3..1.4).contains(&bore), "{bore}");
    let m = tube(SectionKind::Axisymmetric { twist: false }, tissue(0.49995, 0.0, [0.0, s, c], Some([0.0, -s, c])), 8, pressure);
    let r = solve_nonlinear(&m, None, &Limits::default()).unwrap();
    let got = moved(&m, &r, inner);
    assert!((got / (bore - inner) - 1.0).abs() < 2e-3, "the bore moves {got}, not {}", bore - inner);
    let want = (bore * bore + outer * outer - inner * inner).sqrt() - outer;
    let got = moved(&m, &r, outer);
    assert!((got / want - 1.0).abs() < 2e-3, "the outside moves {got}, not {want}");
    // Without its fibres the wall gives far more.
    let matrix = Material { hyperelastic: Some(Hyperelastic::NeoHookean {}), ..tissue(0.49995, 0.0, [1.0, 0.0, 0.0], None) };
    let bare = tube(SectionKind::Axisymmetric { twist: false }, matrix, 8, 0.3 * pressure);
    let soft = solve_nonlinear(&bare, None, &Limits::default()).unwrap();
    assert!(moved(&bare, &soft, inner) > 0.3 * (bore - inner));
}

/// One helical family would twist the wall, and plane stress has no fibres yet.
#[test]
fn fibres_a_2d_model_cannot_hold_are_refused() {
    let strain = SectionKind::PlaneStrain { thickness: 1.0 };
    for (section, fibre, second, says) in [
        (SectionKind::Axisymmetric { twist: false }, [0.0, 1.0, 1.0], None, "mirror"),
        (strain, [1.0, 0.0, 1.0], Some([1.0, 0.0, 1.0]), "mirror"),
        (SectionKind::PlaneStress { thickness: 1.0 }, [1.0, 0.0, 0.0], None, "plane stress"),
    ] {
        let m = tube(section, tissue(0.45, 0.0, fibre, second), 2, 0.1);
        let e = solve_nonlinear(&m, None, &Limits::default()).unwrap_err();
        assert!(e.to_string().contains(says), "{section:?}: {e}");
        assert!(!matches!(e, Error::Internal(_)), "{e}");
        if says == "plane stress" {
            assert!(matches!(e, Error::NotSupported(_)), "{e}");
        }
    }
    // In the plane, or along its normal, one family is enough.
    for fibre in [[1.0, 0.0, 0.0], [0.0, 0.0, 1.0]] {
        solve_nonlinear(&tube(strain, tissue(0.45, 0.0, fibre, None), 2, 0.1), None, &Limits::default()).unwrap();
    }
}
