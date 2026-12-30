//! Soft tissue in nonlinear static steps: a strip with two fibre families in uniaxial tension, muscle that
//! shortens or is held, and an artery's wall under pressure (G. A. Holzapfel, T. C. Gasser, R. W. Ogden,
//! J. Elasticity 61:1–48, 2000, §3 and §5); Fung's exponential law in the same strip and wall; and the 2D models
//! that do not mirror their tissue.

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
        hyperelastic: Some(Hyperelastic::Holzapfel { k1: K1, k2: K2, dispersion, fibre, second_fibre, active_stress: 0.0, optimal_stretch: 1.0 }),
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

/// A strip of `material`, with the energy W of its principal stretches, pulled to the stretch `lam` along X: its
/// principal axes stay the global ones, so the two free stretches are those at which ∂W/∂λ vanishes, found on W itself.
fn check_strip(energy: impl Fn([f64; 3]) -> f64, material: Material, lam: f64) {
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
    assert!((stretches[1] - stretches[2]).abs() > 0.01, "the tissue is anisotropic: {stretches:?}");

    let mut g = grid([1, 1, 1], ElementKind::Hex20, |x| x);
    g.define(iso(1.0, 0.3), None, hybrid(), Procedure::NonlinearStatic(NonlinearStatic::default()));
    g.model.replace_material("Mat", material).unwrap();
    g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
    g.node_set("x1", |x| near(x[0], 1.0));
    g.bc("pull", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(lam - 1.0), None, None, None, None, None] });
    let r = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap();
    let u = corner(&g, &r);
    for k in 0..3 {
        assert!((u[k] - (stretches[k] - 1.0)).abs() < 1e-6, "{u:?}, not {stretches:?}");
    }
    for s in &r.stress {
        assert!((s[0] - want).abs() < 1e-6 * want && s[1].abs() < 1e-6 * want && s[2].abs() < 1e-6 * want, "{s:?}, not {want}");
    }
}

fn bulk(poisson: f64) -> f64 {
    2.0 * SHEAR * (1.0 + poisson) / (3.0 * (1.0 - 2.0 * poisson))
}

/// Families at ±35° to the pull, with dispersion.
#[test]
fn a_strip_with_two_fibre_families() {
    let (poisson, dispersion) = (0.49, 0.1);
    let (c, s) = (35f64.to_radians().cos(), 35f64.to_radians().sin());
    let energy = |l: [f64; 3]| {
        let j = l[0] * l[1] * l[2];
        let scale = j.powf(-2.0 / 3.0);
        let i1 = scale * (l[0] * l[0] + l[1] * l[1] + l[2] * l[2]);
        let i4 = scale * (l[0] * l[0] * c * c + l[1] * l[1] * s * s);
        let e = (dispersion * (i1 - 3.0) + (1.0 - 3.0 * dispersion) * (i4 - 1.0)).max(0.0);
        // Two families, k₁/(2k₂) each.
        0.5 * SHEAR * (i1 - 3.0) + K1 / K2 * ((K2 * e * e).exp() - 1.0) + 0.5 * bulk(poisson) * (j - 1.0) * (j - 1.0)
    };
    check_strip(energy, tissue(poisson, dispersion, [c, s, 0.0], Some([c, -s, 0.0])), 1.4);
}

/// The constants of a rabbit's carotid artery (Chuong & Fung 1983, as tabulated by Holzapfel et al. 2000), c in kPa and
/// the axes hoop, axial and radial.
const FUNG: f64 = 26.95;
const NORMAL: [f64; 3] = [0.9925, 0.4180, 0.0089];
const COUPLING: [f64; 3] = [0.0749, 0.0193, 0.0295];

fn fung(poisson: f64, axis_1: [f64; 3], axis_2: [f64; 3]) -> Material {
    let law = Hyperelastic::Fung { c: FUNG, normal: NORMAL, coupling: COUPLING, shear: [5.0, 5.0, 5.0], axis_1, axis_2 };
    Material { hyperelastic: Some(law), ..tissue(poisson, 0.0, [1.0, 0.0, 0.0], None) }
}

/// B : E of the strains along the three axes.
fn fung_slope(e: [f64; 3]) -> [f64; 3] {
    let ([b11, b22, b33], [b12, b13, b23]) = (NORMAL, COUPLING);
    [b11 * e[0] + b12 * e[1] + b13 * e[2], b12 * e[0] + b22 * e[1] + b23 * e[2], b13 * e[0] + b23 * e[1] + b33 * e[2]]
}

fn exponent(e: [f64; 3]) -> f64 {
    fung_slope(e).iter().zip(&e).map(|(a, e)| a * e).sum()
}

/// Fung's law pulled along its stiffest axis.
#[test]
fn a_strip_of_fung_tissue() {
    let poisson = 0.49;
    let energy = |l: [f64; 3]| {
        let j = l[0] * l[1] * l[2];
        let square = l.map(|l| j.powf(-2.0 / 3.0) * l * l);
        let q = exponent(square.map(|s| 0.5 * (s - 1.0)));
        0.5 * SHEAR * (square.iter().sum::<f64>() - 3.0) + 0.5 * FUNG * (q.exp() - 1.0) + 0.5 * bulk(poisson) * (j - 1.0) * (j - 1.0)
    };
    check_strip(energy, fung(poisson, [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]), 1.4);
}

/// The stresses along and across a muscle of one family along X, at its stretches [along, across, across], from the energy
/// of the matrix and the passive fibres and the force–length curve near its top: σ f x with f = 1 − 4 (1 − x)² and x the
/// isochoric stretch.
fn muscle_stress(l: [f64; 2], poisson: f64, active: f64) -> [f64; 2] {
    let kappa = 2.0 * SHEAR * (1.0 + poisson) / (3.0 * (1.0 - 2.0 * poisson));
    let j = l[0] * l[1] * l[1];
    let scale = j.powf(-2.0 / 3.0);
    let square = scale * l[0] * l[0];
    let e = (square - 1.0).max(0.0);
    let x = square.sqrt();
    assert!((0.6..1.4).contains(&x), "{x}");
    let fibres = 2.0 * K1 * e * (K2 * e * e).exp() * square + active * (1.0 - 4.0 * (1.0 - x) * (1.0 - x)) * x;
    let matrix = SHEAR * scale * (l[0] * l[0] - l[1] * l[1]);
    let volume = kappa * (j - 1.0);
    [volume + (2.0 / 3.0) * (matrix + fibres) / j, volume - (matrix + fibres) / (3.0 * j)]
}

fn muscle(poisson: f64, active_stress: f64) -> Material {
    let passive = tissue(poisson, 0.0, [1.0, 0.0, 0.0], None);
    let fibres =
        Hyperelastic::Holzapfel { k1: K1, k2: K2, dispersion: 0.0, fibre: [1.0, 0.0, 0.0], second_fibre: None, active_stress, optimal_stretch: 1.0 };
    Material { hyperelastic: Some(fibres), ..passive }
}

/// A cube of muscle on three planes of symmetry.
fn cube_of_muscle(poisson: f64, active_stress: f64, settings: NonlinearStatic) -> Grid {
    let mut g = grid([1, 1, 1], ElementKind::Hex20, |x| x);
    g.define(iso(1.0, 0.3), None, hybrid(), Procedure::NonlinearStatic(settings));
    g.model.replace_material("Mat", muscle(poisson, active_stress)).unwrap();
    g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
    g.node_set("x1", |x| near(x[0], 1.0));
    g
}

fn corner(g: &Grid, r: &StaticResult) -> [f64; 3] {
    let corner = g.nodes_where(|x| near(x[0], 1.0) && near(x[1], 1.0) && near(x[2], 1.0))[0];
    r.displacement[r.nodes.binary_search(&corner).unwrap()]
}

/// A muscle that nothing holds shortens until its matrix pushes back as hard as it pulls.
#[test]
fn a_free_muscle_shortens() {
    let (poisson, active) = (0.49, 6.0);
    let across = |along: f64| bisect(1.0, 1.35, |y| muscle_stress([along, y], poisson, active)[1] > 0.0);
    let along = bisect(0.65, 1.0, |x| muscle_stress([x, across(x)], poisson, active)[0] > 0.0);
    assert!((0.7..0.75).contains(&along), "{along}");
    let g = cube_of_muscle(poisson, active, NonlinearStatic::default());
    let r = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap();
    let u = corner(&g, &r);
    assert!((u[0] - (along - 1.0)).abs() < 1e-5 && (u[1] - (across(along) - 1.0)).abs() < 1e-5, "{u:?}, not {along}");
}

/// Held at its length a muscle pulls with its whole stress; a step that continues stretches it while it goes on pulling.
#[test]
fn a_held_muscle_pulls_and_goes_on_pulling() {
    let (poisson, active) = (0.49, 10.0);
    let mut g = cube_of_muscle(poisson, active, NonlinearStatic::default());
    let move_end = |by: f64| BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(by), None, None, None, None, None] };
    g.bc("hold", move_end(0.0));
    let settings = NonlinearStatic { continues_from: Some("Step".into()), ..NonlinearStatic::default() };
    let mut pull = Step::new("Pull", Procedure::NonlinearStatic(settings));
    pull.boundary_conditions = ["x0", "y0", "z0", "pull"].map(String::from).into();
    g.model.add_boundary_condition("pull", move_end(0.2)).unwrap();
    g.model.add_step(pull, None).unwrap();
    let check = |step: &str, along: f64| {
        let y = bisect(0.8, 1.1, |y| muscle_stress([along, y], poisson, active)[1] > 0.0);
        let want = muscle_stress([along, y], poisson, active)[0];
        let r = solve_nonlinear(&g.model, Some(step), &Limits::default()).unwrap();
        for s in &r.stress {
            assert!((s[0] - want).abs() < 1e-5 * want && s[1].abs() < 1e-5 * want, "{step}: {s:?}, not {want}");
        }
        want
    };
    let held = check("Step", 1.0);
    assert!((held / active - 1.0).abs() < 0.04, "{held}");
    check("Pull", 1.2);
}

/// An arc length measures loads, which a muscle has none of.
#[test]
fn muscle_in_an_arc_length_step_is_refused() {
    let settings = NonlinearStatic { arc_length: Some(ArcLength::default()), ..NonlinearStatic::default() };
    let mut g = cube_of_muscle(0.45, 1.0, settings);
    g.load("push", Load::Force { target: Target::Set("x1".into()), vector: [-0.1, 0.0, 0.0], distribution: Distribution::Total });
    let e = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap_err();
    assert!(e.to_string().contains("active muscle"), "{e}");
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

/// The pressure inside an incompressible wall from `inner` to `outer`, held at its length, that opens its bore to `bore`:
/// ∫ λ Ŵ′(λ) dr/r with λ = r/R and r² = bore² + R² − inner², `slope` being λ Ŵ′(λ), by Simpson's rule.
fn wall_pressure(slope: impl Fn(f64) -> f64, inner: f64, outer: f64, bore: f64) -> f64 {
    let n = 400;
    let h = (outer - inner) / f64::from(n);
    let part = |i: i32| {
        let big = inner + h * f64::from(i);
        let r = (bore * bore + big * big - inner * inner).sqrt();
        // dr/r = R dR/r².
        slope(r / big) * big / (r * r)
    };
    let weight = |i: i32| if i == 0 || i == n { 1.0 } else { f64::from(2 + 2 * (i % 2)) };
    (0..=n).map(|i| weight(i) * part(i)).sum::<f64>() * h / 3.0
}

/// The same wall of Fung tissue, its axes hoop, axial and radial: λ Ŵ′ = μ (λ² − λ⁻²) + c exp(Q) (A₁ λ² − A₃ λ⁻²)
/// with A = B : E and E = ½ (λ² − 1, 0, λ⁻² − 1).
#[test]
fn a_fung_artery_under_pressure() {
    let (pressure, inner, outer) = (4.0, 1.0_f64, 1.4_f64);
    let slope = |l: f64| {
        let e = [0.5 * (l * l - 1.0), 0.0, 0.5 * (l.powi(-2) - 1.0)];
        let a = fung_slope(e);
        SHEAR * (l * l - l.powi(-2)) + FUNG * exponent(e).exp() * (a[0] * l * l - a[2] * l.powi(-2))
    };
    let bore = bisect(1.0, 2.0, |r| wall_pressure(slope, inner, outer, r) > pressure);
    assert!((1.35..1.42).contains(&bore), "{bore}");
    let m = tube(SectionKind::Axisymmetric { twist: false }, fung(0.49995, [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]), 8, pressure);
    let r = solve_nonlinear(&m, None, &Limits::default()).unwrap();
    let outside = (bore * bore + outer * outer - inner * inner).sqrt();
    for (at, want) in [(inner, bore - inner), (outer, outside - outer)] {
        let got = moved(&m, &r, at);
        assert!((got / want - 1.0).abs() < 2e-3, "the wall at {at} moves {got}, not {want}");
    }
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
    let slope = |l: f64| {
        let e = c * c * (l * l - 1.0);
        SHEAR * (l * l - l.powi(-2)) + 4.0 * K1 * e * (K2 * e * e).exp() * c * c * l * l
    };
    let bore = bisect(1.0, 2.0, |r| wall_pressure(slope, inner, outer, r) > pressure);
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
    for (section, axis_1, says) in [(strain, [0.0, 1.0, 1.0], "axes"), (SectionKind::PlaneStress { thickness: 1.0 }, [0.0, 0.0, 1.0], "")] {
        let e = solve_nonlinear(&tube(section, fung(0.45, axis_1, [1.0, 0.0, 0.0]), 2, 0.1), None, &Limits::default()).unwrap_err();
        assert!(e.to_string().contains(says) && !matches!(e, Error::Internal(_)), "{section:?}: {e}");
    }
    // In the plane, or along its normal, one family is enough.
    for fibre in [[1.0, 0.0, 0.0], [0.0, 0.0, 1.0]] {
        solve_nonlinear(&tube(strain, tissue(0.45, 0.0, fibre, None), 2, 0.1), None, &Limits::default()).unwrap();
    }
}
