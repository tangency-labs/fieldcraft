//! Implicit J2 plasticity in nonlinear static steps against closed forms: uniaxial tension at
//! finite strain (Kirchhoff stress against the logarithmic strain) and at small strain in every
//! element kind, the Bauschinger effect of linear kinematic hardening on a load path that comes
//! back, Drucker–Prager's uniaxial curve and plane strain collapse, Mohr–Coulomb's uniaxial strengths and a thick cylinder's limit pressure, a crushed foam, a rolled sheet pulled along each of its axes, Chaboche's cycles and ratcheting, Newton's quadratic rate with the consistent tangent, and what plastic steps refuse or
//! stop at. Run with `--nocapture` to see the residuals.

mod common;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Limits, StaticResult, solve_nonlinear};

const E: f64 = 200_000.0;
const NU: f64 = 0.3;
const Y0: f64 = 250.0;
const H: f64 = 2000.0;

fn bilinear(hardening: Hardening) -> Plastic {
    Plastic::Bilinear { yield_stress: Y0, hardening_modulus: H, hardening }
}

fn plastic(g: &mut Grid, p: Plastic) {
    let m = Material { elastic: Some(iso(E, NU)), plastic: Some(p), ..Material::default() };
    g.model.replace_material("Mat", m).unwrap();
}

/// A unit cube on three symmetry planes, its x = 1 face pulled by `stretch` (uniaxial stress).
fn cube(kind: ElementKind, formulation: Formulation, step: NonlinearStatic, p: Plastic, stretch: f64) -> Grid {
    let mut g = grid([2, 2, 2], kind, |x| x);
    g.define(iso(E, NU), None, formulation, Procedure::NonlinearStatic(step));
    plastic(&mut g, p);
    g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
    g.node_set("x1", |x| near(x[0], 1.0));
    g.bc("pull", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(stretch), None, None, None, None, None] });
    g
}

/// The step's result. Every element is plastic here, so each has points and a plastic strain at every
/// one of them: a loop over them is never over nothing.
fn solve(g: &Grid) -> StaticResult {
    let r = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap();
    assert!(!r.elements.is_empty());
    for e in &r.elements {
        assert!(!e.points.is_empty() && e.points.len() == e.plastic_strain.len(), "{}: {} and {}", e.label, e.points.len(), e.plastic_strain.len());
    }
    r
}

/// The uniaxial stress of linear hardening at strain ε past yield: σ_y + E_t (ε − σ_y/E).
fn uniaxial(strain: f64) -> f64 {
    let et = E * H / (E + H);
    Y0 + et * (strain - Y0 / E)
}

fn hybrid() -> Formulation {
    Formulation { hybrid: true, ..Formulation::default() }
}

/// Every element kind (and hybrid hex8, hex20, tet10) stretched to a logarithmic strain of 0.2:
/// the Kirchhoff stress τ = J σ follows the small-strain curve in the logarithmic strain
/// exactly (Simo's exponential map integrates a proportional path exactly), and the
/// equivalent plastic strain is (τ − σ_y)/H.
#[test]
fn finite_strain_uniaxial_tension_follows_the_logarithmic_closed_form() {
    let strain: f64 = 0.2;
    let tau = uniaxial(strain);
    let mut cases: Vec<(ElementKind, Formulation, &str)> = variants();
    cases.extend([
        (ElementKind::Hex8, hybrid(), "hex8 hybrid"),
        (ElementKind::Hex20, hybrid(), "hex20 hybrid"),
        (ElementKind::Tet10, hybrid(), "tet10 hybrid"),
    ]);
    for hardening in [Hardening::Isotropic, Hardening::Kinematic] {
        for &(kind, formulation, name) in &cases {
            let g = cube(kind, formulation, NonlinearStatic::default(), bilinear(hardening), strain.exp() - 1.0);
            let r = solve(&g);
            for e in &r.elements {
                for (p, ep) in e.points.iter().zip(&e.plastic_strain) {
                    // J from the logarithmic strains, σ the Cauchy stress.
                    let j = (p.strain[0] + p.strain[1] + p.strain[2]).exp();
                    assert!((p.stress[0] * j - tau).abs() < 1e-7 * tau, "{name}: τ = {} vs {tau}", p.stress[0] * j);
                    assert!(p.stress[1].abs() < 1e-7 * tau && p.stress[3].abs() < 1e-7 * tau, "{name}: {:?}", p.stress);
                    assert!((ep - (tau - Y0) / H).abs() < 1e-9, "{name}: ε_p = {ep}");
                    assert!((p.strain[0] - strain).abs() < 1e-12, "{name}: {:?}", p.strain);
                }
                assert_eq!(e.plastic_strain.len(), e.points.len(), "{name}");
            }
            let h = r.nonlinear.as_ref().unwrap();
            eprintln!("{name}: {} increments, {} iterations", h.increments.len(), h.iterations);
        }
    }
}

/// Without nonlinear geometry: σ = σ_y + E_t (ε − σ_y/E) in the small strain, isotropic and
/// kinematic hardening alike under monotonic loading, hybrid elements too.
#[test]
fn small_strain_uniaxial_tension_follows_the_closed_form() {
    let strain = 0.01;
    let sigma = uniaxial(strain);
    let small = NonlinearStatic { nonlinear_geometry: false, ..NonlinearStatic::default() };
    for hardening in [Hardening::Isotropic, Hardening::Kinematic] {
        for (kind, formulation, name) in [
            (ElementKind::Hex8, full(), "hex8"),
            (ElementKind::Tet10, full(), "tet10"),
            (ElementKind::Hex20, reduced(), "hex20 reduced"),
            (ElementKind::Hex20, hybrid(), "hex20 hybrid"),
            (ElementKind::Hex8, incompatible(), "hex8 incompatible"),
        ] {
            let r = solve(&cube(kind, formulation, small.clone(), bilinear(hardening), strain));
            for e in &r.elements {
                for (p, ep) in e.points.iter().zip(&e.plastic_strain) {
                    assert!((p.stress[0] - sigma).abs() < 1e-8 * sigma && p.stress[1].abs() < 1e-8 * sigma, "{name} {hardening:?}: {:?}", p.stress);
                    assert!((ep - (sigma - Y0) / H).abs() < 1e-10, "{name}: {ep}");
                }
            }
        }
    }
}

/// The Bauschinger effect: pulled to ε_a and brought back to zero strain on a load path,
/// linear kinematic hardening yields again in reverse at σ_a − 2σ_y and ends at the residual
/// stress σ_a − 2σ_y − E_t (ε_a − 2σ_y/E); isotropic hardening yields again only at −σ_a and
/// ends at −σ_a − E_t (ε_a − 2σ_a/E).
#[test]
fn kinematic_hardening_shows_the_bauschinger_effect_on_unloading() {
    let strain = 0.01;
    let sa = uniaxial(strain);
    let et = E * H / (E + H);
    let path = NonlinearStatic {
        nonlinear_geometry: false,
        initial_increment: 0.05,
        max_increment: 0.05,
        load_path: Some(vec![[0.0, 0.0], [0.5, 1.0], [1.0, 0.0]]),
        ..NonlinearStatic::default()
    };
    for (hardening, want) in
        [(Hardening::Kinematic, sa - 2.0 * Y0 - et * (strain - 2.0 * Y0 / E)), (Hardening::Isotropic, -sa - et * (strain - 2.0 * sa / E))]
    {
        let r = solve(&cube(ElementKind::Hex8, full(), path.clone(), bilinear(hardening), strain));
        let s = r.elements[0].points[0].stress[0];
        assert!((s - want).abs() < 1e-8 * sa, "{hardening:?}: residual stress {s} vs {want}");
        assert!(r.displacement.iter().all(|u| u[0].abs() < 1e-12), "back at zero strain");
        let h = r.nonlinear.unwrap();
        assert!(h.increments.iter().any(|i| i.converged && i.load_factor == 1.0), "the path's turn is an increment's end");
        assert_eq!(h.frames.last().map(|f| f.load_factor), Some(0.0));
        eprintln!("{hardening:?}: residual stress {s:.6} (closed form {want:.6})");
    }
}

/// A finite-strain cycle in uniaxial stress: the return acts on logarithmic strain
/// and Kirchhoff stress, while the reported stress is Cauchy stress.
#[test]
fn finite_kinematic_cycle_matches_the_logarithmic_bauschinger_curve() {
    let strain: f64 = 0.2;
    let path = NonlinearStatic {
        initial_increment: 0.05,
        max_increment: 0.05,
        load_path: Some(vec![[0.0, 0.0], [0.5, 1.0], [1.0, 0.0]]),
        ..NonlinearStatic::default()
    };
    let et = E * H / (E + H);
    let tau = uniaxial(strain) - 2.0 * Y0 - et * (strain - 2.0 * Y0 / E);
    let bulk = E / (3.0 * (1.0 - 2.0 * NU));
    let cauchy = tau / (tau / (3.0 * bulk)).exp();
    let ep = (E * strain - Y0) / (E + H) + (E * strain - 2.0 * Y0) / (E + H);
    for formulation in [full(), hybrid()] {
        let r = solve(&cube(ElementKind::Hex8, formulation, path.clone(), bilinear(Hardening::Kinematic), strain.exp() - 1.0));
        for e in &r.elements {
            for (p, plastic) in e.points.iter().zip(&e.plastic_strain) {
                assert!((p.stress[0] - cauchy).abs() < 1e-6 * cauchy.abs(), "{} vs {cauchy}", p.stress[0]);
                assert!((plastic - ep).abs() < 1e-6 * ep, "{plastic} vs {ep}");
                assert!(p.stress[1].abs() < 1e-6 * cauchy.abs());
            }
        }
        assert!(r.displacement.iter().all(|u| u[0].abs() < 1e-12));
    }
}

#[test]
fn finite_kinematic_simple_shear_has_one_smooth_peak() {
    let mut g = grid([1, 1, 1], ElementKind::Hex8, |x| x);
    let step = NonlinearStatic { initial_increment: 0.01, max_increment: 0.01, ..NonlinearStatic::default() };
    g.define(iso(E, NU), None, full(), Procedure::NonlinearStatic(step));
    plastic(&mut g, bilinear(Hardening::Kinematic));
    g.node_set("y0", |x| near(x[1], 0.0));
    g.node_set("y1", |x| near(x[1], 1.0));
    for (name, x) in [("y0", 0.0), ("y1", 5.0)] {
        g.bc(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values: [Some(x), Some(0.0), None, None, None, None] });
    }
    // τ_zz = 0 on this planar path; leave the upper z face free to move normally.
    g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
    let r = solve(&g);
    let h = r.nonlinear.as_ref().unwrap();
    assert!(h.increments.iter().filter(|i| i.converged).count() >= 100);
    // J = 1 and P_xy = τ_xy: the y face's resultant is the Kirchhoff shear stress.
    let curve: Vec<f64> = h
        .frames
        .iter()
        .map(|frame| r.nodes.iter().enumerate().filter(|(_, label)| near(g.param[label][1], 1.0)).map(|(i, _)| frame.reaction_at(i)[0]).sum())
        .collect();
    let peak = curve.iter().enumerate().max_by(|(_, a), (_, b)| a.total_cmp(b)).unwrap().0;
    assert!((2.6..2.9).contains(&(5.0 * h.frames[peak].load_factor)));
    assert!(curve[..=peak].windows(2).all(|w| w[1] >= w[0]));
    assert!(curve[peak..].windows(2).all(|w| w[1] <= w[0]));
    assert!((curve.last().unwrap() - 870.981_040_199_553).abs() < 1e-3);
    for (label, u) in r.nodes.iter().zip(&r.displacement) {
        assert!((u[0] - 5.0 * g.param[label][1]).abs() < 1e-10);
        assert!(u[1].abs() < 1e-10 && u[2].abs() < 1e-10);
    }
}

/// Newton with the consistent tangent converges quadratically in a plastic structure: a notched
/// bar pulled past general yield, and a cantilever bent into plastic flow at finite strain.
#[test]
fn plastic_newton_converges_quadratically() {
    for hardening in [Hardening::Isotropic, Hardening::Kinematic] {
        for nonlinear_geometry in [false, true] {
            let mut step = NonlinearStatic { initial_increment: 0.5, nonlinear_geometry, ..NonlinearStatic::default() };
            step.tolerances.force = 1e-8;
            step.tolerances.displacement = 1e-8;
            step.tolerances.energy = 1e-16;
            let mut g = grid([8, 1, 2], ElementKind::Hex20, |q| [10.0 * q[0], q[1], q[2]]);
            g.define(iso(E, NU), None, full(), Procedure::NonlinearStatic(step));
            plastic(&mut g, bilinear(hardening));
            g.fixed("root", |q| near(q[0], 0.0));
            g.node_set("tip", |q| near(q[0], 1.0));
            // A tip deflection of ten times the first yield's.
            let first_yield = 2.0 * Y0 * 100.0 / (3.0 * E * 2.0);
            g.bc(
                "push",
                BoundaryCondition::Displacement {
                    target: Target::Set("tip".into()),
                    values: [None, None, Some(-10.0 * first_yield), None, None, None],
                },
            );
            let r = solve(&g);
            assert!(r.elements.iter().flat_map(|e| &e.plastic_strain).any(|p| *p > 0.0), "plastic");
            let h = r.nonlinear.unwrap();
            let mut best = 0.0f64;
            for inc in h.increments.iter().filter(|i| i.converged) {
                let res: Vec<f64> = inc.iterations.iter().map(|i| i.force).collect();
                let orders: Vec<f64> =
                    res.windows(3).filter(|w| w[0] < 1e-2 && w[2] > 1e-11).map(|w| (w[2] / w[1]).ln() / (w[1] / w[0]).ln()).collect();
                eprintln!("geometry {nonlinear_geometry}: increment {} (λ = {}): residuals {res:?}, orders {orders:?}", inc.number, inc.load_factor);
                best = orders.iter().fold(best, |m, o| m.max(*o));
            }
            assert!(best > 1.8, "nonlinear geometry {nonlinear_geometry}: no quadratic convergence (best order {best})");
        }
    }
}

const COHESION: f64 = 10.0;

fn drucker_prager(friction_angle: f64, dilation_angle: Option<f64>, hardening_modulus: f64, cone: Cone) -> Plastic {
    Plastic::DruckerPrager { cohesion: COHESION, friction_angle, dilation_angle, hardening_modulus, cone }
}

/// A Drucker–Prager bar pressed and pulled: with q = σ and p = ∓σ/3, σ (1 ∓ a/3) = b (c + H ε_p),
/// and of the plastic strain the axial share is 1 ∓ ā/3 and each side's ½ ± ā/3 (the upper sign in
/// compression). The compressive yield is Mohr–Coulomb's 2c cos φ/(1 − sin φ).
#[test]
fn drucker_prager_follows_its_uniaxial_closed_form() {
    let (young, nu, h, phi) = (20_000.0, 0.2, 200.0, 30.0_f64);
    let small = NonlinearStatic { nonlinear_geometry: false, ..NonlinearStatic::default() };
    for (dilation, kind, formulation) in
        [(None, ElementKind::Hex8, full()), (Some(0.0), ElementKind::Hex20, reduced()), (Some(10.0), ElementKind::Tet10, full())]
    {
        for sign in [-1.0, 1.0] {
            let strain = 0.01;
            let plastic = drucker_prager(phi, dilation, h, Cone::Compression);
            let mut g = cube(kind, formulation, small.clone(), plastic.clone(), sign * strain);
            g.model.replace_material("Mat", Material { elastic: Some(iso(young, nu)), plastic: Some(plastic), ..Material::default() }).unwrap();
            let (a, b) = Cone::Compression.constants(phi);
            let (swell, _) = Cone::Compression.constants(dilation.unwrap_or(phi));
            // σ = (b c + b H ε_p)/k and strain = σ/E + ε_p share.
            let (k, share) = (1.0 + sign * a / 3.0, 1.0 + sign * swell / 3.0);
            let ep = (strain * young * k - b * COHESION) / (b * h + young * share * k);
            let sigma = (b * COHESION + b * h * ep) / k;
            let sideways = sign * (-nu * sigma / young) + ep * (swell / 3.0 - sign * 0.5);
            let r = solve(&g);
            // The zip below stops at the shorter list: the sizes are checked first, so missing output fails.
            assert!(!r.elements.is_empty());
            for e in &r.elements {
                assert!(!e.points.is_empty() && e.points.len() == e.plastic_strain.len(), "{kind:?}: {} points", e.points.len());
                for (p, got) in e.points.iter().zip(&e.plastic_strain) {
                    assert!((p.stress[0] / (sign * sigma) - 1.0).abs() < 1e-5, "{kind:?} {dilation:?}: {} vs {sigma}", p.stress[0]);
                    assert!((got / ep - 1.0).abs() < 1e-5, "{got} vs {ep}");
                    assert!((p.strain[1] - sideways).abs() < 1e-5 * strain, "{} vs {sideways}", p.strain[1]);
                }
            }
            if sign < 0.0 {
                let mohr = 2.0 * COHESION * phi.to_radians().cos() / (1.0 - phi.to_radians().sin());
                assert!((b * COHESION / k / mohr - 1.0).abs() < 1e-12);
            }
        }
    }
}

/// A perfectly plastic block pressed between frictionless plates in plane strain. Its collapse has
/// no elastic strain rate, so with associated flow the plane strain cone gives Mohr–Coulomb's
/// 2c cos φ/(1 − sin φ) (E. A. de Souza Neto, D. Perić, D. R. J. Owen, *Computational Methods for
/// Plasticity*, Wiley 2008, §6.4.4). Flow without dilation keeps the plane's stress midway between
/// the other two, q = √3/2 σ and p = −σ/2, and it gives way at σ = b c/(√3/2 − a/2).
#[test]
fn drucker_prager_collapses_in_plane_strain_at_mohr_coulombs_load() {
    let phi = 30.0_f64;
    let (a, b) = Cone::PlaneStrain.constants(phi);
    let mohr = 2.0 * COHESION * phi.to_radians().cos() / (1.0 - phi.to_radians().sin());
    let isochoric = b * COHESION / (0.75_f64.sqrt() - 0.5 * a);
    for (dilation, want) in [(None, mohr), (Some(0.0), isochoric)] {
        let mut step = NonlinearStatic { nonlinear_geometry: false, initial_increment: 0.05, max_increment: 0.05, ..NonlinearStatic::default() };
        step.tolerances.force = 1e-8;
        step.tolerances.displacement = 1e-8;
        let mut g = grid([1, 1, 1], ElementKind::Hex8, |x| x);
        g.define(iso(20_000.0, 0.2), None, full(), Procedure::NonlinearStatic(step));
        let plastic = drucker_prager(phi, dilation, 0.0, Cone::PlaneStrain);
        g.model.replace_material("Mat", Material { elastic: Some(iso(20_000.0, 0.2)), plastic: Some(plastic), ..Material::default() }).unwrap();
        g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
        g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
        g.symmetry("planes", Symmetry::Z, |_| true);
        g.node_set("y1", |x| near(x[1], 1.0));
        g.bc("press", BoundaryCondition::Displacement { target: Target::Set("y1".into()), values: [None, Some(-0.03), None, None, None, None] });
        for p in &solve(&g).elements[0].points {
            assert!((p.stress[1] / -want - 1.0).abs() < 1e-4, "{dilation:?}: {} vs {want}", p.stress[1]);
        }
    }
}

fn mohr_coulomb(friction_angle: f64, dilation_angle: Option<f64>) -> Material {
    let plastic = Plastic::MohrCoulomb { cohesion: COHESION, friction_angle, dilation_angle };
    Material { elastic: Some(iso(20_000.0, 0.2)), plastic: Some(plastic), ..Material::default() }
}

/// Steps close enough to equilibrium for a strength that does not harden.
fn close(nonlinear_geometry: bool) -> NonlinearStatic {
    let mut step = NonlinearStatic { nonlinear_geometry, initial_increment: 0.05, max_increment: 0.05, ..NonlinearStatic::default() };
    step.tolerances.force = 1e-8;
    step.tolerances.displacement = 1e-8;
    step
}

/// A porous metal bar (Gurson, q₁ = 1.5, q₂ = 1, q₃ = 2.25) of the matrix curve 250 + 700 ε̄ and first porosity `f0` pulled to the
/// axial strain `target`, by the rate equations of uniaxial stress and Runge and Kutta's fourth-order steps in the plastic
/// shear strain: q = 3p = τ on the surface, dεᵥ = (∂Φ/∂p)/(∂Φ/∂q) dε_q and (1 − f) σ_M dε̄ = q dε_q + p dεᵥ. Returns the
/// stress (Kirchhoff's at finite strain, by which the surface grows with e^(εᵥ)), ε̄ and the sideways strain.
fn porous_bar(f0: f64, target: f64, finite: bool) -> [f64; 3] {
    let (q1, q3) = (1.5, 2.25);
    let matrix = |e: f64| 250.0 + 700.0 * e;
    let state = |v: f64, e: f64| {
        let f = 1.0 - (1.0 - f0) * (-v).exp();
        let volume = if finite { v.exp() } else { 1.0 };
        let size = volume * matrix(e);
        let (mut low, mut high) = (0.0, size);
        for _ in 0..60 {
            let t = 0.5 * (low + high) / size;
            if t * t + 2.0 * q1 * f * (0.5 * t).cosh() - 1.0 - q3 * f * f < 0.0 { low = t * size } else { high = t * size }
        }
        (low, f, volume, size)
    };
    let rate = |v: f64, e: f64| {
        let (t, f, volume, size) = state(v, e);
        let swelling = 3.0 * q1 * f * (0.5 * t / size).sinh() / (2.0 * t / size);
        (swelling, t * (1.0 + swelling / 3.0) / (volume * (1.0 - f) * matrix(e)))
    };
    let (mut shear, mut v, mut e, h) = (0.0, 0.0, 0.0, target / 1000.0);
    let mut last = [0.0; 4];
    loop {
        let t = state(v, e).0;
        let now = [shear + v / 3.0 + t / E, t, e, -0.5 * shear + v / 3.0 - NU * t / E];
        if now[0] >= target {
            let share = (target - last[0]) / (now[0] - last[0]);
            return [1, 2, 3].map(|k| last[k] + share * (now[k] - last[k]));
        }
        last = now;
        let a = rate(v, e);
        let b = rate(v + 0.5 * h * a.0, e + 0.5 * h * a.1);
        let c = rate(v + 0.5 * h * b.0, e + 0.5 * h * b.1);
        let d = rate(v + h * c.0, e + h * c.1);
        v += h / 6.0 * (a.0 + 2.0 * b.0 + 2.0 * c.0 + d.0);
        e += h / 6.0 * (a.1 + 2.0 * b.1 + 2.0 * c.1 + d.1);
        shear += h;
    }
}

/// A porous metal bar pulled at small and at finite strain follows the rate equations: its stress, the plastic strain of the
/// metal between the pores, and how much it narrows. The error is that of 40 increments.
#[test]
fn a_porous_bar_follows_its_rate_equations() {
    for (kind, formulation, finite, f0, strain) in [
        (ElementKind::Hex8, full(), true, 0.05, 0.2),
        (ElementKind::Tet10, full(), true, 0.1, 0.1),
        (ElementKind::Hex20, reduced(), false, 0.05, 0.1),
    ] {
        let points = [(0.0, 250.0), (1.0, 950.0)].map(|(strain, stress)| HardeningPoint { strain, stress });
        let plastic = Plastic::Gurson { points: points.to_vec(), initial_porosity: f0, q1: 1.5, q2: 1.0, q3: None };
        // The path is even in the logarithmic strain nearly enough: the pull itself is.
        let step = NonlinearStatic { initial_increment: 0.025, max_increment: 0.025, ..close(finite) };
        let moved = |e: f64| if finite { e.exp_m1() } else { e };
        let r = solve(&cube(kind, formulation, step, plastic, moved(strain)));
        let [stress, matrix, sideways] = porous_bar(f0, strain, finite);
        let volume = if finite { (strain + 2.0 * sideways).exp() } else { 1.0 };
        for e in &r.elements {
            for (p, got) in e.points.iter().zip(&e.plastic_strain) {
                assert!((p.stress[0] * volume / stress - 1.0).abs() < 1e-3, "{kind:?}: {} vs {stress}", p.stress[0] * volume);
                assert!(p.stress[1..].iter().all(|s| s.abs() < 1e-5 * stress), "{kind:?}: {:?}", p.stress);
                assert!((got / matrix - 1.0).abs() < 2e-3, "{kind:?}: {got} vs {matrix}");
                assert!((p.strain[1] / sideways - 1.0).abs() < 2e-3, "{kind:?}: {} vs {sideways}", p.strain[1]);
            }
        }
    }
}

const CLAY_YOUNG: f64 = 20.0;
const CLAY_NU: f64 = 0.3;
/// M, p_c0, p_t and (1 + e₀)/(λ − κ) of [`clay`].
const CLAY: [f64; 4] = [1.2, 0.1, 0.005, 2.0 / 0.15];

fn clay() -> Material {
    let [critical_slope, preconsolidation, tensile_strength, _] = CLAY;
    let plastic =
        Plastic::CamClay { critical_slope, preconsolidation, tensile_strength, compression_index: 0.2, swelling_index: 0.05, void_ratio: 1.0 };
    Material { elastic: Some(iso(CLAY_YOUNG, CLAY_NU)), plastic: Some(plastic), ..Material::default() }
}

/// A unit cube of clay on three symmetry planes.
fn clay_cube(kind: ElementKind, formulation: Formulation, step: NonlinearStatic) -> Grid {
    let mut g = grid([2, 2, 2], kind, |x| x);
    g.define(iso(CLAY_YOUNG, CLAY_NU), None, formulation, Procedure::NonlinearStatic(step));
    g.model.replace_material("Mat", clay()).unwrap();
    for (name, plane, k) in [("x0", Symmetry::X, 0), ("y0", Symmetry::Y, 1), ("z0", Symmetry::Z, 2)] {
        g.symmetry(name, plane, |x| near(x[k], 0.0));
    }
    g
}

/// Clay pressed evenly packs along its compression line: at a plastic loss of volume v its pressure is p_c0 e^(θv) and its whole
/// loss v + p/K, logarithmic at finite strain, where p is Kirchhoff's. Hybrid elements are refused.
#[test]
fn a_clay_packs_along_its_compression_line() {
    let [_, first, _, theta] = CLAY;
    let bulk = CLAY_YOUNG / (3.0 * (1.0 - 2.0 * CLAY_NU));
    let packed = 0.1;
    let pressure = first * (theta * packed).exp();
    let loss = packed + pressure / bulk;
    let pressed = |kind: ElementKind, formulation: Formulation, finite: bool| {
        let mut g = clay_cube(kind, formulation, close(finite));
        let moved = if finite { (-loss / 3.0).exp_m1() } else { -loss / 3.0 };
        for (name, k) in [("x1", 0), ("y1", 1), ("z1", 2)] {
            g.node_set(name, |x| near(x[k], 1.0));
            let mut values = [None; 6];
            values[k] = Some(moved);
            g.bc(name, BoundaryCondition::Displacement { target: Target::Set(name.into()), values });
        }
        g
    };
    for (kind, formulation, finite) in [(ElementKind::Hex8, full(), true), (ElementKind::Tet10, full(), true), (ElementKind::Hex20, reduced(), false)]
    {
        let r = solve(&pressed(kind, formulation, finite));
        let want = if finite { pressure * loss.exp() } else { pressure };
        for e in &r.elements {
            for (p, sheared) in e.points.iter().zip(&e.plastic_strain) {
                assert!(p.stress[..3].iter().all(|s| (s / -want - 1.0).abs() < 1e-6), "{kind:?}: {:?} vs {want}", p.stress);
                assert!(p.stress[3..].iter().all(|s| s.abs() < 1e-6 * want) && *sheared < 1e-6, "{kind:?}: {:?}, {sheared}", p.stress);
            }
        }
    }
    let err = solve_nonlinear(&pressed(ElementKind::Hex8, hybrid(), true).model, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("hybrid") && err.contains("Cam-clay"), "{err}");
}

/// Clay under a mean pressure p and a shear stress q = ηp that rise together. The surface gives p_c = p + q²/(M²(p + p_t)) and so
/// the loss of volume ln(p_c/p_c0)/θ, whatever the increments; the flow gives dε_q = (2q/M²)/(2p − p_c + p_t) dε_c, integrated
/// here by Simpson's rule from the first yield. That strain's error is first order in the increment, so two solutions
/// extrapolate it away.
#[test]
fn a_clay_pressed_and_sheared_follows_its_flow() {
    let [slope, first, tensile, theta] = CLAY;
    let square = slope * slope;
    let (shear, bulk) = (CLAY_YOUNG / (2.0 * (1.0 + CLAY_NU)), CLAY_YOUNG / (3.0 * (1.0 - 2.0 * CLAY_NU)));
    let last = 0.3;
    for (kind, formulation, ratio) in [(ElementKind::Hex8, full(), 0.2), (ElementKind::Hex20, reduced(), 0.4)] {
        let size = |p: f64| p + (ratio * p).powi(2) / (square * (p + tensile));
        let (mut low, mut high) = (0.0, last);
        for _ in 0..100 {
            let mid = 0.5 * (low + high);
            if size(mid) < first { low = mid } else { high = mid }
        }
        let rate = |p: f64| {
            let grows = 1.0 + ratio * ratio / square * p * (p + 2.0 * tensile) / (p + tensile).powi(2);
            grows / (size(p) * theta) * (2.0 * ratio * p / square) / (2.0 * p - size(p) + tensile)
        };
        let h = (last - low) / 1000.0;
        let inner: f64 = (1..1000).map(|i| (if i % 2 == 1 { 4.0 } else { 2.0 }) * rate(low + f64::from(i) * h)).sum();
        let sheared = h / 3.0 * (rate(low) + inner + rate(last));
        let volume = (size(last) / first).ln() / theta + last / bulk;
        let turned = sheared + ratio * last / (3.0 * shear);
        let solved = |increments: f64| {
            // Equal increments, for the extrapolation: at these ratios none takes the more than eight iterations that shrink the next.
            let step = NonlinearStatic { initial_increment: 1.0 / increments, max_increment: 1.0 / increments, ..close(false) };
            let mut g = clay_cube(kind, formulation, step);
            for (name, k, share) in [("x1", 0, 1.0 + 2.0 * ratio / 3.0), ("y1", 1, 1.0 - ratio / 3.0), ("z1", 2, 1.0 - ratio / 3.0)] {
                g.face_set(name, |x| near(x[k], 1.0));
                g.load(name, Load::Pressure { set: name.into(), magnitude: share * last });
            }
            let r = solve(&g);
            assert_eq!(r.nonlinear.as_ref().unwrap().increments.len(), increments as usize, "{kind:?}: the increments changed size");
            let p = &r.elements[0].points[0];
            for e in &r.elements {
                assert!(e.points.iter().all(|o| (0..6).all(|k| (o.strain[k] - p.strain[k]).abs() < 1e-5)), "{kind:?}: {:?}", e.points);
            }
            [p.strain[0], p.strain[1], r.elements[0].plastic_strain[0]]
        };
        let (coarse, fine) = (solved(40.0), solved(80.0));
        for got in [coarse, fine] {
            assert!(((got[0] + 2.0 * got[1]) / -volume - 1.0).abs() < 1e-5, "{kind:?}: {got:?} vs {volume}");
        }
        let got: [f64; 3] = std::array::from_fn(|k| 2.0 * fine[k] - coarse[k]);
        let want = [-volume / 3.0 - turned, -volume / 3.0 + 0.5 * turned, sheared];
        for k in 0..3 {
            assert!((got[k] - want[k]).abs() < 1e-3 * sheared, "{kind:?}, {k}: {got:?} vs {want:?}");
        }
        assert!((fine[2] / sheared - 1.0).abs() < 5e-3, "{kind:?}: {} vs {sheared}", fine[2]);
    }
}

/// A Mohr–Coulomb block pressed and pulled gives way at 2c cos φ/(1 ∓ sin φ), on an edge of the pyramid. The flow
/// of its two planes is shared by the free sides, each of which takes ½ (1 + sin ψ)/(1 − sin ψ) of the axial
/// plastic strain when pressed, and −½ (1 − sin ψ)/(1 + sin ψ) when pulled. Without friction it is Tresca's 2c.
/// With ψ below φ only on an element with no middle nodes: on others the symmetric part of the tangent lets uneven
/// strains grow from round-off here, where the material resists them by nothing.
#[test]
fn mohr_coulomb_follows_its_uniaxial_closed_form() {
    let (young, nu, strain) = (20_000.0, 0.2, 0.01);
    for (phi, dilation, kind, formulation) in [
        (30.0_f64, None, ElementKind::Hex8, full()),
        (30.0, None, ElementKind::Hex20, reduced()),
        (30.0, Some(10.0), ElementKind::Hex8, full()),
        (30.0, Some(0.0), ElementKind::Hex8, full()),
        (0.0, None, ElementKind::Tet10, full()),
    ] {
        for sign in [-1.0, 1.0] {
            let mut g = grid([1, 1, 1], kind, |x| x);
            g.define(iso(young, nu), None, formulation, Procedure::NonlinearStatic(close(false)));
            g.model.replace_material("Mat", mohr_coulomb(phi, dilation)).unwrap();
            g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
            g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
            g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
            g.node_set("x1", |x| near(x[0], 1.0));
            let pull = [Some(sign * strain), None, None, None, None, None];
            g.bc("pull", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: pull });
            let swell = sign * dilation.unwrap_or(phi).to_radians().sin();
            let strength = 2.0 * COHESION * phi.to_radians().cos() / (1.0 + sign * phi.to_radians().sin());
            let sideways = -sign * (nu * strength / young + 0.5 * (1.0 - swell) / (1.0 + swell) * (strain - strength / young));
            for e in &solve(&g).elements {
                assert!(e.plastic_strain.iter().all(|p| *p > 0.5 * strain));
                for p in &e.points {
                    let what = format!("{kind:?}, φ = {phi}, ψ = {dilation:?}, {sign}");
                    assert!((p.stress[0] / (sign * strength) - 1.0).abs() < 1e-6, "{what}: {} vs {strength}", p.stress[0]);
                    assert!(p.stress[1..].iter().all(|s| s.abs() < 1e-6 * strength), "{what}: {:?}", p.stress);
                    for k in [1, 2] {
                        assert!((p.strain[k] - sideways).abs() < 1e-5 * strain, "{what}: {} vs {sideways}", p.strain[k]);
                    }
                }
            }
        }
    }
}

/// The limit pressure of a thick cylinder held at its ends: all of it yields with the hoop stress the largest and the
/// radial one the smallest, (1 + sin φ) σ_θ − (1 − sin φ) σ_r = 2c cos φ, so that with r dσ_r/dr = σ_θ − σ_r and
/// a free outside p = c cot φ [(b/a)^(2 sin φ/(1 + sin φ)) − 1], and Tresca's 2c ln(b/a) without friction,
/// whatever the dilation.
#[test]
fn a_mohr_coulomb_cylinder_bears_its_limit_pressure() {
    let (a, b, height, n) = (1.0, 2.0, 0.5, 8_u32);
    for (phi, dilation) in [(30.0_f64, None), (30.0, Some(10.0)), (0.0, None)] {
        let mut m = Model::default();
        let label = |i: u32, j: u32| 1 + i + (2 * n + 1) * j;
        for i in 0..=2 * n {
            for j in (0..3).filter(|j| i % 2 == 0 || *j != 1) {
                m.set_node(label(i, j), [a + (b - a) * f64::from(i) / f64::from(2 * n), 0.5 * height * f64::from(j), 0.0]).unwrap();
            }
        }
        for e in 0..n {
            let i = 2 * e;
            let corners = [label(i, 0), label(i + 2, 0), label(i + 2, 2), label(i, 2)];
            let middles = [label(i + 1, 0), label(i + 2, 1), label(i + 1, 2), label(i, 1)];
            m.set_element(e + 1, ElementKind::Quad8, corners.into_iter().chain(middles).collect()).unwrap();
        }
        m.add_set("all", Set { elements: (1..=n).collect(), ..Set::default() }).unwrap();
        m.add_set("every", Set { nodes: m.nodes().keys().copied().collect(), ..Set::default() }).unwrap();
        m.add_set("bore", Set { nodes: (0..3).map(|j| label(0, j)).collect(), ..Set::default() }).unwrap();
        m.add_material("Mat", mohr_coulomb(phi, dilation)).unwrap();
        let kind = SectionKind::Axisymmetric { twist: false };
        let section = Section { set: "all".into(), material: "Mat".into(), kind, formulation: full(), reference_point: None };
        m.add_section("s", section).unwrap();
        m.add_step(Step::new("Step", Procedure::NonlinearStatic(close(false))), None).unwrap();
        let held = BoundaryCondition::Displacement { target: Target::Set("every".into()), values: [None, Some(0.0), None, None, None, None] };
        let pushed = BoundaryCondition::Displacement { target: Target::Set("bore".into()), values: [Some(0.02), None, None, None, None, None] };
        for (name, bc) in [("ends", held), ("push", pushed)] {
            m.add_boundary_condition(name, bc).unwrap();
            m.set_boundary_condition_active("Step", name, true).unwrap();
        }
        let r = solve_nonlinear(&m, Some("Step"), &Limits::default()).unwrap();
        // The reaction is that of the whole circumference.
        let force: f64 = (0..3).map(|j| r.reaction[r.nodes.binary_search(&label(0, j)).unwrap()][0]).sum();
        let pressure = force / (std::f64::consts::TAU * a * height);
        let sine = phi.to_radians().sin();
        let want = if phi > 0.0 {
            COHESION / phi.to_radians().tan() * ((b / a).powf(2.0 * sine / (1.0 + sine)) - 1.0)
        } else {
            2.0 * COHESION * (b / a).ln()
        };
        eprintln!("φ = {phi}, ψ = {dilation:?}: p = {pressure:.6} (closed form {want:.6}), {} iterations", r.nonlinear.as_ref().unwrap().iterations);
        assert!((pressure / want - 1.0).abs() < 1e-4, "φ = {phi}, ψ = {dilation:?}: {pressure} vs {want}");
    }
}

/// A foam pressed and pulled follows its curve, the force over the current area against the logarithmic plastic strain, and
/// its sides move by νₚ of it, at small and at finite strain. At finite strain the elastic part is Hencky's, of the
/// Kirchhoff stress τ = Eεₑ = Y(ε̂) e^(−(1 − 2νₚ)ε̂).
#[test]
fn a_crushable_foam_follows_its_curve() {
    let (young, nu) = (1000.0, 0.1);
    let curve = [(0.0, 5.0), (0.3, 6.0), (0.6, 9.0), (0.8, 40.0)].map(|(strain, stress)| HardeningPoint { strain, stress });
    let at = |e: f64| {
        let w = curve.windows(2).find(|w| e < w[1].strain).unwrap();
        w[0].stress + (w[1].stress - w[0].stress) * (e - w[0].strain) / (w[1].strain - w[0].strain)
    };
    for (plastic_poisson, kind, formulation, finite, strain) in [
        (0.0, ElementKind::Hex8, full(), false, -0.5),
        (0.3, ElementKind::Tet10, full(), false, 0.4),
        (0.0, ElementKind::Hex20, reduced(), true, -0.7),
        (0.25, ElementKind::Hex8, full(), true, -0.65),
        (0.0, ElementKind::Hex8, full(), true, 0.2),
    ] {
        let mut g = grid([1, 1, 1], kind, |x| x);
        g.define(iso(young, nu), None, formulation, Procedure::NonlinearStatic(close(finite)));
        let plastic = Plastic::CrushableFoam { points: curve.to_vec(), plastic_poisson };
        g.model.replace_material("Mat", Material { elastic: Some(iso(young, nu)), plastic: Some(plastic), ..Material::default() }).unwrap();
        g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
        g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
        g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
        g.node_set("x1", |x| near(x[0], 1.0));
        let moved = |e: f64| if finite { e.exp_m1() } else { e };
        let push = [Some(moved(strain)), None, None, None, None, None];
        g.bc("push", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: push });
        // The plastic strain that leaves its stress the elastic one: by halves.
        let loss = if finite { 1.0 - 2.0 * plastic_poisson } else { 0.0 };
        let stress = |e: f64| at(e) * (-loss * e).exp();
        let (mut low, mut high) = (0.0, strain.abs());
        for _ in 0..100 {
            let e = 0.5 * (low + high);
            if stress(e) / young + e < strain.abs() { low = e } else { high = e }
        }
        let sideways = -strain.signum() * (nu * stress(low) / young + plastic_poisson * low);
        let volume = if finite { (strain + 2.0 * sideways).exp() } else { 1.0 };
        let want = strain.signum() * stress(low) / volume;
        // The volume that a pressed foam loses is the curve's own, but for the elastic part.
        if strain < 0.0 {
            assert!((want.abs() / at(low) - 1.0).abs() < 0.03, "{want} vs {}", at(low));
        }
        let r = solve(&g);
        let what = format!("{kind:?}, νₚ = {plastic_poisson}, {strain}, finite {finite}");
        assert!(!r.elements.is_empty(), "{what}");
        for e in &r.elements {
            assert!(!e.points.is_empty() && e.points.len() == e.plastic_strain.len(), "{what}: {} points", e.points.len());
            for (p, got) in e.points.iter().zip(&e.plastic_strain) {
                assert!((got / low - 1.0).abs() < 1e-6, "{what}: {got} vs {low}");
                assert!((p.stress[0] / want - 1.0).abs() < 1e-6, "{what}: {} vs {want}", p.stress[0]);
                assert!(p.stress[1..].iter().all(|s| s.abs() < 1e-6 * want.abs()), "{what}: {:?}", p.stress);
            }
        }
        for (label, u) in r.nodes.iter().zip(&r.displacement) {
            assert!((u[1] - moved(sideways) * g.param[label][1]).abs() < 1e-7, "{what}: {u:?}");
        }
    }
}

/// At finite strain the strength holds for the Kirchhoff stress, J times the Cauchy one; hybrid elements are
/// refused, and with less dilation than friction the solver says that it takes the symmetric part of the tangent.
#[test]
fn mohr_coulomb_at_finite_strain_and_what_it_refuses() {
    let block = |formulation: Formulation, dilation: Option<f64>| {
        let mut g = grid([1, 1, 1], ElementKind::Hex8, |x| x);
        g.define(iso(20_000.0, 0.2), None, formulation, Procedure::NonlinearStatic(close(true)));
        g.model.replace_material("Mat", mohr_coulomb(30.0, dilation)).unwrap();
        g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
        g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
        g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
        g.node_set("x1", |x| near(x[0], 1.0));
        let press = [Some(-0.1), None, None, None, None, None];
        g.bc("press", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: press });
        g
    };
    let strength = 2.0 * COHESION * 3f64.sqrt();
    for dilation in [None, Some(10.0)] {
        let r = solve(&block(full(), dilation));
        assert_eq!(r.warnings.iter().any(|w| w.contains("symmetric part")), dilation.is_some(), "{:?}", r.warnings);
        // The corner that moves in every direction.
        let volume = r
            .displacement
            .iter()
            .map(|u| u.map(|u| 1.0 + u))
            .fold([1.0; 3], |m, u| std::array::from_fn(|k| if (u[k] - 1.0).abs() > f64::abs(m[k] - 1.0) { u[k] } else { m[k] }));
        let j = volume[0] * volume[1] * volume[2];
        assert!(j > 1.01, "it swells: {j}");
        for p in &r.elements[0].points {
            assert!((p.stress[0] * j / -strength - 1.0).abs() < 1e-6, "{dilation:?}: {} vs {strength}", p.stress[0] * j);
        }
    }
    let err = solve_nonlinear(&block(hybrid(), None).model, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("hybrid") && err.contains("Mohr–Coulomb"), "{err}");
}

/// A cantilever of a cohesive material bent into plastic flow at finite strain: hybrid elements are
/// refused, and with less dilation than friction the solver says that it takes the symmetric part of
/// the tangent.
#[test]
fn drucker_prager_bends_at_finite_strain_and_refuses_hybrid_elements() {
    let bar = |formulation: Formulation, dilation: Option<f64>, deflection: f64| {
        let mut g = grid([8, 1, 2], ElementKind::Hex20, |q| [10.0 * q[0], q[1], q[2]]);
        g.define(iso(20_000.0, 0.2), None, formulation, Procedure::NonlinearStatic(NonlinearStatic::default()));
        let plastic = drucker_prager(25.0, dilation, 500.0, Cone::Compression);
        g.model.replace_material("Mat", Material { elastic: Some(iso(20_000.0, 0.2)), plastic: Some(plastic), ..Material::default() }).unwrap();
        g.fixed("root", |q| near(q[0], 0.0));
        g.node_set("tip", |q| near(q[0], 1.0));
        g.bc(
            "push",
            BoundaryCondition::Displacement { target: Target::Set("tip".into()), values: [None, None, Some(-deflection), None, None, None] },
        );
        g
    };
    for (dilation, deflection, least) in [(None, 0.2, 1e-3), (Some(15.0), 0.1, 1e-4)] {
        let r = solve(&bar(full(), dilation, deflection));
        assert!(r.elements.iter().flat_map(|e| &e.plastic_strain).any(|p| *p > least), "plastic");
        assert_eq!(r.warnings.iter().any(|w| w.contains("symmetric part")), dilation.is_some(), "{:?}", r.warnings);
        let h = r.nonlinear.unwrap();
        eprintln!("{dilation:?}: {} increments, {} iterations", h.increments.len(), h.iterations);
    }
    let err = solve_nonlinear(&bar(hybrid(), None, 0.2).model, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("hybrid") && err.contains("Drucker–Prager"), "{err}");
}

/// A rolled sheet (Hill 1948) of r-values 1.8, 1.4 and 2.3 pulled along its rolling, transverse and normal
/// directions, turned to the global X in turn. With R the yield ratio of that direction the stress is
/// R (σ_y + H ε̄) and the plastic strain ε̄/R, which the r-value splits between the sides.
#[test]
fn a_rolled_sheet_yields_and_thins_by_its_r_values() {
    let r = [1.8, 1.4, 2.3];
    let ratios = lankford_ratios(&r);
    let small = NonlinearStatic { nonlinear_geometry: false, ..NonlinearStatic::default() };
    let finite = NonlinearStatic::default();
    let points = vec![HardeningPoint { strain: 0.0, stress: Y0 }, HardeningPoint { strain: 1.0, stress: Y0 + H }];
    // The direction along X, the rolling direction and the normal, and Y's share of the sideways strain.
    for (axis, rolling, normal, share) in [
        (0, [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], r[0] / (1.0 + r[0])),
        (1, [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], r[2] / (1.0 + r[2])),
        (2, [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], r[2] / (r[0] + r[2])),
    ] {
        let ratio = ratios[axis];
        for (step, kind, formulation, strain) in [
            (small.clone(), ElementKind::Hex8, full(), 0.01),
            (small.clone(), ElementKind::Hex20, hybrid(), 0.01),
            (finite.clone(), ElementKind::Hex20, reduced(), 0.15),
            (finite.clone(), ElementKind::Tet10, hybrid(), 0.15),
        ] {
            let stretch = if step.nonlinear_geometry { f64::exp(strain) - 1.0 } else { strain };
            let sheet = Plastic::Hill { points: points.clone(), lankford: Some(r), yield_ratios: None, rolling, normal };
            let result = solve(&cube(kind, formulation, step.clone(), sheet, stretch));
            let equivalent = (strain - ratio * Y0 / E) / (ratio * H / E + 1.0 / ratio);
            let tau = ratio * (Y0 + H * equivalent);
            let sideways = -NU * tau / E - share * equivalent / ratio;
            for e in &result.elements {
                for (p, ep) in e.points.iter().zip(&e.plastic_strain) {
                    let j = if step.nonlinear_geometry { (p.strain[0] + p.strain[1] + p.strain[2]).exp() } else { 1.0 };
                    assert!((p.stress[0] * j / tau - 1.0).abs() < 1e-5, "{axis} {kind:?}: {} vs {tau}", p.stress[0] * j);
                    assert!((ep / equivalent - 1.0).abs() < 1e-5, "{axis} {kind:?}: {ep} vs {equivalent}");
                    assert!((p.strain[1] - sideways).abs() < 1e-5 * strain, "{axis} {kind:?}: {} vs {sideways}", p.strain[1]);
                }
            }
        }
    }
}

/// A square in a 2D section takes a rolled sheet with one of its axes along Z, and no other: the shear it would flow
/// in out of the plane has nothing to balance it.
#[test]
fn a_2d_section_needs_an_axis_of_the_sheet_along_z() {
    let square = |kind: SectionKind, rolling: [f64; 3], normal: [f64; 3]| {
        let mut m = Model::default();
        for (l, x, y) in [(1, 1.0, 0.0), (2, 2.0, 0.0), (3, 2.0, 1.0), (4, 1.0, 1.0)] {
            m.set_node(l, [x, y, 0.0]).unwrap();
        }
        m.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
        for (name, nodes) in [("all", vec![1, 2, 3, 4]), ("low", vec![1, 2]), ("high", vec![3, 4]), ("left", vec![1, 4])] {
            m.add_set(name, Set { elements: if name == "all" { vec![1] } else { Vec::new() }, nodes, ..Set::default() }).unwrap();
        }
        let points = vec![HardeningPoint { strain: 0.0, stress: Y0 }, HardeningPoint { strain: 1.0, stress: Y0 + H }];
        let sheet = Plastic::Hill { points, lankford: Some([1.8, 1.4, 2.3]), yield_ratios: None, rolling, normal };
        let elastic = Some(Elastic::Isotropic { young: E, poisson: NU });
        m.add_material("Mat", Material { elastic, plastic: Some(sheet), ..Material::default() }).unwrap();
        m.add_section("Square", Section { set: "all".into(), material: "Mat".into(), kind, formulation: full(), reference_point: None }).unwrap();
        let mut step = Step::new("Pull", Procedure::NonlinearStatic(NonlinearStatic { nonlinear_geometry: false, ..NonlinearStatic::default() }));
        for (name, set, values) in [
            ("floor", "low", [None, Some(0.0), None, None, None, None]),
            ("side", "left", [Some(0.0), None, None, None, None, None]),
            ("pull", "high", [None, Some(0.005), None, None, None, None]),
        ] {
            m.add_boundary_condition(name, BoundaryCondition::Displacement { target: Target::Set(set.into()), values }).unwrap();
            step.boundary_conditions.insert(name.into());
        }
        m.add_step(step, None).unwrap();
        solve_nonlinear(&m, None, &Limits::default())
    };
    for kind in [SectionKind::PlaneStrain { thickness: 1.0 }, SectionKind::Axisymmetric { twist: false }] {
        for (rolling, normal) in [([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]), ([0.0, 0.0, 1.0], [1.0, 1.0, 0.0]), ([1.0, 2.0, 0.0], [2.0, -1.0, 0.0])] {
            let r = square(kind, rolling, normal).unwrap();
            assert_eq!(r.elements.len(), 1, "{kind:?} {normal:?}");
            for e in &r.elements {
                assert!(!e.points.is_empty() && e.points.len() == e.plastic_strain.len(), "{kind:?} {normal:?}: {} points", e.points.len());
                assert!(e.plastic_strain.iter().all(|p| *p > 0.0), "{kind:?} {normal:?} yields");
            }
        }
        let e = square(kind, [1.0, 0.0, 0.0], [0.0, 1.0, 1.0]).unwrap_err().to_string();
        assert!(e.contains("material `Mat`") && e.contains("along Z"), "{e}");
    }
}

/// With r-values of 1 a sheet is a von Mises material: the same cantilever bent into plastic flow.
#[test]
fn an_isotropic_sheet_bends_as_von_mises_says() {
    let points = vec![HardeningPoint { strain: 0.0, stress: Y0 }, HardeningPoint { strain: 0.1, stress: 400.0 }];
    let bend = |p: Plastic| {
        let mut g = grid([8, 1, 2], ElementKind::Hex20, |q| [10.0 * q[0], q[1], q[2]]);
        let mut step = NonlinearStatic { nonlinear_geometry: false, ..NonlinearStatic::default() };
        step.tolerances.force = 1e-9;
        step.tolerances.displacement = 1e-9;
        g.define(iso(E, NU), None, reduced(), Procedure::NonlinearStatic(step));
        plastic(&mut g, p);
        g.fixed("root", |q| near(q[0], 0.0));
        g.node_set("tip", |q| near(q[0], 1.0));
        g.bc("push", BoundaryCondition::Displacement { target: Target::Set("tip".into()), values: [None, None, Some(-0.4), None, None, None] });
        solve(&g)
    };
    let mises = bend(Plastic::Table { points: points.clone() });
    let sheet = bend(Plastic::Hill { points, lankford: Some([1.0; 3]), yield_ratios: None, rolling: [1.0, 1.0, 0.0], normal: [0.0, 0.0, 1.0] });
    let mut most = 0.0f64;
    for (a, b) in mises.elements.iter().zip(&sheet.elements) {
        for (p, q) in a.points.iter().zip(&b.points) {
            for (x, y) in p.stress.iter().zip(&q.stress) {
                assert!((x - y).abs() < 1e-5 * Y0, "{:?} vs {:?}", p.stress, q.stress);
            }
        }
        for (x, y) in a.plastic_strain.iter().zip(&b.plastic_strain) {
            assert!((x - y).abs() < 1e-8, "{x} vs {y}");
            most = most.max(*x);
        }
    }
    assert!(most > 1e-3, "plastic: {most}");
}

const BACKS: [[f64; 2]; 2] = [[60_000.0, 600.0], [8000.0, 50.0]];

fn chaboche(yield_stress: f64, saturation: f64, rate: f64, backs: &[[f64; 2]]) -> Plastic {
    let back_stresses = backs.iter().map(|&[modulus, recovery]| BackStress { modulus, recovery }).collect();
    Plastic::Chaboche { yield_stress, saturation, rate, back_stresses }
}

/// The uniaxial stress and the equivalent plastic strain of a Chaboche bar (σ₀ = 200, Q = 60, b = 8, [`BACKS`]) at the
/// turns of a strain cycle: along each leg, in the direction ν, α = νC/γ + (α₀ − νC/γ) e^(−γ Δε̄).
fn cycled(turns: &[f64]) -> Vec<(f64, f64)> {
    let (mut total, mut plastic, mut backs, mut last) = (0.0, 0.0, [0.0; 2], 0.0);
    let mut out = Vec::new();
    for &turn in turns {
        let way = if turn > last { 1.0 } else { -1.0 };
        last = turn;
        let at = |d: f64| {
            let x: [f64; 2] = std::array::from_fn(|k| {
                let most = way * BACKS[k][0] / BACKS[k][1];
                most + (backs[k] - most) * (-BACKS[k][1] * d).exp()
            });
            (way * (200.0 + 60.0 * (1.0 - (-8.0 * (total + d)).exp())) + x[0] + x[1], x)
        };
        let (mut low, mut high) = (0.0, 0.1);
        for _ in 0..100 {
            let d = 0.5 * (low + high);
            if way * (E * (turn - plastic - way * d) - at(d).0) > 0.0 { low = d } else { high = d }
        }
        let (stress, x) = at(low);
        backs = x;
        total += low;
        plastic += way * low;
        out.push((stress, total));
    }
    out
}

/// A Chaboche bar pulled, pressed and pulled again ends on the closed form of its hysteresis loop, at small strain and,
/// in the logarithmic strain and the Kirchhoff stress, at finite strain. The return is first order in the increment:
/// 40 of them a leg leave a quarter of a per cent.
#[test]
fn a_chaboche_bar_follows_its_hysteresis_loop() {
    let reach: f64 = 0.01;
    for (nonlinear_geometry, formulation) in [(false, full()), (false, hybrid()), (true, full()), (true, hybrid())] {
        let step = NonlinearStatic {
            nonlinear_geometry,
            initial_increment: 0.01,
            max_increment: 0.01,
            max_increments: 1000,
            load_path: Some(vec![[0.0, 0.0], [0.2, 1.0], [0.6, -1.0], [1.0, 1.0]]),
            ..NonlinearStatic::default()
        };
        let r = solve(&cube(ElementKind::Hex8, formulation, step, chaboche(200.0, 60.0, 8.0, &BACKS), reach));
        let turns = [reach, -reach, reach].map(|e| if nonlinear_geometry { (1.0 + e).ln() } else { e });
        let (stress, total) = cycled(&turns)[2];
        assert!(!r.elements.is_empty());
        for e in &r.elements {
            assert!(!e.points.is_empty() && e.points.len() == e.plastic_strain.len(), "{nonlinear_geometry}: {} points", e.points.len());
            for (p, plastic) in e.points.iter().zip(&e.plastic_strain) {
                let j = if nonlinear_geometry { (p.strain[0] + p.strain[1] + p.strain[2]).exp() } else { 1.0 };
                assert!((p.stress[0] * j / stress - 1.0).abs() < 5e-3, "{nonlinear_geometry}: {} vs {stress}", p.stress[0] * j);
                assert!(p.stress[1].abs() < 1e-5 * stress, "{nonlinear_geometry}: {:?}", p.stress);
                assert!((plastic / total - 1.0).abs() < 2e-3, "{nonlinear_geometry}: {plastic} vs {total}");
            }
        }
        let h = r.nonlinear.unwrap();
        eprintln!("{nonlinear_geometry}: {} increments, {} iterations", h.increments.len(), h.iterations);
    }
}

/// Cycled between two stresses about a mean one, a bar of one back stress grows by
/// ln[((C/γ)² − (σ_min + σ₀)²)/((C/γ)² − (σ_max − σ₀)²)]/γ with every cycle (J. Lemaitre, J.-L. Chaboche, *Mechanics
/// of Solid Materials*, Cambridge 1990, ch. 5): the plastic strains of the two legs' closed forms. The error is first
/// order in the increment, so two solutions extrapolate it away.
#[test]
fn a_chaboche_bar_ratchets_about_a_mean_stress() {
    let (most, least) = (300.0, -250.0);
    let (modulus, recovery) = (40_000.0, 200.0);
    let grown = |legs: f64| {
        let turn = least / most;
        let step = NonlinearStatic {
            nonlinear_geometry: false,
            initial_increment: 0.25 / legs,
            max_increment: 0.25 / legs,
            max_increments: 1000,
            load_path: Some(vec![[0.0, 0.0], [0.25, 1.0], [0.5, turn], [0.75, 1.0], [1.0, turn]]),
            ..NonlinearStatic::default()
        };
        let mut g = grid([2, 2, 2], ElementKind::Hex8, |x| x);
        g.define(iso(E, NU), None, full(), Procedure::NonlinearStatic(step));
        plastic(&mut g, chaboche(200.0, 0.0, 0.0, &[[modulus, recovery]]));
        g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
        g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
        g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
        g.face_set("end", |x| near(x[0], 1.0));
        g.load("pull", Load::Pressure { set: "end".into(), magnitude: -most });
        let r = solve(&g);
        let frames = &r.nonlinear.as_ref().unwrap().frames;
        let end = r.nodes.iter().position(|l| near(g.param[l][0], 1.0)).unwrap();
        // How far the bar's end has moved at the two ends of a cycle.
        let ends: Vec<f64> = frames.iter().filter(|f| (f.load_factor - turn).abs() < 1e-9).map(|f| f.displacement[end][0]).collect();
        assert_eq!(ends.len(), 2, "{ends:?}");
        ends[1] - ends[0]
    };
    let (coarse, fine) = (grown(20.0), grown(40.0));
    let limit = modulus / recovery;
    let squares = |x: f64| limit * limit - x * x;
    let want = (squares(least + 200.0) / squares(most - 200.0)).ln() / recovery;
    let got = 2.0 * fine - coarse;
    eprintln!("ratchet strain per cycle: {coarse:.6e}, {fine:.6e}, extrapolated {got:.6e} (closed form {want:.6e})");
    assert!((got / want - 1.0).abs() < 0.01, "{got} vs {want}");
    assert!((fine / want - 1.0).abs() < 0.6 * (coarse / want - 1.0).abs(), "first order: {coarse}, {fine} vs {want}");
}

/// What a static step cannot take is refused by name; a material that softens faster than it
/// unloads makes the step cut back and stop cleanly; the results do not depend on the threads.
#[test]
fn plastic_steps_refuse_and_fail_cleanly() {
    let jc = |c: f64| Plastic::JohnsonCook {
        a: 350.0,
        b: 275.0,
        n: 0.36,
        c,
        m: 1.0,
        reference_strain_rate: 1.0,
        room_temperature: 293.0,
        melt_temperature: 1356.0,
        specific_heat: Some(4.5e8),
        taylor_quinney: 0.9,
    };
    let err = solve_nonlinear(&cube(ElementKind::Hex8, full(), NonlinearStatic::default(), jc(0.02), 0.01).model, None, &Limits::default())
        .unwrap_err()
        .to_string();
    assert!(err.contains("strain-rate term") && err.contains("C = 0.02"), "{err}");
    // C = 0 is the rate-independent law: it solves, warning that a static step does not heat.
    let r = solve(&cube(ElementKind::Hex8, full(), NonlinearStatic::default(), jc(0.0), 0.01));
    assert!(r.warnings.iter().any(|w| w.contains("isothermal")), "{:?}", r.warnings);
    let small = NonlinearStatic { nonlinear_geometry: false, ..NonlinearStatic::default() };
    // Softening steeper than −3G past a small plastic strain: the point localises, the step cuts
    // back to its minimum increment and stops, naming the element.
    let g_mod = E / (2.0 * (1.0 + NU));
    let softening =
        Plastic::Table { points: vec![HardeningPoint { strain: 0.0, stress: Y0 }, HardeningPoint { strain: 1e-4, stress: Y0 - 4.0 * g_mod * 1e-4 }] };
    let soft = NonlinearStatic { min_increment: 1e-3, ..small.clone() };
    let err = solve_nonlinear(&cube(ElementKind::Hex8, full(), soft, softening, 0.01).model, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("stopped at load factor") && err.contains("element"), "{err}");
    // Damage is left out with a warning.
    let mut g = cube(ElementKind::Hex8, full(), small, bilinear(Hardening::Isotropic), 0.01);
    let mut m = g.model.material("Mat").unwrap().clone();
    m.damage = Some(Damage::JohnsonCook { d1: 0.5, d2: 0.0, d3: 0.0, d4: 0.0, d5: 0.0 });
    g.model.replace_material("Mat", m).unwrap();
    let r = solve(&g);
    assert!(r.warnings.iter().any(|w| w.contains("damage and erosion")), "{:?}", r.warnings);
    // Hostile plasticity never reaches the solver: non-finite or negative tables and yield.
    let mut g = cube(ElementKind::Hex8, full(), NonlinearStatic::default(), bilinear(Hardening::Isotropic), 0.01);
    for bad in [
        Plastic::Bilinear { yield_stress: -250.0, hardening_modulus: H, hardening: Hardening::Isotropic },
        Plastic::Bilinear { yield_stress: Y0, hardening_modulus: f64::NAN, hardening: Hardening::Isotropic },
        Plastic::Table { points: vec![HardeningPoint { strain: 0.0, stress: f64::INFINITY }] },
        Plastic::Table { points: vec![HardeningPoint { strain: 0.0, stress: Y0 }, HardeningPoint { strain: f64::NAN, stress: Y0 }] },
        Plastic::Table { points: vec![HardeningPoint { strain: 0.0, stress: Y0 }, HardeningPoint { strain: 0.1, stress: -1.0 }] },
    ] {
        let m = Material { elastic: Some(iso(E, NU)), plastic: Some(bad.clone()), ..Material::default() };
        assert!(g.model.replace_material("Mat", m).is_err(), "{bad:?}");
    }
    // Bit for bit on any number of threads.
    let g = cube(ElementKind::Tet10, full(), NonlinearStatic::default(), bilinear(Hardening::Isotropic), 0.1);
    let a = fieldcraft_parallel::with_threads(1, || solve(&g));
    for threads in [2, 7] {
        assert_eq!(fieldcraft_parallel::with_threads(threads, || solve(&g)), a, "{threads} threads");
    }
}

/// #1304 exact benchmark: 10×1×1 mm two-hex8 bar, E = 200 000 MPa, ν = 0.3, bilinear isotropic
/// plasticity (σ_y = 200 MPa, H = 2000 MPa, small strains): Step 1 pulls to 0.05 mm, Step 2
/// (`continues_from: Preload`) returns to 0.02 mm. Both steps match a single-step `load_path:
/// [[0, 0], [0.5, 1], [1, 0.4]]` at turn and end, bit for bit across threads.
#[test]
fn chained_two_step_bar_matches_single_step_load_path() {
    let build = |chained: bool| -> Model {
        let mut g = grid([2, 1, 1], ElementKind::Hex8, |p| [10.0 * p[0], p[1], p[2]]);
        let mat = Plastic::Bilinear { yield_stress: 200.0, hardening_modulus: 2000.0, hardening: Hardening::Isotropic };
        let path_step = NonlinearStatic {
            nonlinear_geometry: false,
            initial_increment: 0.05,
            max_increment: 0.05,
            load_path: Some(vec![[0.0, 0.0], [0.5, 1.0], [1.0, 0.4]]),
            ..NonlinearStatic::default()
        };
        g.define(iso(200_000.0, 0.3), None, full(), Procedure::NonlinearStatic(path_step));
        plastic(&mut g, mat);
        g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
        g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
        g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
        g.node_set("x10", |p| near(p[0], 1.0));
        g.bc("pull1", BoundaryCondition::Displacement { target: Target::Set("x10".into()), values: [Some(0.05), None, None, None, None, None] });
        if chained {
            let s1 = NonlinearStatic { nonlinear_geometry: false, initial_increment: 0.1, max_increment: 0.1, ..NonlinearStatic::default() };
            g.model.replace_step(Step { procedure: Procedure::NonlinearStatic(s1), ..g.model.step("Step").unwrap().clone() }).unwrap();
            g.model
                .add_boundary_condition(
                    "pull2",
                    BoundaryCondition::Displacement { target: Target::Set("x10".into()), values: [Some(0.02), None, None, None, None, None] },
                )
                .unwrap();
            let s2_settings = NonlinearStatic {
                nonlinear_geometry: false,
                continues_from: Some("Step".into()),
                initial_increment: 0.1,
                max_increment: 0.1,
                ..NonlinearStatic::default()
            };
            let mut s2 = Step::new("Service", Procedure::NonlinearStatic(s2_settings));
            for bc in ["x0", "y0", "z0", "pull2"] {
                s2.boundary_conditions.insert(bc.into());
            }
            g.model.add_step(s2, None).unwrap();
        }
        g.model
    };
    let single = solve_nonlinear(&build(false), Some("Step"), &Limits::default()).unwrap();
    let chained = build(true);
    let r1 = solve_nonlinear(&chained, Some("Step"), &Limits::default()).unwrap();
    let r2 = fieldcraft_solver::solve_nonlinear_from(&chained, Some("Service"), &Limits::default(), Some(&r1)).unwrap();
    let r2_direct = solve_nonlinear(&chained, Some("Service"), &Limits::default()).unwrap();
    assert_eq!(r2.displacement, r2_direct.displacement);
    assert_eq!(r2.elements, r2_direct.elements);

    let x0_nodes: Vec<usize> = chained.nodes().iter().filter(|(_, n)| near(n.xyz[0], 0.0)).map(|(l, _)| r2.nodes.binary_search(l).unwrap()).collect();
    let x10_nodes: Vec<usize> =
        chained.nodes().iter().filter(|(_, n)| near(n.xyz[0], 10.0)).map(|(l, _)| r2.nodes.binary_search(l).unwrap()).collect();
    let r1_ep = r1.elements[0].plastic_strain[0];
    assert!((r1_ep - 0.0039604).abs() < 1e-6, "step 1 ep {r1_ep}");
    let r2_fx: f64 = x10_nodes.iter().map(|i| r2.reaction[*i][0]).sum();
    let s_fx: f64 = x10_nodes.iter().map(|i| single.reaction[*i][0]).sum();
    assert!((r2_fx - s_fx).abs() < 1e-6 && (r2_fx + 209.74414).abs() < 1e-3, "r2_fx={r2_fx} vs s_fx={s_fx}");
    let r2_left: f64 = x0_nodes.iter().map(|i| r2.reaction[*i][0]).sum();
    assert!((r2_left + r2_fx).abs() < 1e-6, "equilibrium {r2_left} vs {r2_fx}");
    let r2_ep = r2.elements[0].plastic_strain[0];
    let s_ep = single.elements[0].plastic_strain[0];
    assert!((r2_ep - s_ep).abs() < 1e-9 && (r2_ep - 0.00487207).abs() < 1e-6, "r2_ep={r2_ep} vs s_ep={s_ep}");
    for i in &x10_nodes {
        assert!((r2.displacement[*i][0] - 0.02).abs() < 1e-12);
    }
    // Bit-for-bit across thread counts.
    let one = fieldcraft_parallel::with_threads(1, || solve_nonlinear(&chained, Some("Service"), &Limits::default()).unwrap());
    for threads in [2, 7] {
        let many = fieldcraft_parallel::with_threads(threads, || solve_nonlinear(&chained, Some("Service"), &Limits::default()).unwrap());
        assert_eq!(many, one, "{threads} threads");
    }
}

/// Split `j2-bauschinger` across two sequential nonlinear static steps (small strain and finite
/// strain): Step 1 pulls to ε_a = 0.01, Step 2 (`continues_from: Step`) returns to 0 displacement,
/// matching the single-step `load_path: [[0, 0], [0.5, 1], [1, 0]]` on residual stress and
/// accumulated equivalent plastic strain.
#[test]
fn chained_j2_bauschinger_matches_single_step_load_path() {
    for nonlinear_geometry in [false, true] {
        let make = |split: bool| -> Model {
            let mut g = cube(
                ElementKind::Hex8,
                full(),
                NonlinearStatic {
                    nonlinear_geometry,
                    initial_increment: 0.05,
                    max_increment: 0.05,
                    load_path: (!split).then(|| vec![[0.0, 0.0], [0.5, 1.0], [1.0, 0.0]]),
                    ..NonlinearStatic::default()
                },
                bilinear(Hardening::Kinematic),
                0.01,
            );
            if split {
                g.model
                    .add_boundary_condition(
                        "back",
                        BoundaryCondition::Displacement { target: Target::Set("x1".into()), values: [Some(0.0), None, None, None, None, None] },
                    )
                    .unwrap();
                let mut s2 = Step::new(
                    "Back",
                    Procedure::NonlinearStatic(NonlinearStatic {
                        nonlinear_geometry,
                        continues_from: Some("Step".into()),
                        initial_increment: 0.05,
                        max_increment: 0.05,
                        ..NonlinearStatic::default()
                    }),
                );
                for bc in ["x0", "y0", "z0", "back"] {
                    s2.boundary_conditions.insert(bc.into());
                }
                g.model.add_step(s2, None).unwrap();
            }
            g.model
        };
        let single = solve_nonlinear(&make(false), Some("Step"), &Limits::default()).unwrap();
        let chained = solve_nonlinear(&make(true), Some("Back"), &Limits::default()).unwrap();
        let s_sig = single.elements[0].points[0].stress[0];
        let c_sig = chained.elements[0].points[0].stress[0];
        let s_ep = single.elements[0].plastic_strain[0];
        let c_ep = chained.elements[0].plastic_strain[0];
        assert!((c_sig - s_sig).abs() <= 1e-5 * s_sig.abs().max(1.0), "nlgeom={nonlinear_geometry}: stress {c_sig} vs {s_sig}");
        assert!((c_ep - s_ep).abs() <= 1e-7, "nlgeom={nonlinear_geometry}: ep {c_ep} vs {s_ep}");
        if !nonlinear_geometry {
            assert!((c_sig - (-247.52475247524754)).abs() < 1e-5, "{c_sig}");
            assert!((c_ep - 0.016089108910891083).abs() < 1e-8, "{c_ep}");
        }
    }
}

/// Removing a prescribed displacement in a continued step releases its reaction to zero over the step
/// and lets the specimen spring back elastically to its permanent plastic strain.
#[test]
fn removed_boundary_condition_releases_springback_after_plastic_preload() {
    let stretch = 0.01;
    let small = NonlinearStatic { nonlinear_geometry: false, initial_increment: 0.1, max_increment: 0.1, ..NonlinearStatic::default() };
    let mut g = cube(ElementKind::Hex8, full(), small.clone(), bilinear(Hardening::Isotropic), stretch);
    let mut release = Step::new("Release", Procedure::NonlinearStatic(NonlinearStatic { continues_from: Some("Step".into()), ..small }));
    for bc in ["x0", "y0", "z0"] {
        release.boundary_conditions.insert(bc.into());
    }
    g.model.add_step(release, None).unwrap();
    let r = solve_nonlinear(&g.model, Some("Release"), &Limits::default()).unwrap();
    // After complete unloading from σ_a: elastic strain σ_a / E recovers, leaving ε_p * 1.0 length.
    let sigma_a = uniaxial(stretch);
    let want_u = stretch - sigma_a / E;
    let x1_nodes = g.nodes_where(|x| near(x[0], 1.0));
    for l in x1_nodes {
        let i = r.nodes.binary_search(&l).unwrap();
        assert!((r.displacement[i][0] - want_u).abs() < 1e-8, "node {l}: {} vs {want_u}", r.displacement[i][0]);
        assert!(r.reaction[i][0].abs() < 1e-6, "released face carries zero reaction: {:?}", r.reaction[i]);
    }
    assert!(r.elements[0].points[0].stress[0].abs() < 1e-5, "stress relaxed to zero: {:?}", r.elements[0].points[0].stress);
}
