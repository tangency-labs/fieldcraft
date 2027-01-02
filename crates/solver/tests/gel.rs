//! Gels in equilibrium with their solvent in nonlinear static steps (W. Hong, Z. Liu, Z. Suo, Int. J. Solids Struct.
//! 46:3282–3289, 2009): free swelling, a pull on the swollen gel, and a layer whose plane is held, against the
//! equilibrium of a homogeneous gel.

mod common;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Limits, StaticResult, solve_nonlinear};

/// The gel as drawn: J₀, χ, kT/v in kPa, and Nv, so its shear modulus is Nv (kT/v) J₀^(−1/3).
const SWELLING: f64 = 2.0;
const CHI: f64 = 0.1;
const MIXING: f64 = 1000.0;
const CHAINS: f64 = 0.01;
/// The solvent's potential at the end.
const POTENTIAL: f64 = -0.005;

fn shear() -> f64 {
    CHAINS * MIXING / SWELLING.cbrt()
}

fn law() -> Hyperelastic {
    Hyperelastic::Gel { swelling: SWELLING, chi: CHI, mixing_stress: MIXING, potential: POTENTIAL }
}

fn gel(poisson: f64) -> Material {
    Material { elastic: Some(iso(2.0 * shear() * (1.0 + poisson), poisson)), hyperelastic: Some(law()), ..Material::default() }
}

/// The Cauchy stress at the principal stretches `l` from the shape as drawn, by eq. 18 of the paper on the stretches
/// from the dry network.
fn stress(l: [f64; 3]) -> [f64; 3] {
    let dry = l.map(|l| l * SWELLING.cbrt());
    let j = dry[0] * dry[1] * dry[2];
    let mixing = (1.0 - 1.0 / j).ln() + 1.0 / j + CHI / (j * j) - POTENTIAL;
    dry.map(|l| MIXING * (CHAINS * (l * l - 1.0) / j + mixing))
}

fn bisect(mut lo: f64, mut hi: f64, positive: impl Fn(f64) -> bool) -> f64 {
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if positive(mid) { hi = mid } else { lo = mid }
    }
    0.5 * (lo + hi)
}

/// A cube of gel on three planes of symmetry.
fn cube(poisson: f64, settings: NonlinearStatic, formulation: Formulation) -> Grid {
    let mut g = grid([1, 1, 1], ElementKind::Hex20, |x| x);
    g.define(iso(1.0, 0.3), None, formulation, Procedure::NonlinearStatic(settings));
    g.model.replace_material("Mat", gel(poisson)).unwrap();
    g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
    g.node_set("x1", |x| near(x[0], 1.0));
    g
}

fn own_poisson() -> f64 {
    law().gel_start(shear()).unwrap()[1]
}

fn check(g: &Grid, r: &StaticResult, stretches: [f64; 3]) {
    let corner = g.nodes_where(|x| near(x[0], 1.0) && near(x[1], 1.0) && near(x[2], 1.0))[0];
    let u = r.displacement[r.nodes.binary_search(&corner).unwrap()];
    let want = stress(stretches);
    for k in 0..3 {
        assert!((u[k] - (stretches[k] - 1.0)).abs() < 1e-5, "{u:?}, not {stretches:?}");
        assert!(r.stress.iter().all(|s| (s[k] - want[k]).abs() < 1e-5 * MIXING * CHAINS), "{:?}, not {want:?}", r.stress);
    }
}

/// A free gel swells the same way in every direction until its network holds the solvent back; the step after it pulls the
/// gel, which takes up more solvent.
#[test]
fn a_free_gel_swells_and_is_pulled() {
    let mut g = cube(own_poisson(), NonlinearStatic::default(), Formulation::default());
    let free = bisect(1.0, 3.0, |l| stress([l; 3])[0] > 0.0);
    assert!((1.52..1.54).contains(&free), "{free}");
    let r = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap();
    check(&g, &r, [free; 3]);
    assert!(!r.warnings.iter().any(|w| w.contains("Poisson")), "{:?}", r.warnings);

    let along = 1.2 * free;
    let across = bisect(1.0, 3.0, |l| stress([along, l, l])[1] > 0.0);
    assert!(along * across * across > 1.02 * free.powi(3), "it takes up solvent: {across}");
    let values = [Some(along - 1.0), None, None, None, None, None];
    g.model.add_boundary_condition("pull", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values }).unwrap();
    let settings = NonlinearStatic { continues_from: Some("Step".into()), ..NonlinearStatic::default() };
    let mut pull = Step::new("Pull", Procedure::NonlinearStatic(settings));
    pull.boundary_conditions = ["x0", "y0", "z0", "pull"].map(String::from).into();
    g.model.add_step(pull, None).unwrap();
    let r = solve_nonlinear(&g.model, Some("Pull"), &Limits::default()).unwrap();
    check(&g, &r, [along, across, across]);
}

/// A layer bonded to a stiff base swells in its thickness alone, and is pressed in its plane.
#[test]
fn a_held_layer_swells_in_its_thickness() {
    // An elastic ratio that is not the gel's own is said, and changes nothing.
    let mut g = cube(0.3, NonlinearStatic::default(), Formulation::default());
    g.symmetry("xh", Symmetry::X, |x| near(x[0], 1.0));
    g.symmetry("yh", Symmetry::Y, |x| near(x[1], 1.0));
    let thick = bisect(1.0, 4.0, |l| stress([1.0, 1.0, l])[2] > 0.0);
    assert!((2.3..2.4).contains(&thick), "{thick}");
    let r = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap();
    check(&g, &r, [1.0, 1.0, thick]);
    assert!(stress([1.0, 1.0, thick])[0] < -MIXING * CHAINS);
    assert!(r.warnings.iter().any(|w| w.contains("Poisson")), "{:?}", r.warnings);
}

/// A gel has no split for hybrid elements, and an arc length measures loads.
#[test]
fn what_a_gel_cannot_do_is_refused() {
    let hybrid = Formulation { hybrid: true, ..Formulation::default() };
    let e = solve_nonlinear(&cube(own_poisson(), NonlinearStatic::default(), hybrid).model, Some("Step"), &Limits::default()).unwrap_err();
    assert!(e.to_string().contains("hybrid"), "{e}");
    let settings = NonlinearStatic { arc_length: Some(ArcLength::default()), ..NonlinearStatic::default() };
    let mut g = cube(own_poisson(), settings, Formulation::default());
    g.load("push", Load::Force { target: Target::Set("x1".into()), vector: [-0.1, 0.0, 0.0], distribution: Distribution::Total });
    let e = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap_err();
    assert!(e.to_string().contains("gel"), "{e}");
}
