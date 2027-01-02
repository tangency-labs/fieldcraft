//! Compressible elastomeric foam in nonlinear static steps, in uniaxial stress: the lateral stretch is λ^(−ν) whatever the
//! terms, and the stress Σ 2μᵢ/(αᵢJ) (λ^αᵢ − λ^(−αᵢν)) (B. Storåkers, J. Mech. Phys. Solids 34(2):125–145, 1986).

mod common;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Limits, solve_nonlinear};

const SHEAR: f64 = 0.2;
const POISSON: f64 = 0.1;

fn cube(formulation: Formulation, stretch: f64) -> Grid {
    let mut g = grid([1, 1, 1], ElementKind::Hex20, |x| x);
    g.define(iso(1.0, 0.3), None, formulation, Procedure::NonlinearStatic(NonlinearStatic::default()));
    let law = Hyperelastic::Foam { exponent: 8.0, second: Some(FoamTerm { shear: 0.05, exponent: -2.0 }), third: None };
    let foam = Material { elastic: Some(iso(2.0 * SHEAR * (1.0 + POISSON), POISSON)), hyperelastic: Some(law), ..Material::default() };
    g.model.replace_material("Mat", foam).unwrap();
    g.symmetry("x0", Symmetry::X, |x| near(x[0], 0.0));
    g.symmetry("y0", Symmetry::Y, |x| near(x[1], 0.0));
    g.symmetry("z0", Symmetry::Z, |x| near(x[2], 0.0));
    g.node_set("x1", |x| near(x[0], 1.0));
    let values = [Some(stretch - 1.0), None, None, None, None, None];
    g.bc("move", BoundaryCondition::Displacement { target: Target::Set("x1".into()), values });
    g
}

#[test]
fn foam_in_uniaxial_stress() {
    for stretch in [0.4_f64, 1.5] {
        let g = cube(Formulation::default(), stretch);
        let r = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap();
        let across = stretch.powf(-POISSON);
        let volume = stretch * across * across;
        let want: f64 = [(SHEAR - 0.05, 8.0), (0.05, -2.0)].iter().map(|(m, a)| 2.0 * m / (a * volume) * (stretch.powf(*a) - across.powf(*a))).sum();
        let corner = g.nodes_where(|x| near(x[0], 1.0) && near(x[1], 1.0) && near(x[2], 1.0))[0];
        let u = r.displacement[r.nodes.binary_search(&corner).unwrap()];
        assert!((u[1] - (across - 1.0)).abs() < 1e-6 && (u[2] - (across - 1.0)).abs() < 1e-6, "{u:?}, not {across}");
        for s in &r.stress {
            assert!((s[0] - want).abs() < 1e-6 * want.abs() && s[1].abs() < 1e-6 * want.abs(), "{stretch}: {s:?}, not {want}");
        }
    }
}

#[test]
fn hybrid_foam_is_refused() {
    let g = cube(Formulation { hybrid: true, ..Formulation::default() }, 0.9);
    let e = solve_nonlinear(&g.model, Some("Step"), &Limits::default()).unwrap_err();
    assert!(e.to_string().contains("hybrid"), "{e}");
}
