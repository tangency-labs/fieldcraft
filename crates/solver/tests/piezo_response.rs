//! The impedance of vibrating ceramic ([`fieldcraft_solver::piezo`]) against the closed forms of
//! ANSI/IEEE Std 176-1987 for bars, with a structural loss η of the stiffness and a dielectric
//! loss of the permittivity.
//!
//! A bar without Poisson effect whose sides cannot move is one-dimensional exactly. With the
//! stiffness Y_c = Y(1 + iη) and e = d Y, a free bar of length l strains by the field alone at its
//! ends, and its mean strain is that at the ends times tan X/X.
//!
//! - **Field across the bar** (electrodes along it): the ends strain by eE/Y_c, X = (ωl/2)√(ρ/Y_c),
//!   and the admittance is iω (A/t)(ε + (e²/Y_c) tan X/X), ε the permittivity at constant strain.
//! - **Field along the bar** (electrodes at its ends): the electric displacement 𝔻 is uniform, which
//!   stiffens the bar to Y_D = Y_c + e²/ε; its ends strain by e𝔻/(ε Y_D), X = (ωl/2)√(ρ/Y_D), and the
//!   impedance is l/(iωAε) (1 − e²/(ε Y_D) tan X/X).

mod common;

use std::f64::consts::TAU;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{
    Electrode, ElectrodeCondition, Error, Limits, PiezoInput, PiezoRegion, PiezoResponse, PiezoResponseInput, solve_piezoelectric_response,
};
use num_complex::Complex64;

const YOUNG: f64 = 60e9;
const DENSITY: f64 = 7500.0;
const ETA: f64 = 0.01;
const LOSS: f64 = 0.02;
const VACUUM: f64 = 8.854_187_812_8e-12;
const FREE: f64 = 1800.0 * VACUUM;
/// Length along x, width and thickness.
const SIZE: [f64; 3] = [0.02, 0.004, 0.001];
const VOLTS: f64 = 10.0;

/// A bar held across its length, its ends free but for the middle, poled along `poling`.
fn bar(kind: ElementKind, hz: f64, structural: f64) -> Grid {
    let mut g = grid([12, 1, 1], kind, |p| [0, 1, 2].map(|k| SIZE[k] * p[k]));
    let harmonic = Harmonic { damping: Damping { structural, ..Damping::default() }, ..Harmonic::new(hz, hz, 1) };
    g.define(iso(YOUNG, 0.0), Some(DENSITY), full(), Procedure::Harmonic(harmonic));
    let held = |values| BoundaryCondition::Displacement { target: Target::Set("every".into()), values };
    g.node_set("every", |_| true);
    g.bc("sides", held([None, Some(0.0), Some(0.0), None, None, None]));
    g.symmetry("middle", Symmetry::X, |p| near(p[0], 0.5));
    for (name, axis, at) in [("left", 0, 0.0), ("right", 0, 1.0), ("bottom", 2, 0.0), ("top", 2, 1.0)] {
        g.face_set(name, |p| near(p[axis], at));
    }
    g
}

fn input(poling: [f64; 3], d31: f64, d33: f64, electrodes: [(&str, ElectrodeCondition); 2]) -> PiezoResponseInput {
    let region = PiezoRegion { set: "all".into(), poling, d31, d33, d15: 0.0, permittivity: [1800.0; 2] };
    let electrodes = electrodes.map(|(set, condition)| Electrode { set: set.into(), condition }).to_vec();
    PiezoResponseInput { piezo: PiezoInput { regions: vec![region], electrodes }, dielectric_loss: LOSS, nodes: Vec::new() }
}

const GROUND: ElectrodeCondition = ElectrodeCondition::Voltage(0.0);
const DRIVE: ElectrodeCondition = ElectrodeCondition::Voltage(VOLTS);

fn solve(g: &Grid, i: &PiezoResponseInput) -> PiezoResponse {
    solve_piezoelectric_response(&g.model, None, i, &Limits::default()).unwrap()
}

fn of(x: [f64; 2]) -> Complex64 {
    Complex64::new(x[0], x[1])
}

fn close(got: Complex64, want: Complex64, tolerance: f64) {
    assert!((got - want).norm() < tolerance * want.norm(), "{got} against {want}");
}

/// tan X/X for the stiffness `y`.
fn swing(hz: f64, y: Complex64) -> Complex64 {
    let x = 0.5 * TAU * hz * SIZE[0] * (DENSITY / y).sqrt();
    x.tan() / x
}

/// The electrodes' currents are equal and opposite, and the power is that of the source.
fn check_electrodes(r: &PiezoResponse, tolerance: f64) {
    let f = &r.frames[0];
    let (ground, drive) = (of(f.electrodes[0].current), of(f.electrodes[1].current));
    assert!((ground + drive).norm() < 1e-7 * drive.norm(), "{ground} and {drive}");
    assert!(f.electrodes[0].impedance.is_none());
    let want = 0.5 * VOLTS * drive.re;
    assert!(want > 0.0 && (f.power - want).abs() < tolerance * want, "{} against {want}", f.power);
}

/// Below, near and above the first resonance, √(Y/ρ)/2l ≈ 71 kHz.
const FREQUENCIES: [f64; 4] = [1e4, 6.9e4, 7.4e4, 1.1e5];

#[test]
fn a_bar_with_the_field_across_it_has_its_impedance() {
    let (d31, stiff) = (-170e-12, Complex64::new(YOUNG, ETA * YOUNG));
    let e = d31 * YOUNG;
    // The width is held as the thickness is, so the field strains neither.
    let permittivity = (FREE - 2.0 * YOUNG * d31 * d31) * Complex64::new(1.0, -LOSS);
    for kind in [ElementKind::Hex20, ElementKind::Tet10] {
        for hz in FREQUENCIES {
            let r = solve(&bar(kind, hz, ETA), &input([0.0, 0.0, 1.0], d31, 0.0, [("bottom", GROUND), ("top", DRIVE)]));
            let admittance = Complex64::new(0.0, TAU * hz) * (SIZE[0] * SIZE[1] / SIZE[2]) * (permittivity + e * e / stiff * swing(hz, stiff));
            close(of(r.frames[0].electrodes[1].impedance.unwrap()), admittance.inv(), 2e-3);
            check_electrodes(&r, 1e-9);
            assert!(r.warnings.is_empty(), "{:?}", r.warnings);
        }
    }
}

#[test]
fn a_bar_with_the_field_along_it_has_its_impedance() {
    let (d33, stiff) = (370e-12, Complex64::new(YOUNG, ETA * YOUNG));
    let e = d33 * YOUNG;
    let permittivity = (FREE - YOUNG * d33 * d33) * Complex64::new(1.0, -LOSS);
    let stiffened = stiff + e * e / permittivity;
    for hz in FREQUENCIES {
        let r = solve(&bar(ElementKind::Hex20, hz, ETA), &input([1.0, 0.0, 0.0], 0.0, d33, [("left", GROUND), ("right", DRIVE)]));
        let plain = SIZE[0] / (Complex64::new(0.0, TAU * hz) * SIZE[1] * SIZE[2] * permittivity);
        let impedance = plain * (1.0 - e * e / (permittivity * stiffened) * swing(hz, stiffened));
        close(of(r.frames[0].electrodes[1].impedance.unwrap()), impedance, 2e-3);
        check_electrodes(&r, 1e-9);
    }
}

/// Far below resonance a charge source and a voltage source are the static device's, and what a
/// shaken bar shows on an open electrode is its load's: d₃₃ p l/εᵀ for the tension p.
#[test]
fn slow_vibration_is_static() {
    let (hz, d33) = (10.0, 370e-12);
    let lossless = |i: PiezoResponseInput| PiezoResponseInput { dielectric_loss: 0.0, ..i };
    let ends = |right| lossless(input([1.0, 0.0, 0.0], 0.0, d33, [("left", GROUND), ("right", right)]));
    let g = bar(ElementKind::Hex20, hz, 0.0);
    let capacitance = FREE * SIZE[1] * SIZE[2] / SIZE[0];
    let driven = solve(&g, &ends(ElectrodeCondition::Charge(1e-9)));
    close(of(driven.frames[0].electrodes[1].voltage), (1e-9 / capacitance).into(), 1e-5);
    assert!(driven.frames[0].electrodes[1].impedance.is_none());
    assert!(driven.warnings.iter().any(|w| w.contains("undamped")), "{:?}", driven.warnings);

    // The electrodes drive the solved step only: another step without loads is still warned about.
    let mut two = g.model.clone();
    two.add_step(Step { name: "Idle".into(), ..two.step("Step").unwrap().clone() }, None).unwrap();
    let r = solve_piezoelectric_response(&two, Some("Step"), &ends(ElectrodeCondition::Charge(1e-9)), &Limits::default()).unwrap();
    let told: Vec<&String> = r.warnings.iter().filter(|w| w.contains("nothing loads the model")).collect();
    assert!(told.len() == 1 && told[0].contains("step `Idle`"), "{told:?}");

    let mut g = g;
    let pull = 1e5;
    g.load("right_pull", Load::Pressure { set: "right".into(), magnitude: -pull });
    g.load("left_pull", Load::Pressure { set: "left".into(), magnitude: -pull });
    let end = g.nodes_where(|p| p == [1.0, 0.0, 0.0])[0];
    let r = solve(&g, &PiezoResponseInput { nodes: vec![end], ..ends(ElectrodeCondition::Charge(0.0)) });
    let volts = d33 * pull * SIZE[0] / FREE;
    close(of(r.frames[0].electrodes[1].voltage), volts.into(), 1e-5);
    let (u, potential) = r.frames[0].nodes[0];
    // An open circuit is stiffer, by 1 − k².
    let open = 1.0 - YOUNG * d33 * d33 / FREE;
    close(of(u[0]), (pull / YOUNG * open * 0.5 * SIZE[0]).into(), 1e-5);
    close(of(potential.unwrap()), volts.into(), 1e-5);
}

/// Held at every node the bar is a lossy capacitor of the permittivity at constant strain, whatever the frequency:
/// Z = 1/(iωC (1 − i tan δ)). Along it the potentials are still to be solved for; across it, one linear element thick,
/// every one of them is given and only the charges are left.
#[test]
fn a_bar_held_everywhere_is_a_lossy_capacitor() {
    let (d33, d31) = (370e-12, -170e-12);
    let along = input([1.0, 0.0, 0.0], 0.0, d33, [("left", GROUND), ("right", DRIVE)]);
    let across = input([0.0, 0.0, 1.0], d31, 0.0, [("bottom", GROUND), ("top", DRIVE)]);
    for (i, permittivity, shape) in
        [(along, FREE - YOUNG * d33 * d33, SIZE[1] * SIZE[2] / SIZE[0]), (across, FREE - 2.0 * YOUNG * d31 * d31, SIZE[0] * SIZE[1] / SIZE[2])]
    {
        for hz in [1e4, 7.4e4] {
            let mut g = bar(ElementKind::Hex8, hz, ETA);
            g.fixed("held", |_| true);
            let r = solve(&g, &i);
            let admittance = Complex64::new(0.0, TAU * hz) * permittivity * shape * Complex64::new(1.0, -LOSS);
            close(of(r.frames[0].electrodes[1].impedance.unwrap()), admittance.inv(), 1e-9);
            check_electrodes(&r, 1e-9);
            assert_eq!(r.frames[0].displacement.1, 0.0);
            assert!(r.warnings.is_empty(), "{:?}", r.warnings);
        }
    }
}

#[test]
fn what_has_no_answer_is_refused() {
    let g = bar(ElementKind::Hex8, 1e4, ETA);
    let good = input([1.0, 0.0, 0.0], 0.0, 370e-12, [("left", GROUND), ("right", DRIVE)]);
    let run = |i: &PiezoResponseInput, limits: Limits| solve_piezoelectric_response(&g.model, None, i, &limits).map(|r| r.frames.len());
    assert_eq!(run(&good, Limits::default()).unwrap(), 1);
    let quiet = input([1.0, 0.0, 0.0], 0.0, 370e-12, [("left", GROUND), ("right", GROUND)]);
    assert!(run(&quiet, Limits::default()).unwrap_err().to_string().contains("nothing drives"));
    for bad in [
        PiezoResponseInput { dielectric_loss: -0.1, ..good.clone() },
        PiezoResponseInput { dielectric_loss: f64::NAN, ..good.clone() },
        PiezoResponseInput { nodes: vec![9999], ..good.clone() },
    ] {
        assert!(matches!(run(&bad, Limits::default()), Err(Error::Invalid(_))), "{bad:?}");
    }
    assert!(matches!(run(&good, Limits { max_factor_entries: 10, ..Limits::default() }), Err(Error::Limit(_))));
    // A voltage that is a number whose square, in the power, is none.
    let huge = input([1.0, 0.0, 0.0], 0.0, 0.0, [("left", GROUND), ("right", ElectrodeCondition::Voltage(1e160))]);
    let e = run(&huge, Limits::default()).unwrap_err().to_string();
    assert!(e.contains("the power at 10000 Hz"), "{e}");
}
