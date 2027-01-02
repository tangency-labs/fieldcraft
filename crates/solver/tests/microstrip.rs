//! Ports of more than one medium against theory: a shielded microstrip line and a partly filled guide
//! between two ports, solved by `solve_driven`. The modes' own β is checked in `guide`'s tests.

mod common;

use std::f64::consts::PI;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::analysis::TOLERANCE;
use fieldcraft_solver::cavity::SPEED_OF_LIGHT;
use fieldcraft_solver::driven::{HYBRID, QUASI_TEM};
use fieldcraft_solver::{DrivenResult, Limits, solve_driven};
use num_complex::Complex64;

/// A box 10 mm wide and 6 mm high along z, a substrate of εᵣ 4 on its floor up to 1 mm.
const SIZE: [f64; 3] = [0.01, 0.006, 0.01];
const HEIGHT: f64 = 0.001;

struct Line {
    /// A strip 2 mm wide on the substrate, or none.
    strip: bool,
    /// Cells along the line, and the substrate's rows n, of 10 n cells across the line, or 4 n
    /// without a strip, where the field is smooth.
    cells: [usize; 2],
    order: u8,
    /// εᵣ of the substrate and of what is above it.
    eps: [f64; 2],
    hz: [f64; 2],
}

impl Line {
    fn new(nz: usize, order: u8) -> Line {
        Line { strip: true, cells: [nz, 1], order, eps: [4.0, 1.0], hz: [5e9, 5e9] }
    }

    fn build(&self) -> Grid {
        let [nz, n] = self.cells;
        // The height by rows: n to the substrate's top, then 2 n above it.
        let y_of = |s: f64| if s < 1.0 / 3.0 { 3.0 * s * HEIGHT } else { HEIGHT + (s - 1.0 / 3.0) * 1.5 * (SIZE[1] - HEIGHT) };
        let mut g = grid([if self.strip { 10 } else { 4 } * n, 3 * n, nz], ElementKind::Tet4, |p| [SIZE[0] * p[0], y_of(p[1]), SIZE[2] * p[2]]);
        let [below, above] = self.eps;
        sections(&mut g, |c| (if c[1] < HEIGHT { below } else { above }, 1.0));
        let [start_hz, stop_hz] = self.hz;
        let points = if start_hz == stop_hz { 1 } else { 2 };
        g.model.add_step(Step::new("Step", Procedure::Driven { start_hz, stop_hz, points, order: self.order }), None).unwrap();
        let mut metal: Vec<ElementFace> = (0..2).flat_map(|a| [0.0, 1.0].map(|s| (a, s))).flat_map(|(a, s)| g.faces_where(|p| p[a] == s)).collect();
        if self.strip {
            metal.extend(g.faces_where(|p| near(p[1], 1.0 / 3.0) && p[0] > 0.4 - 1e-9 && p[0] < 0.6 + 1e-9));
        }
        metal.sort_unstable_by_key(|f| (f.element, f.face));
        metal.dedup();
        g.model.add_set("metal", Set { faces: metal, ..Set::default() }).unwrap();
        g.bc("metal", BoundaryCondition::PerfectConductor { target: Target::Set("metal".into()) });
        for (port, end) in [(1, 0.0), (2, 1.0)] {
            let name = format!("port{port}");
            let faces = g.faces_where(|p| p[2] == end);
            g.model.add_set(&name, Set { faces, ..Set::default() }).unwrap();
            g.bc(&name, BoundaryCondition::WaveguidePort { target: Target::Set(name.clone()), port });
        }
        g
    }

    fn solve(&self) -> DrivenResult {
        solve_driven(&self.build().model, None, &Limits::default()).unwrap()
    }
}

fn s(r: &DrivenResult, point: usize, q: usize, p: usize) -> Complex64 {
    let [re, im] = r.points[point].s[q][p];
    Complex64::new(re, im)
}

/// S₁₁ = 0 and S₂₁ = e^{−jβL} of the port's own β: the larger of the two distances.
fn error(r: &DrivenResult, point: usize) -> f64 {
    let beta = r.points[point].beta[0].unwrap()[0];
    s(r, point, 0, 0).norm().max((s(r, point, 1, 0) - Complex64::from_polar(1.0, -beta * SIZE[2])).norm())
}

/// β of the guide without a strip: the root of (k₁/ε) tan(k₁ d) + k₂ tan(k₂ (b − d)) = 0 with
/// k₁² = ε k₀² − (π/a)² − β² and k₂² = k₀² − (π/a)² − β² < 0 (R. F. Harrington, *Time-Harmonic
/// Electromagnetic Fields*, McGraw-Hill 1961, §4-6), by bisection.
fn exact_beta(eps: f64, hz: f64) -> f64 {
    let (k0, across) = (2.0 * PI * hz / SPEED_OF_LIGHT, (PI / SIZE[0]).powi(2));
    let f = |t: f64| {
        let (k1, k2) = ((eps * k0 * k0 - across - t).sqrt(), (across + t - k0 * k0).sqrt());
        k1 / eps * (k1 * HEIGHT).tan() - k2 * (k2 * (SIZE[1] - HEIGHT)).tanh()
    };
    let (mut lo, mut hi) = ((k0 * k0 - across).max(0.0), eps * k0 * k0 - across);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if f(mid) > 0.0 { lo = mid } else { hi = mid }
    }
    lo.sqrt()
}

fn is_lossless_and_reciprocal(r: &DrivenResult) {
    for point in 0..r.points.len() {
        for p in 0..2 {
            assert!(((0..2).map(|q| s(r, point, q, p).norm_sqr()).sum::<f64>() - 1.0).abs() <= TOLERANCE);
        }
        assert!((s(r, point, 0, 1) - s(r, point, 1, 0)).norm() <= TOLERANCE, "{} {}", s(r, point, 0, 1), s(r, point, 1, 0));
    }
}

#[test]
fn a_matched_microstrip_passes_its_mode() {
    for strip in [true, false] {
        // Without the strip the filled guide's mode has a cutoff, 14.4 GHz or less.
        let hz = if strip { [2e9, 5e9] } else { [15e9, 16e9] };
        let r = Line { strip, hz, ..Line::new(6, 2) }.solve();
        assert!(r.warnings.is_empty(), "{:?}", r.warnings);
        assert!(r.ports.iter().all(|p| p.mode == if strip { QUASI_TEM } else { HYBRID }));
        assert_eq!(r.ports[0].cutoff == Some(0.0), strip);
        is_lossless_and_reciprocal(&r);
        for point in 0..2 {
            let e = error(&r, point);
            assert!(e <= 2e-2, "{e:e}");
        }
    }
}

/// The field is singular at the strip's edges, as r^-1/2, so the error falls as h there, not as the elements' order.
#[test]
fn the_error_of_a_microstrip_falls_with_the_mesh() {
    let e = [1, 2].map(|n| error(&Line { cells: [5 * n, n], ..Line::new(5, 1) }.solve(), 0));
    assert!(e[1] < e[0] / 1.5, "{e:?}");
}

/// Without the strip the field is smooth: S against the exact β, at the order of the elements' energy, h⁴.
#[test]
fn a_partly_filled_guide_has_its_exact_phase() {
    let hz = 16e9;
    let through = Complex64::from_polar(1.0, -exact_beta(4.0, hz) * SIZE[2]);
    let e = [1, 2].map(|n| {
        let r = Line { strip: false, cells: [4 * n, n], hz: [hz; 2], ..Line::new(4, 2) }.solve();
        [s(&r, 0, 0, 0).norm(), (s(&r, 0, 1, 0) - through).norm()]
    });
    for i in 0..2 {
        assert!(e[1][i] < e[0][i] / 8.0, "{e:?}");
    }
}

#[test]
fn a_second_mode_warns_and_a_frequency_below_cutoff_is_refused() {
    let r = Line { hz: [20e9, 20e9], ..Line::new(4, 2) }.solve();
    assert_eq!(r.warnings.iter().filter(|w| w.contains("carries more than quasi-TEM")).count(), 2, "{:?}", r.warnings);
    let refused = solve_driven(&Line { strip: false, ..Line::new(2, 1) }.build().model, None, &Limits::default()).unwrap_err().to_string();
    assert!(refused.contains("below the cutoff of its mode"), "{refused}");
}
