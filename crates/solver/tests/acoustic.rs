//! Acoustic cavity modes ([`fieldcraft_solver::acoustic`]) against closed forms.
//!
//! - **A rigid box** (H. Kuttruff, *Room Acoustics*, 5th ed., Spon 2009, ch. 3): k² = (lπ/a)² + (mπ/b)² + (nπ/d)², f = ck/2π.
//! - **The same box on a mesh of bricks.** p = Π cos(k_a x_a) is an eigenvector of the discrete
//!   problem too, its matrices being tensor products of the line's, so each term is exactly
//!   (6/h²)(1 − cos kh)/(2 + cos kh) (T. J. R. Hughes, *The Finite Element Method*, Dover 2000,
//!   ch. 7, the consistent mass on linear elements).
//! - **A pipe open at one end**: a quarter wave and its odd multiples, k = (n + ½)π/L; open at
//!   both, k = nπ/L with no uniform pressure.
//! - **A rigid sphere**: p = j₁(kr) cos θ about any of three axes, with j₁′(ka) = 0, that is
//!   tan x = 2x/(2 − x²), whose lowest root is ka = 2.081 576 (A. D. Pierce, *Acoustics*, 3rd ed.,
//!   Springer 2019, for the spherical wave functions).

mod common;

use std::f64::consts::{PI, TAU};

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::acoustic::{AcousticInput, AcousticResult, MAX_MODES, solve_acoustic_modes};
use fieldcraft_solver::{Error, Limits};

const C: f64 = 343.0;
const SIDES: [f64; 3] = [1.0, 0.8, 0.55];

fn input(modes: usize) -> AcousticInput {
    AcousticInput { sound_speed: C, modes, region: None, open: Vec::new() }
}

fn solve(m: &Model, i: &AcousticInput) -> AcousticResult {
    solve_acoustic_modes(m, i, &Limits::default()).unwrap()
}

fn room(cells: [usize; 3], kind: ElementKind) -> Grid {
    grid(cells, kind, |p| [0, 1, 2].map(|k| SIDES[k] * p[k]))
}

/// The lowest `count` frequencies whose squared wavenumbers are a term per axis each, `term(axis, index)`.
fn lowest(count: usize, term: impl Fn(usize, usize) -> f64) -> Vec<f64> {
    let mut all = Vec::new();
    for l in 0..5 {
        for m in 0..5 {
            for n in 0..5 {
                all.push(C / TAU * (term(0, l) + term(1, m) + term(2, n)).sqrt());
            }
        }
    }
    all.sort_by(f64::total_cmp);
    all.into_iter().filter(|f| *f > 0.0).take(count).collect()
}

fn close(r: &AcousticResult, want: &[f64], tolerance: f64) {
    assert_eq!(r.modes.len(), want.len());
    for (m, w) in r.modes.iter().zip(want) {
        assert!((m.frequency / w - 1.0).abs() < tolerance, "{} vs {w}", m.frequency);
    }
}

#[test]
fn a_box_of_bricks_has_its_discrete_modes_exactly() {
    let cells = [6, 5, 5];
    let g = room(cells, ElementKind::Hex8);
    let r = solve(&g.model, &input(8));
    let want = lowest(8, |a, i| {
        let h = SIDES[a] / cells[a] as f64;
        let cos = (i as f64 * PI / cells[a] as f64).cos();
        6.0 / (h * h) * (1.0 - cos) / (2.0 + cos)
    });
    close(&r, &want, 1e-7);
    assert_eq!((r.uniform, r.nodes.len()), (1, 7 * 6 * 6));
    assert!((r.volume / SIDES.iter().product::<f64>() - 1.0).abs() < 1e-12);
    // The lowest runs along the longest side: cos(πx/a), its largest value 1 on an end wall.
    let mode = &r.modes[0];
    let sign = if mode.pressure[0] > 0.0 { 1.0 } else { -1.0 };
    for (n, p) in r.nodes.iter().zip(&mode.pressure) {
        assert!((p - sign * (PI * g.param[n][0]).cos()).abs() < 1e-6, "node {n}: {p}");
    }
    assert_eq!(mode.pressure.len(), r.nodes.len());
    assert!((mode.wavelength / (C / mode.frequency) - 1.0).abs() < 1e-14);
    // Twelve nodes to the wavelength of 2 along x, over the longest edge, 1/6.
    assert!((mode.nodes_per_wavelength - 12.0).abs() < 0.3, "{}", mode.nodes_per_wavelength);
    assert!(r.warnings.iter().any(|w| w.contains("coarse for mode 2")), "{:?}", r.warnings);
}

#[test]
fn quadratic_elements_have_the_boxes_frequencies() {
    let want = lowest(6, |a, i| (i as f64 * PI / SIDES[a]).powi(2));
    for kind in [ElementKind::Hex20, ElementKind::Tet10] {
        close(&solve(&room([5, 4, 3], kind).model, &input(6)), &want, 3e-3);
    }
}

/// Halving linear elements divides the error by four.
#[test]
fn linear_elements_converge_at_second_order() {
    let exact = C / (2.0 * SIDES[0]);
    for kind in [ElementKind::Tet4, ElementKind::Wedge6] {
        let error = |n: usize| solve(&room([2 * n, n, n], kind).model, &input(1)).modes[0].frequency / exact - 1.0;
        let (coarse, fine) = (error(3), error(6));
        assert!(coarse > fine && fine > 0.0 && (3.4..4.4).contains(&(coarse / fine)), "{kind:?}: {coarse} then {fine}");
    }
}

#[test]
fn open_ends_make_quarter_and_half_waves() {
    let mut g = grid([12, 1, 1], ElementKind::Hex20, |p| [p[0], 0.05 * p[1], 0.05 * p[2]]);
    g.face_set("left", |p| p[0] == 0.0);
    g.node_set("right", |p| p[0] == 1.0);
    let one = solve(&g.model, &AcousticInput { open: vec!["left".into()], ..input(3) });
    close(&one, &[0.25 * C, 0.75 * C, 1.25 * C], 1e-3);
    assert_eq!(one.uniform, 0);
    assert_eq!(one.modes[0].pressure.len(), one.nodes.len());
    for (n, p) in one.nodes.iter().zip(&one.modes[0].pressure) {
        assert!((p - (0.5 * PI * g.param[n][0]).sin()).abs() < 1e-3, "node {n}: {p}");
    }
    let both = solve(&g.model, &AcousticInput { open: vec!["left".into(), "right".into()], ..input(3) });
    close(&both, &[0.5 * C, C, 1.5 * C], 1e-3);
}

/// The cube mapped smoothly onto the ball of radius 1, its faces onto the sphere:
/// x √(1 − y²/2 − z²/2 + y²z²/3) and its like, whose squares add up to 1 where one of x, y, z is ±1.
#[test]
fn a_sphere_has_its_three_equal_lowest_modes() {
    let ball = |p: [f64; 3]| {
        let [x, y, z] = p.map(|v| 2.0 * v - 1.0);
        let along = |x: f64, y: f64, z: f64| x * (1.0 - 0.5 * (y * y + z * z) + y * y * z * z / 3.0).sqrt();
        [along(x, y, z), along(y, z, x), along(z, x, y)]
    };
    let r = solve(&grid([4, 4, 4], ElementKind::Hex20, ball).model, &input(3));
    assert_eq!(r.modes.len(), 3);
    for m in &r.modes {
        let ka = TAU * m.frequency / C;
        assert!((ka / 2.081_576 - 1.0).abs() < 2e-3, "{ka}");
    }
}

/// The middle of a pipe left out: two equal closed parts, each with its uniform pressure and the
/// same modes twice; a region of one part has them once.
#[test]
fn separate_parts_ring_on_their_own() {
    let mut g = grid([9, 1, 1], ElementKind::Hex8, |p| [p[0], 0.05 * p[1], 0.05 * p[2]]);
    let part = |g: &Grid, low: f64, high: f64| -> Vec<u32> {
        let inside = |e: &Element| e.nodes.iter().all(|n| (low - 1e-9..=high + 1e-9).contains(&g.param[n][0]));
        g.model.elements().iter().filter(|(_, e)| inside(e)).map(|(l, _)| *l).collect()
    };
    let (left, right) = (part(&g, 0.0, 1.0 / 3.0), part(&g, 2.0 / 3.0, 1.0));
    assert_eq!((left.len(), right.len()), (3, 3));
    g.model.add_set("left", Set { elements: left.clone(), ..Set::default() }).unwrap();
    g.model.add_set("ends", Set { elements: [left, right].concat(), ..Set::default() }).unwrap();
    let both = solve(&g.model, &AcousticInput { region: Some("ends".into()), ..input(4) });
    let one = solve(&g.model, &AcousticInput { region: Some("left".into()), ..input(2) });
    assert_eq!((both.uniform, one.uniform), (2, 1));
    assert!(both.warnings.iter().any(|w| w.contains("2 parts")), "{:?}", both.warnings);
    assert!(!both.warnings.iter().any(|w| w.contains("were found")), "{:?}", both.warnings);
    assert_eq!((one.modes.len(), both.modes.len()), (2, 4));
    let twice: Vec<f64> = one.modes.iter().flat_map(|m| [m.frequency; 2]).collect();
    close(&both, &twice, 1e-7);
}

#[test]
fn what_is_no_cavity_is_refused() {
    let mut g = room([2, 2, 2], ElementKind::Hex8);
    g.node_set("every", |_| true);
    let run = |m: &Model, i: AcousticInput, limits: Limits| solve_acoustic_modes(m, &i, &limits).map(|r| r.modes.len());
    let bad = [
        AcousticInput { sound_speed: 0.0, ..input(1) },
        AcousticInput { sound_speed: f64::NAN, ..input(1) },
        input(0),
        input(MAX_MODES + 1),
        AcousticInput { region: Some("none".into()), ..input(1) },
        AcousticInput { region: Some("every".into()), ..input(1) },
        AcousticInput { open: vec!["none".into()], ..input(1) },
        AcousticInput { open: vec!["every".into()], ..input(1) },
    ];
    for i in bad {
        assert!(run(&g.model, i.clone(), Limits::default()).is_err(), "{i:?}");
    }
    assert!(run(&Model::default(), input(1), Limits::default()).is_err());
    assert!(matches!(run(&g.model, input(1), Limits { max_dofs: 5, ..Limits::default() }), Err(Error::Limit(_))));
    assert!(matches!(run(&g.model, input(1), Limits { max_factor_entries: 5, ..Limits::default() }), Err(Error::Limit(_))));
    // Fewer modes than asked for: 27 pressures, one of them uniform.
    let r = solve(&g.model, &input(100));
    assert_eq!(r.modes.len(), 26);
    assert!(r.warnings.iter().any(|w| w.contains("26 of the 100")), "{:?}", r.warnings);
}
