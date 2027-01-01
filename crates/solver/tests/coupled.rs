//! Coupled strips against theory: two strips in a shield between two ports of two TEM modes,
//! solved by `solve_driven` and compared with the closed forms of a TEM line (D. M. Pozar,
//! *Microwave Engineering*, 4th ed., Wiley 2012, §3.1, ch. 2 and §7.6). The modes' own fields
//! and impedances are checked in `tem`'s tests.

mod common;

use std::f64::consts::PI;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::analysis::TOLERANCE;
use fieldcraft_solver::cavity::SPEED_OF_LIGHT;
use fieldcraft_solver::driven::{TEM_EVEN, TEM_ODD};
use fieldcraft_solver::{DrivenResult, Limits, solve_driven};
use num_complex::Complex64;

/// The line's length along z, and the wavenumber in vacuum of the tests (1/m): a third of the
/// shield's own first cutoff, π over its width of 2.2 m.
const L: f64 = 2.0;
const K0: f64 = 0.5;

/// A shield 1 m high round strips of `widths`, 0.2 m apart and 0.5 m from its side walls.
struct Line {
    widths: Vec<f64>,
    /// Strips of a third of the height, or none.
    thick: bool,
    /// Cells across each strip and each gap, and along the line.
    cells: [usize; 2],
    order: u8,
    /// εᵣ by an element's centroid's z.
    eps: fn(f64) -> f64,
    k0: f64,
}

impl Line {
    fn new(cells: [usize; 2], order: u8) -> Line {
        Line { widths: vec![0.5, 0.5], thick: false, cells, order, eps: |_| 1.0, k0: K0 }
    }

    fn build(&self) -> Grid {
        let [n, nz] = self.cells;
        let mut xs = vec![0.0, 0.5];
        for (i, w) in self.widths.iter().enumerate() {
            let gap = if i + 1 == self.widths.len() { 0.5 } else { 0.2 };
            let x = xs[xs.len() - 1];
            xs.extend([x + w, x + w + gap]);
        }
        let parts = xs.len() - 1;
        let rows = if self.thick { 3 } else { 2 };
        let x_of = |s: f64| {
            let at = s * parts as f64;
            let i = (at.floor() as usize).min(parts - 1);
            xs[i] + (at - i as f64) * (xs[i + 1] - xs[i])
        };
        let mut g = grid([parts * n, rows * n, nz], ElementKind::Tet4, |p| [x_of(p[0]), p[1], L * p[2]]);
        sections(&mut g, |c| ((self.eps)(c[2]), 1.0));
        let f = self.k0 * SPEED_OF_LIGHT / (2.0 * PI);
        g.model.add_step(Step::new("Step", Procedure::Driven { start_hz: f, stop_hz: f, points: 1, order: self.order }), None).unwrap();

        // The shield, then each strip: a sheet midway up, or the surface of a box whose inside no
        // wave reaches.
        let (low, high) = if self.thick { (1.0 / 3.0, 2.0 / 3.0) } else { (0.5, 0.5) };
        let mut metal: Vec<ElementFace> = (0..2).flat_map(|a| [0.0, 1.0].map(|s| (a, s))).flat_map(|(a, s)| g.faces_where(|p| p[a] == s)).collect();
        let mut ends = Vec::new();
        for i in 0..self.widths.len() {
            let (from, to) = ((2 * i + 1) as f64 / parts as f64, (2 * i + 2) as f64 / parts as f64);
            let inside = |p: [f64; 3]| p[0] > from - 1e-9 && p[0] < to + 1e-9 && p[1] > low - 1e-9 && p[1] < high + 1e-9;
            for y in [low, high] {
                metal.extend(g.faces_where(|p| inside(p) && near(p[1], y)));
            }
            for x in [from, to] {
                metal.extend(g.faces_where(|p| inside(p) && near(p[0], x)));
            }
            ends.extend(g.faces_where(|p| inside(p) && (p[2] == 0.0 || p[2] == 1.0)));
        }
        metal.sort_unstable_by_key(|f| (f.element, f.face));
        metal.dedup();
        g.model.add_set("metal", Set { faces: metal, ..Set::default() }).unwrap();
        g.bc("metal", BoundaryCondition::PerfectConductor { target: Target::Set("metal".into()) });
        for (port, end) in [(1, 0.0), (2, 1.0)] {
            let name = format!("port{port}");
            let faces = g.faces_where(|p| p[2] == end).into_iter().filter(|f| !ends.contains(f)).collect();
            g.model.add_set(&name, Set { faces, ..Set::default() }).unwrap();
            g.bc(&name, BoundaryCondition::WaveguidePort { target: Target::Set(name.clone()), port });
        }
        g
    }

    fn solve(&self) -> DrivenResult {
        solve_driven(&self.build().model, None, &Limits::default()).unwrap()
    }
}

/// S's rows and columns: port 1's even and odd mode, then port 2's.
fn s(r: &DrivenResult) -> [[Complex64; 4]; 4] {
    assert_eq!(r.points[0].s.len(), 4);
    std::array::from_fn(|q| std::array::from_fn(|p| Complex64::new(r.points[0].s[q][p][0], r.points[0].s[q][p][1])))
}

/// The largest distance of an entry of S from that of two lines side by side, each of reflection
/// `s11` and transmission `s21`, with nothing between the even mode and the odd one.
fn error(r: &DrivenResult, s11: Complex64, s21: Complex64) -> f64 {
    let exact = |q: usize, p: usize| match (q % 2 == p % 2, q / 2 == p / 2) {
        (false, _) => Complex64::new(0.0, 0.0),
        (true, true) => s11,
        (true, false) => s21,
    };
    let s = s(r);
    (0..16).map(|i| (s[i / 4][i % 4] - exact(i / 4, i % 4)).norm()).fold(0.0, f64::max)
}

/// S = Sᵀ, and every wave's power leaves through the ports.
fn is_lossless_and_reciprocal(r: &DrivenResult) {
    let s = s(r);
    for p in 0..4 {
        assert!(((0..4).map(|q| s[q][p].norm_sqr()).sum::<f64>() - 1.0).abs() <= TOLERANCE, "{s:?}");
        assert!((0..4).all(|q| (s[q][p] - s[p][q]).norm() <= TOLERANCE), "{s:?}");
    }
}

fn through(k: f64) -> Complex64 {
    Complex64::from_polar(1.0, -k)
}

/// Even and odd modes of equal strips, and the pair of unequal ones and of thick ones. Each bound
/// is its mesh's own error, measured and rounded up ([`the_error_falls_with_the_mesh`]).
#[test]
fn a_matched_line_passes_both_modes() {
    for (widths, thick, bound) in [(vec![0.5, 0.5], false, 5.8e-3), (vec![0.3, 0.7], false, 6.4e-3), (vec![0.5, 0.5], true, 1.8e-3)] {
        let r = Line { widths, thick, ..Line::new([2, 4], 2) }.solve();
        assert!(r.warnings.is_empty(), "{:?}", r.warnings);
        let modes: Vec<(u32, &str)> = r.ports.iter().map(|p| (p.port, p.mode.as_str())).collect();
        assert_eq!(modes, [(1, TEM_EVEN), (1, TEM_ODD), (2, TEM_EVEN), (2, TEM_ODD)]);
        assert!(r.points[0].beta.iter().all(|b| b.is_some_and(|b| (b[0] / K0 - 1.0).abs() <= TOLERANCE && b[1] == 0.0)));
        is_lossless_and_reciprocal(&r);
        let e = error(&r, Complex64::new(0.0, 0.0), through(K0 * L));
        assert!(e <= bound, "{e:e}");
    }
}

/// A slab of εᵣ over the line's middle half: a section of impedance Z₀ / √εᵣ and wavenumber
/// k₀ √εᵣ (Pozar eq. 2.44), the same for both modes.
#[test]
fn a_slab_reflects_both_modes_as_their_line_section() {
    let r = Line { eps: |z| if z > 0.25 * L && z < 0.75 * L { 4.0 } else { 1.0 }, ..Line::new([2, 8], 2) }.solve();
    is_lossless_and_reciprocal(&r);
    // Γ of the step from 1 to 1 / √εᵣ, and the slab's reflections summed.
    let (gamma, t) = (-1.0 / 3.0, through(2.0 * K0 * L / 2.0));
    let outside = through(K0 * L / 2.0);
    let round = 1.0 - gamma * gamma * t * t;
    let (s11, s21) = (gamma * (1.0 - t * t) / round * outside, (1.0 - gamma * gamma) * t / round * outside);
    let e = error(&r, s11, s21);
    assert!(e <= 8.1e-3, "{e:e}");
}

/// The error falls as the cells' length, across the line and along it: the field goes as r^-1/2 at
/// a thin strip's edge (J. Meixner, *The behavior of electromagnetic fields at edges*, IEEE Trans.
/// Antennas Propag. 20(4):442–446, 1972), so its own error falls as h^1/2 on uniform cells, and
/// that of S, quadratic in it, as h.
#[test]
fn the_error_falls_with_the_mesh() {
    let e = [1, 2, 4].map(|n| error(&Line::new([n, 4 * n], 1).solve(), Complex64::new(0.0, 0.0), through(K0 * L)));
    assert!(e[1] < e[0] / 1.8 && e[2] < e[1] / 1.8, "{e:?}");
}

#[test]
fn a_third_mode_warns_and_a_third_strip_is_refused() {
    let r = Line { k0: 2.0, ..Line::new([1, 4], 2) }.solve();
    let warnings: Vec<&String> = r.warnings.iter().filter(|w| w.contains("carries more than TEM even and TEM odd")).collect();
    // Once a port, not once a mode.
    assert_eq!(warnings.len(), 2, "{:?}", r.warnings);
    let refused =
        solve_driven(&Line { widths: vec![0.5; 3], ..Line::new([1, 2], 1) }.build().model, None, &Limits::default()).unwrap_err().to_string();
    assert!(refused.contains("`port1`") && refused.contains("3 conductors inside its shield"), "{refused}");
}

/// The ports' dense blocks count against the factor's cap, once a port: its two modes share their entries.
#[test]
fn a_ports_block_counts_against_the_factors_cap() {
    let g = Line::new([1, 2], 1).build();
    let limits = Limits { max_factor_entries: 5_000, ..Limits::default() };
    let message = solve_driven(&g.model, None, &limits).unwrap_err().to_string();
    assert!(message.contains("dense blocks"), "{message}");
}
