//! Coaxial lines against theory: lines built in code between two TEM ports, solved by
//! `solve_driven` and compared with the closed forms of D. M. Pozar, *Microwave Engineering*,
//! 4th ed., Wiley 2012 (§2.2 and §3.5 for the line, ch. 2 for a section of another medium).

mod common;

use std::collections::BTreeMap;
use std::f64::consts::PI;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::analysis::TOLERANCE;
use fieldcraft_solver::cavity::{SPEED_OF_LIGHT, VACUUM_PERMEABILITY};
use fieldcraft_solver::{DrivenAsked, DrivenResult, Limits, solve_driven, solve_driven_asking};
use num_complex::Complex64;

/// The radii of the inner and the outer conductor and the line's length (metres), its axis z.
const A: f64 = 1.0;
const B: f64 = 2.3;
const L: f64 = 4.0;

/// Half of TE₁₁'s cutoff by its estimate k_c = 2 / (a + b) (Pozar §3.5), in vacuum.
fn test_frequency() -> f64 {
    0.5 * SPEED_OF_LIGHT * 2.0 / (A + B) / (2.0 * PI)
}

/// A line of `cells` along the radius, round the axis and along it, εᵣ of each element by its
/// centroid's z, ports 1 and 2 on its ends, `metal` on both conductors.
fn line(cells: [usize; 3], order: u8, eps: impl Fn(f64) -> f64, metal: Option<f64>, (start, stop, points): (f64, f64, u32)) -> Grid {
    let [nr, nt, nz] = cells;
    let mut g = Grid { model: Model::default(), param: BTreeMap::new(), kind: ElementKind::Tet4 };
    let label = |i: usize, j: usize, k: usize| (1 + i + (nr + 1) * ((j % nt) + nt * k)) as u32;
    for (i, j, k) in (0..=nz).flat_map(|k| (0..nt).flat_map(move |j| (0..=nr).map(move |i| (i, j, k)))) {
        // Radii in geometric progression: the field falls as 1 / r.
        let (s, z) = (i as f64 / nr as f64, k as f64 / nz as f64);
        let (r, angle) = (A * (B / A).powf(s), 2.0 * PI * j as f64 / nt as f64);
        g.model.set_node(label(i, j, k), [r * angle.cos(), r * angle.sin(), L * z]).unwrap();
        g.param.insert(label(i, j, k), [s, j as f64 / nt as f64, z]);
    }
    let mut regions: BTreeMap<u64, Vec<u32>> = BTreeMap::new();
    let mut next = 1;
    for (i, j, k) in (0..nz).flat_map(|k| (0..nt).flat_map(move |j| (0..nr).map(move |i| (i, j, k)))) {
        // Six tetrahedra round each cell's main diagonal (Kuhn), the same in every cell, so the
        // cells also join where the ring closes.
        for (perm, even) in [([0, 1, 2], true), ([0, 2, 1], false), ([1, 0, 2], false), ([1, 2, 0], true), ([2, 0, 1], true), ([2, 1, 0], false)] {
            let mut v = [[i, j, k]; 4];
            for s in 0..3 {
                v[s + 1] = v[s];
                v[s + 1][perm[s]] += 1;
            }
            if !even {
                v.swap(1, 2);
            }
            g.model.set_element(next, ElementKind::Tet4, v.map(|[i, j, k]| label(i, j, k)).to_vec()).unwrap();
            let z = L * v.iter().map(|c| c[2] as f64).sum::<f64>() / (4 * nz) as f64;
            regions.entry(eps(z).to_bits()).or_default().push(next);
            next += 1;
        }
    }
    for (i, (eps, elements)) in regions.into_iter().enumerate() {
        let (set, name) = (format!("region{i}"), format!("medium{i}"));
        let em = Electromagnetic { permittivity: f64::from_bits(eps), permeability: 1.0, magnetization: [0.0, 0.0] };
        g.model.add_set(&set, Set { elements, ..Set::default() }).unwrap();
        g.model.add_material(&name, Material { electromagnetic: Some(em), ..Material::default() }).unwrap();
        g.model
            .add_section(&name, Section { set, material: name.clone(), kind: SectionKind::Solid {}, formulation: full(), reference_point: None })
            .unwrap();
    }
    g.model.add_step(Step::new("Step", Procedure::Driven { start_hz: start, stop_hz: stop, points, order }), None).unwrap();
    for (name, s) in [("inner", 0.0), ("outer", 1.0)] {
        g.face_set(name, |p| p[0] == s);
        let target = Target::Set(name.into());
        g.bc(
            name,
            match metal {
                None => BoundaryCondition::PerfectConductor { target },
                Some(conductivity) => BoundaryCondition::Conductor { target, conductivity, permeability: 1.0 },
            },
        );
    }
    for (port, end) in [(1, 0.0), (2, 1.0)] {
        let name = format!("port{port}");
        g.face_set(&name, |p| p[2] == end);
        g.bc(&name, BoundaryCondition::WaveguidePort { target: Target::Set(name.clone()), port });
    }
    g
}

fn vacuum(_: f64) -> f64 {
    1.0
}

fn solve(g: &Grid) -> DrivenResult {
    solve_driven(&g.model, None, &Limits::default()).unwrap()
}

fn s(r: &DrivenResult, q: usize, p: usize) -> Complex64 {
    let [re, im] = r.points[0].s[q][p];
    Complex64::new(re, im)
}

/// Equal to a frozen value to the solver's tolerance: the solve is deterministic, and a change
/// to it shows here before it shows against theory.
fn frozen(value: f64, frozen: f64) {
    assert!((value - frozen).abs() <= TOLERANCE * frozen.abs().max(1.0), "{value:e} against the frozen {frozen:e}");
}

/// Within `error` of theory, relatively: `error` is the frozen mesh's own error, measured and
/// rounded up in its second digit ([`the_errors_fall_with_the_mesh`] shows it falls with the mesh).
fn within(value: f64, exact: f64, error: f64) {
    assert!((value / exact - 1.0).abs() <= error, "{value:e} against {exact:e}: beyond the frozen mesh's error {error}");
}

/// S₂₁'s phase −βL against the exact one, relatively, by the turn nearest it.
fn phase_error(s21: Complex64, exact: f64) -> f64 {
    let off = (-s21.arg() - exact).rem_euclid(2.0 * PI);
    off.min(2.0 * PI - off) / exact
}

/// A matched line at half its next cutoff: |S₁₁| and S₂₁'s phase error.
fn matched(n: usize, order: u8) -> (f64, f64) {
    let r = solve(&line([n, 8 * n, 3 * n], order, vacuum, None, (test_frequency(), test_frequency(), 1)));
    (s(&r, 0, 0).norm(), phase_error(s(&r, 1, 0), 2.0 * PI * test_frequency() / SPEED_OF_LIGHT * L))
}

#[test]
fn a_matched_line_passes_its_mode_with_the_phase_of_its_length() {
    let r = solve(&line([2, 12, 6], 2, vacuum, None, (test_frequency(), test_frequency(), 1)));
    assert!(r.warnings.is_empty(), "{:?}", r.warnings);
    let k0 = 2.0 * PI * test_frequency() / SPEED_OF_LIGHT;
    for p in &r.ports {
        assert_eq!((p.mode.as_str(), p.cutoff), ("TEM", Some(0.0)));
        // The next mode is TE₁₁, whose k_c is near 2 / (a + b) (Pozar §3.5; exactly in `tem`'s tests).
        assert!((p.next_cutoff.unwrap() / (2.0 * test_frequency()) - 1.0).abs() < 0.05, "{} {}", p.next_cutoff.unwrap(), 2.0 * test_frequency());
    }
    // β = k₀, with no cutoff.
    assert!(r.points[0].beta.iter().all(|b| b.is_some_and(|b| (b[0] / k0 - 1.0).abs() <= TOLERANCE && b[1] == 0.0)));
    let (s11, s21, s12) = (s(&r, 0, 0), s(&r, 1, 0), s(&r, 0, 1));
    // Lossless and reciprocal to rounding.
    assert!((s11.norm_sqr() + s21.norm_sqr() - 1.0).abs() <= TOLERANCE, "{s11} {s21}");
    assert!((s12 - s21).norm() <= TOLERANCE, "{s12} against {s21}");
    // Matched: nothing reflects but the mesh, and S21 = e^{−jβL}.
    frozen(s11.norm(), 1.036_352_583_233_332_4e-3);
    assert!(phase_error(s21, k0 * L) <= 8.8e-4, "{s21}");
}

/// The mesh's reflection and phase error fall as it is refined, at both orders: by at least the
/// h² of first-order elements.
#[test]
fn the_errors_fall_with_the_mesh() {
    for order in [1, 2] {
        let ((r1, p1), (r2, p2)) = (matched(1, order), matched(2, order));
        assert!(r2 < r1 / 3.0 && p2 < p1 / 3.0, "order {order}: |S11| {r1:e} → {r2:e}, phase {p1:e} → {p2:e}");
    }
}

/// An off-centre line along x, away from the origin, is matched too: TEM needs no symmetry, only
/// two conductors. Its errors fall with the mesh as a centred line's do.
#[test]
fn an_off_centre_line_along_another_axis_is_matched() {
    let k0 = 2.0 * PI * test_frequency() / SPEED_OF_LIGHT;
    let errors = |n: usize| {
        let mut g = line([n, 8 * n, 3 * n], 2, vacuum, None, (test_frequency(), test_frequency(), 1));
        let nodes: Vec<(u32, [f64; 3])> = g.model.nodes().iter().map(|(label, node)| (*label, node.xyz)).collect();
        for (label, [x, y, z]) in nodes {
            // The inner conductor moved by half the gap, the outer one kept.
            let x = x + 0.5 * (B - x.hypot(y));
            g.model.set_node(label, [z + 3.0, x - 4.0, y + 5.0]).unwrap();
        }
        let r = solve(&g);
        assert!(r.ports.iter().all(|p| p.mode == "TEM"));
        (s(&r, 0, 0).norm(), phase_error(s(&r, 1, 0), k0 * L))
    };
    let ((r1, p1), (r2, p2)) = (errors(1), errors(2));
    assert!(r2 < r1 / 3.0 && p2 < p1 / 3.0, "|S11| {r1:e} → {r2:e}, phase {p1:e} → {p2:e}");
}

/// Walls of σ take 1 − e^{−2 α L} of the power, α = R_s (1/a + 1/b) / (2 η ln(b/a)) (Pozar §2.2,
/// α = R / (2 Z₀) with the line's R = R_s (1/a + 1/b) / 2π): the share absorbed, and that.
fn loss(cells: [usize; 3]) -> (f64, f64) {
    let sigma = 1.0e4;
    let r = solve(&line(cells, 2, vacuum, Some(sigma), (test_frequency(), test_frequency(), 1)));
    let rs = (2.0 * PI * test_frequency() * VACUUM_PERMEABILITY / (2.0 * sigma)).sqrt();
    let eta = VACUUM_PERMEABILITY * SPEED_OF_LIGHT;
    let alpha = rs * (1.0 / A + 1.0 / B) / (2.0 * eta * (B / A).ln());
    (r.points[0].absorbed[0].unwrap(), 1.0 - (-2.0 * alpha * L).exp())
}

/// The losses take the tangential H on the walls, whose error falls as h²: 4.9 % on the first
/// mesh here, and a quarter of it, to a tenth, on one of half the cells' size.
#[test]
fn lossy_conductors_absorb_what_the_lines_resistance_gives() {
    let ((coarse, exact), (fine, _)) = (loss([1, 8, 3]), loss([2, 16, 6]));
    let (e1, e2) = (coarse / exact - 1.0, fine / exact - 1.0);
    frozen(fine, 1.448_496_369_231_278e-3);
    within(fine, exact, 0.049);
    assert!(e2.abs() < e1.abs() / 3.6, "{e1:e} → {e2:e}");
}

/// The TEM mode's H falls as 1/r, so the loss per length ½ R_s |H|² 2πr falls as 1/r too: of one
/// metal, the inner conductor takes b/a times the outer's power (Pozar §2.2, the two terms of the
/// line's R = R_s (1/a + 1/b) / 2π). Swapping the two would keep the total and fail here. The
/// two add up to what the S-matrix leaves, from either port.
#[test]
fn the_inner_conductor_takes_more_of_the_loss_by_the_radii() {
    let g = line([2, 16, 6], 2, vacuum, Some(1.0e4), (test_frequency(), test_frequency(), 1));
    let r = solve_driven_asking(&g.model, None, &Limits::default(), DrivenAsked { wall_losses: true, ..DrivenAsked::default() }).unwrap();
    let walls = r.walls.as_ref().unwrap();
    assert_eq!(walls.conductors, ["inner", "outer"]);
    for (port, losses) in r.points[0].wall_losses.iter().enumerate() {
        let losses = losses.as_ref().unwrap();
        assert_eq!((losses.faces.len(), losses.radiated), (walls.faces.len(), 0.0));
        let of = |c: u32| walls.faces.iter().zip(&losses.faces).filter(|(f, _)| f.conductor == c).map(|(_, x)| x).sum::<f64>();
        let (inner, outer) = (of(0), of(1));
        let absorbed = r.points[0].absorbed[port].unwrap();
        assert!((inner + outer - absorbed).abs() <= TOLERANCE, "{inner:e} + {outer:e} against {absorbed:e}");
        // The mesh's error on the total is 4.9 % at most here (above); the split's is of its order.
        assert!((inner / outer / (B / A) - 1.0).abs() < 0.1, "port {port}: {}", inner / outer);
    }
}

/// A dielectric bead over the line's middle third: a section of impedance Z₀ / √εᵣ and
/// wavenumber k₀ √εᵣ (Pozar eq. 2.44 for its input impedance).
#[test]
fn a_dielectric_bead_reflects_as_its_line_section() {
    let eps = 2.25;
    let r = solve(&line([2, 12, 12], 2, |z| if z > L / 3.0 && z < 2.0 * L / 3.0 { eps } else { 1.0 }, None, (test_frequency(), test_frequency(), 1)));
    let k = 2.0 * PI * test_frequency() / SPEED_OF_LIGHT * eps.sqrt();
    let (z1, z2) = (1.0, 1.0 / eps.sqrt());
    let t = Complex64::new(0.0, (k * L / 3.0).tan());
    let zin = z2 * (z1 + z2 * t) / (z2 + z1 * t);
    let gamma = ((zin - z1) / (zin + z1)).norm();
    let (s11, s21) = (s(&r, 0, 0).norm(), s(&r, 1, 0).norm());
    frozen(s11, 2.300_282_633_844_420_4e-1);
    frozen(s21, 9.731_839_487_190_153e-1);
    within(s11, gamma, 4.0e-3);
    within(s21, (1.0 - gamma * gamma).sqrt(), 2.3e-4);
    // S21 of the bead's ABCD matrix (Pozar tables 4.1 and 4.2), e^{−jk₀L/3} on each side of it.
    let theta = k * L / 3.0;
    let through = Complex64::new(2.0 * theta.cos(), (z2 + 1.0 / z2) * theta.sin()).arg() + 2.0 / 3.0 * k / eps.sqrt() * L;
    assert!(phase_error(s(&r, 1, 0), through) <= 1.1e-3, "{}", s(&r, 1, 0));
}

/// A line filled with a medium: β = k₀ √εᵣ, and the next cutoff falls by √εᵣ.
#[test]
fn a_filled_line_is_slower() {
    let (empty, filled) = (
        solve(&line([1, 8, 3], 1, vacuum, None, (test_frequency(), test_frequency(), 1))),
        solve(&line([1, 8, 3], 1, |_| 4.0, None, (test_frequency() / 2.0, test_frequency() / 2.0, 1))),
    );
    assert!((filled.points[0].beta[0].unwrap()[0] / empty.points[0].beta[0].unwrap()[0] - 1.0).abs() <= TOLERANCE);
    assert!((2.0 * filled.ports[0].next_cutoff.unwrap() / empty.ports[0].next_cutoff.unwrap() - 1.0).abs() <= TOLERANCE);
}

/// A medium of μᵣ = 4 has the β, the next cutoff and the S-matrix of one of εᵣ = 4: with ν = 1/μᵣ the
/// whole system, the ports' terms with it, is that of εᵣ = 4 over 4.
#[test]
fn a_magnetic_filling_solves_as_its_dielectric_twin() {
    let sweep = (test_frequency() / 2.0, test_frequency() / 2.0, 1);
    let dielectric = solve(&line([1, 8, 3], 2, |_| 4.0, None, sweep));
    let mut g = line([1, 8, 3], 2, vacuum, None, sweep);
    let magnetic = Electromagnetic { permittivity: 1.0, permeability: 4.0, magnetization: [0.0, 0.0] };
    g.model.replace_material("medium0", Material { electromagnetic: Some(magnetic), ..Material::default() }).unwrap();
    let magnetic = solve(&g);
    let k0 = 2.0 * PI * sweep.0 / SPEED_OF_LIGHT;
    assert!((magnetic.points[0].beta[0].unwrap()[0] / (2.0 * k0) - 1.0).abs() <= TOLERANCE);
    assert!((magnetic.ports[0].next_cutoff.unwrap() / dielectric.ports[0].next_cutoff.unwrap() - 1.0).abs() <= TOLERANCE);
    for (q, p) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
        assert!((s(&magnetic, q, p) - s(&dielectric, q, p)).norm() <= TOLERANCE, "S{q}{p}");
    }
}

/// Half of port 1 over one medium and half over another: its mode is no longer TEM.
#[test]
fn a_port_over_two_media_is_refused() {
    let mut g = line([1, 8, 2], 1, vacuum, None, (test_frequency(), test_frequency(), 1));
    let elements = g.model.set("region0").unwrap().elements.clone();
    let (lower, upper): (Vec<u32>, Vec<u32>) = elements.iter().partition(|e| **e as usize <= elements.len() / 4);
    g.model.replace_set("region0", Set { elements: upper, ..Set::default() }).unwrap();
    g.model.add_set("region1", Set { elements: lower, ..Set::default() }).unwrap();
    let em = Electromagnetic { permittivity: 2.0, permeability: 1.0, magnetization: [0.0, 0.0] };
    g.model.add_material("medium1", Material { electromagnetic: Some(em), ..Material::default() }).unwrap();
    let section = Section { set: "region1".into(), material: "medium1".into(), ..g.model.section("medium0").unwrap().clone() };
    g.model.add_section("medium1", section).unwrap();
    let e = solve_driven(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(e.contains("port `port1`") && e.contains("more than one material"), "{e}");
}

#[test]
fn a_second_mode_warns_and_other_rings_are_refused() {
    // Above TE₁₁'s cutoff the port no longer holds TEM alone.
    let r = solve(&line([1, 8, 4], 1, vacuum, None, (test_frequency(), 2.5 * test_frequency(), 2)));
    assert!(r.warnings.iter().any(|w| w.contains("more than TEM")), "{:?}", r.warnings);
    let refused = |g: &Grid| solve_driven(&g.model, None, &Limits::default()).unwrap_err().to_string();
    // A rim with no conductor on it: not a line of two conductors.
    let mut g = line([1, 8, 2], 1, vacuum, None, (test_frequency(), test_frequency(), 1));
    g.model.set_boundary_condition_active("Step", "inner", false).unwrap();
    let e = refused(&g);
    assert!(e.contains("port `port1`") && e.contains("rims are not both on conductors"), "{e}");
    // Half the ring: neither a ring nor a rectangle.
    let mut g = line([1, 8, 2], 1, vacuum, None, (test_frequency(), test_frequency(), 1));
    let half = g.faces_where(|p| p[2] == 0.0 && p[1] <= 0.5);
    g.model.replace_set("port1", Set { faces: half, ..Set::default() }).unwrap();
    let e = refused(&g);
    assert!(e.contains("port `port1`") && e.contains("nor a ring"), "{e}");
}
