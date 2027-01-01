//! Lumped ports against theory: a parallel-plate line built in code between two lumped ports,
//! solved by `solve_driven` and compared with the network of a line section (D. M. Pozar,
//! *Microwave Engineering*, 4th ed., Wiley 2012, §3.2 for the line, §4.4 for its ABCD matrix and
//! the S-matrix it gives).
//!
//! The plates are perfect conductors and the line's two open sides are left free, magnetic walls,
//! so its field is uniform across it and a port over its whole end sees no fringing field: the
//! network's S-matrix is the model's, to the mesh's error.

mod common;

use std::collections::BTreeSet;
use std::f64::consts::PI;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::analysis::TOLERANCE;
use fieldcraft_solver::cavity::{SPEED_OF_LIGHT, VACUUM_PERMEABILITY};
use fieldcraft_solver::driven::LUMPED;
use fieldcraft_solver::{DrivenResult, Limits, solve_driven};
use num_complex::Complex64;

/// The plates' width w (along x), their spacing d (along y) and the line's length (metres).
const W: f64 = 0.3;
const D: f64 = 0.1;
const L: f64 = 1.0;

/// The frequency at which the empty line is 1 rad long.
const F: f64 = SPEED_OF_LIGHT / (2.0 * PI * L);

const UP: [f64; 3] = [0.0, 1.0, 0.0];

/// Z₀ = η d / w of the line filled with εᵣ (Pozar §3.2).
fn line_impedance(eps: f64) -> f64 {
    VACUUM_PERMEABILITY * SPEED_OF_LIGHT / eps.sqrt() * D / W
}

fn lumped(set: &str, port: u32, resistance: f64, direction: [f64; 3]) -> BoundaryCondition {
    BoundaryCondition::LumpedPort { target: Target::Set(set.into()), port, resistance, direction }
}

/// A box of `cells` tetrahedral cells per axis, its sides `size`, filled with εᵣ, with an empty
/// driven step and nothing on its faces.
fn block(cells: [usize; 3], size: [f64; 3], order: u8, eps: f64, (start, stop, points): (f64, f64, u32)) -> Grid {
    let mut g = grid(cells, ElementKind::Tet4, |p| [0, 1, 2].map(|k| size[k] * p[k]));
    let elements: Vec<u32> = g.model.elements().keys().copied().collect();
    let em = Electromagnetic { permittivity: eps, permeability: 1.0, magnetization: [0.0, 0.0] };
    g.model.add_set("all", Set { elements, ..Set::default() }).unwrap();
    g.model.add_material("medium", Material { electromagnetic: Some(em), ..Material::default() }).unwrap();
    g.model
        .add_section(
            "medium",
            Section { set: "all".into(), material: "medium".into(), kind: SectionKind::Solid {}, formulation: full(), reference_point: None },
        )
        .unwrap();
    g.model.add_step(Step::new("Step", Procedure::Driven { start_hz: start, stop_hz: stop, points, order }), None).unwrap();
    g
}

/// The line of `cells`, a lumped port of each of `resistances` over its two ends.
fn line(cells: [usize; 3], order: u8, eps: f64, resistances: [f64; 2], sweep: (f64, f64, u32)) -> Grid {
    let mut g = block(cells, [W, D, L], order, eps, sweep);
    g.face_set("plates", |p| p[1] == 0.0);
    let top = g.faces_where(|p| p[1] == 1.0);
    g.model.add_set("top", Set { faces: top, ..Set::default() }).unwrap();
    for plate in ["plates", "top"] {
        g.bc(plate, BoundaryCondition::PerfectConductor { target: Target::Set(plate.into()) });
    }
    for (port, end, r) in [(1, 0.0, resistances[0]), (2, 1.0, resistances[1])] {
        let name = format!("port{port}");
        g.face_set(&name, |p| p[2] == end);
        g.bc(&name, lumped(&name, port, r, UP));
    }
    g
}

/// An element's centroid, as shares of the block's sides.
fn centre(g: &Grid, element: u32) -> [f64; 3] {
    let nodes = &g.model.elements()[&element].nodes;
    [0, 1, 2].map(|k| nodes.iter().map(|n| g.param[n][k]).sum::<f64>() / nodes.len() as f64)
}

/// Fills the elements `inside` picks by their centroid with εᵣ, their set and material `name`.
fn fill(g: &mut Grid, name: &str, eps: f64, inside: impl Fn([f64; 3]) -> bool) {
    let (filled, rest): (Vec<u32>, Vec<u32>) = g.model.elements().keys().partition(|e| inside(centre(g, **e)));
    let em = Electromagnetic { permittivity: eps, permeability: 1.0, magnetization: [0.0, 0.0] };
    g.model.add_material(name, Material { electromagnetic: Some(em), ..Material::default() }).unwrap();
    g.model.replace_set("all", Set { elements: rest, ..Set::default() }).unwrap();
    g.model.add_set(name, Set { elements: filled, ..Set::default() }).unwrap();
    let section = Section { set: name.into(), material: name.into(), kind: SectionKind::Solid {}, formulation: full(), reference_point: None };
    g.model.add_section(name, section).unwrap();
}

fn solve(g: &Grid) -> DrivenResult {
    solve_driven(&g.model, None, &Limits::default()).unwrap()
}

fn refused(g: &Grid) -> String {
    solve_driven(&g.model, None, &Limits::default()).unwrap_err().to_string()
}

fn s(r: &DrivenResult, point: usize) -> [[Complex64; 2]; 2] {
    [0, 1].map(|q| [0, 1].map(|p| Complex64::new(r.points[point].s[q][p][0], r.points[point].s[q][p][1])))
}

/// The line's S-matrix between reference resistances `r1` and `r2`: from its ABCD matrix
/// A = D = cos βL, B = j Z₀ sin βL, C = j sin βL / Z₀ (Pozar table 4.1), power waves of real
/// references.
fn exact(f: f64, eps: f64, [r1, r2]: [f64; 2]) -> [[Complex64; 2]; 2] {
    let (z0, angle) = (line_impedance(eps), 2.0 * PI * f / SPEED_OF_LIGHT * eps.sqrt() * L);
    let j = Complex64::new(0.0, 1.0);
    let (a, b, c) = (Complex64::new(angle.cos(), 0.0), j * z0 * angle.sin(), j * angle.sin() / z0);
    let all = a * r2 + b + c * r1 * r2 + a * r1;
    let through = 2.0 * (r1 * r2).sqrt() / all;
    [[(a * r2 + b - c * r1 * r2 - a * r1) / all, through], [through, (-a * r2 + b - c * r1 * r2 + a * r1) / all]]
}

/// The largest error of an S-parameter at `point`.
fn error(r: &DrivenResult, point: usize, exact: [[Complex64; 2]; 2]) -> f64 {
    let s = s(r, point);
    (0..2).flat_map(|q| (0..2).map(move |p| (s[q][p] - exact[q][p]).norm())).fold(0.0, f64::max)
}

#[test]
fn a_matched_line_passes_the_wave_with_the_phase_of_its_length() {
    let z0 = line_impedance(1.0);
    let r = solve(&line([2, 1, 6], 2, 1.0, [z0, z0], (F, F, 1)));
    assert!(r.warnings.is_empty(), "{:?}", r.warnings);
    for (p, number) in r.ports.iter().zip([1, 2]) {
        assert_eq!((p.port, p.mode.as_str(), p.resistance), (number, LUMPED, Some(z0)));
        assert_eq!((p.cutoff, p.next_cutoff), (None, None));
        assert!(near(p.width, W) && near(p.height, D), "{} {}", p.width, p.height);
    }
    assert_eq!(r.points[0].beta, [None, None]);
    let [[s11, s12], [s21, _]] = s(&r, 0);
    assert!(s11.norm() < 1e-4, "{s11}");
    assert!((s21 - Complex64::from_polar(1.0, -1.0)).norm() < 1e-4, "{s21}");
    // The solve's own accuracy, not the mesh's: a reciprocal model has a symmetric S.
    assert!((s12 - s21).norm() <= TOLERANCE, "{s12} {s21}");
}

/// Mismatched, each port of its own resistance, over a sweep and in a dielectric.
#[test]
fn a_mismatched_line_has_the_networks_s_matrix() {
    for (eps, resistances) in [(1.0, [50.0, 50.0]), (1.0, [50.0, 300.0]), (2.25, [75.0, 20.0])] {
        let r = solve(&line([2, 1, 6], 2, eps, resistances, (0.2 * F, F, 3)));
        for (k, point) in r.points.iter().enumerate() {
            let e = error(&r, k, exact(point.frequency, eps, resistances));
            assert!(e < 5e-4, "εᵣ {eps}, {resistances:?} Ω, {} Hz: {e:e}", point.frequency);
            let [[s11, s12], [s21, s22]] = s(&r, k);
            assert!((s12 - s21).norm() <= TOLERANCE, "{s12} {s21}");
            // Nothing in the model absorbs: what a port sends leaves by the two.
            for (share, column) in point.absorbed.iter().zip([[s11, s21], [s12, s22]]) {
                assert!(share.unwrap().abs() < 1e-5, "{share:?}");
                assert!((column.iter().map(Complex64::norm_sqr).sum::<f64>() + share.unwrap() - 1.0).abs() <= TOLERANCE);
            }
        }
    }
}

/// The error falls with the mesh, at least as h² at first order and h⁴ at second: S is a
/// quadratic functional of the field, so its error falls twice as fast as the field's own energy
/// error, h^p. Every direction is refined: a cell's cross-section holds an error of its own.
#[test]
fn the_error_falls_with_the_mesh() {
    let resistances = [50.0, 200.0];
    for (order, rate) in [(1u8, 2.0), (2, 4.0)] {
        let errors = [1usize, 2, 4].map(|n| {
            let r = solve(&line([n, n, 2 * n], order, 1.0, resistances, (F, F, 1)));
            error(&r, 0, exact(F, 1.0, resistances))
        });
        for pair in errors.windows(2) {
            assert!((pair[0] / pair[1]).log2() > 0.85 * rate, "order {order}: {errors:?}");
        }
    }
}

/// The voltage counts along the port's direction, whatever its length: turning one port round
/// turns the sign of what passes between the two and leaves the reflections.
#[test]
fn a_ports_direction_is_the_sign_of_its_voltage() {
    let g = line([1, 1, 3], 1, 1.0, [50.0, 50.0], (F, F, 1));
    let straight = s(&solve(&g), 0);
    let mut turned = line([1, 1, 3], 1, 1.0, [50.0, 50.0], (F, F, 1));
    turned.model.replace_boundary_condition("port2", lumped("port2", 2, 50.0, [0.0, -3.0, 0.0])).unwrap();
    let turned = s(&solve(&turned), 0);
    for (q, p, sign) in [(0, 0, 1.0), (1, 1, 1.0), (0, 1, -1.0), (1, 0, -1.0)] {
        assert!((turned[q][p] - sign * straight[q][p]).norm() <= TOLERANCE, "S{}{}", q + 1, p + 1);
    }
}

/// A rectangular guide with a TE₁₀ port on one end and a lumped port across the middle of the
/// other, from its bottom wall to its top one: the two kinds share one S-matrix, in unit power
/// both, so it is symmetric and passes no more than it is given.
#[test]
fn a_lumped_and_a_waveguide_port_share_an_s_matrix() {
    let size = [1.0, 0.1, 1.0];
    let f = 1.5 * SPEED_OF_LIGHT / (2.0 * size[0]);
    let mut g = block([6, 1, 6], size, 2, 1.0, (f, f, 1));
    let sides: Vec<ElementFace> = [(0, 0.0), (0, 1.0), (1, 0.0), (1, 1.0)].into_iter().flat_map(|(a, at)| g.faces_where(|p| p[a] == at)).collect();
    g.model.add_set("walls", Set { faces: sides, ..Set::default() }).unwrap();
    g.bc("walls", BoundaryCondition::PerfectConductor { target: Target::Set("walls".into()) });
    g.face_set("guide", |p| p[2] == 0.0);
    g.bc("guide", BoundaryCondition::WaveguidePort { target: Target::Set("guide".into()), port: 1 });
    // The strip between x = 1/2 and 2/3 of the end.
    g.face_set("gap", |p| p[2] == 1.0 && p[0] > 0.49 && p[0] < 0.67);
    g.bc("gap", lumped("gap", 2, 100.0, UP));
    let r = solve(&g);
    assert_eq!(r.ports.iter().map(|p| p.mode.as_str()).collect::<Vec<_>>(), ["TE10", LUMPED]);
    assert!(r.points[0].beta[0].is_some() && r.points[0].beta[1].is_none());
    let [[_, s12], [s21, _]] = s(&r, 0);
    assert!((s12 - s21).norm() <= TOLERANCE, "{s12} {s21}");
    assert!(s21.norm() > 0.1, "{s21}");
    for share in &r.points[0].absorbed {
        assert!(share.is_some_and(|a| (-TOLERANCE..0.5).contains(&a)), "{share:?}");
    }
}

/// Plates of a good conductor: the ends of a gap may lie on one, and a matched line absorbs
/// 1 − e^{−2αL} of the wave, α = R_s / (η d) (Pozar table 3.2), R_s = √(ω μ₀ / (2σ)) (eq. 1.131).
#[test]
fn lossy_plates_absorb_the_lines_attenuation() {
    let z0 = line_impedance(1.0);
    let mut g = line([2, 1, 6], 2, 1.0, [z0, z0], (F, F, 1));
    let conductivity = 5.8e3;
    for plate in ["plates", "top"] {
        let metal = BoundaryCondition::Conductor { target: Target::Set(plate.into()), conductivity, permeability: 1.0 };
        g.model.replace_boundary_condition(plate, metal).unwrap();
    }
    let rs = (PI * F * VACUUM_PERMEABILITY / conductivity).sqrt();
    let expected = 1.0 - (-2.0 * rs / (VACUUM_PERMEABILITY * SPEED_OF_LIGHT * D) * L).exp();
    let absorbed = solve(&g).points[0].absorbed[0].unwrap();
    assert!((absorbed / expected - 1.0).abs() < 0.01, "{absorbed:e}, {expected:e}");
}

/// Two media side by side behind the ports, as a board and the air beside it. While the line is
/// narrow against the wavelength its field is the static one, uniform across both, so its
/// capacitance is that of their mean εᵣ and so are its β and Z₀ (Pozar §2.1).
#[test]
fn a_port_may_have_two_media_behind_it() {
    let (f, eps) = (0.2 * F, 3.0);
    let resistances = [50.0, 200.0];
    let mut g = line([2, 1, 6], 2, 1.0, resistances, (f, f, 1));
    fill(&mut g, "board", eps, |c| c[0] < 0.5);
    assert_eq!(g.model.sets()["all"].elements.len(), g.model.sets()["board"].elements.len());
    let e = error(&solve(&g), 0, exact(f, (1.0 + eps) / 2.0, resistances));
    assert!(e < 1e-3, "{e:e}");
}

/// Resistances at the ends of what a number holds give a finite S-matrix or a refusal.
#[test]
fn extreme_resistances_never_give_a_number_that_is_not_finite() {
    for r in [f64::MIN_POSITIVE, 1e-300, 1e-30, 1e30, 1e300, f64::MAX] {
        for resistances in [[r, 50.0], [r, r]] {
            if let Ok(result) = solve_driven(&line([1, 1, 2], 1, 1.0, resistances, (F, F, 1)).model, None, &Limits::default()) {
                assert!(result.points[0].s.iter().flatten().flatten().all(|x| x.is_finite()), "{resistances:?} Ω");
            }
        }
    }
}

/// A port on the matched layer, where space is stretched, is refused.
#[test]
fn a_port_on_the_matched_layer_is_refused() {
    let mut g = line([1, 1, 4], 1, 1.0, [50.0, 50.0], (F, F, 1));
    let shell = g.model.elements().keys().copied().filter(|e| centre(&g, *e)[2] < 0.5).collect();
    g.model.add_set("shell", Set { elements: shell, ..Set::default() }).unwrap();
    g.bc("layer", BoundaryCondition::MatchedLayer { target: Target::Set("shell".into()), reflection: 1e-6 });
    assert!(refused(&g).contains("lies on the matched layer"), "{}", refused(&g));
}

/// A port that is not small against the wavelength is warned of, by its number.
#[test]
fn a_long_port_is_warned_of() {
    // k w = 0.6 rad across the plates at twice F: (k w)² / 24 = 1.5 %.
    let r = solve(&line([1, 1, 4], 2, 1.0, [50.0, 50.0], (F, 2.0 * F, 2)));
    let found: BTreeSet<&str> = r.warnings.iter().map(String::as_str).filter(|w| w.contains("not small against the wavelength")).collect();
    assert_eq!(found.len(), 2, "{:?}", r.warnings);
    assert!(found.iter().any(|w| w.starts_with("lumped port 1 ")), "{found:?}");
}

#[test]
fn ports_that_are_no_gap_between_conductors_are_refused() {
    let sweep = (F, F, 1);
    let fresh = || line([2, 2, 2], 1, 1.0, [50.0, 50.0], sweep);
    let set_port = |g: &mut Grid, bc: BoundaryCondition| g.model.replace_boundary_condition("port1", bc).unwrap();
    // Across the gap instead of along it, off the sides, and out of the faces' plane.
    let mut g = fresh();
    set_port(&mut g, lumped("port1", 1, 50.0, [1.0, 0.0, 0.0]));
    assert!(refused(&g).contains("is not on a conductor"), "{}", refused(&g));
    for direction in [[1.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 1e-3]] {
        let mut g = fresh();
        set_port(&mut g, lumped("port1", 1, 50.0, direction));
        assert!(refused(&g).contains("does not run along a side"), "{direction:?}: {}", refused(&g));
    }
    // One plate gone: the gap ends on nothing.
    let mut g = fresh();
    g.model.set_boundary_condition_active("Step", "top", false).unwrap();
    assert!(refused(&g).contains("is not on a conductor"), "{}", refused(&g));
    // A conductor along a side of the gap shorts it.
    let mut g = fresh();
    g.face_set("side", |p| p[0] == 0.0);
    g.bc("side", BoundaryCondition::Conductor { target: Target::Set("side".into()), conductivity: 5.8e7, permeability: 1.0 });
    assert!(refused(&g).contains("shorts the port"), "{}", refused(&g));
    // Half the end, and the corner left out of it.
    let mut g = fresh();
    g.face_set("half", |p| p[2] == 0.0 && p[1] <= 0.5);
    set_port(&mut g, lumped("half", 1, 50.0, UP));
    assert!(refused(&g).contains("is not on a conductor"), "{}", refused(&g));
    let mut g = fresh();
    let mut faces = g.faces_where(|p| p[2] == 0.0);
    faces.pop();
    g.model.add_set("ragged", Set { faces, ..Set::default() }).unwrap();
    set_port(&mut g, lumped("ragged", 1, 50.0, UP));
    assert!(refused(&g).contains("a lumped port is a flat rectangle"), "{}", refused(&g));
    // The number of another port, and its faces.
    let mut g = fresh();
    set_port(&mut g, lumped("port1", 2, 50.0, UP));
    assert!(refused(&g).contains("given twice"), "{}", refused(&g));
    let mut g = fresh();
    set_port(&mut g, lumped("port2", 1, 50.0, UP));
    assert!(refused(&g).contains("share a face"), "{}", refused(&g));
    // On a conductor's own faces.
    let mut g = fresh();
    set_port(&mut g, lumped("top", 1, 50.0, [0.0, 0.0, 1.0]));
    assert!(refused(&g).contains("also a conductor's"), "{}", refused(&g));
    // On an absorbing boundary's faces.
    let mut g = fresh();
    g.bc("open", BoundaryCondition::Absorbing { target: Target::Set("port1".into()) });
    assert!(refused(&g).contains("absorbing boundary `open`: a face of it is also a conductor's or a port's"), "{}", refused(&g));
}

/// The line with each half filled with its own of `eps`, matched at both ends, and port 3 of `r` on
/// a sheet across its middle, its faces named from the elements `on` lets through by their
/// centroid's z.
fn sheet(n: usize, order: u8, eps: [f64; 2], r: f64, on: impl Fn(f64) -> bool) -> Grid {
    let mut g = line([n, n, 4 * n], order, eps[0], eps.map(line_impedance), (F, F, 1));
    fill(&mut g, "far", eps[1], |c| c[2] > 0.5);
    let faces: Vec<ElementFace> = g.faces_where(|p| p[2] == 0.5).into_iter().filter(|f| on(centre(&g, f.element)[2])).collect();
    g.model.add_set("sheet", Set { faces, ..Set::default() }).unwrap();
    g.bc("sheet", lumped("sheet", 3, r, UP));
    g
}

/// The largest error of an S-parameter of [`sheet`]: three ports in shunt at one node, of reference
/// admittances Y, have S_qp = 2 √(Y_q Y_p) / ΣY − δ_qp (Pozar §4.3: the same voltage on all three,
/// the currents into the node adding to 0), and ports 1 and 2 the phase of their half of the line.
fn shunt_error(r: &DrivenResult, eps: [f64; 2], resistance: f64) -> f64 {
    let y = [1.0 / line_impedance(eps[0]), 1.0 / line_impedance(eps[1]), 1.0 / resistance];
    let angle = [0.5 * eps[0].sqrt(), 0.5 * eps[1].sqrt(), 0.0];
    let total: f64 = y.iter().sum();
    let mut worst = 0.0f64;
    for (q, p) in (0..3).flat_map(|q| (0..3).map(move |p| (q, p))) {
        let junction = 2.0 * (y[q] * y[p]).sqrt() / total - if p == q { 1.0 } else { 0.0 };
        let [re, im] = r.points[0].s[q][p];
        worst = worst.max((Complex64::new(re, im) - Complex64::from_polar(junction, -angle[q] - angle[p])).norm());
    }
    worst
}

/// A port on a sheet inside the model, the field on both its sides, is a shunt port across the
/// line: in one medium and between two, whichever side names its faces. The error falls as h⁴ at
/// second order, as the end ports' does.
#[test]
fn a_sheet_inside_the_model_is_a_port_in_shunt() {
    for (eps, r) in [([1.0, 1.0], 30.0), ([1.0, 1.0], 400.0), ([1.0, 2.25], 75.0)] {
        for side in [|_| true, |z| z < 0.5, |z| z > 0.5] {
            let [coarse, fine] = [1, 2].map(|n| {
                let result = solve(&sheet(n, 2, eps, r, side));
                assert!(result.points[0].absorbed.iter().all(|a| a.unwrap().abs() < 1e-5), "{:?}", result.points[0].absorbed);
                shunt_error(&result, eps, r)
            });
            assert!(fine < 2e-5 && (coarse / fine).log2() > 3.4, "εᵣ {eps:?}, {r} Ω: {coarse:e} {fine:e}");
        }
    }
}

/// What lies on the far side of a sheet counts, whichever side names its faces: a slower medium in
/// the warning of its size, and the matched layer.
#[test]
fn a_sheet_inside_the_model_answers_for_both_its_sides() {
    for side in [|z: f64| z < 0.5, |z: f64| z > 0.5] {
        // k w = 0.3 rad in vacuum and 0.9 rad in εᵣ = 9: (k w)² / 24 = 0.4 % and 3.4 %.
        let r = solve(&sheet(1, 2, [1.0, 9.0], 50.0, side));
        assert!(r.warnings.iter().any(|w| w.starts_with("lumped port 3 ")), "{:?}", r.warnings);
        assert!(!r.warnings.iter().any(|w| w.starts_with("lumped port 1 ")), "{:?}", r.warnings);
        let mut g = sheet(1, 1, [1.0, 1.0], 50.0, side);
        g.model.set_boundary_condition_active("Step", "port2", false).unwrap();
        g.bc("layer", BoundaryCondition::MatchedLayer { target: Target::Set("far".into()), reflection: 1e-6 });
        assert!(refused(&g).contains("lumped port 3 lies on the matched layer"), "{}", refused(&g));
    }
}

/// A sheet inside the model is held to the boundary's rules: its ends on conductors, no other
/// edge on one, no face another port's or a conductor's.
#[test]
fn a_sheet_inside_the_model_that_is_no_gap_is_refused() {
    let fresh = || sheet(2, 1, [1.0, 1.0], 50.0, |_| true);
    let mut g = fresh();
    g.face_set("half", |p| p[2] == 0.5 && p[1] <= 0.5);
    g.model.replace_boundary_condition("sheet", lumped("half", 3, 50.0, UP)).unwrap();
    assert!(refused(&g).contains("is not on a conductor"), "{}", refused(&g));
    let pec = |set: &str| BoundaryCondition::PerfectConductor { target: Target::Set(set.into()) };
    let mut g = fresh();
    g.face_set("fin", |p| p[0] == 0.5 && p[2] >= 0.5);
    g.bc("fin", pec("fin"));
    assert!(refused(&g).contains("shorts the port"), "{}", refused(&g));
    let mut g = fresh();
    g.bc("plate", pec("sheet"));
    assert!(refused(&g).contains("also a conductor's"), "{}", refused(&g));
    let mut g = fresh();
    g.bc("again", lumped("sheet", 4, 50.0, UP));
    assert!(refused(&g).contains("share a face"), "{}", refused(&g));
}
