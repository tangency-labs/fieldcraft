//! Driven steps against theory (docs/rfc/0001-phase3-driven.md): straight rectangular guides
//! built in code, two TE₁₀ ports, solved by `solve_driven` and compared with Pozar's closed forms
//! (D. M. Pozar, *Microwave Engineering*, 4th ed., Wiley 2012, §3.3 and ch. 2).

mod common;

use std::collections::BTreeMap;
use std::f64::consts::PI;

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::analysis::TOLERANCE;
use fieldcraft_solver::cavity::{SPEED_OF_LIGHT, VACUUM_PERMEABILITY};
use fieldcraft_solver::{DrivenAsked, DrivenResult, Limits, solve_driven, solve_driven_asking, solve_driven_fields};
use num_complex::Complex64;

/// The guide: broad side a along x, narrow side b along y, length along z (metres).
const SIDES: [f64; 3] = [1.0, 0.5, 2.0];

/// 1.5 times TE₁₀'s cutoff c₀ / (2a).
const F: f64 = 1.5 * SPEED_OF_LIGHT / 2.0;

/// A guide of `cells` per axis, the material of each element by its centroid ((εᵣ, μᵣ)), ports 1
/// and 2 on its ends z = 0 and z = L, `walls` on its four sides, a driven step of `order` from
/// `start` to `stop` Hz in `points`.
fn guide(
    cells: [usize; 3],
    order: u8,
    material: impl Fn([f64; 3]) -> (f64, f64),
    walls: BoundaryCondition,
    (start, stop, points): (f64, f64, u32),
) -> Grid {
    let mut g = grid(cells, ElementKind::Tet4, |p| [0, 1, 2].map(|k| SIDES[k] * p[k]));
    sections(&mut g, material);
    g.model.add_step(Step::new("Step", Procedure::Driven { start_hz: start, stop_hz: stop, points, order }), None).unwrap();
    let sides: Vec<ElementFace> = (0..2).flat_map(|a| [0.0, 1.0].map(|s| (a, s))).flat_map(|(a, s)| g.faces_where(|p| p[a] == s)).collect();
    g.model.add_set("walls", Set { faces: sides, ..Set::default() }).unwrap();
    g.bc("walls", walls);
    for (port, end) in [(1, 0.0), (2, 1.0)] {
        let name = format!("port{port}");
        let faces = g.faces_where(|p| p[2] == end);
        g.model.add_set(&name, Set { faces, ..Set::default() }).unwrap();
        g.bc(&name, BoundaryCondition::WaveguidePort { target: Target::Set(name.clone()), port });
    }
    g
}

/// A section per material ((εᵣ, μᵣ) by element centroid).
fn sections(g: &mut Grid, material: impl Fn([f64; 3]) -> (f64, f64)) {
    let mut regions: BTreeMap<(u64, u64), Vec<u32>> = BTreeMap::new();
    for (label, e) in g.model.elements() {
        let c = e.nodes.iter().fold([0.0; 3], |a, n| {
            let p = g.model.nodes()[n].xyz;
            [0, 1, 2].map(|k| a[k] + p[k] / 4.0)
        });
        let (eps, mu) = material(c);
        regions.entry((eps.to_bits(), mu.to_bits())).or_default().push(*label);
    }
    for (i, ((eps, mu), elements)) in regions.into_iter().enumerate() {
        let (set, name) = (format!("region{i}"), format!("medium{i}"));
        let em = Electromagnetic { permittivity: f64::from_bits(eps), permeability: f64::from_bits(mu), magnetization: [0.0, 0.0] };
        g.model.add_set(&set, Set { elements, ..Set::default() }).unwrap();
        g.model.add_material(&name, Material { electromagnetic: Some(em), ..Material::default() }).unwrap();
        g.model
            .add_section(&name, Section { set, material: name.clone(), kind: SectionKind::Solid {}, formulation: full(), reference_point: None })
            .unwrap();
    }
}

fn vacuum(_: [f64; 3]) -> (f64, f64) {
    (1.0, 1.0)
}

fn pec() -> BoundaryCondition {
    BoundaryCondition::PerfectConductor { target: Target::Set("walls".into()) }
}

fn solve(g: &Grid) -> DrivenResult {
    solve_driven(&g.model, None, &Limits::default()).unwrap()
}

fn s(r: &DrivenResult, point: usize, q: usize, p: usize) -> Complex64 {
    let [re, im] = r.points[point].s[q][p];
    Complex64::new(re, im)
}

/// TE₁₀'s β in a guide filled with εᵣ (Pozar eq. 3.84).
fn beta(f: f64, eps: f64) -> f64 {
    let k = 2.0 * PI * f / SPEED_OF_LIGHT;
    (k * k * eps - (PI / SIDES[0]).powi(2)).sqrt()
}

/// Equal to a frozen value to the solver's tolerance: the solve is deterministic, and a change
/// to it shows here before it shows against theory.
fn frozen(value: f64, frozen: f64) {
    assert!((value - frozen).abs() <= TOLERANCE * frozen.abs().max(1.0), "{value:e} against the frozen {frozen:e}");
}

/// Within `error` of theory, relatively: `error` is the frozen mesh's own error, measured and
/// rounded up in its second digit (the heavy test shows it falls with the mesh).
fn within(value: f64, exact: f64, error: f64) {
    assert!((value / exact - 1.0).abs() <= error, "{value:e} against {exact:e}: beyond the frozen mesh's error {error}");
}

/// S21's phase −βL, unwrapped to the turn nearest `exact`.
fn phase(s21: Complex64, exact: f64) -> f64 {
    let wrapped = (-s21.arg()).rem_euclid(2.0 * PI);
    wrapped + 2.0 * PI * ((exact - wrapped) / (2.0 * PI)).round()
}

/// TE₁₀'s attenuation by walls of σ (Pozar eq. 3.96).
fn alpha(f: f64, sigma: f64) -> f64 {
    let [a, b, _] = SIDES;
    let omega = 2.0 * PI * f;
    let k = omega / SPEED_OF_LIGHT;
    let eta = VACUUM_PERMEABILITY * SPEED_OF_LIGHT;
    let rs = (omega * VACUUM_PERMEABILITY / (2.0 * sigma)).sqrt();
    rs / (a.powi(3) * b * beta(f, 1.0) * k * eta) * (2.0 * b * PI * PI + a.powi(3) * k * k)
}

/// A poor metal, so the loss is well above the mesh's reflection: σ = 1000 S/m, skin depth
/// 3.4 cm against a 1 m guide (a good conductor still).
const POOR_METAL: f64 = 1000.0;

fn metal(sigma: f64) -> BoundaryCondition {
    BoundaryCondition::Conductor { target: Target::Set("walls".into()), conductivity: sigma, permeability: 1.0 }
}

#[test]
fn a_matched_guide_passes_its_mode_with_the_phase_of_its_length() {
    let r = solve(&guide([3, 1, 6], 2, vacuum, pec(), (F, F, 1)));
    assert_eq!(r.ports.len(), 2);
    assert!(r.warnings.is_empty(), "{:?}", r.warnings);
    let (s11, s21, s12) = (s(&r, 0, 0, 0), s(&r, 0, 1, 0), s(&r, 0, 0, 1));
    // No walls lose power: |S11|² + |S21|² = 1, and nothing is absorbed, to rounding.
    assert!((s11.norm_sqr() + s21.norm_sqr() - 1.0).abs() <= TOLERANCE, "{s11} {s21}");
    assert!(r.points[0].absorbed.iter().all(|a| a.is_some_and(|a| a.abs() <= TOLERANCE)), "{:?}", r.points[0].absorbed);
    // Reciprocal, as a complex symmetric system is: S12 = S21.
    assert!((s12 - s21).norm() <= TOLERANCE, "{s12} against {s21}");
    // Matched: nothing reflects but the mesh's dispersion, and S21 = e^{−jβL} (Pozar §3.3).
    frozen(s11.norm(), 8.929_934e-4);
    let exact = beta(F, 1.0) * SIDES[2];
    within(phase(s21, exact), exact, 3.9e-4);
    // β and the cutoffs are the closed form's (TE₂₀ and TE₀₁ share the next one here).
    assert!((r.points[0].beta[0].unwrap()[0] / beta(F, 1.0) - 1.0).abs() <= TOLERANCE);
    assert!((r.ports[0].cutoff.unwrap() / (SPEED_OF_LIGHT / 2.0) - 1.0).abs() <= TOLERANCE);
    assert!((r.ports[0].next_cutoff.unwrap() / SPEED_OF_LIGHT - 1.0).abs() <= TOLERANCE);
}

#[test]
fn lossy_walls_absorb_what_pozars_attenuation_gives() {
    let r = solve(&guide([3, 1, 6], 2, vacuum, metal(POOR_METAL), (F, F, 1)));
    let (s11, s21) = (s(&r, 0, 0, 0), s(&r, 0, 1, 0));
    let absorbed = r.points[0].absorbed[0].unwrap();
    assert!((absorbed - (1.0 - s11.norm_sqr() - s21.norm_sqr())).abs() <= TOLERANCE);
    frozen(absorbed, 3.900_312_980_184_872e-2);
    // The losses take the tangential H on the walls, whose error falls as h²: 2.6 % here.
    within(absorbed, 1.0 - (-2.0 * alpha(F, POOR_METAL) * SIDES[2]).exp(), 0.026);
}

#[test]
fn a_dielectric_slab_reflects_as_its_line_section() {
    // εᵣ = 2.25 over the middle third of the guide: a line section of Z₂ = ωμ₀/β₂ and length d
    // between lines of Z₁ (Pozar ch. 2, eq. 2.44 for its input impedance).
    let eps = 2.25;
    let (z1, z2) = (SIDES[2] / 3.0, 2.0 * SIDES[2] / 3.0);
    let r = solve(&guide([3, 1, 12], 2, |c| if c[2] > z1 && c[2] < z2 { (eps, 1.0) } else { (1.0, 1.0) }, pec(), (F, F, 1)));
    let (b1, b2) = (beta(F, 1.0), beta(F, eps));
    let omega = 2.0 * PI * F;
    let (zl1, zl2) = (omega * VACUUM_PERMEABILITY / b1, omega * VACUUM_PERMEABILITY / b2);
    let t = Complex64::new(0.0, (b2 * (z2 - z1)).tan());
    let zin = zl2 * (zl1 + zl2 * t) / (zl2 + zl1 * t);
    let gamma = ((zin - zl1) / (zin + zl1)).norm();
    let (s11, s21) = (s(&r, 0, 0, 0).norm(), s(&r, 0, 1, 0).norm());
    frozen(s11, 4.862_210_778_366_443e-1);
    frozen(s21, 8.738_358_332_475_114e-1);
    within(s11, gamma, 8.5e-3);
    within(s21, (1.0 - gamma * gamma).sqrt(), 2.6e-3);
}

#[test]
fn below_cutoff_the_mode_is_reflected_and_the_step_warns() {
    let r = solve(&guide([3, 1, 6], 1, vacuum, pec(), (0.5 * F, 0.5 * F, 1)));
    assert!(r.warnings.iter().any(|w| w.contains("below cutoff")), "{:?}", r.warnings);
    assert!(r.points[0].beta[0].unwrap()[1] < 0.0 && r.points[0].beta[0].unwrap()[0] == 0.0);
    // An evanescent mode brings no power in: no absorbed share.
    assert_eq!(r.points[0].absorbed, vec![None, None]);
    // The field decays as e^{−αL}, α = √(k_c² − k₀²); this coarse first-order mesh lets 1.51 times
    // that through.
    let k = PI * F / SPEED_OF_LIGHT;
    let decay = (-((PI / SIDES[0]).powi(2) - k * k).sqrt() * SIDES[2]).exp();
    let through = s(&r, 0, 1, 0).norm();
    frozen(through, 2.367_114_104_024_569e-2);
    within(through, decay, 0.52);
}

/// The frozen meshes' errors fall with the mesh: halving the cells at order 2 cuts the phase and
/// the loss errors by at least the h² of the walls' trace.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (CI heavy job)"]
fn the_errors_fall_with_the_mesh() {
    let exact_phase = beta(F, 1.0) * SIDES[2];
    let exact_loss = 1.0 - (-2.0 * alpha(F, POOR_METAL) * SIDES[2]).exp();
    let errors = |n: usize| {
        let r = solve(&guide([3 * n, n, 6 * n], 2, vacuum, pec(), (F, F, 1)));
        let phase_error = (phase(s(&r, 0, 1, 0), exact_phase) / exact_phase - 1.0).abs();
        let r = solve(&guide([3 * n, n, 6 * n], 2, vacuum, metal(POOR_METAL), (F, F, 1)));
        (phase_error, (r.points[0].absorbed[0].unwrap() / exact_loss - 1.0).abs())
    };
    let ((p1, l1), (p2, l2)) = (errors(1), errors(2));
    assert!(p2 < p1 / 4.0 && l2 < l1 / 4.0, "phase {p1:e} → {p2:e}, loss {l1:e} → {l2:e}");
}

#[test]
fn the_fields_come_with_the_s_matrix() {
    let g = guide([3, 1, 6], 1, vacuum, pec(), (F, 1.1 * F, 2));
    let plain = solve(&g);
    let (r, fields) = solve_driven_fields(&g.model, None, &Limits::default()).unwrap();
    // The same solve: the S-matrix bit for bit.
    assert_eq!(r, plain);
    assert_eq!(fields.iter().map(|f| f.frequency).collect::<Vec<_>>(), r.points.iter().map(|p| p.frequency).collect::<Vec<_>>());
    for f in &fields {
        assert_eq!(f.fields.len(), 2);
        for e in &f.fields {
            // The whole layout, the walls' unknowns held at 0, the rest a field.
            assert_eq!(e.len(), r.stats.dofs);
            let free = e.iter().filter(|v| v.norm() > 0.0).count();
            assert!(free > 0 && free <= r.stats.equations, "{free} of {}", r.stats.equations);
        }
    }
    // Driven from either end of the guide, the field carries the same power: the two
    // excitations' coefficients have the same norm (the guide is symmetric end to end).
    let norm = |e: &Vec<num_complex::Complex64>| e.iter().map(|v| v.norm_sqr()).sum::<f64>().sqrt();
    let [one, two] = [&fields[0].fields[0], &fields[0].fields[1]];
    assert!((norm(one) / norm(two) - 1.0).abs() < 1e-6, "{} against {}", norm(one), norm(two));
    // A sweep whose fields exceed the cap is refused; without the fields it runs.
    let g = guide([3, 1, 6], 1, vacuum, pec(), (F, 1.1 * F, 50));
    let r = solve(&g);
    let limits = Limits { max_factor_entries: 50 * 2 * r.stats.dofs * 2 - 1, ..Limits::default() };
    assert!(solve_driven(&g.model, None, &limits).is_ok());
    let refused = solve_driven_fields(&g.model, None, &limits).unwrap_err().to_string();
    assert!(refused.contains("fields"), "{refused}");
}

fn solve_losses(g: &Grid) -> DrivenResult {
    solve_driven_asking(&g.model, None, &Limits::default(), DrivenAsked { wall_losses: true, ..DrivenAsked::default() }).unwrap()
}

/// The faces' shares add up to what the S-matrix leaves, at every frequency and from either port,
/// and asking for them changes nothing else.
#[test]
fn the_wall_losses_add_up_to_the_absorbed_share() {
    let g = guide([3, 1, 6], 2, vacuum, metal(POOR_METAL), (F, 1.2 * F, 2));
    let (plain, r) = (solve(&g), solve_losses(&g));
    assert_eq!(plain.points.iter().map(|p| &p.s).collect::<Vec<_>>(), r.points.iter().map(|p| &p.s).collect::<Vec<_>>());
    assert!(plain.walls.is_none() && plain.points.iter().all(|p| p.wall_losses.is_empty()));
    let walls = r.walls.as_ref().unwrap();
    let area: f64 = walls.faces.iter().map(|f| f.area).sum();
    assert!((area / (2.0 * (SIDES[0] + SIDES[1]) * SIDES[2]) - 1.0).abs() <= TOLERANCE, "{area}");
    for p in &r.points {
        for (losses, absorbed) in p.wall_losses.iter().zip(&p.absorbed) {
            let taken: f64 = losses.as_ref().unwrap().faces.iter().sum();
            assert!((taken - absorbed.unwrap()).abs() <= TOLERANCE, "{taken:e} against {absorbed:?}");
        }
    }
}

/// Perfect walls take nothing, a verified zero; a mode below cutoff brings nothing in, which is no
/// zero but no answer.
#[test]
fn no_loss_is_not_no_answer() {
    let r = solve_losses(&guide([3, 1, 6], 1, vacuum, pec(), (F, F, 1)));
    assert!(r.walls.as_ref().is_some_and(|w| w.faces.is_empty() && w.conductors.is_empty()));
    assert!(r.points[0].wall_losses.iter().all(|l| l.as_ref().is_some_and(|l| l.faces.is_empty() && l.radiated == 0.0)));
    let r = solve_losses(&guide([3, 1, 6], 1, vacuum, metal(POOR_METAL), (0.5 * F, 0.5 * F, 1)));
    assert_eq!(r.points[0].wall_losses, vec![None, None]);
}

/// A guide that ends in an absorbing face instead of a port: what it lets out is told from what
/// the walls take, and the two close the balance.
#[test]
fn radiated_power_is_not_wall_loss() {
    let mut g = guide([3, 1, 6], 2, vacuum, metal(POOR_METAL), (F, F, 1));
    g.model.replace_boundary_condition("port2", BoundaryCondition::Absorbing { target: Target::Set("port2".into()) }).unwrap();
    let r = solve_driven_asking(&g.model, Some("Step"), &Limits::default(), DrivenAsked { wall_losses: true, ..DrivenAsked::default() }).unwrap();
    let losses = r.points[0].wall_losses[0].as_ref().unwrap();
    let walls: f64 = losses.faces.iter().sum();
    assert!(walls > 0.0 && losses.radiated > 0.5, "{walls:e} {}", losses.radiated);
    assert!((s(&r, 0, 0, 0).norm_sqr() + walls + losses.radiated - 1.0).abs() <= TOLERANCE, "{walls:e} {}", losses.radiated);
}

#[test]
fn a_sweep_gives_a_point_per_frequency() {
    let r = solve(&guide([3, 1, 6], 1, vacuum, pec(), (F, 1.2 * F, 3)));
    let f: Vec<f64> = r.points.iter().map(|p| p.frequency).collect();
    assert_eq!(f.len(), 3);
    assert!(f[0] == F && (f[1] / (1.1 * F) - 1.0).abs() <= TOLERANCE && f[2] == 1.2 * F, "{f:?}");
}

#[test]
fn a_sweep_too_narrow_for_its_points_is_refused() {
    // One ulp from start to stop in three points: the middle one repeats an end.
    let refused = solve_driven(&guide([2, 1, 2], 1, vacuum, pec(), (F, F.next_up(), 3)).model, None, &Limits::default()).unwrap_err().to_string();
    assert!(refused.contains("too close to tell apart"), "{refused}");
}

#[test]
fn one_mode_only() {
    // Above TE₂₀'s cutoff (2 × TE₁₀'s) the port holds TE₁₀ alone no more: a warning.
    let r = solve(&guide([3, 1, 6], 1, vacuum, pec(), (F, 2.2 * SPEED_OF_LIGHT / 2.0, 2)));
    assert!(r.warnings.iter().any(|w| w.contains("next mode's cutoff")), "{:?}", r.warnings);
    // At TE₁₀'s cutoff itself β = 0: refused.
    let cutoff = SPEED_OF_LIGHT / 2.0;
    let refused = solve_driven(&guide([2, 1, 2], 1, vacuum, pec(), (cutoff, cutoff, 1)).model, None, &Limits::default()).unwrap_err().to_string();
    assert!(refused.contains("cutoff"), "{refused}");
    // A square port cannot tell TE₁₀ from TE₀₁: refused.
    let mut g = grid([2, 2, 2], ElementKind::Tet4, |p| [p[0], p[1], 2.0 * p[2]]);
    sections(&mut g, vacuum);
    g.model.add_step(Step::new("Step", Procedure::Driven { start_hz: F, stop_hz: F, points: 1, order: 1 }), None).unwrap();
    let faces = g.faces_where(|p| p[2] == 0.0);
    g.model.add_set("in", Set { faces, ..Set::default() }).unwrap();
    g.bc("in", BoundaryCondition::WaveguidePort { target: Target::Set("in".into()), port: 1 });
    let refused = solve_driven(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(refused.contains("square"), "{refused}");
}

#[test]
fn a_port_too_large_for_the_factor_is_refused() {
    let limits = Limits { max_factor_entries: 100, ..Limits::default() };
    // The check counts every unknown on the edges a mode reaches: at order 2 two an edge, so
    // more entries than pairs of edges; at order 1 as many.
    let counts = |order: u8, walls: BoundaryCondition| {
        let g = guide([3, 1, 6], order, vacuum, walls, (F, F, 1));
        let refused = solve_driven(&g.model, None, &limits).unwrap_err().to_string();
        assert!(refused.contains("dense blocks"), "{refused}");
        let words: Vec<&str> = refused.split(' ').collect();
        let at = |word: &str| words.iter().position(|w| *w == word).and_then(|i| words.get(i - 1)).unwrap().parse::<usize>().unwrap();
        (at("entries"), at("pairs"))
    };
    let (entries, pairs) = counts(2, pec());
    assert_eq!(entries, 4 * pairs);
    let (entries, pairs) = counts(1, pec());
    assert_eq!(entries, pairs);
    // The edges on a perfect conductor are no unknowns, so the check leaves them out: fewer
    // pairs than with the same walls of metal, whose edges stay free.
    let (_, metal_pairs) = counts(1, metal(POOR_METAL));
    assert!(pairs < metal_pairs, "{pairs} pairs with perfect conductors, {metal_pairs} with metal");
}

#[test]
fn a_complex_factor_counts_two_units_an_entry() {
    // A guide long enough that its factor, not its ports' dense blocks, meets the cap first.
    let g = guide([2, 1, 40], 1, vacuum, pec(), (F, F, 1));
    let r = solve(&g);
    let e = r.stats.factor_entries;
    // Room for the entries as 8-byte units is not room for them as 16-byte complex values.
    let tight = Limits { max_factor_entries: e * 2 - 2, ..Limits::default() };
    // The factor's own refusal, not the dense blocks', the right-hand sides' or the S-matrix's.
    let refused = solve_driven(&g.model, None, &tight).unwrap_err();
    assert!(matches!(refused, fieldcraft_solver::Error::Limit(_)), "{refused:?}");
    let refused = refused.to_string();
    assert!(refused.contains(&format!("{}", e * 2 - 2)) && refused.contains("bytes of factor values alone"), "{refused}");
    let enough = Limits { max_factor_entries: e * 2, ..Limits::default() };
    solve_driven(&g.model, None, &enough).unwrap();
}

#[test]
fn the_retained_s_matrices_are_bounded() {
    let g = guide([2, 1, 2], 1, vacuum, pec(), (F, 1.2 * F, 3));
    let limits = Limits { max_factor_entries: 3 * 2 - 1, ..Limits::default() };
    let refused = solve_driven(&g.model, None, &limits).unwrap_err().to_string();
    assert!(refused.contains("S-matrices"), "{refused}");
}

#[test]
fn ports_that_do_not_fit_are_refused() {
    // The same number twice.
    let mut g = guide([2, 1, 2], 1, vacuum, pec(), (F, F, 1));
    g.model.replace_boundary_condition("port2", BoundaryCondition::WaveguidePort { target: Target::Set("port2".into()), port: 1 }).unwrap();
    assert!(solve_driven(&g.model, None, &Limits::default()).unwrap_err().to_string().contains("twice"));
    // Faces in two planes are no port.
    let mut g = guide([2, 1, 2], 1, vacuum, pec(), (F, F, 1));
    let mut faces = g.faces_where(|p| p[2] == 0.0);
    faces.extend(g.faces_where(|p| p[0] == 1.0));
    g.model.replace_set("port1", Set { faces, ..Set::default() }).unwrap();
    // (the side x = 1 taken off the walls, so that it is the plane that is refused)
    let walls: Vec<ElementFace> = (0..2)
        .flat_map(|a| [0.0, 1.0].map(|s| (a, s)))
        .filter(|&(a, s)| (a, s) != (0, 1.0))
        .flat_map(|(a, s)| g.faces_where(|p| p[a] == s))
        .collect();
    g.model.replace_set("walls", Set { faces: walls, ..Set::default() }).unwrap();
    let refused = solve_driven(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(refused.contains("one plane"), "{refused}");
    // Part of a cross-section with a gap: not the rectangle of its extent.
    let mut g = guide([3, 1, 2], 1, vacuum, pec(), (F, F, 1));
    let faces: Vec<ElementFace> = g.faces_where(|p| p[2] == 0.0 && (p[0] <= 1.0 / 3.0 || p[0] >= 2.0 / 3.0)).into_iter().collect();
    let middle = g.faces_where(|p| p[2] == 0.0 && p[0] >= 1.0 / 3.0 && p[0] <= 2.0 / 3.0);
    let faces: Vec<ElementFace> = faces.into_iter().filter(|f| !middle.contains(f)).collect();
    g.model.replace_set("port1", Set { faces, ..Set::default() }).unwrap();
    let refused = solve_driven(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(refused.contains("rectangle"), "{refused}");
    // A port inside the model: its faces are on two tetrahedra.
    let mut g = guide([2, 1, 2], 1, vacuum, pec(), (F, F, 1));
    let faces = g.faces_where(|p| p[2] == 0.5);
    g.model.replace_set("port2", Set { faces, ..Set::default() }).unwrap();
    let refused = solve_driven(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(refused.contains("inside the model"), "{refused}");
    // Two ports on the same faces.
    let mut g = guide([2, 1, 2], 1, vacuum, pec(), (F, F, 1));
    let faces = g.faces_where(|p| p[2] == 0.0);
    g.model.replace_set("port2", Set { faces, ..Set::default() }).unwrap();
    let refused = solve_driven(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(refused.contains("share a face"), "{refused}");
    // A port face that is a wall's too: refused, for a perfect conductor and for a conductor.
    for wall in [pec(), metal(POOR_METAL)] {
        let mut g = guide([2, 1, 2], 1, vacuum, wall, (F, F, 1));
        let mut faces = g.faces_where(|p| p[0] == 1.0);
        faces.extend(g.faces_where(|p| p[0] == 0.0));
        faces.extend(g.faces_where(|p| p[1] == 0.0 || p[1] == 1.0));
        faces.extend(g.faces_where(|p| p[2] == 0.0));
        g.model.replace_set("walls", Set { faces, ..Set::default() }).unwrap();
        let refused = solve_driven(&g.model, None, &Limits::default()).unwrap_err().to_string();
        assert!(refused.contains("also a conductor's"), "{refused}");
    }
    // A model too large for the unknowns' cap is refused before its elements are built.
    let g = guide([2, 1, 2], 2, vacuum, pec(), (F, F, 1));
    let refused = solve_driven(&g.model, None, &Limits { max_dofs: 10, ..Limits::default() }).unwrap_err().to_string();
    assert!(refused.contains("the limit is 10"), "{refused}");
    // A perfect conductor over a conductor's faces would leave the copper no field: refused.
    let mut g = guide([2, 1, 2], 1, vacuum, metal(POOR_METAL), (F, F, 1));
    g.bc("pec", pec());
    let refused = solve_driven(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(refused.contains("held by a perfect conductor too"), "{refused}");
    // No port at all: the model check says so first.
    let mut g = guide([2, 1, 2], 1, vacuum, pec(), (F, F, 1));
    for name in ["port1", "port2"] {
        g.model.set_boundary_condition_active("Step", name, false).unwrap();
    }
    let refused = solve_driven(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(refused.contains("waveguide port"), "{refused}");
}
