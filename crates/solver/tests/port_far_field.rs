//! Port-driven far fields: two waveguide ports in a vacuum cavity, and dipoles fed by a lumped port in their gap,
//! against C. A. Balanis, Antenna Theory, 4th ed., Wiley 2016 (ch. 2: gain and realized gain; §4.3 the short dipole,
//! §4.6 the half-wave dipole).

mod common;
#[allow(dead_code)]
mod theory {
    include!("theory/open.rs");
}

use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::cavity::SPEED_OF_LIGHT;
use fieldcraft_solver::{DrivenPoint, FarFieldPoint, FarFieldRequest, Limits, solve_driven_with};

/// A centre-fed dipole along z, `length` long from tip to tip with a gap of `gap`, its rod square with half its side
/// `rod`, in a cube of vacuum 1 m across with absorbing faces, at the frequency where λ = 1 m. The rod and its gap are
/// left out of the mesh: the arms' faces are perfect conductors, the gap's face at x = `rod` is the lumped port and its
/// other three are magnetic walls. Each cell of the mesh is split `refinement` times along each axis.
fn dipole(length: f64, gap: f64, rod: f64, refinement: usize) -> Model {
    let mirrored = |half: &[f64]| -> Vec<f64> { half.iter().rev().map(|x| -x).chain(half.iter().copied()).collect() };
    let across = mirrored(&[rod, 3.5 * rod, 0.17, 0.32, 0.5]);
    let (g0, tip) = (0.5 * gap, 0.5 * length);
    let along = mirrored(&[g0, g0 + (tip - g0) / 3.0, g0 + (tip - g0) / 1.5, tip, tip + (0.5 - tip) * 0.25, tip + (0.5 - tip) * 0.6, 0.5]);
    let place = |planes: &[f64], p: f64| {
        let cells = planes.len() - 1;
        let cell = ((p * cells as f64 + 1e-9) as usize).min(cells - 1);
        planes[cell] + (planes[cell + 1] - planes[cell]) * (p * cells as f64 - cell as f64)
    };
    let n = [across.len() - 1, across.len() - 1, along.len() - 1].map(|n| n * refinement);
    let mut g = grid(n, ElementKind::Tet4, |p| [place(&across, p[0]), place(&across, p[1]), place(&along, p[2])]);
    let at = |g: &Grid, node: &u32| g.model.nodes()[node].xyz;
    let removed: Vec<u32> = g
        .model
        .elements()
        .iter()
        .filter(|(_, e)| {
            let nodes = e.nodes.len() as f64;
            let centre = [0, 1, 2].map(|k| e.nodes.iter().map(|n| at(&g, n)[k]).sum::<f64>() / nodes);
            centre[0].abs() < rod && centre[1].abs() < rod && centre[2].abs() < 0.5 * length
        })
        .map(|(label, _)| *label)
        .collect();
    for label in removed {
        g.model.remove_element(label).unwrap();
    }

    let faces = |on: &dyn Fn([f64; 3]) -> bool| -> Vec<ElementFace> {
        let mut out = Vec::new();
        for (label, e) in g.model.elements() {
            for (i, face) in e.kind.faces().iter().enumerate() {
                if face.iter().all(|k| on(at(&g, &e.nodes[*k]))) {
                    out.push(ElementFace { element: *label, face: i as u8 + 1 });
                }
            }
        }
        out
    };
    let equal = |a: f64, b: f64| (a - b).abs() < 1e-9;
    let within = |a: f64, b: f64| a.abs() <= b + 1e-9;
    let side = |p: [f64; 3]| (equal(p[0].abs(), rod) && within(p[1], rod)) || (equal(p[1].abs(), rod) && within(p[0], rod));
    let tip = |p: [f64; 3]| equal(p[2].abs(), 0.5 * length) && within(p[0], rod) && within(p[1], rod);
    let arm = |p: [f64; 3], sign: f64| (side(p) && sign * p[2] >= 0.5 * gap - 1e-9 && within(p[2], 0.5 * length)) || (tip(p) && sign * p[2] > 0.0);
    let mut arms = faces(&|p| arm(p, 1.0));
    arms.extend(faces(&|p| arm(p, -1.0)));
    let port = faces(&|p| equal(p[0], rod) && within(p[1], rod) && within(p[2], 0.5 * gap));
    let outside = (0..3).flat_map(|k| [-0.5, 0.5].map(|x| faces(&move |p| equal(p[k], x)))).flatten().collect();

    let air: Vec<u32> = g.model.elements().keys().copied().collect();
    vacuum(&mut g, air);
    g.model.add_step(Step::new("Step", Procedure::Driven { start_hz: SPEED_OF_LIGHT, stop_hz: SPEED_OF_LIGHT, points: 1, order: 2 }), None).unwrap();
    let target = |name: &str| Target::Set(name.into());
    for (name, faces, condition) in [
        ("arms", arms, BoundaryCondition::PerfectConductor { target: target("arms") }),
        ("feed", port, BoundaryCondition::LumpedPort { target: target("feed"), port: 1, resistance: 50.0, direction: [0.0, 0.0, 1.0] }),
        ("outside", outside, BoundaryCondition::Absorbing { target: target("outside") }),
    ] {
        g.model.add_set(name, Set { faces, ..Set::default() }).unwrap();
        g.bc(name, condition);
    }
    g.model
}

/// Vacuum on `elements`.
fn vacuum(g: &mut Grid, elements: Vec<u32>) {
    g.model.add_set("air", Set { elements, ..Set::default() }).unwrap();
    g.model.add_material("vacuum", Material { electromagnetic: Some(Electromagnetic::default()), ..Material::default() }).unwrap();
    let section = Section { set: "air".into(), material: "vacuum".into(), kind: SectionKind::Solid {}, formulation: full(), reference_point: None };
    g.model.add_section("vacuum", section).unwrap();
}

/// The far field of a dipole's only port at θ = 90°, 45° and 0°, from a box 0.75 m across.
fn radiated(model: &Model) -> (DrivenPoint, FarFieldPoint) {
    let request = FarFieldRequest {
        min: [-0.375; 3],
        max: [0.375; 3],
        panels: [5; 3],
        points: 4,
        angles: vec![[std::f64::consts::FRAC_PI_2, 0.0], [std::f64::consts::FRAC_PI_4, 0.0], [0.0, 0.0]],
    };
    let point =
        solve_driven_with(model, None, &Limits { max_factor_entries: 1_000_000_000, ..Limits::default() }, Some(&request)).unwrap().points.remove(0);
    let far_field = point.port_far_fields.as_ref().unwrap()[0].far_field.clone().unwrap();
    (point, far_field)
}

/// Directivities at θ = 90° and 45° over the closed form's, and the power radiated over the power accepted.
fn against_theory(model: &Model, theory: impl Fn(f64) -> f64) -> ([f64; 2], f64) {
    let (point, far_field) = radiated(model);
    let d: Vec<f64> = far_field.pattern.iter().map(|p| p.directivity.unwrap()).collect();
    let [re, im] = point.s[0][0];
    let accepted = 1.0 - re * re - im * im;
    assert!(d[2] < 0.01 * d[0], "no radiation along the wire: {d:?}");
    // The definitions: gain · P_acc = realized gain · P_inc = D · P_rad = 4πU, with P_inc = 1 W.
    for p in &far_field.pattern {
        let (d, gain, realized) = (p.directivity.unwrap(), p.gain.unwrap(), p.realized_gain.unwrap());
        assert!((gain * accepted - d * far_field.power).abs() <= 1e-12 * realized.max(1e-6), "{p:?}");
        assert!((realized - d * far_field.power).abs() <= 1e-12 * realized.max(1e-6), "{p:?}");
    }
    ([d[0] / theory(std::f64::consts::FRAC_PI_2), d[1] / theory(std::f64::consts::FRAC_PI_4)], far_field.power / accepted)
}

/// The half-wave dipole's D = (4/Cin(2π)) cos²((π/2) cos θ)/sin²θ, 1.6409 at broadside (`theory/open.rs`, checked
/// against its pattern's integral in `open_theory.rs`; Balanis §4.6 has 1.643, from Cin(2π) rounded to 2.435).
fn half_wave(theta: f64) -> f64 {
    theory::halfwave_directivity(theta)
}

/// A short dipole's D = 1.5 sin²θ: U ∝ sin²θ, whose mean over the sphere is ½ ∫ sin³θ dθ = 2/3 (Balanis §4.3).
fn short(theta: f64) -> f64 {
    1.5 * theta.sin().powi(2)
}

fn model_with_two_ports() -> Model {
    model_with_two_ports_named(["p1", "p2"])
}

/// The same two ports with their boundary conditions named so that `step.boundary_conditions`
/// lists port 2 before port 1 when `names` is `["z2", "a1"]`.
fn model_with_two_ports_named(names: [&str; 2]) -> Model {
    let mut g = grid([8; 3], ElementKind::Tet4, |p| p);
    let removed: Vec<u32> = g
        .model
        .elements()
        .iter()
        .filter_map(|(label, element)| {
            let centre = element.nodes.iter().fold([0.0; 3], |mut sum, node| {
                let point = g.param.get(node).copied().expect("each element node has a parametric coordinate");
                for (total, coordinate) in sum.iter_mut().zip(point) {
                    *total += coordinate / element.nodes.len() as f64;
                }
                sum
            });
            (centre[0] > 3.0 / 8.0
                && centre[0] < 4.0 / 8.0
                && centre[1] > 3.0 / 8.0
                && centre[1] < 5.0 / 8.0
                && centre[2] > 3.0 / 8.0
                && centre[2] < 4.0 / 8.0)
                .then_some(*label)
        })
        .collect();
    for label in removed {
        g.model.remove_element(label).unwrap();
    }

    let elements: Vec<u32> = g.model.elements().keys().copied().collect();
    vacuum(&mut g, elements);

    let cutoff = SPEED_OF_LIGHT / (2.0 * 0.25);
    g.model.add_step(Step::new("Step", Procedure::Driven { start_hz: 0.5 * cutoff, stop_hz: 1.5 * cutoff, points: 2, order: 2 }), None).unwrap();
    for (name, x, port) in [(names[0], 3.0 / 8.0, 1), (names[1], 4.0 / 8.0, 2)] {
        g.face_set(name, move |p| p[0] == x && (3.0 / 8.0..=5.0 / 8.0).contains(&p[1]) && (3.0 / 8.0..=4.0 / 8.0).contains(&p[2]));
        g.bc(name, BoundaryCondition::WaveguidePort { target: Target::Set(name.into()), port });
    }
    let outside = (0..3).flat_map(|axis| [0.0, 1.0].map(move |at| (axis, at))).flat_map(|(axis, at)| g.faces_where(|p| p[axis] == at)).collect();
    g.model.add_set("outside", Set { faces: outside, ..Set::default() }).unwrap();
    g.bc("outside", BoundaryCondition::Absorbing { target: Target::Set("outside".into()) });
    g.model
}

#[test]
fn port_drives_produce_one_power_normalized_far_field_per_port() {
    let model = model_with_two_ports();
    let request = FarFieldRequest {
        min: [0.25; 3],
        max: [0.75; 3],
        panels: [2; 3],
        points: 2,
        angles: vec![[std::f64::consts::FRAC_PI_2, 0.0], [std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2]],
    };
    let result = solve_driven_with(&model, None, &Limits::default(), Some(&request)).unwrap();
    let below_cutoff = result.points[0].port_far_fields.as_ref().unwrap();
    assert!(below_cutoff.iter().all(|field| field.far_field.is_none()), "{below_cutoff:?}");
    let point = &result.points[1];
    let fields = point.port_far_fields.as_ref().unwrap();
    assert_eq!(fields.iter().map(|field| field.port).collect::<Vec<_>>(), [1, 2]);

    for (index, field) in fields.iter().enumerate() {
        let far_field = field.far_field.as_ref().unwrap();
        assert!(far_field.power.is_finite() && far_field.power > 0.0, "{far_field:?}");
        assert_eq!(far_field.pattern.len(), request.angles.len());
        let outgoing_power: f64 = point.s.iter().map(|row| row[index][0].powi(2) + row[index][1].powi(2)).sum();
        assert!((far_field.power + outgoing_power - 1.0).abs() < 0.2, "{} W radiated + {} W through ports", far_field.power, outgoing_power);
        let reflection = point.s[index][index];
        let accepted = 1.0 - (reflection[0] * reflection[0] + reflection[1] * reflection[1]);
        assert!(accepted > 0.0, "{accepted}");
        for direction in &far_field.pattern {
            assert!(direction.directivity.is_some_and(|value| value.is_finite() && value > 0.0));
            assert!(direction.gain.is_some_and(|value| value.is_finite() && value >= 0.0));
            assert!(direction.realized_gain.is_some_and(|value| value.is_finite() && value >= 0.0));
            let gain = direction.gain.unwrap();
            let realized = direction.realized_gain.unwrap();
            assert!((gain * accepted - realized).abs() < 1e-12 * realized.abs().max(1.0), "{gain} {accepted} {realized}");
            assert!(
                (direction.directivity.unwrap() * far_field.power - realized).abs() < 1e-12 * realized.abs().max(1.0),
                "{direction:?} with {far_field:?}"
            );
        }
    }
}

#[test]
fn port_far_fields_do_not_depend_on_the_order_ports_are_listed() {
    let request = FarFieldRequest {
        min: [0.25; 3],
        max: [0.75; 3],
        panels: [2; 3],
        points: 2,
        angles: vec![[std::f64::consts::FRAC_PI_2, 0.0], [std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2]],
    };
    let first = solve_driven_with(&model_with_two_ports(), None, &Limits::default(), Some(&request)).unwrap();
    let second = solve_driven_with(&model_with_two_ports_named(["z2", "a1"]), None, &Limits::default(), Some(&request)).unwrap();
    assert_eq!(first, second);
}

#[test]
fn port_far_field_box_and_work_are_checked_for_every_port() {
    let model = model_with_two_ports();
    let request = FarFieldRequest {
        min: [0.25; 3],
        max: [0.75; 3],
        panels: [2; 3],
        points: 2,
        angles: vec![[std::f64::consts::FRAC_PI_2, 0.0], [std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2]],
    };
    let outside_port = FarFieldRequest { min: [0.4; 3], ..request.clone() };
    let error = solve_driven_with(&model, None, &Limits::default(), Some(&outside_port)).unwrap_err().to_string();
    assert!(error.contains("does not strictly enclose every face of port 1"), "{error}");

    let small = Limits { max_factor_entries: 600, ..Limits::default() };
    let error = solve_driven_with(&model, None, &small, Some(&request)).unwrap_err().to_string();
    assert!(error.contains("transformation") && error.contains("2 drives"), "{error}");
}

#[test]
fn port_far_field_patterns_are_counted_for_every_frequency_and_port() {
    let model = model_with_two_ports();
    let request =
        FarFieldRequest { min: [0.25; 3], max: [0.75; 3], panels: [2; 3], points: 2, angles: vec![[std::f64::consts::FRAC_PI_2, 0.0]; 100] };
    let entries = 2 * 2 * request.angles.len() * std::mem::size_of::<fieldcraft_solver::PatternPoint>().div_ceil(8);
    let at_limit = Limits { max_factor_entries: entries, ..Limits::default() };
    let error = solve_driven_with(&model, None, &at_limit, Some(&request)).unwrap_err().to_string();
    assert!(error.contains("transformation") && !error.contains("patterns"), "patterns fit exactly: {error}");
    let over_limit = Limits { max_factor_entries: entries - 1, ..Limits::default() };
    let error = solve_driven_with(&model, None, &over_limit, Some(&request)).unwrap_err().to_string();
    assert!(error.contains("patterns"), "one entry short: {error}");
}

/// A port that no power leaves (one port, no absorbing boundary) reflects all it is sent: a realized gain, but no gain,
/// for what 1 − |S|² then holds is rounding.
#[test]
fn a_port_that_accepts_no_power_has_no_gain() {
    let mut model = model_with_two_ports();
    for name in ["p2", "outside"] {
        model.set_boundary_condition_active("Step", name, false).unwrap();
    }
    let request = FarFieldRequest { min: [0.25; 3], max: [0.75; 3], panels: [2; 3], points: 2, angles: vec![[std::f64::consts::FRAC_PI_2, 0.0]] };
    let result = solve_driven_with(&model, None, &Limits::default(), Some(&request)).unwrap();
    let point = &result.points[1];
    let [re, im] = point.s[0][0];
    assert!((re * re + im * im - 1.0).abs() < 1e-9, "{:?}", point.s);
    let far_field = point.port_far_fields.as_ref().unwrap()[0].far_field.as_ref().unwrap();
    assert!(far_field.pattern[0].gain.is_none(), "{far_field:?}");
    assert!(far_field.pattern[0].realized_gain.is_some_and(f64::is_finite), "{far_field:?}");
}

/// The coarse mesh is 5.1 % high at broadside, 2.0 % low at 45° and radiates 98.7 % of what the port accepts.
#[test]
fn a_lumped_port_half_wave_dipole_has_the_theoretical_pattern() {
    let (d, balance) = against_theory(&dipole(0.5, 0.02, 0.01, 1), half_wave);
    assert!(d.iter().all(|r| (r - 1.0).abs() < 0.07), "{d:?}");
    assert!((balance - 1.0).abs() < 0.03, "{balance}");
}

/// Any short dipole has D = 1.5 sin²θ; this one is λ/10 long, 2.8 % high at broadside.
#[test]
fn a_lumped_port_short_dipole_has_the_theoretical_pattern() {
    let (d, _) = against_theory(&dipole(0.1, 0.02, 0.01, 1), short);
    assert!(d.iter().all(|r| (r - 1.0).abs() < 0.05), "{d:?}");
}

/// Refined, the half-wave dipole comes nearer to its closed form and to P_rad = P_acc: 4.4 % and 0.9 % off. What a
/// lumped port accepts and the antenna does not radiate is what its sheet takes of the field that is not uniform on it,
/// so a port half the size leaves less of it: the short dipole radiates 85 %, then 94 %.
#[test]
#[ignore = "heavy: cargo xtask test --heavy (monthly heavy run)"]
fn half_wave_dipole_pattern_and_power_balance_converge() {
    let [coarse, fine] = [1, 2].map(|refinement| against_theory(&dipole(0.5, 0.02, 0.01, refinement), half_wave));
    assert!(fine.0.iter().all(|r| (r - 1.0).abs() < 0.05), "{fine:?}");
    assert!((fine.1 - 1.0).abs() < 0.015, "{fine:?}");
    assert!((fine.0[0] - 1.0).abs() < (coarse.0[0] - 1.0).abs() && (fine.1 - 1.0).abs() < (coarse.1 - 1.0).abs(), "{coarse:?} {fine:?}");
    let [large, small] = [0.01, 0.005].map(|rod| against_theory(&dipole(0.1, 2.0 * rod, rod, 1), short).1);
    assert!(large < small && small < 1.0, "{large} {small}");
}

/// Two strips in a shield that opens into a cube of vacuum 1 m across with absorbing faces, fed at its foot by a port
/// of two modes. One strip reaches the shield's mouth and the other ends halfway, so each mode turns partly into the
/// other. With `closed`, a perfect conductor shuts the mouth and nothing leaves but through the port.
fn coupled_line_into_space(closed: bool) -> Model {
    let n = [9, 6, 7];
    let mut g = grid(n, ElementKind::Tet4, |p| p);
    // In cells: x from 2 to 7, y from 2 to 4, and along z the port's back from 2 to 3 and the shield from 3 to 5.
    let cells = move |p: [f64; 3]| -> [f64; 3] { std::array::from_fn(|k| p[k] * n[k] as f64) };
    let between = |x: f64, lo: f64, hi: f64| x > lo - 1e-9 && x < hi + 1e-9;
    let in_guide = move |c: [f64; 3]| between(c[0], 2.0, 7.0) && between(c[1], 2.0, 4.0);
    let behind = |label: &u32| {
        let c = cells(centre(&g, *label));
        in_guide(c) && between(c[2], 2.0, 3.0)
    };
    let removed: Vec<u32> = g.model.elements().keys().copied().filter(behind).collect();
    for label in removed {
        g.model.remove_element(label).unwrap();
    }
    let elements: Vec<u32> = g.model.elements().keys().copied().collect();
    vacuum(&mut g, elements);

    // k₀ = 3 / m, below the shield's first cutoff of π / (5/9 m).
    let f = 3.0 * SPEED_OF_LIGHT / std::f64::consts::TAU;
    g.model.add_step(Step::new("Step", Procedure::Driven { start_hz: f, stop_hz: f, points: 1, order: 2 }), None).unwrap();
    let on = |x: f64, at: f64| (x - at).abs() < 1e-9;
    let mut metal = Vec::new();
    for (axis, at) in [(0, 2.0), (0, 7.0), (1, 2.0), (1, 4.0)] {
        metal.extend(g.faces_where(move |p| in_guide(cells(p)) && between(cells(p)[2], 2.0, 5.0) && on(cells(p)[axis], at)));
    }
    metal.extend(g.faces_where(move |p| in_guide(cells(p)) && on(cells(p)[2], 2.0)));
    for (x, top) in [(3.0, 5.0), (5.0, 4.0)] {
        metal.extend(g.faces_where(move |p| {
            let c = cells(p);
            on(c[1], 3.0) && between(c[0], x, x + 1.0) && between(c[2], 3.0, top)
        }));
    }
    if closed {
        metal.extend(g.faces_where(move |p| in_guide(cells(p)) && on(cells(p)[2], 5.0)));
    }
    metal.sort_unstable_by_key(|f| (f.element, f.face));
    metal.dedup();
    let port = g.faces_where(move |p| in_guide(cells(p)) && on(cells(p)[2], 3.0));
    let outside = box_faces(&g);
    let target = |name: &str| Target::Set(name.into());
    for (name, faces, condition) in [
        ("metal", metal, BoundaryCondition::PerfectConductor { target: target("metal") }),
        ("feed", port, BoundaryCondition::WaveguidePort { target: target("feed"), port: 1 }),
        ("outside", outside, BoundaryCondition::Absorbing { target: target("outside") }),
    ] {
        g.model.add_set(name, Set { faces, ..Set::default() }).unwrap();
        g.bc(name, condition);
    }
    g.model
}

/// What one mode of a port sends back in the other is not accepted: P_acc = 1 − Σ |S_qp|² over the port's modes. A
/// closed line returns all of it, so neither mode has a gain, though 1 − |S_pp|² alone is far from zero.
#[test]
fn a_ports_other_mode_takes_back_power_that_is_not_accepted() {
    let request =
        FarFieldRequest { min: [0.1; 3], max: [0.9; 3], panels: [3; 3], points: 3, angles: vec![[0.0, 0.0], [std::f64::consts::FRAC_PI_2, 0.0]] };
    for closed in [false, true] {
        let result = solve_driven_with(&coupled_line_into_space(closed), None, &Limits::default(), Some(&request)).unwrap();
        assert_eq!((result.modes_of(1), result.modes_of(2), result.mode_numbers()), (vec![0, 1], vec![], Some(vec![1, 2])));
        let point = &result.points[0];
        let power = |q: usize, p: usize| point.s[q][p][0].powi(2) + point.s[q][p][1].powi(2);
        let fields = point.port_far_fields.as_ref().unwrap();
        assert_eq!(fields.iter().map(|f| f.port).collect::<Vec<_>>(), [1, 1]);
        for (p, field) in fields.iter().enumerate() {
            let far_field = field.far_field.as_ref().unwrap();
            let (converted, accepted) = (power(1 - p, p), 1.0 - power(0, p) - power(1, p));
            assert!(converted > 0.01, "closed {closed}, mode {p}: {:?}", point.s);
            if closed {
                assert!(accepted.abs() < 1e-9, "{accepted:e}");
                assert!(far_field.pattern.iter().all(|d| d.gain.is_none()), "{far_field:?}");
                continue;
            }
            // The odd mode, its strips' fields opposed, radiates little: about 0.009 of it.
            assert!(accepted > 1e-3, "mode {p}: {:?}", point.s);
            for d in &far_field.pattern {
                let (gain, realized) = (d.gain.unwrap(), d.realized_gain.unwrap());
                assert!((gain * accepted - realized).abs() <= 1e-12 * realized.max(1e-6), "{gain} {accepted} {realized}");
            }
        }
    }
}
