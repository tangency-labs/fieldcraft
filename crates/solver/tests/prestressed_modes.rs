use std::collections::BTreeSet;

use fieldcraft_model::{
    ArcLength, BeamProfile, BoundaryCondition, Contact, ContactSurfaces, Coupling, CouplingKind, Direction, Directional, Distribution, Dofs, Elastic,
    ElementFace, ElementKind, Formulation, Friction, Load, Material, Model, NonlinearStatic, Procedure, ReferencePoint, Section, SectionKind, Set,
    Spring, Step, Target, Thermal, Tie,
};
use fieldcraft_solver::contact::Status;
use fieldcraft_solver::{FrequencyOptions, Limits, solve_frequency, solve_frequency_from, solve_nonlinear, solve_static};

fn hex20_slender_beam(nx: usize, length: f64, width: f64, height: f64, young: f64, density: f64, tension: f64) -> (Model, f64, f64, f64) {
    let mut m = Model::default();
    let dx = length / nx as f64;
    let ny = 1usize;
    let nz = 1usize;
    // 20-node hex grid of nx x 1 x 1 elements on [0, L] x [-b/2, b/2] x [-h/2, h/2].
    // Mid-nodes at (i2, j2, k2) in (0..=2*nx, 0..=2, 0..=2) exist unless two or three indices are odd.
    let mut grid = vec![vec![vec![None::<u32>; 2 * nz + 1]; 2 * ny + 1]; 2 * nx + 1];
    let mut label = 1u32;
    let mut root_axis = Vec::new();
    let mut tip_axis = Vec::new();
    let mut y_hold = Vec::new();
    for (i, plane) in grid.iter_mut().enumerate() {
        for (j, row) in plane.iter_mut().enumerate() {
            for (k, cell) in row.iter_mut().enumerate() {
                let odd = usize::from(i % 2 == 1) + usize::from(j % 2 == 1) + usize::from(k % 2 == 1);
                if odd >= 2 {
                    continue;
                }
                let x = 0.5 * dx * i as f64;
                let y = -0.5 * width + 0.5 * width * j as f64;
                let z = -0.5 * height + 0.5 * height * k as f64;
                m.set_node(label, [x, y, z]).unwrap();
                *cell = Some(label);
                if k == 1 && i == 0 {
                    root_axis.push(label);
                }
                if k == 1 && i == 2 * nx {
                    tip_axis.push(label);
                }
                if i == 0 || i == 2 * nx {
                    y_hold.push(label);
                }
                label += 1;
            }
        }
    }
    let mut all_elems = Vec::new();
    let mut end_faces = Vec::new();
    for ex in 0..nx {
        let i0 = 2 * ex;
        let nodes = vec![
            grid[i0][0][0].unwrap(),
            grid[i0 + 2][0][0].unwrap(),
            grid[i0 + 2][2][0].unwrap(),
            grid[i0][2][0].unwrap(),
            grid[i0][0][2].unwrap(),
            grid[i0 + 2][0][2].unwrap(),
            grid[i0 + 2][2][2].unwrap(),
            grid[i0][2][2].unwrap(),
            grid[i0 + 1][0][0].unwrap(),
            grid[i0 + 2][1][0].unwrap(),
            grid[i0 + 1][2][0].unwrap(),
            grid[i0][1][0].unwrap(),
            grid[i0 + 1][0][2].unwrap(),
            grid[i0 + 2][1][2].unwrap(),
            grid[i0 + 1][2][2].unwrap(),
            grid[i0][1][2].unwrap(),
            grid[i0][0][1].unwrap(),
            grid[i0 + 2][0][1].unwrap(),
            grid[i0 + 2][2][1].unwrap(),
            grid[i0][2][1].unwrap(),
        ];
        let el_label = (ex + 1) as u32;
        m.set_element(el_label, ElementKind::Hex20, nodes).unwrap();
        all_elems.push(el_label);
        if ex + 1 == nx {
            // +X face of Hex20: local nodes [1, 2, 6, 5] -> face 4 (1-based).
            end_faces.push(ElementFace { element: el_label, face: 4 });
        }
    }
    m.add_set("all", Set { elements: all_elems, ..Set::default() }).unwrap();
    m.add_set("root_axis", Set { nodes: root_axis, ..Set::default() }).unwrap();
    m.add_set("tip_axis", Set { nodes: tip_axis, ..Set::default() }).unwrap();
    m.add_set("y_hold", Set { nodes: y_hold, ..Set::default() }).unwrap();
    m.add_set("end", Set { faces: end_faces, ..Set::default() }).unwrap();

    // ν = 0 gives exact uniaxial stress σ_xx = T / A without Poisson end restraint.
    m.add_material("Steel", Material { elastic: Some(Elastic::Isotropic { young, poisson: 0.0 }), density: Some(density), ..Material::default() })
        .unwrap();
    m.add_section(
        "solid",
        Section {
            set: "all".into(),
            material: "Steel".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();

    m.add_boundary_condition(
        "pin_root",
        BoundaryCondition::Displacement { target: Target::Set("root_axis".into()), values: [Some(0.0), None, Some(0.0), None, None, None] },
    )
    .unwrap();
    m.add_boundary_condition(
        "pin_tip",
        BoundaryCondition::Displacement { target: Target::Set("tip_axis".into()), values: [None, None, Some(0.0), None, None, None] },
    )
    .unwrap();
    m.add_boundary_condition(
        "hold_y",
        BoundaryCondition::Displacement { target: Target::Set("y_hold".into()), values: [None, Some(0.0), None, None, None, None] },
    )
    .unwrap();

    let area = width * height;
    let inertia = width * height.powi(3) / 12.0;
    if tension != 0.0 {
        let sigma = tension / area;
        m.add_load("pull", Load::Traction { set: "end".into(), vector: [sigma, 0.0, 0.0] }).unwrap();
    }

    (m, area, inertia, width)
}

#[test]
fn tensioned_beam_matches_prestressed_euler_bernoulli_and_string_limit() {
    let length = 1.0;
    let width = 0.02;
    let height = 0.005;
    let young = 2.1e11;
    let density = 7800.0;
    let tension = 20_000.0; // T L² / (π² E I) ≈ 46.3 (string-dominated regime)
    let (base, area, inertia, _) = hex20_slender_beam(16, length, width, height, young, density, tension);

    let exact_hz = |n: usize, load: f64| -> f64 {
        let kn = n as f64 * std::f64::consts::PI / length;
        let omega2 = (young * inertia / (density * area)) * kn.powi(4) + (load / (density * area)) * kn.powi(2);
        omega2.sqrt() / (2.0 * std::f64::consts::PI)
    };

    let z_bending_hz = |model: &Model, res: &fieldcraft_solver::FrequencyResult| -> Vec<f64> {
        let mid_y_indices: Vec<usize> =
            res.nodes.iter().enumerate().filter_map(|(idx, &lbl)| model.node(lbl).filter(|n| n.xyz[1].abs() < 1e-12).map(|_| idx)).collect();
        res.modes
            .iter()
            .filter(|m| {
                let max_all = m.shape.iter().flat_map(|v| v.iter()).fold(0.0f64, |a, b| a.max(b.abs()));
                let max_cz = mid_y_indices.iter().map(|&i| m.shape[i][2].abs()).fold(0.0f64, f64::max);
                let max_cy = mid_y_indices.iter().map(|&i| m.shape[i][1].abs()).fold(0.0f64, f64::max);
                max_cz > 0.5 * max_all && max_cz > 2.0 * max_cy
            })
            .map(|m| m.frequency)
            .collect()
    };

    // 1. Nonlinear static preload (nonlinear_geometry: true) + prestressed frequency.
    let mut nl_model = base.clone();
    let mut nl_step = Step::new("Preload", Procedure::NonlinearStatic(NonlinearStatic { initial_increment: 0.5, ..NonlinearStatic::default() }));
    nl_step.boundary_conditions.extend(["pin_root".into(), "pin_tip".into(), "hold_y".into()]);
    nl_step.loads.insert("pull".into());
    nl_model.add_step(nl_step, None).unwrap();

    let mut modes_nl = Step::new("Modes", Procedure::Frequency { modes: 10, min_hz: None, max_hz: None, preload: Some("Preload".into()) });
    modes_nl.boundary_conditions.extend(["pin_root".into(), "pin_tip".into(), "hold_y".into()]);
    nl_model.add_step(modes_nl, None).unwrap();

    // Unloaded reference for comparison (same BCs, no preload).
    let mut unloaded_model = base.clone();
    let mut unloaded_modes = Step::new("Modes", Procedure::Frequency { modes: 10, min_hz: None, max_hz: None, preload: None });
    unloaded_modes.boundary_conditions.extend(["pin_root".into(), "pin_tip".into(), "hold_y".into()]);
    unloaded_model.add_step(unloaded_modes, None).unwrap();
    let r0 = solve_frequency(&unloaded_model, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    let z0 = z_bending_hz(&unloaded_model, &r0);
    assert!((z0[0] - exact_hz(1, 0.0)).abs() / exact_hz(1, 0.0) < 0.01, "unloaded f1={}", z0[0]);

    let r_nl = solve_frequency(&nl_model, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    let z_nl = z_bending_hz(&nl_model, &r_nl);
    assert!(z_nl.len() >= 3, "expected at least 3 Z-bending modes, got {z_nl:?}");
    for (mode_idx, &got) in z_nl.iter().take(3).enumerate() {
        let want = exact_hz(mode_idx + 1, tension);
        let rel = (got - want).abs() / want;
        assert!(rel < 0.01, "NL preload mode {}: got {got:.4} Hz vs exact {want:.4} Hz (rel {rel:.4})", mode_idx + 1);
    }

    // Reusing the solved StaticResult gives bit-for-bit identical frequencies.
    let solved_nl = solve_nonlinear(&nl_model, Some("Preload"), &Limits::default()).unwrap();
    let r_nl_cached = solve_frequency_from(&nl_model, Some("Modes"), &FrequencyOptions::default(), &Limits::default(), Some(&solved_nl)).unwrap();
    assert_eq!(r_nl.modes[0].frequency, r_nl_cached.modes[0].frequency);
    assert_eq!(r_nl.modes[1].frequency, r_nl_cached.modes[1].frequency);

    // 2. Linear static preload (K + K_σ) + prestressed frequency.
    let mut lin_model = base.clone();
    let mut lin_step = Step::new("Preload", Procedure::Static {});
    lin_step.boundary_conditions.extend(["pin_root".into(), "pin_tip".into(), "hold_y".into()]);
    lin_step.loads.insert("pull".into());
    lin_model.add_step(lin_step, None).unwrap();
    let mut modes_lin = Step::new("Modes", Procedure::Frequency { modes: 10, min_hz: None, max_hz: None, preload: Some("Preload".into()) });
    modes_lin.boundary_conditions.extend(["pin_root".into(), "pin_tip".into(), "hold_y".into()]);
    lin_model.add_step(modes_lin, None).unwrap();

    let r_lin = solve_frequency(&lin_model, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    let z_lin = z_bending_hz(&lin_model, &r_lin);
    assert!(z_lin.len() >= 3, "expected at least 3 linear Z-bending modes, got {z_lin:?}");
    for (mode_idx, &got) in z_lin.iter().take(3).enumerate() {
        let want = exact_hz(mode_idx + 1, tension);
        let rel = (got - want).abs() / want;
        assert!(rel < 0.01, "Linear preload mode {}: got {got:.4} Hz vs exact {want:.4} Hz (rel {rel:.4})", mode_idx + 1);
    }

    // 3. Moderate compression lowers frequency according to sqrt(1 - P/P_cr).
    let p_cr = std::f64::consts::PI.powi(2) * young * inertia / length.powi(2);
    let comp = -0.5 * p_cr;
    let (mut comp_model, _, _, _) = hex20_slender_beam(16, length, width, height, young, density, comp);
    let mut comp_step = Step::new("Preload", Procedure::Static {});
    comp_step.boundary_conditions.extend(["pin_root".into(), "pin_tip".into(), "hold_y".into()]);
    comp_step.loads.insert("pull".into());
    comp_model.add_step(comp_step, None).unwrap();
    let mut modes_comp = Step::new("Modes", Procedure::Frequency { modes: 2, min_hz: None, max_hz: None, preload: Some("Preload".into()) });
    modes_comp.boundary_conditions.extend(["pin_root".into(), "pin_tip".into(), "hold_y".into()]);
    comp_model.add_step(modes_comp, None).unwrap();
    let r_comp = solve_frequency(&comp_model, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    let z_comp = z_bending_hz(&comp_model, &r_comp);
    let want_comp = exact_hz(1, comp);
    let rel_comp = (z_comp[0] - want_comp).abs() / want_comp;
    assert!(rel_comp < 0.01, "compression mode 1: got {:.4} vs exact {want_comp:.4}", z_comp[0]);
}

/// Build two stacked Hex8 incompatible-mode beams [0, L] x [0, W] x [0, H/2] and [0, L] x [0, W] x [H/2 + gap(x), H + gap(x)],
/// clamped at x = 0, with contact between the mating faces.
fn stacked_beams(
    nx: usize,
    length: f64,
    width: f64,
    height: f64,
    step_gap: f64,
    press_half_only: bool,
    friction: Option<Friction>,
) -> (Model, Vec<(u32, u32, bool)>) {
    let mut m = Model::default();
    let dx = length / nx as f64;
    let half_h = 0.5 * height;
    let mut next_node = 1u32;
    let mut bot_grid = vec![vec![vec![0u32; 2]; 2]; nx + 1];
    let mut top_grid = vec![vec![vec![0u32; 2]; 2]; nx + 1];
    for (i, plane) in bot_grid.iter_mut().enumerate() {
        let x = dx * i as f64;
        for (j, row) in plane.iter_mut().enumerate() {
            let y = width * j as f64;
            for (k, cell) in row.iter_mut().enumerate() {
                let z = half_h * k as f64;
                m.set_node(next_node, [x, y, z]).unwrap();
                *cell = next_node;
                next_node += 1;
            }
        }
    }
    let gap_at = |i: usize| if step_gap > 0.0 && 2 * i > nx { step_gap } else { 0.0 };
    for (i, plane) in top_grid.iter_mut().enumerate() {
        let x = dx * i as f64;
        let g = gap_at(i);
        for (j, row) in plane.iter_mut().enumerate() {
            let y = width * j as f64;
            for (k, cell) in row.iter_mut().enumerate() {
                let z = half_h + g + half_h * k as f64;
                m.set_node(next_node, [x, y, z]).unwrap();
                *cell = next_node;
                next_node += 1;
            }
        }
    }

    let mut all_elems = Vec::new();
    let mut bot_top_faces = Vec::new();
    let mut top_bot_faces = Vec::new();
    let mut press_top_faces = Vec::new();
    let mut press_bot_faces = Vec::new();
    let mut next_el = 1u32;
    for ex in 0..nx {
        let b_nodes = vec![
            bot_grid[ex][0][0],
            bot_grid[ex + 1][0][0],
            bot_grid[ex + 1][1][0],
            bot_grid[ex][1][0],
            bot_grid[ex][0][1],
            bot_grid[ex + 1][0][1],
            bot_grid[ex + 1][1][1],
            bot_grid[ex][1][1],
        ];
        m.set_element(next_el, ElementKind::Hex8, b_nodes).unwrap();
        all_elems.push(next_el);
        bot_top_faces.push(ElementFace { element: next_el, face: 2 }); // +Z face
        if !press_half_only || 2 * (ex + 1) <= nx {
            press_bot_faces.push(ElementFace { element: next_el, face: 1 }); // -Z face
        }
        next_el += 1;

        let t_nodes = vec![
            top_grid[ex][0][0],
            top_grid[ex + 1][0][0],
            top_grid[ex + 1][1][0],
            top_grid[ex][1][0],
            top_grid[ex][0][1],
            top_grid[ex + 1][0][1],
            top_grid[ex + 1][1][1],
            top_grid[ex][1][1],
        ];
        m.set_element(next_el, ElementKind::Hex8, t_nodes).unwrap();
        all_elems.push(next_el);
        top_bot_faces.push(ElementFace { element: next_el, face: 1 }); // -Z face
        if !press_half_only || 2 * (ex + 1) <= nx {
            press_top_faces.push(ElementFace { element: next_el, face: 2 }); // +Z face
        }
        next_el += 1;
    }

    let clamp_nodes = vec![
        bot_grid[0][0][0],
        bot_grid[0][1][0],
        bot_grid[0][0][1],
        bot_grid[0][1][1],
        top_grid[0][0][0],
        top_grid[0][1][0],
        top_grid[0][0][1],
        top_grid[0][1][1],
    ];
    m.add_set("all", Set { elements: all_elems, ..Set::default() }).unwrap();
    m.add_set("clamp", Set { nodes: clamp_nodes, ..Set::default() }).unwrap();
    m.add_set("bot_iface", Set { faces: bot_top_faces, ..Set::default() }).unwrap();
    m.add_set("top_iface", Set { faces: top_bot_faces, ..Set::default() }).unwrap();
    m.add_set("press_top", Set { faces: press_top_faces, ..Set::default() }).unwrap();
    m.add_set("press_bot", Set { faces: press_bot_faces, ..Set::default() }).unwrap();

    m.add_material(
        "Steel",
        Material { elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }), density: Some(7800.0), ..Material::default() },
    )
    .unwrap();
    m.add_section(
        "solid",
        Section {
            set: "all".into(),
            material: "Steel".into(),
            kind: SectionKind::Solid {},
            formulation: Formulation { incompatible_modes: true, ..Formulation::default() },
            reference_point: None,
        },
    )
    .unwrap();
    m.add_boundary_condition("fix", BoundaryCondition::Fixed { target: Target::Set("clamp".into()) }).unwrap();
    // Self-equilibrated normal clamping pressure on top and bottom outer faces.
    m.add_load("clamp_top", Load::Pressure { set: "press_top".into(), magnitude: 1.0e6 }).unwrap();
    m.add_load("clamp_bot", Load::Pressure { set: "press_bot".into(), magnitude: 1.0e6 }).unwrap();

    m.add_contact(
        "pair",
        Contact {
            friction: friction.unwrap_or(Friction::NONE),
            ..Contact::new(ContactSurfaces::Pair { main: "bot_iface".into(), secondary: "top_iface".into() })
        },
    )
    .unwrap();

    let mut preload = Step::new(
        "Clamp",
        Procedure::NonlinearStatic(NonlinearStatic { nonlinear_geometry: false, initial_increment: 1.0, ..NonlinearStatic::default() }),
    );
    preload.boundary_conditions.insert("fix".into());
    preload.loads.extend(["clamp_top".into(), "clamp_bot".into()]);
    m.add_step(preload, None).unwrap();

    let mut modes = Step::new("Modes", Procedure::Frequency { modes: 4, min_hz: None, max_hz: None, preload: Some("Clamp".into()) });
    modes.boundary_conditions.insert("fix".into());
    m.add_step(modes, None).unwrap();

    let interface_pairs = (1..=nx).map(|i| (bot_grid[i][0][1], top_grid[i][0][0], gap_at(i) == 0.0)).collect();
    (m, interface_pairs)
}

#[test]
fn two_pressed_beams_vibrate_as_one_where_contact_is_closed() {
    let nx = 8;
    let length = 0.2;
    let width = 0.02;
    let height = 0.02;

    // Reference: tied beams (no contact, welded interface across z = H/2).
    let (mut tied, _) = stacked_beams(nx, length, width, height, 0.0, false, None);
    tied.remove_step("Modes").unwrap();
    tied.remove_step("Clamp").unwrap();
    tied.remove_contact("pair").unwrap();
    tied.add_tie("weld", Tie::new("bot_iface", "top_iface")).unwrap();
    let mut tied_modes = Step::new("Modes", Procedure::Frequency { modes: 4, min_hz: None, max_hz: None, preload: None });
    tied_modes.boundary_conditions.insert("fix".into());
    tied.add_step(tied_modes, None).unwrap();
    let r_tied = solve_frequency(&tied, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();

    // Uncoupled reference (no contact, no tie -> each half vibrates independently at ~1/2 frequency).
    let mut open_ref = tied.clone();
    open_ref.remove_tie("weld").unwrap();
    let r_open = solve_frequency(&open_ref, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    assert!(r_open.modes[0].frequency < 0.6 * r_tied.modes[0].frequency);

    // Case A: full closed contact with sticking friction -> matches tied monolithic cantilever!
    let stick = Some(Friction { static_coefficient: 0.8, kinetic: Some(0.8), decay: 0.0 });
    let (stuck_model, pairs_a) = stacked_beams(nx, length, width, height, 0.0, false, stick);
    let nl_stuck = solve_nonlinear(&stuck_model, Some("Clamp"), &Limits::default()).unwrap();
    assert_eq!(nl_stuck.contacts[0].closed(), nl_stuck.contacts[0].nodes.len(), "entire interface must be closed");
    let r_stuck = solve_frequency_from(&stuck_model, Some("Modes"), &FrequencyOptions::default(), &Limits::default(), Some(&nl_stuck)).unwrap();
    // Sticking contact agrees with the tied beam's first Z-bending frequency closely.
    let tied_z = r_tied.modes.iter().find(|m| m.effective_mass[2] > 0.1 * m.effective_mass[1]).unwrap().frequency;
    let stuck_z = r_stuck.modes.iter().find(|m| m.effective_mass[2] > 0.1 * m.effective_mass[1]).unwrap().frequency;
    let rel = (stuck_z - tied_z).abs() / tied_z;
    assert!(rel < 0.03, "stuck contact bending {stuck_z:.2} Hz vs tied {tied_z:.2} Hz (open was {:.2} Hz)", r_open.modes[0].frequency);
    let z_mode_idx = r_stuck.modes.iter().position(|m| m.effective_mass[2] > 0.1 * m.effective_mass[1]).unwrap();
    let shape = &r_stuck.modes[z_mode_idx].shape;
    let max_amp = shape.iter().flat_map(|v| v.iter()).fold(0.0f64, |a, b| a.max(b.abs()));
    for (nb, nt, _) in pairs_a {
        let ib = r_stuck.nodes.binary_search(&nb).unwrap();
        let it = r_stuck.nodes.binary_search(&nt).unwrap();
        let diff = (0..3).map(|c| (shape[ib][c] - shape[it][c]).abs()).fold(0.0f64, f64::max);
        assert!(diff < 0.02 * max_amp, "closed interface nodes {nb}/{nt} separated by {diff:.3e} vs max {max_amp:.3e}");
    }

    // Case B: partial contact (closed on x <= L/2, open 2 mm gap on x > L/2).
    // Closed region moves together; open prongs separate and vibrate independently.
    let (partial_model, pairs_b) = stacked_beams(nx, length, width, height, 0.002, true, stick);
    let nl_partial = solve_nonlinear(&partial_model, Some("Clamp"), &Limits::default()).unwrap();
    let closed_count = nl_partial.contacts[0].closed();
    assert!(closed_count > 0 && closed_count < nl_partial.contacts[0].nodes.len(), "expected partial contact, got {closed_count}");
    let status_of: std::collections::BTreeMap<u32, Status> =
        nl_partial.contacts[0].nodes.iter().copied().zip(nl_partial.contacts[0].status.iter().copied()).collect();
    assert!(status_of.values().any(|s| matches!(s, Status::Stick | Status::Closed)));
    let r_partial = solve_frequency_from(&partial_model, Some("Modes"), &FrequencyOptions::default(), &Limits::default(), Some(&nl_partial)).unwrap();
    // Across all extracted modes, closed pairs stay locked in normal Z (and 3D where sticking) while open prongs exhibit independent motion in at least one mode.
    let mut open_prong_moved_differently = false;
    for mode in &r_partial.modes {
        let amp = mode.shape.iter().flat_map(|v| v.iter()).fold(0.0f64, |a, b| a.max(b.abs()));
        let mut closed_max = 0.0f64;
        let mut open_max = 0.0f64;
        for &(nb, nt, _) in &pairs_b {
            let ib = r_partial.nodes.binary_search(&nb).unwrap();
            let it = r_partial.nodes.binary_search(&nt).unwrap();
            match status_of.get(&nt).copied().unwrap_or(Status::Open) {
                Status::Stick | Status::Closed => {
                    let d = (0..3).map(|c| (mode.shape[ib][c] - mode.shape[it][c]).abs()).fold(0.0f64, f64::max);
                    closed_max = closed_max.max(d);
                }
                Status::Slip => {
                    closed_max = closed_max.max((mode.shape[ib][2] - mode.shape[it][2]).abs());
                }
                Status::Open => {
                    let d = (0..3).map(|c| (mode.shape[ib][c] - mode.shape[it][c]).abs()).fold(0.0f64, f64::max);
                    open_max = open_max.max(d);
                }
            }
        }
        assert!(closed_max < 0.03 * amp, "closed half jumped by {closed_max:.3e} vs {amp:.3e}");
        if open_max > 0.1 * amp {
            open_prong_moved_differently = true;
        }
    }
    assert!(open_prong_moved_differently, "open prongs never vibrated independently");

    // Case C: frictionless closed contact couples normal (Z) motion while allowing tangential (X) slip.
    let (slip_model, pairs_c) = stacked_beams(nx, length, width, height, 0.0, false, None);
    let r_slip = solve_frequency(&slip_model, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    let slip_z_idx = r_slip.modes.iter().position(|m| m.effective_mass[2] > 0.1 * m.effective_mass[1]).unwrap();
    let slip_z_freq = r_slip.modes[slip_z_idx].frequency;
    // Slipping layers bend softer than stuck/tied layers, yet stay locked in normal Z.
    assert!(slip_z_freq < 0.85 * tied_z, "frictionless contact must allow tangential slip: {slip_z_freq:.2} vs {tied_z:.2}");
    let slip_shape = &r_slip.modes[slip_z_idx].shape;
    let slip_amp = slip_shape.iter().map(|v| v[2].abs()).fold(0.0f64, f64::max);
    for (nb, nt, _) in pairs_c {
        let ib = r_slip.nodes.binary_search(&nb).unwrap();
        let it = r_slip.nodes.binary_search(&nt).unwrap();
        assert!((slip_shape[ib][2] - slip_shape[it][2]).abs() < 0.02 * slip_amp);
    }
}

#[test]
fn prestressed_frequency_refuses_unsupported_and_hostile_inputs() {
    let (mut m, _, _, _) = hex20_slender_beam(2, 1.0, 0.02, 0.01, 2.1e11, 7800.0, 100.0);
    let mut pre = Step::new("Pre", Procedure::NonlinearStatic(NonlinearStatic::default()));
    pre.boundary_conditions.extend(["pin_root".into(), "pin_tip".into(), "hold_y".into()]);
    pre.loads.insert("pull".into());
    m.add_step(pre, None).unwrap();
    let mut modes = Step::new("Modes", Procedure::Frequency { modes: 1, min_hz: None, max_hz: None, preload: Some("Pre".into()) });
    modes.boundary_conditions.extend(["pin_root".into(), "pin_tip".into(), "hold_y".into()]);
    m.add_step(modes, None).unwrap();

    // Wrong preload StaticResult step name or missing nonlinear state is rejected cleanly.
    let mut static_res = solve_static(
        &{
            let mut sm = m.clone();
            sm.remove_step("Modes").unwrap();
            sm.replace_step({
                let mut s = Step::new("Pre", Procedure::Static {});
                s.boundary_conditions = m.step("Pre").unwrap().boundary_conditions.clone();
                s.loads = m.step("Pre").unwrap().loads.clone();
                s
            })
            .unwrap();
            sm
        },
        Some("Pre"),
        &Limits::default(),
    )
    .unwrap();
    assert!(solve_frequency_from(&m, Some("Modes"), &FrequencyOptions::default(), &Limits::default(), Some(&static_res)).is_err());
    static_res.step = "Other".into();
    assert!(solve_frequency_from(&m, Some("Modes"), &FrequencyOptions::default(), &Limits::default(), Some(&static_res)).is_err());

    // NonlinearStatic with nonlinear_geometry: true + coupling is refused cleanly.
    let mut cm = m.clone();
    let root_nodes = cm.set("root_axis").unwrap().nodes.clone();
    cm.replace_set("y_hold", Set { nodes: root_nodes, ..Set::default() }).unwrap();
    cm.add_reference_point("RP", ReferencePoint { xyz: [1.0, 0.0, 0.0], label: 0 }).unwrap();
    cm.add_coupling("c", Coupling { reference_point: "RP".into(), set: "tip_axis".into(), kind: CouplingKind::Kinematic, dofs: Dofs::all() })
        .unwrap();
    cm.add_boundary_condition(
        "hold_rp",
        BoundaryCondition::Displacement {
            target: Target::ReferencePoint("RP".into()),
            values: [None, Some(0.0), Some(0.0), Some(0.0), Some(0.0), Some(0.0)],
        },
    )
    .unwrap();
    for sname in ["Pre", "Modes"] {
        let mut s = cm.step(sname).unwrap().clone();
        s.boundary_conditions.remove("pin_tip");
        s.boundary_conditions.insert("hold_rp".into());
        cm.replace_step(s).unwrap();
    }
    let nl_res = solve_nonlinear(&cm, Some("Pre"), &Limits::default()).unwrap();
    let err = solve_frequency_from(&cm, Some("Modes"), &FrequencyOptions::default(), &Limits::default(), Some(&nl_res)).unwrap_err();
    assert!(matches!(err, fieldcraft_solver::Error::NotSupported(_)), "{err}");

    // Linear static preload with contact is refused cleanly.
    let (mut contact_lin, _) = stacked_beams(2, 0.2, 0.02, 0.02, 0.0, false, None);
    contact_lin.remove_step("Modes").unwrap();
    contact_lin
        .replace_step(Step {
            name: "Clamp".into(),
            procedure: Procedure::Static {},
            output: BTreeSet::new(),
            boundary_conditions: contact_lin.step("Clamp").unwrap().boundary_conditions.clone(),
            loads: contact_lin.step("Clamp").unwrap().loads.clone(),
        })
        .unwrap();
    let mut m_lin = Step::new("Modes", Procedure::Frequency { modes: 1, min_hz: None, max_hz: None, preload: Some("Clamp".into()) });
    m_lin.boundary_conditions.insert("fix".into());
    contact_lin.add_step(m_lin, None).unwrap();
    let err = solve_frequency(&contact_lin, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap_err();
    assert!(matches!(err, fieldcraft_solver::Error::NotSupported(_)), "{err}");
}

#[test]
fn tensioned_truss_matches_exact_string_stiffness_and_beam_is_refused() {
    // A pin-ended rod2 strut of length L braced laterally at its top by a spring k, under axial
    // force P: the consistent lateral mass at the top is m_22 = ρ A L / 3 and the exact lateral
    // stiffness is k + P / L (string matrix K_σ = (P / L) [[I, -I], [-I, I]]; Cook et al. 2002,
    // ch. 18; Bažant & Cedolin 1991, §1.1).
    let (length, area, young, density, k, load) = (2.0, 0.01, 2e5, 1.0, 50.0, 10.0);
    let build = |axial_force: f64| {
        let mut m = Model::default();
        m.set_node(1, [0.0, 0.0, 0.0]).unwrap();
        m.set_node(2, [0.0, 0.0, length]).unwrap();
        m.set_element(1, ElementKind::Rod2, vec![1, 2]).unwrap();
        m.add_set("strut", Set { elements: vec![1], ..Set::default() }).unwrap();
        m.add_set("base", Set { nodes: vec![1], ..Set::default() }).unwrap();
        m.add_set("top", Set { nodes: vec![2], ..Set::default() }).unwrap();
        m.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: 0.3 }), density: Some(density), ..Material::default() })
            .unwrap();
        m.add_section(
            "strut",
            Section {
                set: "strut".into(),
                material: "Mat".into(),
                kind: SectionKind::Rod { area },
                formulation: Formulation::default(),
                reference_point: None,
            },
        )
        .unwrap();
        m.add_boundary_condition(
            "pin",
            BoundaryCondition::Displacement { target: Target::Set("base".into()), values: [Some(0.0), Some(0.0), Some(0.0), None, None, None] },
        )
        .unwrap();
        m.add_boundary_condition(
            "guide",
            BoundaryCondition::Displacement { target: Target::Set("top".into()), values: [None, Some(0.0), None, None, None, None] },
        )
        .unwrap();
        m.add_spring("brace", Spring::Spring { first: Target::Set("top".into()), second: None, direction: Direction::Dof(1), stiffness: k }).unwrap();
        m.add_load("axial", Load::Force { target: Target::Set("top".into()), vector: [0.0, 0.0, axial_force], distribution: Distribution::Total })
            .unwrap();
        let mut pre = Step::new("Preload", Procedure::Static {});
        pre.boundary_conditions.extend(["pin".into(), "guide".into()]);
        pre.loads.insert("axial".into());
        m.add_step(pre, None).unwrap();
        let mut modes = Step::new("Modes", Procedure::Frequency { modes: 1, min_hz: None, max_hz: None, preload: Some("Preload".into()) });
        modes.boundary_conditions.extend(["pin".into(), "guide".into()]);
        m.add_step(modes, None).unwrap();
        m
    };

    let m_eff = density * area * length / 3.0;
    for p in [load, -load] {
        let model = build(p);
        let r = solve_frequency(&model, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
        let want_hz = ((k + p / length) / m_eff).sqrt() / (2.0 * std::f64::consts::PI);
        let got_hz = r.modes[0].frequency;
        assert!((got_hz - want_hz).abs() / want_hz < 1e-10, "truss preload P={p}: got {got_hz:.12} vs {want_hz:.12}");
    }

    // Beams have no initial-stress stiffness yet and are refused by name in linear prestressed frequency.
    let mut beam = Model::default();
    beam.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    beam.set_node(2, [1.0, 0.0, 0.0]).unwrap();
    beam.set_element(1, ElementKind::Beam2, vec![1, 2]).unwrap();
    beam.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    beam.add_set("root", Set { nodes: vec![1], ..Set::default() }).unwrap();
    beam.add_set("tip", Set { nodes: vec![2], ..Set::default() }).unwrap();
    beam.add_material("Mat", Material { elastic: Some(Elastic::Isotropic { young, poisson: 0.3 }), density: Some(density), ..Material::default() })
        .unwrap();
    beam.add_section(
        "beam",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Beam { profile: BeamProfile::Circle { radius: 0.01 }, orientation: [0.0, 1.0, 0.0] },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    beam.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("root".into()) }).unwrap();
    beam.add_load("pull", Load::Force { target: Target::Set("tip".into()), vector: [1.0, 0.0, 0.0], distribution: Distribution::Total }).unwrap();
    let mut pre = Step::new("Preload", Procedure::Static {});
    pre.boundary_conditions.insert("clamp".into());
    pre.loads.insert("pull".into());
    beam.add_step(pre, None).unwrap();
    let mut modes = Step::new("Modes", Procedure::Frequency { modes: 1, min_hz: None, max_hz: None, preload: Some("Preload".into()) });
    modes.boundary_conditions.insert("clamp".into());
    beam.add_step(modes, None).unwrap();
    let err = solve_frequency(&beam, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap_err();
    assert!(matches!(err, fieldcraft_solver::Error::NotSupported(_)) && err.to_string().contains("beams"), "{err}");
}

#[test]
fn nonlinear_preload_uses_achieved_end_state_temperatures() {
    // A slender bar held axially at both ends and thermally cycled back to its reference
    // temperature (load_path: 0 -> 1 -> 0) finishes stress-free; its prestressed modes must match
    // the unloaded bar rather than evaluating at the peak step temperature.
    let (mut m, _, _, _) = hex20_slender_beam(8, 1.0, 0.02, 0.005, 2.1e11, 7800.0, 0.0);
    let t_ref = 293.15;
    m.replace_material(
        "Steel",
        Material {
            elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.0 }),
            density: Some(7800.0),
            thermal: Some(Thermal {
                conductivity: None,
                specific_heat: None,
                expansion: Some(Directional::Isotropic(1e-5)),
                reference_temperature: t_ref,
            }),
            ..Material::default()
        },
    )
    .unwrap();
    // Hold x on both ends so peak heating (+1 K) creates ~49% of the Euler buckling load.
    m.replace_boundary_condition(
        "pin_tip",
        BoundaryCondition::Displacement { target: Target::Set("tip_axis".into()), values: [Some(0.0), None, Some(0.0), None, None, None] },
    )
    .unwrap();
    let all_nodes: Vec<u32> = m.nodes().keys().copied().collect();
    m.add_set("all_nodes", Set { nodes: all_nodes, ..Set::default() }).unwrap();
    m.add_load("heat", Load::Temperature { target: Target::Set("all_nodes".into()), value: t_ref + 1.0 }).unwrap();

    let mut unloaded = m.clone();
    let mut u_modes = Step::new("Modes", Procedure::Frequency { modes: 4, min_hz: None, max_hz: None, preload: None });
    u_modes.boundary_conditions.extend(["pin_root".into(), "pin_tip".into(), "hold_y".into()]);
    unloaded.add_step(u_modes, None).unwrap();
    let r_unloaded = solve_frequency(&unloaded, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();

    let mut cycled = m;
    let mut pre = Step::new(
        "Cycle",
        Procedure::NonlinearStatic(NonlinearStatic {
            nonlinear_geometry: true,
            initial_increment: 0.5,
            load_path: Some(vec![[0.0, 0.0], [0.5, 1.0], [1.0, 0.0]]),
            ..NonlinearStatic::default()
        }),
    );
    pre.boundary_conditions.extend(["pin_root".into(), "pin_tip".into(), "hold_y".into()]);
    pre.loads.insert("heat".into());
    cycled.add_step(pre, None).unwrap();
    let mut c_modes = Step::new("Modes", Procedure::Frequency { modes: 4, min_hz: None, max_hz: None, preload: Some("Cycle".into()) });
    c_modes.boundary_conditions.extend(["pin_root".into(), "pin_tip".into(), "hold_y".into()]);
    cycled.add_step(c_modes, None).unwrap();
    let r_cycled = solve_frequency(&cycled, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();

    let rel = (r_cycled.modes[0].frequency - r_unloaded.modes[0].frequency).abs() / r_unloaded.modes[0].frequency;
    assert!(
        rel < 1e-6,
        "cooled bar frequency {:.6} Hz diverged from unloaded {:.6} Hz (rel {rel:.3e})",
        r_cycled.modes[0].frequency,
        r_unloaded.modes[0].frequency
    );
}

#[test]
fn preload_warnings_propagate_without_duplicating_setup_warnings() {
    // 1. Nonlinear arc-length preload stopped at max_increments = 1 propagates its cap warning.
    let (mut nl_model, _, _, _) = hex20_slender_beam(4, 1.0, 0.02, 0.01, 2.1e11, 7800.0, 1000.0);
    let mut nl_pre = Step::new(
        "Preload",
        Procedure::NonlinearStatic(NonlinearStatic {
            nonlinear_geometry: true,
            arc_length: Some(ArcLength::default()),
            initial_increment: 0.2,
            max_increment: 0.2,
            max_increments: 1,
            ..NonlinearStatic::default()
        }),
    );
    nl_pre.boundary_conditions.extend(["pin_root".into(), "pin_tip".into(), "hold_y".into()]);
    nl_pre.loads.insert("pull".into());
    nl_model.add_step(nl_pre, None).unwrap();
    let mut nl_modes = Step::new("Modes", Procedure::Frequency { modes: 2, min_hz: None, max_hz: None, preload: Some("Preload".into()) });
    nl_modes.boundary_conditions.extend(["pin_root".into(), "pin_tip".into(), "hold_y".into()]);
    nl_model.add_step(nl_modes, None).unwrap();

    let r_nl = solve_frequency(&nl_model, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    let cap_warnings: Vec<_> = r_nl.warnings.iter().filter(|w| w.contains("ended at its cap of 1 increments")).collect();
    assert_eq!(cap_warnings.len(), 1, "expected arc-length cap warning once, got {:?}", r_nl.warnings);
    let unique_nl: BTreeSet<_> = r_nl.warnings.iter().collect();
    assert_eq!(unique_nl.len(), r_nl.warnings.len(), "duplicate warnings in nonlinear prestressed result: {:?}", r_nl.warnings);

    // 2. Linear preload warning (shell temperature load producing no thermal strain) propagates once.
    let mut sh = Model::default();
    sh.set_node(1, [0.0, 0.0, 0.0]).unwrap();
    sh.set_node(2, [1.0, 0.0, 0.0]).unwrap();
    sh.set_node(3, [1.0, 1.0, 0.0]).unwrap();
    sh.set_node(4, [0.0, 1.0, 0.0]).unwrap();
    sh.set_element(1, ElementKind::Quad4, vec![1, 2, 3, 4]).unwrap();
    sh.add_set("all", Set { elements: vec![1], ..Set::default() }).unwrap();
    sh.add_set("edge", Set { nodes: vec![1, 4], ..Set::default() }).unwrap();
    sh.add_set("nodes", Set { nodes: vec![1, 2, 3, 4], ..Set::default() }).unwrap();
    sh.add_material(
        "Steel",
        Material {
            elastic: Some(Elastic::Isotropic { young: 2.1e11, poisson: 0.3 }),
            density: Some(7800.0),
            thermal: Some(Thermal {
                conductivity: None,
                specific_heat: None,
                expansion: Some(Directional::Isotropic(1.2e-5)),
                reference_temperature: 293.15,
            }),
            ..Material::default()
        },
    )
    .unwrap();
    sh.add_section(
        "skin",
        Section {
            set: "all".into(),
            material: "Steel".into(),
            kind: SectionKind::Shell { thickness: 0.01, offset: 0.0, points: 3 },
            formulation: Formulation::default(),
            reference_point: None,
        },
    )
    .unwrap();
    sh.add_boundary_condition("clamp", BoundaryCondition::Fixed { target: Target::Set("edge".into()) }).unwrap();
    sh.add_load("heat", Load::Temperature { target: Target::Set("nodes".into()), value: 393.15 }).unwrap();
    let mut sh_pre = Step::new("Preload", Procedure::Static {});
    sh_pre.boundary_conditions.insert("clamp".into());
    sh_pre.loads.insert("heat".into());
    sh.add_step(sh_pre, None).unwrap();
    let mut sh_modes = Step::new("Modes", Procedure::Frequency { modes: 2, min_hz: None, max_hz: None, preload: Some("Preload".into()) });
    sh_modes.boundary_conditions.insert("clamp".into());
    sh.add_step(sh_modes, None).unwrap();

    let r_sh = solve_frequency(&sh, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    let shell_temp_warnings: Vec<_> = r_sh.warnings.iter().filter(|w| w.contains("shells and beams take no thermal strain yet")).collect();
    assert_eq!(shell_temp_warnings.len(), 1, "expected shell thermal warning once, got {:?}", r_sh.warnings);
    let unique_sh: BTreeSet<_> = r_sh.warnings.iter().collect();
    assert_eq!(unique_sh.len(), r_sh.warnings.len(), "duplicate warnings in linear prestressed result: {:?}", r_sh.warnings);
}

#[test]
fn thermal_restraint_controls_coupled_preload_frequency() {
    // Slender simply supported Hex20 beam: L = 1 m, EI = 100 N*m^2, rho*A = 1 kg/m, nu = 0.3.
    // Unloaded first bending frequency: f0 = 5*pi = 15.70796 Hz.
    // Uniform rise with E*A*alpha*dT = P0 = pi^2*EI/(4*L^2) = 246.74011 N:
    //   1. Axially restrained: reaction = 246.74011 N at each end, f1 -> 13.60350 Hz.
    //   2. One end free axially at the same temperature: reaction = 0, f1 -> 15.70796 Hz.
    //   3. Same force in tension: f1 -> 17.56204 Hz.
    let length: f64 = 1.0;
    let width: f64 = 0.02;
    let height: f64 = 0.01;
    let area = width * height;
    let inertia = width * height.powi(3) / 12.0;
    let young = 100.0 / inertia;
    let density = 1.0 / area;
    let p0 = std::f64::consts::PI.powi(2) * 100.0 / (4.0 * length * length);
    let alpha = 1e-5;
    let t_ref = 293.15;
    let dt = p0 / (young * area * alpha);
    let f0 = 5.0 * std::f64::consts::PI;
    let f_comp = f0 * 0.75f64.sqrt();
    let f_tens = f0 * 1.25f64.sqrt();

    let (mut base, _, _, _) = hex20_slender_beam(16, length, width, height, young, density, p0);
    base.replace_material(
        "Steel",
        Material {
            elastic: Some(Elastic::Isotropic { young, poisson: 0.3 }),
            density: Some(density),
            thermal: Some(Thermal {
                conductivity: Some(Directional::Isotropic(50.0)),
                specific_heat: None,
                expansion: Some(Directional::Isotropic(alpha)),
                reference_temperature: t_ref,
            }),
            ..Material::default()
        },
    )
    .unwrap();

    let left_face: Vec<u32> = base.nodes().iter().filter_map(|(&l, n)| (n.xyz[0].abs() < 1e-12).then_some(l)).collect();
    let right_face: Vec<u32> = base.nodes().iter().filter_map(|(&l, n)| ((n.xyz[0] - length).abs() < 1e-12).then_some(l)).collect();
    // Hold uy = 0 only on the y = 0 symmetry plane so Poisson lateral expansion in y and z is free.
    let y_center_ends: Vec<u32> = base
        .nodes()
        .iter()
        .filter_map(|(&l, n)| {
            let at_end = n.xyz[0].abs() < 1e-12 || (n.xyz[0] - length).abs() < 1e-12;
            (at_end && n.xyz[1].abs() < 1e-12).then_some(l)
        })
        .collect();
    let mut ends_temp = left_face.clone();
    ends_temp.extend_from_slice(&right_face);
    let root_axis = base.resolve_set("root_axis").unwrap().nodes;
    base.add_set("left_face", Set { nodes: left_face, ..Set::default() }).unwrap();
    base.add_set("right_face", Set { nodes: right_face, ..Set::default() }).unwrap();
    base.add_set("y_center_ends", Set { nodes: y_center_ends, ..Set::default() }).unwrap();
    base.add_set("ends_temp", Set { nodes: ends_temp, ..Set::default() }).unwrap();
    base.add_set("x_left_axis_set", Set { nodes: root_axis, ..Set::default() }).unwrap();

    base.add_boundary_condition(
        "z_root",
        BoundaryCondition::Displacement { target: Target::Set("root_axis".into()), values: [None, None, Some(0.0), None, None, None] },
    )
    .unwrap();
    base.add_boundary_condition(
        "z_tip",
        BoundaryCondition::Displacement { target: Target::Set("tip_axis".into()), values: [None, None, Some(0.0), None, None, None] },
    )
    .unwrap();
    base.add_boundary_condition(
        "x_left_face",
        BoundaryCondition::Displacement { target: Target::Set("left_face".into()), values: [Some(0.0), None, None, None, None, None] },
    )
    .unwrap();
    base.add_boundary_condition(
        "x_right_face",
        BoundaryCondition::Displacement { target: Target::Set("right_face".into()), values: [Some(0.0), None, None, None, None, None] },
    )
    .unwrap();
    base.add_boundary_condition(
        "x_left_axis",
        BoundaryCondition::Displacement { target: Target::Set("x_left_axis_set".into()), values: [Some(0.0), None, None, None, None, None] },
    )
    .unwrap();
    base.add_boundary_condition(
        "y_center",
        BoundaryCondition::Displacement { target: Target::Set("y_center_ends".into()), values: [None, Some(0.0), None, None, None, None] },
    )
    .unwrap();
    base.add_boundary_condition("heated", BoundaryCondition::Temperature { target: Target::Set("ends_temp".into()), value: t_ref + dt }).unwrap();

    let end_rx = |model: &Model, res: &fieldcraft_solver::StaticResult, at_x: f64| -> f64 {
        res.nodes.iter().zip(&res.reaction).filter_map(|(&lbl, rx)| model.node(lbl).filter(|n| (n.xyz[0] - at_x).abs() < 1e-12).map(|_| rx[0])).sum()
    };
    let first_z_bending = |model: &Model, res: &fieldcraft_solver::FrequencyResult| -> f64 {
        let mid_y: Vec<usize> =
            res.nodes.iter().enumerate().filter_map(|(i, &l)| model.node(l).filter(|n| n.xyz[1].abs() < 1e-12).map(|_| i)).collect();
        res.modes
            .iter()
            .find(|m| {
                let max_all = m.shape.iter().flat_map(|v| v.iter()).fold(0.0f64, |a, b| a.max(b.abs()));
                let max_cz = mid_y.iter().map(|&i| m.shape[i][2].abs()).fold(0.0f64, f64::max);
                let max_cy = mid_y.iter().map(|&i| m.shape[i][1].abs()).fold(0.0f64, f64::max);
                max_cz > 0.5 * max_all && max_cz > 2.0 * max_cy
            })
            .expect("first Z-bending mode")
            .frequency
    };

    // Unloaded reference on the same simply supported modal BCs.
    let mut unloaded = base.clone();
    let mut u_modes = Step::new("Modes", Procedure::Frequency { modes: 4, min_hz: None, max_hz: None, preload: None });
    u_modes.boundary_conditions.extend(["z_root".into(), "z_tip".into(), "x_left_axis".into(), "y_center".into()]);
    unloaded.add_step(u_modes, None).unwrap();
    let r_unloaded = solve_frequency(&unloaded, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    let got_unloaded = first_z_bending(&unloaded, &r_unloaded);
    assert!((got_unloaded - f0).abs() / f0 < 0.01, "unloaded f1={got_unloaded:.5} Hz vs {f0:.5} Hz");

    // 1. Axially restrained coupled preload: uniform compression -P0.
    let mut restrained = base.clone();
    let mut pre1 = Step::new("Preload", Procedure::CoupledTemperatureDisplacement {});
    pre1.boundary_conditions.extend([
        "z_root".into(),
        "z_tip".into(),
        "x_left_face".into(),
        "x_right_face".into(),
        "y_center".into(),
        "heated".into(),
    ]);
    restrained.add_step(pre1, None).unwrap();
    let mut m1 = Step::new("Modes", Procedure::Frequency { modes: 4, min_hz: None, max_hz: None, preload: Some("Preload".into()) });
    m1.boundary_conditions.extend(["z_root".into(), "z_tip".into(), "x_left_axis".into(), "y_center".into()]);
    restrained.add_step(m1, None).unwrap();
    let s1 = solve_static(&restrained, Some("Preload"), &Limits::default()).unwrap();
    let temps = s1.temperature.as_deref().expect("coupled preload temperatures");
    assert!(temps.iter().all(|&t| (t - (t_ref + dt)).abs() < 1e-6), "expected uniform elevated temperature");
    let (rx_left, rx_right) = (end_rx(&restrained, &s1, 0.0), end_rx(&restrained, &s1, length));
    assert!((rx_left - p0).abs() / p0 < 1e-6 && (rx_right + p0).abs() / p0 < 1e-6, "reactions ({rx_left:.5}, {rx_right:.5}) vs ±{p0:.5} N");
    let r1 = solve_frequency_from(&restrained, Some("Modes"), &FrequencyOptions::default(), &Limits::default(), Some(&s1)).unwrap();
    let got_comp = first_z_bending(&restrained, &r1);
    assert!((got_comp - f_comp).abs() / f_comp < 0.01, "restrained thermal f1={got_comp:.5} Hz vs {f_comp:.5} Hz");

    // 2. Same elevated temperature with the right end free axially: stress vanishes, f1 returns to f0.
    let mut free = base.clone();
    let mut pre2 = Step::new("Preload", Procedure::CoupledTemperatureDisplacement {});
    pre2.boundary_conditions.extend(["z_root".into(), "z_tip".into(), "x_left_face".into(), "y_center".into(), "heated".into()]);
    free.add_step(pre2, None).unwrap();
    let mut m2 = Step::new("Modes", Procedure::Frequency { modes: 4, min_hz: None, max_hz: None, preload: Some("Preload".into()) });
    m2.boundary_conditions.extend(["z_root".into(), "z_tip".into(), "x_left_axis".into(), "y_center".into()]);
    free.add_step(m2, None).unwrap();
    let s2 = solve_static(&free, Some("Preload"), &Limits::default()).unwrap();
    let rx_free = end_rx(&free, &s2, 0.0);
    assert!(rx_free.abs() < 1e-6 * p0, "free expansion left axial reaction {rx_free:.3e} N");
    let r2 = solve_frequency_from(&free, Some("Modes"), &FrequencyOptions::default(), &Limits::default(), Some(&s2)).unwrap();
    let got_free = first_z_bending(&free, &r2);
    assert!((got_free - f0).abs() / f0 < 0.01, "free thermal f1={got_free:.5} Hz vs {f0:.5} Hz");
    assert!((got_free - got_unloaded).abs() / got_unloaded < 1e-6, "free thermal {got_free:.6} vs unloaded {got_unloaded:.6}");

    // 3. Sign check: same force magnitude P0 in tension.
    let mut tension = base;
    let mut pre3 = Step::new("Preload", Procedure::Static {});
    pre3.boundary_conditions.extend(["z_root".into(), "z_tip".into(), "x_left_face".into(), "y_center".into()]);
    pre3.loads.insert("pull".into());
    tension.add_step(pre3, None).unwrap();
    let mut m3 = Step::new("Modes", Procedure::Frequency { modes: 4, min_hz: None, max_hz: None, preload: Some("Preload".into()) });
    m3.boundary_conditions.extend(["z_root".into(), "z_tip".into(), "x_left_axis".into(), "y_center".into()]);
    tension.add_step(m3, None).unwrap();
    let r3 = solve_frequency(&tension, Some("Modes"), &FrequencyOptions::default(), &Limits::default()).unwrap();
    let got_tens = first_z_bending(&tension, &r3);
    assert!((got_tens - f_tens).abs() / f_tens < 0.01, "tension f1={got_tens:.5} Hz vs {f_tens:.5} Hz");
    assert!(got_comp < got_free && got_free < got_tens, "expected {got_comp:.4} < {got_free:.4} < {got_tens:.4}");
}
